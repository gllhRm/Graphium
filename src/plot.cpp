#include "plot.hpp"
#include "frequency.hpp"

#include <gdiplus.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iterator>
#include <limits>
#include <map>
#include <numbers>
#include <sstream>
#include <stdexcept>

namespace graphium {
namespace {

constexpr COLORREF ink = RGB(33, 39, 59), muted = RGB(73, 82, 105), grid = RGB(226, 230, 241);

COLORREF series_color(ColorScheme scheme, std::size_t index) {
    static constexpr std::array<std::array<COLORREF, 6>, 4> schemes{{
        {RGB(74, 71, 180), RGB(9, 140, 126), RGB(195, 103, 50), RGB(152, 62, 116), RGB(56, 118, 153), RGB(113, 123, 69)},
        {RGB(0, 114, 178), RGB(230, 159, 0), RGB(0, 158, 115), RGB(213, 94, 0), RGB(204, 121, 167), RGB(86, 180, 233)},
        {RGB(33, 39, 59), RGB(92, 100, 122), RGB(144, 152, 174), RGB(58, 66, 88), RGB(118, 126, 148), RGB(176, 184, 202)},
        {RGB(108, 126, 203), RGB(76, 175, 162), RGB(223, 144, 98), RGB(187, 110, 156), RGB(100, 162, 194), RGB(148, 162, 106)}
    }};
    const auto& row = schemes.at(static_cast<std::size_t>(scheme));
    return row[index % row.size()];
}
constexpr auto pi = std::numbers::pi;
using K = Shape::Kind;

struct Datum {
    double x, y, error = 0, base = 0, width = 0;
    bool censored = false;
};
struct BoxPlot {
    double x, width, low, q1, median, q3, high;
    std::optional<double> mean;
    std::vector<double> dots;
};
struct DensityPoint {
    double value, half_width;
};
struct ViolinPlot {
    double x;
    std::array<double, 3> quartiles;
    std::vector<DensityPoint> density;
    std::vector<double> dots;
};
struct Series {
    std::wstring name;
    std::vector<Datum> points;
    bool joined = false;
    bool stepped = false;
    bool fit = false;
    std::vector<BoxPlot> boxes;
    std::vector<ViolinPlot> violins;
    std::vector<double> band;
};

bool finite(double value) { return std::isfinite(value); }
double transform(double value, bool log) { return log ? (value > 0 ? std::log10(value) : NAN) : value; }
int pixel(double v) { return static_cast<int>(std::lround(v)); }

std::vector<double> axis_ticks(double lower, double upper, bool round_values, std::optional<double> interval = {}) {
    std::vector<double> ticks;
    if (interval && (upper - lower) / *interval <= 50.) {
        for (int i = 0; i <= 50; ++i) {
            const auto value = std::fma(i, *interval, lower);
            if (value > upper || (!ticks.empty() && value <= ticks.back())) break;
            ticks.push_back(value);
        }
        if (!ticks.empty()) return ticks;
    }
    if (round_values) {
        const auto spacing = (upper - lower) / 5.;
        const auto decade = std::pow(10., std::floor(std::log10(spacing)));
        const auto unit = spacing / decade;
        constexpr std::array factors{1., 2., 2.5, 5., 10.};
        const auto factor = std::lower_bound(factors.begin(), factors.end(), unit);
        const auto step = (factor == factors.end() ? factors.back() : *factor) * decade;
        if (finite(step) && step > 0.) {
            const auto first = std::ceil(lower / step), last = std::floor(upper / step);
            for (int i = 0; i < 8 && first + i <= last; ++i) {
                const auto value = (first + i) * step;
                if (finite(value) && (ticks.empty() || value > ticks.back())) ticks.push_back(value == 0. ? 0. : value);
            }
        }
    }
    if (ticks.size() < 2) {
        ticks.clear();
        for (int i = 0; i <= 5; ++i) ticks.push_back(std::lerp(lower, upper, i / 5.));
    }
    return ticks;
}

void text(Figure& f, double x, double y, std::wstring label, int size = 13, COLORREF color = muted) {
    f.shapes.push_back({K::text, x, y, 0, 0, color, std::move(label), size});
}
void line(Figure& f, double x, double y, double a, double b, COLORREF color) {
    f.shapes.push_back({K::line, x, y, a, b, color});
}
void box(Figure& f, double x, double y, double a, double b, COLORREF color) {
    f.shapes.push_back({K::box, std::min(x, a), std::min(y, b), std::max(x, a), std::max(y, b), color});
}

std::wstring short_label(std::wstring value, std::size_t maximum) {
    std::replace(value.begin(), value.end(), L'\n', L' ');
    return value.size() <= maximum ? value : value.substr(0, maximum - 1) + L"…";
}

double error_value(SampleSummary summary, ErrorBars error) {
    if (error == ErrorBars::none || summary.n < 2) return 0;
    return error == ErrorBars::sd ? summary.sd : summary.sem();
}

double cell_number(const Table& table, std::size_t row, std::size_t col) {
    const auto& cell = table.at(row, col);
    return cell.excluded ? NAN : number(cell.text).value_or(NAN);
}

SampleSummary row_summary(const Table& table, std::size_t row, const std::vector<std::size_t>& cols) {
    std::vector<double> values;
    for (auto col : cols) values.push_back(cell_number(table, row, col));
    return summarize(values);
}

double row_error(const Table& table, std::size_t row, const std::vector<std::size_t>& cols,
                 SampleSummary summary, ErrorBars error) {
    if (error == ErrorBars::none) return 0;
    const auto& group = table.columns[cols.front()].group;
    const auto suffix = error == ErrorBars::sd ? L" · DP" : L" · EPM";
    if (!group.empty()) {
        for (std::size_t i = 0; i < table.columns.size(); ++i) {
            const auto& column = table.columns[i];
            if (column.role == Role::auxiliary && column.group == group && column.name.ends_with(suffix)) {
                const auto value = cell_number(table, row, i);
                return finite(value) ? std::abs(value) : 0;
            }
        }
    }
    return error_value(summary, error);
}

double percentile(const std::vector<double>& sorted, double fraction) {
    const auto index = std::clamp(fraction * (sorted.size() + 1.) - 1., 0., sorted.size() - 1.);
    const auto lower = static_cast<std::size_t>(index);
    return std::lerp(sorted[lower], sorted[std::min(lower + 1, sorted.size() - 1)], index - lower);
}

std::optional<BoxPlot> summarize_box(std::vector<double> values, double x, double width, const Graph& graph) {
    std::erase_if(values, [](double value) { return !finite(value); });
    if (values.empty()) return {};
    std::sort(values.begin(), values.end());
    BoxPlot result{x, width, values.front(), percentile(values, .25), percentile(values, .5),
                   percentile(values, .75), values.back()};
    switch (graph.whiskers) {
    case Whiskers::tukey: {
        const auto fence = 1.5 * (result.q3 - result.q1);
        result.low = *std::lower_bound(values.begin(), values.end(), result.q1 - fence);
        result.high = *std::prev(std::upper_bound(values.begin(), values.end(), result.q3 + fence));
        break;
    }
    case Whiskers::p10:
    case Whiskers::p5:
    case Whiskers::p2_5:
    case Whiskers::p1: {
        constexpr std::array fractions{.10, .05, .025, .01};
        const auto tail = fractions.at(static_cast<unsigned>(graph.whiskers) - static_cast<unsigned>(Whiskers::p10));
        result.low = percentile(values, tail);
        result.high = percentile(values, 1. - tail);
        break;
    }
    default: break;
    }
    if (graph.log_y && std::min(result.low, result.q1) <= 0) return {};
    if (graph.box_mean) result.mean = summarize(values).mean;
    for (auto value : values) {
        if (graph.whiskers == Whiskers::all_points || value < result.low || value > result.high) {
            result.dots.push_back(value);
        }
    }
    return result;
}

double between_fraction(double value, double low, double high) {
    const auto span = high - low;
    return finite(span) ? (value - low) / span : (value / 2. - low / 2.) / (high / 2. - low / 2.);
}

std::optional<ViolinPlot> summarize_violin(std::vector<double> values, double x, double width, const Graph& graph) {
    std::erase_if(values, [&](double value) { return !finite(value) || (graph.log_y && value <= 0.); });
    if (values.empty()) return {};
    std::sort(values.begin(), values.end());
    const auto low = values.front(), high = values.back();
    ViolinPlot result{x, {percentile(values, .25), percentile(values, .50), percentile(values, .75)}};
    if (low == high) {
        result.density.push_back({low, width * .5});
    } else {
        std::vector<double> normalized;
        normalized.reserve(values.size());
        for (auto value : values) normalized.push_back(between_fraction(value, low, high));
        const auto sd = summarize(normalized).sd;
        const auto iqr = percentile(normalized, .75) - percentile(normalized, .25);
        const auto spread = iqr > 0. ? std::min(sd, iqr / 1.34) : sd;
        constexpr std::array smoothing{.5, 1., 2.};
        const auto bandwidth = .9 * spread * std::pow(static_cast<double>(normalized.size()), -.2) *
                               smoothing.at(static_cast<std::size_t>(graph.violin.smoothing));
        struct KernelSample { double position; std::size_t count; };
        std::vector<KernelSample> locations;
        for (auto value : normalized) {
            if (!locations.empty() && locations.back().position == value) ++locations.back().count;
            else locations.push_back({value, 1});
        }
        std::vector<double> coordinates;
        constexpr std::size_t intervals = 160, quantiles = 64;
        for (std::size_t i = 0; i <= intervals; ++i) coordinates.push_back(static_cast<double>(i) / intervals);
        for (std::size_t i = 0; i <= quantiles; ++i) coordinates.push_back(normalized[i * (values.size() - 1) / quantiles]);
        for (auto value : result.quartiles) coordinates.push_back(between_fraction(value, low, high));
        std::sort(coordinates.begin(), coordinates.end());
        coordinates.erase(std::unique(coordinates.begin(), coordinates.end()), coordinates.end());
        double maximum = 0.;
        for (auto position : coordinates) {
            const auto begin = std::lower_bound(locations.begin(), locations.end(), position - 8. * bandwidth,
                                                [](const auto& a, double b) { return a.position < b; });
            const auto end = std::upper_bound(begin, locations.end(), position + 8. * bandwidth,
                                              [](double a, const auto& b) { return a < b.position; });
            double density = 0.;
            for (auto iter = begin; iter != end; ++iter) {
                const auto distance = (position - iter->position) / bandwidth;
                density += iter->count * std::exp(-.5 * distance * distance);
            }
            maximum = std::max(maximum, density);
            result.density.push_back({std::lerp(low, high, position), density});
        }
        for (auto& point : result.density) point.half_width *= width / (2. * maximum);
    }
    if (graph.violin.points) result.dots = std::move(values);
    return result;
}

double violin_width(const std::vector<DensityPoint>& density, double value) {
    const auto next = std::lower_bound(density.begin(), density.end(), value, [](const auto& a, double b) { return a.value < b; });
    if (next == density.begin()) return next->half_width;
    if (next == density.end()) return density.back().half_width;
    const auto& before = *std::prev(next);
    return std::lerp(before.half_width, next->half_width, between_fraction(value, before.value, next->value));
}

std::vector<Series> violin_series(const Table& table, const Graph& graph, std::vector<std::wstring>& labels) {
    std::vector<Series> result;
    const auto columns = table.value_columns();
    if (table.kind != TableKind::xy && table.kind != TableKind::grouped) {
        for (auto col : columns) {
            auto& data = result.emplace_back(Series{table.columns[col].name});
            labels.push_back(data.name);
            if (auto violin = summarize_violin(numeric_column(table, col), labels.size(), .78, graph)) {
                data.violins.push_back(std::move(*violin));
            }
        }
        return result;
    }
    const auto groups = series_groups(table, columns);
    if (groups.empty()) return result;
    for (const auto& [name, indices] : groups) {
        const auto& key = table.columns[indices.front()].group;
        if (!key.empty() && std::any_of(table.columns.begin(), table.columns.end(), [&](const auto& column) {
            return column.role == Role::auxiliary && column.group == key;
        })) throw std::runtime_error("Use réplicas brutas para o diagrama de violino.");
        result.push_back({name});
    }
    using Samples = std::vector<std::vector<double>>;
    const auto x = table.kind == TableKind::xy ? table.role_column(Role::x) : std::nullopt;
    if (table.kind == TableKind::xy && !x) throw std::runtime_error("Marque uma coluna como X.");
    const auto collect = [&](Samples& samples, std::size_t r) {
        for (std::size_t i = 0; i < groups.size(); ++i) for (auto col : groups[i].second) {
            samples[i].push_back(cell_number(table, r, col));
        }
    };
    const auto append = [&](Samples& samples, double center, double spacing) {
        const auto slot = .8 * spacing / samples.size();
        bool plotted = false;
        for (std::size_t i = 0; i < samples.size(); ++i) {
            const auto position = center + (i + .5 - samples.size() / 2.) * slot;
            if (auto violin = summarize_violin(std::move(samples[i]), position, slot * .9, graph)) {
                result[i].violins.push_back(std::move(*violin));
                plotted = true;
            }
        }
        return plotted;
    };
    if (!x) {
        for (std::size_t r = 0; r < table.rows.size(); ++r) {
            Samples samples(groups.size());
            collect(samples, r);
            if (append(samples, labels.size() + 1., 1.)) labels.push_back(table.row_label(r));
        }
        return result;
    }
    std::map<double, Samples> coordinates;
    for (std::size_t r = 0; r < table.rows.size(); ++r) {
        const auto position = transform(cell_number(table, r, *x), graph.log_x);
        if (finite(position)) collect(coordinates.try_emplace(position, groups.size()).first->second, r);
    }
    auto spacing = 1.;
    if (coordinates.size() >= 2) {
        spacing = std::numeric_limits<double>::infinity();
        for (auto next = std::next(coordinates.begin()); next != coordinates.end(); ++next) {
            if (const auto gap = next->first - std::prev(next)->first; finite(gap)) spacing = std::min(spacing, gap);
        }
        if (!finite(spacing)) spacing = 1.;
    }
    for (auto& [coordinate, samples] : coordinates) append(samples, coordinate, spacing);
    return result;
}

void legend(Figure& f, const std::vector<Series>& data, int width, ColorScheme scheme) {
    double x = 62, y = 42;
    for (std::size_t i = 0; i < data.size(); ++i) {
        if (data[i].points.empty() && data[i].boxes.empty() && data[i].violins.empty()) continue;
        const auto label = short_label(data[i].name, 25);
        const double step = 29 + label.size() * 6;
        if (x + step > width - 11) { x = 62; y += 14; }
        if (y > 72) break;
        box(f, x, y + 2, x + 8, y + 10, series_color(scheme, i));
        text(f, x + 12, y - 1, label, 11);
        x += step;
    }
}

void violin_marker(Figure& figure, double left, double right, double y, ViolinLine style, COLORREF color) {
    if (style == ViolinLine::hidden) return;
    if (style == ViolinLine::solid || right - left < 6.) {
        line(figure, left, y, right, y, color);
        return;
    }
    const auto dash = style == ViolinLine::dashed ? 4. : 1.;
    for (auto x = left; x < right; x += dash + 3.) {
        line(figure, x, y, std::min(x + dash, right), y, color);
    }
}

template<class ProjectX, class ProjectY>
void draw_violin(Figure& figure, const ViolinPlot& sample, const ViolinOptions& options,
                 COLORREF color, const ProjectX& xpos, const ProjectY& ypos) {
    const auto& density = sample.density;
    const auto center = sample.x;
    if (density.size() == 1) {
        const auto [value, half] = density.front();
        line(figure, xpos(center - half), ypos(value), xpos(center + half), ypos(value), color);
    } else {
        Shape shape{K::polygon, 0., 0., 0., 0., color};
        if (options.filled) {
            shape.fill = RGB((GetRValue(color) + 3 * 255) / 4, (GetGValue(color) + 3 * 255) / 4,
                             (GetBValue(color) + 3 * 255) / 4);
        }
        shape.path.reserve(2 * density.size());
        for (const auto& point : density) shape.path.push_back({xpos(center - point.half_width), ypos(point.value)});
        for (auto point = density.rbegin(); point != density.rend(); ++point) {
            shape.path.push_back({xpos(center + point->half_width), ypos(point->value)});
        }
        figure.shapes.push_back(std::move(shape));
        for (std::size_t i = 0; i < sample.quartiles.size(); ++i) {
            const auto value = sample.quartiles[i];
            const auto width = violin_width(density, value);
            const auto style = i == 1 ? options.median : options.quartiles;
            violin_marker(figure, xpos(center - width), xpos(center + width), ypos(value), style, i == 1 ? ink : color);
        }
    }
    for (std::size_t i = 0; i < sample.dots.size(); ++i) {
        const auto value = sample.dots[i];
        const auto half = violin_width(density, value);
        const auto offset = (static_cast<int>((i * 7) % 17) - 8) / 8. * half * .65;
        figure.shapes.push_back({K::dot, xpos(center + offset), ypos(value), 2.25, 0., ink});
    }
}

Figure heatmap(const Table& t, const Graph& g, int width, int height) {
    Figure f{width, height};
    text(f, 28, 16, short_label(g.title, 84), 19, ink);
    const auto cols = t.value_columns();
    if (cols.empty()) return f;
    std::vector<std::size_t> rows;
    double min = INFINITY, max = -INFINITY;
    for (std::size_t r = 0; r < t.rows.size(); ++r) {
        bool used = false;
        for (auto c : cols) {
            const auto value = cell_number(t, r, c);
            if (!finite(value)) continue;
            used = true;
            min = std::min(min, value);
            max = std::max(max, value);
        }
        if (used) rows.push_back(r);
    }
    if (rows.empty()) { text(f, 28, 65, L"Adicione dados numéricos à tabela."); return f; }
    const double dx = (width - 131.) / cols.size(), dy = (height - 106.) / rows.size();
    const auto color = [&](double value) {
        if (!finite(value)) return grid;
        const auto q = max > min ? (value - min) / (max - min) : .5;
        return RGB(pixel(238 - 178 * q), pixel(233 - 179 * q), pixel(252 - 93 * q));
    };
    const auto col_step = std::max<std::size_t>(1, cols.size() / 8);
    const auto row_step = std::max<std::size_t>(1, rows.size() / 12);
    for (std::size_t i = 0; i < rows.size(); ++i) {
        if (i % row_step == 0) text(f, 10, 61 + i * dy, short_label(t.row_label(rows[i]), 13), 11);
        for (std::size_t j = 0; j < cols.size(); ++j) {
            if (i == 0 && j % col_step == 0) {
                text(f, 108 + j * dx, height - 37, short_label(t.columns[cols[j]].name, 11), 11);
            }
            box(f, 106 + j * dx, 56 + i * dy, 106 + (j + 1) * dx, 56 + (i + 1) * dy,
                color(cell_number(t, rows[i], cols[j])));
        }
    }
    return f;
}

Figure pie(const Table& table, const Graph& graph, int width, int height) {
    Figure f{width, height};
    text(f, 28, 16, short_label(graph.title, 84), 19, ink);
    const auto cols = table.value_columns();
    if (cols.empty()) return f;
    double total = 0;
    std::vector<std::pair<std::wstring, double>> values;
    for (std::size_t row = 0; row < table.rows.size(); ++row) {
        const auto n = cell_number(table, row, cols.front());
        if (n < 0) throw std::runtime_error("A composição exige valores não negativos.");
        if (n > 0) { total += n; values.emplace_back(table.row_label(row), n); }
    }
    if (!total) { text(f, 28, 65, L"Adicione valores positivos à tabela."); return f; }
    const auto size = std::min(width * .24, (height - 100.) / 2);
    const auto x = width * .33, y = (height + 36.) / 2;
    double angle = -pi / 2;
    for (std::size_t i = 0; i < values.size(); ++i) {
        const auto [label, count] = values[i];
        const auto sweep = 2 * pi * count / total;
        const auto color = series_color(graph.palette, i);
        f.shapes.push_back({K::wedge, x, y, size, angle, color, {}, pixel(sweep * 10000)});
        angle += sweep;
        if (graph.legend && i * 20 + 67 < static_cast<std::size_t>(height)) {
            box(f, width * .66, 66 + i * 20, width * .66 + 10, 76 + i * 20, color);
            text(f, width * .66 + 15, 63 + i * 20, short_label(label, 19) + L"  " + number_text(count / total * 100, 4) + L"%");
        }
    }
    return f;
}

std::vector<Series> series(const Project& project, const Table& t, const Graph& g, std::vector<std::wstring>& labels,
                           const std::optional<FrequencyDistribution>& distribution) {
    if (g.kind == PlotKind::violin) return violin_series(t, g, labels);
    const auto cols = t.value_columns();
    std::vector<Series> data;
    if (distribution) {
        const auto& positions = distribution->positions;
        const auto width = distribution->width / distribution->series.size();
        for (std::size_t i = 0; i < distribution->series.size(); ++i) {
            const auto& source = distribution->series[i];
            auto& out = data.emplace_back(Series{source.name, {}, distribution->cumulative, distribution->cumulative});
            if (distribution->cumulative) out.points.push_back({positions.front(), 0.});
            for (std::size_t j = 0; j < positions.size(); ++j) {
                const auto offset = (i + .5) * width - distribution->width / 2.;
                out.points.push_back(distribution->cumulative ? Datum{positions[j], source.values[j]} :
                    Datum{positions[j] + offset, source.values[j], 0., 0., width * .94});
            }
        }
    } else if (const auto method = g.kind == PlotKind::histogram ? std::nullopt : linked_plot_method(g.kind)) {
        const auto* linked = project.find_analysis(g.fit);
        if (!linked || linked->method != static_cast<unsigned>(*method)) {
            throw std::runtime_error("Vincule ao gráfico uma análise do mesmo tipo.");
        }
        const auto result = analyze(t, *linked);
        for (std::size_t i = 0; i < result.curves.size(); ++i) {
            const auto& curve = result.curves[i];
            const bool connect = g.kind == PlotKind::roc || g.kind == PlotKind::p_distribution || i > 0;
            auto& out = data.emplace_back(Series{curve.name, {}, connect, false, connect && g.kind != PlotKind::p_distribution});
            for (auto p : curve.points) out.points.push_back({p.x, p.y});
        }
        if (g.kind == PlotKind::roc) data.push_back({L"Referência", {{0, 0}, {1, 1}}, true, false, true});
    } else if (g.kind == PlotKind::survival) {
        for (const auto& curve : survival_curves(t, cols)) {
            if (curve.points.empty()) continue;
            auto& out = data.emplace_back(Series{curve.name, {{0, 1}}, true, true});
            for (const auto& point : curve.points) {
                out.points.push_back({point.time, point.probability, 0, 0, 0, point.censored > 0});
            }
        }
    } else if (g.kind == PlotKind::scatter || g.kind == PlotKind::line) {
        const auto x = t.role_column(Role::x);
        if (!x) throw std::runtime_error("Marque uma coluna como X.");
        for (const auto& [name, group] : series_groups(t, cols)) {
            auto& out = data.emplace_back(Series{name, {}, g.kind == PlotKind::line});
            for (std::size_t r = 0; r < t.rows.size(); ++r) {
                const auto xv = cell_number(t, r, *x);
                const auto s = row_summary(t, r, group);
                if (finite(xv) && s.n) out.points.push_back({xv, s.mean, row_error(t, r, group, s, g.error)});
            }
            std::stable_sort(out.points.begin(), out.points.end(), [](auto a, auto b) { return a.x < b.x; });
        }
        if (const auto* fit = project.find_analysis(g.fit)) {
            for (const auto& result : analyze(t, *fit).curves) {
                auto& out = data.emplace_back(Series{L"Ajuste · " + result.name, {}, true, false, true});
                for (const auto point : result.points) out.points.push_back({point.x, point.y});
                if (g.band != CurveBand::none) {
                    for (const auto& interval : result.intervals) {
                        out.band.push_back(g.band == CurveBand::confidence ? interval.confidence_half : interval.prediction_half);
                    }
                }
            }
        }
    } else if (g.kind == PlotKind::boxplot && t.kind == TableKind::grouped) {
        const auto groups = series_groups(t, cols);
        for (const auto& [name, indices] : groups) {
            const auto& key = t.columns[indices.front()].group;
            if (!key.empty() && std::any_of(t.columns.begin(), t.columns.end(), [&](const auto& column) {
                return column.role == Role::auxiliary && column.group == key;
            })) throw std::runtime_error("Use réplicas brutas para o diagrama de caixa.");
            data.push_back({name});
        }
        if (groups.empty()) return data;
        const auto slot = .8 / groups.size();
        for (std::size_t r = 0; r < t.rows.size(); ++r) {
            const double position = labels.size() + 1.;
            bool plotted = false;
            for (std::size_t i = 0; i < groups.size(); ++i) {
                std::vector<double> values;
                for (auto col : groups[i].second) values.push_back(cell_number(t, r, col));
                const auto x = position + (i + .5 - groups.size() / 2.) * slot;
                if (auto summary = summarize_box(std::move(values), x, slot * .9, g)) {
                    data[i].boxes.push_back(std::move(*summary));
                    plotted = true;
                }
            }
            if (plotted) labels.push_back(t.row_label(r));
        }
    } else if (g.kind == PlotKind::grouped || g.kind == PlotKind::stacked) {
        const auto groups = series_groups(t, cols);
        for (const auto& group : groups) data.push_back({group.first});
        for (std::size_t r = 0; r < t.rows.size(); ++r) {
            std::vector<SampleSummary> values;
            for (const auto& group : groups) values.push_back(row_summary(t, r, group.second));
            if (!std::any_of(values.begin(), values.end(), [](auto s) { return s.n > 0; })) continue;
            const double position = labels.size() + 1.;
            labels.push_back(t.row_label(r));
            double positive = 0, negative = 0;
            for (std::size_t i = 0; i < groups.size(); ++i) {
                const auto& s = values[i];
                if (!s.n) continue;
                if (g.kind == PlotKind::stacked) {
                    auto& base = s.mean >= 0 ? positive : negative;
                    data[i].points.push_back({position, base + s.mean, 0, base, .70});
                    base += s.mean;
                } else {
                    const auto slot = .8 / groups.size();
                    data[i].points.push_back({position + (i + .5 - groups.size() / 2.) * slot, s.mean,
                        row_error(t, r, groups[i].second, s, g.error), 0, slot * .9});
                }
            }
        }
    } else if (g.kind == PlotKind::histogram) {
        double min = INFINITY, max = -INFINITY;
        for (auto col : cols) for (auto v : numeric_column(t, col)) if (finite(v)) {
            min = std::min(min, v);
            max = std::max(max, v);
        }
        if (max == min) { min -= .5; max += .5; }
        if (max < min) return data;
        constexpr std::size_t bins = 12;
        const auto dx = (max - min) / bins;
        for (std::size_t i = 0; i < cols.size(); ++i) {
            const auto c = cols[i];
            std::array<int, bins> counts{};
            for (auto v : numeric_column(t, c)) if (finite(v)) {
                ++counts[std::min(bins - 1, static_cast<std::size_t>((v - min) / dx))];
            }
            auto& out = data.emplace_back(Series{t.columns[c].name});
            for (std::size_t bin = 0; bin < bins; ++bin) {
                const auto w = dx / cols.size();
                out.points.push_back({min + bin * dx + (i + .5) * w, static_cast<double>(counts[bin]), 0, 0, w * .9});
            }
        }
    } else {
        for (auto c : cols) {
            labels.push_back(t.columns[c].name);
            auto& out = data.emplace_back(Series{t.columns[c].name});
            auto y = numeric_column(t, c);
            if (g.kind == PlotKind::bars) {
                const auto s = summarize(y);
                if (s.n) out.points.push_back({static_cast<double>(labels.size()), s.mean, error_value(s, g.error), 0, .65});
            } else if (g.kind == PlotKind::boxplot) {
                if (auto summary = summarize_box(std::move(y), static_cast<double>(labels.size()), .55, g)) {
                    out.boxes.push_back(std::move(*summary));
                }
            } else {
                for (std::size_t i = 0; i < y.size(); ++i) if (finite(y[i])) {
                    const auto offset = (static_cast<int>((i * 37) % 19) - 9) / 70.;
                    out.points.push_back({labels.size() + offset, y[i]});
                }
            }
        }
    }
    return data;
}

std::string xml(std::wstring_view value) {
    std::string result;
    for (const char c : utf8(value)) {
        if (c == '&') result += "&amp;";
        else if (c == '<') result += "&lt;";
        else if (c == '>') result += "&gt;";
        else if (static_cast<unsigned char>(c) >= 32 || c == '\n' || c == '\t') result += c;
    }
    return result;
}

std::string css(COLORREF color) {
    return "rgb(" + std::to_string(GetRValue(color)) + "," + std::to_string(GetGValue(color)) + "," +
           std::to_string(GetBValue(color)) + ")";
}

}

Figure draw_graph(const Project& project, const Graph& g, int width, int height) {
    Figure f{width, height};
    text(f, 28, 16, short_label(g.title, 90), 19, ink);
    const auto* table = project.find_table(g.table);
    if (!table || width < 220 || height < 170) return f;
    try {
        if (g.kind == PlotKind::heatmap) return heatmap(*table, g, width, height);
        if (g.kind == PlotKind::pie) return pie(*table, g, width, height);
        std::optional<FrequencyDistribution> distribution;
        if (g.kind == PlotKind::histogram && g.fit) {
            const auto* linked = project.find_analysis(g.fit);
            if (!linked || linked->table != g.table || linked->method != static_cast<unsigned>(Method::frequency_distribution)) {
                throw std::runtime_error("Vincule uma análise de distribuição de frequências.");
            }
            distribution = frequency_distribution(*table, linked->columns, linked->frequency.value_or(FrequencyOptions{}));
        }
        std::vector<std::wstring> labels;
        const auto data = series(project, *table, g, labels, distribution);
        const bool cumulative_relative = distribution && distribution->cumulative && distribution->scale != FrequencyScale::count;
        const bool probability = cumulative_relative || g.kind == PlotKind::roc || g.kind == PlotKind::survival ||
                                 g.kind == PlotKind::p_distribution;
        const bool log_x = labels.empty() && g.log_x && g.kind != PlotKind::roc;
        const bool log_y = g.log_y && !probability && g.kind != PlotKind::bland_altman;
        double minx = INFINITY, maxx = -INFINITY, miny = INFINITY, maxy = -INFINITY;
        for (const auto& item : data) for (auto p : item.points) {
            const auto x = transform(p.x, log_x), y = transform(p.y, log_y);
            if (!finite(x) || !finite(y)) continue;
            const auto low = transform(p.y - p.error, log_y), high = transform(p.y + p.error, log_y);
            minx = std::min(minx, x - (log_x ? 0 : p.width / 2));
            maxx = std::max(maxx, x + (log_x ? 0 : p.width / 2));
            miny = std::min(miny, finite(low) ? low : y);
            maxy = std::max(maxy, finite(high) ? high : y);
            if (p.width && !log_y) {
                miny = std::min(miny, p.base);
                maxy = std::max(maxy, p.base);
            }
        }
        for (const auto& item : data) for (std::size_t j = 0; j < item.band.size(); ++j) {
            const auto& point = item.points[j];
            const auto lo = transform(point.y - item.band[j], log_y), hi = transform(point.y + item.band[j], log_y);
            if (finite(transform(point.x, log_x)) && finite(lo) && finite(hi)) {
                miny = std::min(miny, lo);
                maxy = std::max(maxy, hi);
            }
        }
        for (const auto& item : data) for (const auto& sample : item.boxes) {
            minx = std::min(minx, sample.x - sample.width / 2);
            maxx = std::max(maxx, sample.x + sample.width / 2);
            miny = std::min(miny, transform(std::min(sample.low, sample.q1), log_y));
            maxy = std::max(maxy, transform(std::max(sample.high, sample.q3), log_y));
            for (auto value : sample.dots) {
                const auto y = transform(value, log_y);
                if (!finite(y)) continue;
                miny = std::min(miny, y);
                maxy = std::max(maxy, y);
            }
        }
        for (const auto& item : data) for (const auto& sample : item.violins) {
            for (const auto& point : sample.density) {
                minx = std::min(minx, sample.x - point.half_width);
                maxx = std::max(maxx, sample.x + point.half_width);
            }
            miny = std::min(miny, transform(sample.density.front().value, log_y));
            maxy = std::max(maxy, transform(sample.density.back().value, log_y));
        }
        if (maxx < minx) { text(f, 28, 65, L"Adicione valores compatíveis com a escala dos eixos."); return f; }
        const auto dx = std::max(.04 * (maxx - minx), maxx == minx ? .5 : 0.);
        const auto dy = std::max(.06 * (maxy - miny), maxy == miny ? .5 : 0.);
        minx -= dx; maxx += dx;
        miny -= dy; maxy += dy;
        if (!labels.empty()) { minx = .25; maxx = labels.size() + .75; }
        if (g.kind == PlotKind::survival) { miny = -.02; maxy = 1.04; }
        if (g.kind == PlotKind::p_distribution) { miny = 0.; maxy = 1.; }
        if (cumulative_relative) { miny = 0.; maxy = distribution->scale == FrequencyScale::percent ? 100. : 1.; }
        if (g.kind == PlotKind::roc) { minx = miny = 0; maxx = maxy = 1; }
        const auto apply_range = [](const std::optional<AxisRange>& range, bool log, double& lower, double& upper) {
            if (!range) return;
            if (!valid_axis_range(*range, log)) throw std::runtime_error("Limites de eixo inválidos.");
            const auto span = upper - lower;
            if (range->lower) lower = transform(*range->lower, log);
            if (range->upper) upper = transform(*range->upper, log);
            if (upper <= lower) {
                const auto margin = std::max(span, .01 * std::max(std::abs(lower), std::abs(upper)));
                if (range->lower) upper = lower + margin;
                else lower = upper - margin;
            }
            if (!finite(upper - lower) || upper <= lower) throw std::runtime_error("Intervalo de eixo fora da faixa numérica.");
        };
        if (labels.empty()) apply_range(g.x_range, log_x, minx, maxx);
        apply_range(g.y_range, log_y, miny, maxy);
        const double left = 72, right = width - 26., top = g.legend ? 89. : 55., bottom = height - 60.;
        const auto xpos = [&](double x) { return left + (x - minx) / (maxx - minx) * (right - left); };
        const auto ypos = [&](double y) { return bottom - (y - miny) / (maxy - miny) * (bottom - top); };
        const auto fmt = [](double value, bool log) { return number_text(log ? std::pow(10., value) : value, 4); };
        for (auto y : axis_ticks(miny, maxy, g.kind == PlotKind::violin && !log_y,
                                 g.y_range ? g.y_range->interval : std::nullopt)) {
            const auto sy = ypos(y);
            if (g.grid) line(f, left, sy, right, sy, grid);
            text(f, 12, sy - 6, fmt(y, log_y), 11);
        }
        if (labels.empty()) for (auto x : axis_ticks(minx, maxx, g.kind == PlotKind::violin && !log_x,
                                                    g.x_range ? g.x_range->interval : std::nullopt)) {
            const auto sx = xpos(x);
            if (g.grid) line(f, sx, top, sx, bottom, grid);
            text(f, sx - 12, bottom + 9, fmt(x, log_x), 11);
        }
        const auto stride = std::max<std::size_t>(1, (labels.size() + 7) / 8);
        for (std::size_t i = 0; i < labels.size(); i += stride) {
            text(f, xpos(i + 1) - 14, bottom + 10, short_label(labels[i], 13), 11);
        }
        line(f, left, top, left, bottom, muted);
        line(f, left, bottom, right, bottom, muted);
        const auto x = table->role_column(Role::x);
        const auto xlabel = !g.xlabel.empty() ? g.xlabel :
            distribution ? (distribution->width ? L"Centro da classe" : L"Valor") : x ? table->columns[*x].name :
            g.kind == PlotKind::roc ? L"1 − Especificidade" : g.kind == PlotKind::bland_altman ? L"Média do par" :
            g.kind == PlotKind::p_distribution ? L"Posição ordenada" : L"";
        const auto ylabel = !g.ylabel.empty() ? g.ylabel : distribution ? frequency_axis(*distribution) :
                           g.kind == PlotKind::roc ? L"Sensibilidade" :
                           g.kind == PlotKind::p_distribution ? L"Valor de p" :
            g.kind == PlotKind::bland_altman ? L"Diferença A − B" : L"";
        text(f, width / 2. - xlabel.size() * 3.2, bottom + 35, short_label(xlabel, 58));
        if (!ylabel.empty()) text(f, left, top - 18, short_label(ylabel, 58));
        const auto data_start = f.shapes.size();
        for (std::size_t i = 0; i < data.size(); ++i) {
            const auto& item = data[i];
            const auto color = series_color(g.palette, i);
            const auto fill = RGB((GetRValue(color) + 6 * 255) / 7, (GetGValue(color) + 6 * 255) / 7,
                                  (GetBValue(color) + 6 * 255) / 7);
            std::vector<Point> upper, lower;
            const auto flush = [&] {
                if (upper.size() > 1) {
                    upper.insert(upper.end(), lower.rbegin(), lower.rend());
                    Shape region{K::polygon, 0, 0, 0, 0, fill};
                    region.path = std::move(upper);
                    region.fill = fill;
                    f.shapes.push_back(std::move(region));
                }
                upper.clear();
                lower.clear();
            };
            for (std::size_t j = 0; j < item.band.size(); ++j) {
                const auto& point = item.points[j];
                const auto x = transform(point.x, log_x);
                const auto lo = transform(point.y - item.band[j], log_y);
                const auto hi = transform(point.y + item.band[j], log_y);
                if (!finite(x) || !finite(lo) || !finite(hi)) {
                    flush();
                    continue;
                }
                upper.push_back({xpos(x), ypos(hi)});
                lower.push_back({xpos(x), ypos(lo)});
            }
            flush();
        }
        for (std::size_t i = 0; i < data.size(); ++i) {
            const auto& item = data[i];
            const auto color = series_color(g.palette, i);
            for (const auto& sample : item.violins) {
                draw_violin(f, sample, g.violin, color, xpos, [&](double y) { return ypos(transform(y, log_y)); });
            }
            for (const auto& sample : item.boxes) {
                const auto screen_y = [&](double value) { return ypos(transform(value, log_y)); };
                const auto sx = xpos(sample.x);
                const auto half = (xpos(sample.x + sample.width / 2) - sx);
                const auto low = screen_y(sample.low), q1 = screen_y(sample.q1), median = screen_y(sample.median);
                const auto high = screen_y(sample.high), q3 = screen_y(sample.q3);
                const auto fill = RGB((GetRValue(color) + 765) / 4, (GetGValue(color) + 765) / 4,
                                      (GetBValue(color) + 765) / 4);
                for (const auto& [tip, edge] : {std::pair{low, q1}, std::pair{high, q3}}) {
                    line(f, sx, tip, sx, edge, color);
                    line(f, sx - half * .48, tip, sx + half * .48, tip, color);
                }
                if (q1 != q3) {
                    box(f, sx - half, q3, sx + half, q1, fill);
                    line(f, sx - half, q3, sx - half, q1, color);
                    line(f, sx + half, q3, sx + half, q1, color);
                    line(f, sx - half, q3, sx + half, q3, color);
                    line(f, sx - half, q1, sx + half, q1, color);
                }
                line(f, sx - half, median, sx + half, median, ink);
                for (std::size_t j = 0; j < sample.dots.size(); ++j) {
                    const auto y = screen_y(sample.dots[j]);
                    if (!finite(y)) continue;
                    const auto offset = ((static_cast<int>((j * 13) % 11) - 5) / 5.) * half * .6;
                    f.shapes.push_back({K::dot, sx + offset, y, 2.6, 0, color});
                }
                if (sample.mean) {
                    const auto y = screen_y(*sample.mean);
                    if (finite(y)) {
                        const auto radius = std::min(4., half * .72);
                        line(f, sx - radius, y, sx + radius, y, ink);
                        line(f, sx, y - radius, sx, y + radius, ink);
                    }
                }
            }
            std::optional<Point> last;
            for (auto p : item.points) {
                const auto x = transform(p.x, log_x), y = transform(p.y, log_y);
                if (!finite(x) || !finite(y)) { last.reset(); continue; }
                const auto sx = xpos(x), sy = ypos(y);
                if (p.width) {
                    const auto a = transform(p.x - p.width / 2, log_x), b = transform(p.x + p.width / 2, log_x);
                    if (finite(a) && finite(b)) box(f, xpos(a), sy, xpos(b), ypos(log_y ? miny : p.base), color);
                } else if (!item.fit && !item.stepped) {
                    f.shapes.push_back({K::dot, sx, sy, 3.2, 0, color});
                }
                if (item.joined && last) {
                    if (item.stepped) { line(f, last->x, last->y, sx, last->y, color); line(f, sx, last->y, sx, sy, color); }
                    else line(f, last->x, last->y, sx, sy, color);
                }
                if (p.censored) line(f, sx, sy - 4, sx, sy + 4, color);
                if (p.error > 0) {
                    const auto low = transform(p.y - p.error, log_y), high = transform(p.y + p.error, log_y);
                    if (finite(low) && finite(high)) {
                        line(f, sx, ypos(low), sx, ypos(high), color);
                        line(f, sx - 4, ypos(low), sx + 4, ypos(low), color);
                        line(f, sx - 4, ypos(high), sx + 4, ypos(high), color);
                    }
                }
                last = Point{sx, sy};
            }
        }
        if ((labels.empty() && g.x_range) || g.y_range) {
            for (auto i = data_start; i < f.shapes.size(); ++i) f.shapes[i].clip = PlotClip{left, top, right, bottom};
        }
        if (g.legend) legend(f, data, width, g.palette);
    } catch (const std::exception& ex) {
        text(f, 28, 65, wide(ex.what()));
    }
    return f;
}

Figure draw_layout(const Project& project, const Layout& layout, int width, int height) {
    Figure f{width, height};
    text(f, 28, 17, short_label(layout.title, 90), 21, ink);
    if (layout.graphs.empty()) return f;
    const auto columns = std::min<std::size_t>(layout.columns, layout.graphs.size());
    const auto rows = (layout.graphs.size() + columns - 1) / columns;
    const auto dx = width / columns, dy = (height - 46) / rows;
    for (std::size_t i = 0; i < layout.graphs.size(); ++i) {
        const auto* graph = project.find_graph(layout.graphs[i]);
        if (!graph) continue;
        const double tx = (i % columns) * dx, ty = 46 + (i / columns) * dy;
        for (auto shape : draw_graph(project, *graph, dx, dy).shapes) {
            shape.x += tx;
            shape.y += ty;
            if (shape.kind == K::line || shape.kind == K::box) { shape.a += tx; shape.b += ty; }
            for (auto& point : shape.path) { point.x += tx; point.y += ty; }
            if (shape.clip) {
                shape.clip->left += tx;
                shape.clip->right += tx;
                shape.clip->top += ty;
                shape.clip->bottom += ty;
            }
            f.shapes.push_back(std::move(shape));
        }
    }
    return f;
}

static void paint_shapes(Gdiplus::Graphics& dev, const Figure& f) {
    dev.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    std::optional<PlotClip> current_clip;
    auto clip_state = dev.Save();
    for (const auto& s : f.shapes) {
        if (s.clip != current_clip) {
            dev.Restore(clip_state);
            clip_state = dev.Save();
            current_clip = s.clip;
            if (current_clip) {
                const auto& c = *current_clip;
                dev.SetClip(Gdiplus::RectF(static_cast<float>(c.left), static_cast<float>(c.top),
                    static_cast<float>(c.right - c.left), static_cast<float>(c.bottom - c.top)), Gdiplus::CombineModeIntersect);
            }
        }
        const Gdiplus::Color color(GetRValue(s.color), GetGValue(s.color), GetBValue(s.color));
        Gdiplus::SolidBrush fill(color);
        Gdiplus::Pen pen(color, 1.3f);
        using R = Gdiplus::REAL;
        const auto x = R(s.x), y = R(s.y), a = R(s.a), b = R(s.b);
        switch (s.kind) {
        case K::text: {
            Gdiplus::Font font(L"Segoe UI", R(s.font), s.font >= 19 ? Gdiplus::FontStyleBold : Gdiplus::FontStyleRegular,
                               Gdiplus::UnitPixel);
            dev.DrawString(s.text.c_str(), static_cast<int>(s.text.size()), &font, Gdiplus::PointF(x, y), &fill);
            break;
        }
        case K::line: dev.DrawLine(&pen, x, y, a, b); break;
        case K::box: dev.FillRectangle(&fill, x, y, a - x, b - y); break;
        case K::dot: dev.FillEllipse(&fill, x - a, y - a, 2 * a, 2 * a); break;
        case K::wedge: dev.FillPie(&fill, x - a, y - a, 2 * a, 2 * a, b * R(180 / pi), R(s.font / 10000. * 180 / pi)); break;
        case K::polygon: {
            std::vector<Gdiplus::PointF> points;
            points.reserve(s.path.size());
            for (const auto& point : s.path) points.emplace_back(R(point.x), R(point.y));
            if (s.fill) {
                const auto rgb = *s.fill;
                Gdiplus::SolidBrush interior(Gdiplus::Color(GetRValue(rgb), GetGValue(rgb), GetBValue(rgb)));
                dev.FillPolygon(&interior, points.data(), static_cast<INT>(points.size()));
            }
            dev.DrawPolygon(&pen, points.data(), static_cast<INT>(points.size()));
            break;
        }
        }
    }
    dev.Restore(clip_state);
}

void paint_figure(HDC dc, const Figure& f) {
    Gdiplus::Graphics dev(dc);
    dev.Clear(Gdiplus::Color::White);
    paint_shapes(dev, f);
}

void export_svg(const std::filesystem::path& path, const Figure& f, bool transparent) {
    std::ostringstream out;
    out << std::setprecision(7) << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" << f.width
        << "\" height=\"" << f.height << "\" viewBox=\"0 0 " << f.width << ' ' << f.height
        << "\">\n";
    if (!transparent) out << "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n";
    std::optional<PlotClip> current_clip;
    std::size_t clip_id = 0;
    for (const auto& s : f.shapes) {
        if (s.clip != current_clip) {
            if (current_clip) out << "</g>\n";
            current_clip = s.clip;
            if (current_clip) {
                const auto& c = *current_clip;
                out << "<defs><clipPath id=\"plot-" << ++clip_id << "\"><rect x=\"" << c.left
                    << "\" y=\"" << c.top << "\" width=\"" << c.right - c.left << "\" height=\""
                    << c.bottom - c.top << "\"/></clipPath></defs>\n<g clip-path=\"url(#plot-" << clip_id << ")\">\n";
            }
        }
        const auto color = css(s.color);
        switch (s.kind) {
        case K::text:
            out << "<text x=\"" << s.x << "\" y=\"" << s.y + s.font << "\" font-family=\"Segoe UI, sans-serif\" font-size=\""
                << s.font << "\" font-weight=\"" << (s.font >= 19 ? "bold" : "normal") << "\" fill=\"" << color
                << "\">" << xml(s.text) << "</text>\n";
            break;
        case K::line:
            out << "<line x1=\"" << s.x << "\" y1=\"" << s.y << "\" x2=\"" << s.a << "\" y2=\"" << s.b
                << "\" stroke=\"" << color << "\" stroke-width=\"1.3\"/>\n";
            break;
        case K::box:
            out << "<rect x=\"" << s.x << "\" y=\"" << s.y << "\" width=\"" << s.a - s.x << "\" height=\""
                << s.b - s.y << "\" fill=\"" << color << "\"/>\n";
            break;
        case K::dot:
            out << "<circle cx=\"" << s.x << "\" cy=\"" << s.y << "\" r=\"" << s.a << "\" fill=\"" << color << "\"/>\n";
            break;
        case K::polygon:
            out << "<polygon points=\"";
            for (const auto& point : s.path) out << point.x << ',' << point.y << ' ';
            out << "\" stroke=\"" << color << "\" stroke-width=\"1.3\" fill=\""
                << (s.fill ? css(*s.fill) : "none") << "\"/>\n";
            break;
        case K::wedge: {
            const auto sweep = s.font / 10000.;
            if (sweep >= 2 * pi - .0002) {
                out << "<circle cx=\"" << s.x << "\" cy=\"" << s.y << "\" r=\"" << s.a << "\" fill=\"" << color << "\"/>\n";
            } else {
                const double start = s.b, end = start + sweep;
                out << "<path d=\"M " << s.x << ' ' << s.y << " L " << s.x + s.a * std::cos(start) << ' '
                    << s.y + s.a * std::sin(start) << " A " << s.a << ' ' << s.a << " 0 " << (sweep > pi ? 1 : 0)
                    << " 1 " << s.x + s.a * std::cos(end) << ' ' << s.y + s.a * std::sin(end)
                    << " Z\" fill=\"" << color << "\"/>\n";
            }
            break;
        }
        }
    }
    if (current_clip) out << "</g>\n";
    out << "</svg>\n";
    write_text(path, out.str());
}

void export_raster(const std::filesystem::path& path, const Figure& f, RasterFormat format, int dpi, double scale, bool transparent) {
    const auto width = std::lround(f.width * scale), height = std::lround(f.height * scale);
    if (width < 1 || height < 1 || width > 16384 || height > 16384 || dpi <= 0) {
        throw std::runtime_error("As dimensões ou a resolução da imagem são inválidas.");
    }
    Gdiplus::Bitmap image(width, height, transparent ? PixelFormat32bppARGB : PixelFormat32bppRGB);
    if (image.GetLastStatus() != Gdiplus::Ok || image.SetResolution(dpi, dpi) != Gdiplus::Ok) {
        throw std::runtime_error("Não foi possível criar a imagem.");
    }
    {
        Gdiplus::Graphics graphics(&image);
        graphics.SetPageUnit(Gdiplus::UnitPixel);
        graphics.ScaleTransform(static_cast<float>(scale), static_cast<float>(scale));
        graphics.Clear(transparent ? Gdiplus::Color(0, 0, 0, 0) : Gdiplus::Color(Gdiplus::Color::White));
        paint_shapes(graphics, f);
    }
    constexpr std::array<unsigned long, 4> encoders{0x557cf406, 0x557cf401, 0x557cf400, 0x557cf405};
    const CLSID encoder{encoders.at(static_cast<std::size_t>(format)), 0x1a04, 0x11d3,
                        {0x9a, 0x73, 0x00, 0x00, 0xf8, 0x1e, 0xf3, 0x2e}};
    if (image.Save(path.c_str(), &encoder, nullptr) != Gdiplus::Ok) {
        throw std::runtime_error("Não foi possível exportar a imagem.");
    }
}

void export_png(const std::filesystem::path& path, const Figure& f, int dpi, double scale, bool transparent) {
    export_raster(path, f, RasterFormat::png, dpi, scale, transparent);
}

}
