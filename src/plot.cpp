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

constexpr COLORREF ink = RGB(25, 26, 30), muted = RGB(73, 82, 105), grid = RGB(217, 219, 225);
constexpr COLORREF accent_cobalt = RGB(0, 47, 167), accent_coral = RGB(194, 65, 45), neutral_dot = RGB(148, 156, 174);

COLORREF series_color(ColorScheme scheme, std::size_t index) {
    static constexpr std::array<std::array<COLORREF, 6>, 4> schemes{{
        {RGB(74, 71, 180), RGB(9, 140, 126), RGB(195, 103, 50), RGB(152, 62, 116), RGB(56, 118, 153), RGB(113, 123, 69)},
        {RGB(0, 114, 178), RGB(230, 159, 0), RGB(0, 158, 115), RGB(213, 94, 0), RGB(204, 121, 167), RGB(86, 180, 233)},
        {RGB(25, 26, 30), RGB(92, 100, 122), RGB(144, 152, 174), RGB(58, 66, 88), RGB(118, 126, 148), RGB(176, 184, 202)},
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
    bool horizontal = false;
    bool has_ci = false;
    double ci_low = 0, ci_high = 0;
    double tick_width = 0;
    std::optional<COLORREF> point_color;
    std::vector<double> raw_dots;
    std::wstring label;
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
    bool area = false;
    bool show_in_legend = true;
    std::optional<COLORREF> fixed_color;
    float stroke_scale = 1.f;
    bool dashed = false;
};

bool finite(double value) { return std::isfinite(value); }
double transform(double value, bool log) { return log ? (value > 0 ? std::log10(value) : NAN) : value; }
int pixel(double v) { return static_cast<int>(std::lround(v)); }

double normal_quantile(double p) {
    if (!(p > 0. && p < 1.)) return p <= 0. ? -INFINITY : p >= 1. ? INFINITY : NAN;
    const double q = p < .5 ? p : 1. - p;
    const double t = std::sqrt(-2. * std::log(q));
    double z = t - (2.515517 + 0.802853 * t + 0.010328 * t * t) /
                   (1. + 1.432788 * t + 0.189269 * t * t + 0.001308 * t * t * t);
    if (p < .5) z = -z;
    const double inv_sqrt_2pi = 1. / std::sqrt(2. * pi);
    for (int iter = 0; iter < 3; ++iter) {
        const double cdf = .5 * std::erfc(-z / std::numbers::sqrt2);
        const double pdf = std::exp(-.5 * z * z) * inv_sqrt_2pi;
        if (pdf > 0.) z -= (cdf - p) / pdf;
    }
    return z;
}

double beta_cf(double a, double b, double x) {
    constexpr double tiny = 1e-300;
    const auto nz = [](double v) { return std::abs(v) < tiny ? std::copysign(tiny, v) : v; };
    double c = 1., d = 1. / nz(1. - (a + b) * x / (a + 1.)), res = d;
    for (int m = 1; m <= 256; ++m) {
        const double two = 2. * m;
        const auto step = [&](double coeff) {
            d = 1. / nz(1. + coeff * d);
            c = nz(1. + coeff / c);
            return d * c;
        };
        res *= step(m * (b - m) * x / ((a + two - 1.) * (a + two)));
        const double delta = step(-(a + m) * (a + b + m) * x / ((a + two) * (a + two + 1.)));
        res *= delta;
        if (std::abs(delta - 1.) <= 2e-14) break;
    }
    return res;
}

double student_p(double t, double df) {
    if (!finite(t) || !(df > 0.)) return NAN;
    const double x = df / (df + t * t);
    if (x <= 0.) return 0.;
    if (x >= 1.) return 1.;
    const double a = df * .5, b = .5;
    const double w = std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) + a * std::log(x) + b * std::log1p(-x));
    if (x < (a + 1.) / (a + b + 2.)) return std::clamp(w * beta_cf(a, b, x) / a, 0., 1.);
    return std::clamp(1. - w * beta_cf(b, a, 1. - x) / b, 0., 1.);
}

double student_t_975(double df) {
    if (!(df > 0.)) return NAN;
    double low = 0., high = 4.;
    while (student_p(high, df) > .05 && high < 1e12) high *= 2.;
    for (int i = 0; i < 48; ++i) {
        const double mid = .5 * (low + high);
        if (student_p(mid, df) > .05) low = mid;
        else high = mid;
    }
    return .5 * (low + high);
}

std::vector<double> axis_ticks(double lower, double upper, bool round_values, std::optional<double> interval = {}) {
    std::vector<double> ticks;
    if (!finite(lower) || !finite(upper)) return ticks;
    if (upper < lower) {
        ticks.push_back(lower);
        return ticks;
    }
    if (upper == lower) {
        const double expanded_low = lower - .5, expanded_high = upper + .5;
        if (!finite(expanded_low) || !finite(expanded_high) || !(expanded_high > expanded_low)) {
            ticks.push_back(lower);
            return ticks;
        }
        lower = expanded_low;
        upper = expanded_high;
    }
    const double span = upper - lower;
    const double half_span = upper / 2. - lower / 2.;
    if (!(half_span > 0.) || !finite(half_span)) {
        ticks.push_back(lower);
        return ticks;
    }
    const double safe_span = finite(span) ? span : half_span;
    if (interval && finite(*interval) && *interval > 0. &&
        (finite(span) ? span / *interval <= 50. : half_span / *interval <= 25.)) {
        for (int i = 0; i <= 50; ++i) {
            const auto value = std::fma(i, *interval, lower);
            if (!finite(value) || value > upper || (!ticks.empty() && value <= ticks.back())) break;
            ticks.push_back(value);
        }
        if (!ticks.empty()) return ticks;
    }
    if (round_values) {
        const auto spacing = finite(span) ? span / 5. : half_span / 2.5;
        if (finite(spacing) && spacing > 0.) {
            const auto decade = std::pow(10., std::floor(std::log10(spacing)));
            if (finite(decade) && decade > 0.) {
                const auto unit = spacing / decade;
                constexpr std::array factors{1., 2., 2.5, 5., 10.};
                const auto factor = std::lower_bound(factors.begin(), factors.end(), unit);
                const auto step = (factor == factors.end() ? factors.back() : *factor) * decade;
                if (finite(step) && step > 0.) {
                    const auto first = std::ceil(lower / step), last = std::floor(upper / step);
                    if (finite(first) && finite(last)) {
                        for (int i = 0; i < 8 && first + i <= last; ++i) {
                            const auto value = (first + i) * step;
                            if (finite(value) && (ticks.empty() || value > ticks.back())) ticks.push_back(value == 0. ? 0. : value);
                        }
                    }
                }
            }
        }
    }
    if (ticks.size() < 2) {
        ticks.clear();
        for (int i = 0; i <= 5; ++i) {
            const double value = finite(span)
                ? std::lerp(lower, upper, i / 5.)
                : 2. * std::lerp(lower / 2., upper / 2., i / 5.);
            if (finite(value)) ticks.push_back(value);
        }
        if (ticks.empty()) ticks.push_back(lower);
    }
    return ticks;
}

void text(Figure& f, double x, double y, std::wstring label, int size = 13, COLORREF color = muted,
          bool data_mark = false) {
    Shape s{K::text, x, y, 0, 0, color, std::move(label), size};
    s.data_mark = data_mark;
    f.shapes.push_back(std::move(s));
}
void line(Figure& f, double x, double y, double a, double b, COLORREF color, float stroke = 1.3f,
          bool data_mark = false, std::uint8_t alpha = 255) {
    Shape s{K::line, x, y, a, b, color};
    s.stroke = stroke;
    s.data_mark = data_mark;
    s.alpha = alpha;
    f.shapes.push_back(std::move(s));
}
void dashed_line(Figure& f, double x, double y, double a, double b, COLORREF color, float stroke = 1.2f,
                 bool data_mark = false) {
    const double dx = a - x, dy = b - y;
    const double length = std::hypot(dx, dy);
    if (!(length > 0.)) return;
    const double ux = dx / length, uy = dy / length;
    constexpr double dash = 5., gap = 4.;
    for (double pos = 0.; pos < length; pos += dash + gap) {
        const double end = std::min(pos + dash, length);
        line(f, x + ux * pos, y + uy * pos, x + ux * end, y + uy * end, color, stroke, data_mark);
    }
}
void box(Figure& f, double x, double y, double a, double b, COLORREF color, bool data_mark = false, int kind_tag = 13) {
    Shape s{K::box, std::min(x, a), std::min(y, b), std::max(x, a), std::max(y, b), color};
    s.font = kind_tag;
    s.data_mark = data_mark;
    f.shapes.push_back(std::move(s));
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
        double bandwidth = .9 * spread * std::pow(static_cast<double>(normalized.size()), -.2) *
                           smoothing.at(static_cast<std::size_t>(graph.violin.smoothing));
        if (!finite(bandwidth)) bandwidth = 1e-6;
        bandwidth = std::max(1e-6, bandwidth);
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
        if (!(maximum > 0.) || !finite(maximum)) {
            result.density.clear();
            result.density.push_back({low, width * .5});
        } else {
            for (auto& point : result.density) point.half_width *= width / (2. * maximum);
        }
    }
    if (graph.violin.points) result.dots = std::move(values);
    return result;
}

double violin_width(const std::vector<DensityPoint>& density, double value) {
    if (density.empty()) return 0.;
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
        if (!data[i].show_in_legend) continue;
        if (data[i].points.empty() && data[i].boxes.empty() && data[i].violins.empty()) continue;
        const auto label = short_label(data[i].name, 25);
        const double step = 29 + label.size() * 6;
        if (x + step > width - 11) { x = 62; y += 14; }
        if (y > 72) break;
        box(f, x, y + 2, x + 8, y + 10, data[i].fixed_color.value_or(series_color(scheme, i)));
        text(f, x + 12, y - 1, label, 11);
        x += step;
    }
}

void violin_marker(Figure& figure, double left, double right, double y, ViolinLine style, COLORREF color, float stroke) {
    if (style == ViolinLine::hidden) return;
    if (style == ViolinLine::solid || right - left < 6.) {
        line(figure, left, y, right, y, color, stroke, true);
        return;
    }
    const auto dash = style == ViolinLine::dashed ? 4. : 1.;
    for (auto x = left; x < right; x += dash + 3.) {
        line(figure, x, y, std::min(x + dash, right), y, color, stroke, true);
    }
}

template<class ProjectX, class ProjectY>
void draw_violin(Figure& figure, const ViolinPlot& sample, const Graph& graph,
                 COLORREF color, const ProjectX& xpos, const ProjectY& ypos) {
    const auto& options = graph.violin;
    const float stroke = std::clamp(graph.stroke_width, .5f, 6.f);
    const double dot_r = std::max(1.4, std::clamp(static_cast<double>(graph.marker_radius), 1., 12.) * .7);
    const auto& density = sample.density;
    const auto center = sample.x;
    if (density.empty()) return;
    if (density.size() == 1) {
        const auto [value, half] = density.front();
        line(figure, xpos(center - half), ypos(value), xpos(center + half), ypos(value), color, stroke, true);
    } else {
        Shape shape{K::polygon, 0., 0., 0., 0., color};
        shape.stroke = stroke;
        shape.data_mark = true;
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
            violin_marker(figure, xpos(center - width), xpos(center + width), ypos(value), style, i == 1 ? ink : color, stroke);
        }
    }
    for (std::size_t i = 0; i < sample.dots.size(); ++i) {
        const auto value = sample.dots[i];
        const auto half = violin_width(density, value);
        const auto offset = (static_cast<int>((i * 7) % 17) - 8) / 8. * half * .65;
        Shape dot{K::dot, xpos(center + offset), ypos(value), dot_r, 0., ink};
        dot.data_mark = true;
        figure.shapes.push_back(std::move(dot));
    }
}

Figure heatmap(const Table& t, const Graph& g, int width, int height) {
    Figure f{width, height};
    text(f, 28, 16, short_label(g.title, 84), std::clamp(g.title_size, 10, 36), ink);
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
                color(cell_number(t, rows[i], cols[j])), true, 4);
        }
    }
    return f;
}

Figure pie(const Table& table, const Graph& graph, int width, int height) {
    Figure f{width, height};
    text(f, 28, 16, short_label(graph.title, 84), std::clamp(graph.title_size, 10, 36), ink);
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
        Shape wedge{K::wedge, x, y, size, angle, color, {}, pixel(sweep * 10000)};
        wedge.data_mark = true;
        f.shapes.push_back(std::move(wedge));
        angle += sweep;
        if (graph.legend && i * 20 + 67 < static_cast<std::size_t>(height)) {
            box(f, width * .66, 66 + i * 20, width * .66 + 10, 76 + i * 20, color);
            text(f, width * .66 + 15, 63 + i * 20, short_label(label, 19) + L"  " + number_text(count / total * 100, 4) + L"%");
        }
    }
    if (graph.kind == PlotKind::donut && size > 12.) {
        f.shapes.push_back({K::dot, x, y, size * .54, 0., RGB(255, 255, 255)});
        const auto total_label = number_text(total, 6);
        text(f, x - total_label.size() * 4.2, y - 12, total_label, 15, ink);
        const std::wstring sub = L"Total";
        text(f, x - sub.size() * 3.0, y + 6, sub, 11, muted);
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
            if (distribution->cumulative && !positions.empty()) out.points.push_back({positions.front(), 0.});
            for (std::size_t j = 0; j < positions.size(); ++j) {
                const auto offset = (i + .5) * width - distribution->width / 2.;
                out.points.push_back(distribution->cumulative ? Datum{positions[j], source.values[j]} :
                    Datum{positions[j] + offset, source.values[j], 0., 0., width * .94});
            }
        }
    } else if (g.kind == PlotKind::qq_plot) {
        if (g.fit != 0) {
            const auto* linked = project.find_analysis(g.fit);
            if (!linked || linked->method != static_cast<unsigned>(Method::normality_tests)) {
                throw std::runtime_error("Vincule ao gráfico uma análise de normalidade.");
            }
            const auto result = analyze(t, *linked);
            bool has_ref = false;
            std::vector<std::pair<double, std::pair<double, double>>> bounds;
            for (const auto& curve : result.curves) {
                const bool is_ref = curve.name.find(L"Refer") != std::wstring::npos ||
                                    curve.name.find(L"Linha") != std::wstring::npos;
                if (is_ref) {
                    has_ref = true;
                    Series ref{curve.name, {}, true, false, true};
                    ref.fixed_color = muted;
                    for (auto p : curve.points) ref.points.push_back({p.x, p.y});
                    data.push_back(std::move(ref));
                } else {
                    Series pts{curve.name};
                    std::vector<double> ys;
                    double zmin = INFINITY, zmax = -INFINITY;
                    for (auto p : curve.points) {
                        pts.points.push_back({p.x, p.y});
                        if (finite(p.x) && finite(p.y)) {
                            zmin = std::min(zmin, p.x);
                            zmax = std::max(zmax, p.x);
                            ys.push_back(p.y);
                        }
                    }
                    data.push_back(std::move(pts));
                    if (ys.size() >= 2 && zmax > zmin) {
                        const auto s = summarize(ys);
                        if (finite(s.sd) && s.sd > 0.) {
                            bounds.push_back({s.mean, {s.sd, zmin}});
                            bounds.push_back({s.mean, {s.sd, zmax}});
                        }
                    }
                }
            }
            if (!has_ref && bounds.size() >= 2) {
                const double mean = bounds[0].first, sd = bounds[0].second.first;
                const double zmin = bounds[0].second.second, zmax = bounds[1].second.second;
                Series ref{L"Linha normal", {{zmin, mean + sd * zmin}, {zmax, mean + sd * zmax}}, true, false, true};
                ref.show_in_legend = false;
                ref.fixed_color = muted;
                data.push_back(std::move(ref));
            }
        } else {
            for (auto c : cols) {
                std::vector<double> values = numeric_column(t, c);
                std::erase_if(values, [&](double v) { return !finite(v) || (g.log_y && v <= 0.); });
                if (values.empty()) continue;
                std::sort(values.begin(), values.end());
                const auto s = summarize(values);
                auto& out = data.emplace_back(Series{t.columns[c].name});
                for (std::size_t i = 0; i < values.size(); ++i) {
                    const double p = (i + 1. - .375) / (values.size() + .25);
                    out.points.push_back({normal_quantile(p), values[i]});
                }
                if (values.size() >= 2 && finite(s.sd) && s.sd > 0.) {
                    const double z0 = out.points.front().x, z1 = out.points.back().x;
                    Series ref{L"Linha normal", {{z0, s.mean + s.sd * z0}, {z1, s.mean + s.sd * z1}}, true, false, true};
                    ref.show_in_legend = (cols.size() == 1);
                    ref.fixed_color = muted;
                    data.push_back(std::move(ref));
                }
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
    } else if (g.kind == PlotKind::scatter || g.kind == PlotKind::line || g.kind == PlotKind::area_plot) {
        const auto x = t.role_column(Role::x);
        if (!x) throw std::runtime_error("Marque uma coluna como X.");
        const bool is_area = g.kind == PlotKind::area_plot;
        for (const auto& [name, group] : series_groups(t, cols)) {
            auto& out = data.emplace_back(Series{name, {}, g.kind == PlotKind::line || is_area});
            out.area = is_area;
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
    } else if (g.kind == PlotKind::volcano) {
        const auto x_opt = t.role_column(Role::x);
        std::size_t fc_col = 0, p_col = 0;
        if (t.kind == TableKind::xy || x_opt) {
            if (!x_opt || cols.empty()) throw std::runtime_error("O gráfico de vulcão exige coluna X (log₂FC) e coluna de p.");
            fc_col = *x_opt;
            p_col = cols.front();
        } else {
            if (cols.size() < 2) throw std::runtime_error("O gráfico de vulcão exige ao menos duas colunas (log₂FC e p).");
            fc_col = cols[0];
            p_col = cols[1];
        }
        const auto label_col = t.role_column(Role::label);
        struct VolcanoPoint { double fc, pv; std::wstring label; };
        std::vector<VolcanoPoint> raw;
        bool all_p_scale = true;
        for (std::size_t r = 0; r < t.rows.size(); ++r) {
            const double fc = cell_number(t, r, fc_col);
            const double pv = cell_number(t, r, p_col);
            if (!finite(fc) || !finite(pv)) continue;
            if (pv <= 0. || pv > 1.) all_p_scale = false;
            std::wstring lbl = label_col ? t.at(r, *label_col).text : L"";
            raw.push_back({fc, pv, std::move(lbl)});
        }
        if (raw.empty()) return data;
        constexpr double x_thresh = 1.;
        const double y_thresh = -std::log10(.05);
        Series down{L"Reduzido (p ≤ 0,05)"};
        down.fixed_color = accent_cobalt;
        Series ns{L"Não significativo"};
        ns.fixed_color = neutral_dot;
        Series up{L"Aumentado (p ≤ 0,05)"};
        up.fixed_color = accent_coral;
        for (const auto& pt : raw) {
            const double y = all_p_scale ? -std::log10(std::max(pt.pv, 1e-300)) : pt.pv;
            if (!finite(y)) continue;
            Datum d{pt.fc, y};
            d.label = pt.label;
            if (pt.fc <= -x_thresh && y >= y_thresh) {
                d.point_color = accent_cobalt;
                down.points.push_back(std::move(d));
            } else if (pt.fc >= x_thresh && y >= y_thresh) {
                d.point_color = accent_coral;
                up.points.push_back(std::move(d));
            } else {
                d.point_color = neutral_dot;
                ns.points.push_back(std::move(d));
            }
        }
        data.push_back(std::move(down));
        data.push_back(std::move(ns));
        data.push_back(std::move(up));
    } else if (g.kind == PlotKind::forest) {
        struct ForestEntry { std::wstring label; double est, lo, hi; };
        std::vector<ForestEntry> entries;
        bool bracketed_mode = false;
        if (cols.size() >= 3) {
            std::size_t complete = 0;
            bool all_bracketed = true;
            for (std::size_t r = 0; r < t.rows.size(); ++r) {
                const double est = cell_number(t, r, cols[0]);
                const double lo = cell_number(t, r, cols[1]);
                const double hi = cell_number(t, r, cols[2]);
                if (finite(est) && finite(lo) && finite(hi)) {
                    ++complete;
                    if (!(lo <= est && est <= hi)) { all_bracketed = false; break; }
                }
            }
            if (complete > 0 && all_bracketed) {
                bracketed_mode = true;
                for (std::size_t r = 0; r < t.rows.size(); ++r) {
                    const double est = cell_number(t, r, cols[0]);
                    const double lo = cell_number(t, r, cols[1]);
                    const double hi = cell_number(t, r, cols[2]);
                    if (finite(est) && finite(lo) && finite(hi)) {
                        entries.push_back({t.row_label(r), est, lo, hi});
                    }
                }
            }
        }
        if (!bracketed_mode) {
            bool used_grouped = false;
            if (t.kind == TableKind::grouped) {
                const auto groups = series_groups(t, cols);
                const bool has_reps = std::any_of(groups.begin(), groups.end(),
                                                  [](const auto& grp) { return grp.second.size() >= 2; });
                if (has_reps) {
                    used_grouped = true;
                    for (std::size_t r = 0; r < t.rows.size(); ++r) {
                        for (const auto& [gname, gcols] : groups) {
                            const auto s = row_summary(t, r, gcols);
                            if (s.n == 0) continue;
                            const double ci = s.n >= 2 ? student_t_975(s.n - 1.) * s.sem() : 0.;
                            const double err = finite(ci) ? ci : 0.;
                            entries.push_back({t.row_label(r) + L" · " + gname, s.mean, s.mean - err, s.mean + err});
                        }
                    }
                }
            }
            if (!used_grouped) {
                for (auto c : cols) {
                    const auto s = summarize(numeric_column(t, c));
                    if (s.n == 0) continue;
                    const double ci = s.n >= 2 ? student_t_975(s.n - 1.) * s.sem() : 0.;
                    const double err = finite(ci) ? ci : 0.;
                    entries.push_back({t.columns[c].name, s.mean, s.mean - err, s.mean + err});
                }
            }
        }
        if (entries.empty()) return data;
        for (std::size_t i = 0; i < entries.size(); ++i) {
            labels.push_back(entries[i].label);
            Series s{entries[i].label};
            Datum d{entries[i].est, static_cast<double>(entries.size() - i)};
            d.has_ci = true;
            d.ci_low = entries[i].lo;
            d.ci_high = entries[i].hi;
            s.points.push_back(std::move(d));
            data.push_back(std::move(s));
        }
    } else if (g.kind == PlotKind::horizontal_bars) {
        struct BarEntry { std::wstring label; double value, error; };
        std::vector<BarEntry> entries;
        if (t.kind == TableKind::parts && !cols.empty()) {
            for (std::size_t r = 0; r < t.rows.size(); ++r) {
                const double v = cell_number(t, r, cols.front());
                if (finite(v)) entries.push_back({t.row_label(r), v, 0.});
            }
        } else {
            for (auto c : cols) {
                const auto s = summarize(numeric_column(t, c));
                if (s.n) entries.push_back({t.columns[c].name, s.mean, error_value(s, g.error)});
            }
        }
        for (std::size_t i = 0; i < entries.size(); ++i) {
            labels.push_back(entries[i].label);
            Series s{entries[i].label};
            Datum d{entries[i].value, static_cast<double>(entries.size() - i), entries[i].error, 0., .65};
            d.horizontal = true;
            s.points.push_back(std::move(d));
            data.push_back(std::move(s));
        }
    } else if (g.kind == PlotKind::before_after) {
        std::vector<Series> dot_series;
        std::vector<Series> lines;
        if (t.kind == TableKind::grouped) {
            const auto groups = series_groups(t, cols);
            if (groups.empty()) return data;
            std::size_t max_rep = 0;
            for (const auto& [name, gcols] : groups) {
                labels.push_back(name);
                dot_series.push_back(Series{name});
                max_rep = std::max(max_rep, gcols.size());
            }
            for (std::size_t r = 0; r < t.rows.size(); ++r) {
                for (std::size_t rep = 0; rep < max_rep; ++rep) {
                    Series traj{L"", {}, true, false, true};
                    traj.show_in_legend = false;
                    traj.fixed_color = RGB(140, 148, 166);
                    for (std::size_t gi = 0; gi < groups.size(); ++gi) {
                        if (rep >= groups[gi].second.size()) continue;
                        const double v = cell_number(t, r, groups[gi].second[rep]);
                        if (!finite(v)) continue;
                        const double x = static_cast<double>(gi + 1);
                        traj.points.push_back({x, v});
                        dot_series[gi].points.push_back({x, v});
                    }
                    if (traj.points.size() >= 2) lines.push_back(std::move(traj));
                }
            }
        } else {
            for (std::size_t ci = 0; ci < cols.size(); ++ci) {
                const auto name = t.columns[cols[ci]].name;
                labels.push_back(name);
                dot_series.push_back(Series{name});
            }
            for (std::size_t r = 0; r < t.rows.size(); ++r) {
                Series traj{L"", {}, true, false, true};
                traj.show_in_legend = false;
                traj.fixed_color = RGB(140, 148, 166);
                for (std::size_t ci = 0; ci < cols.size(); ++ci) {
                    const double v = cell_number(t, r, cols[ci]);
                    if (!finite(v)) continue;
                    const double x = static_cast<double>(ci + 1);
                    traj.points.push_back({x, v});
                    dot_series[ci].points.push_back({x, v});
                }
                if (traj.points.size() >= 2) lines.push_back(std::move(traj));
            }
        }
        Series mean_line{L"Média", {}, true, false, true};
        mean_line.fixed_color = ink;
        mean_line.stroke_scale = 1.6f;
        for (std::size_t i = 0; i < dot_series.size(); ++i) {
            std::vector<double> vals;
            for (const auto& pt : dot_series[i].points) vals.push_back(pt.y);
            const auto s = summarize(vals);
            if (s.n) mean_line.points.push_back({static_cast<double>(i + 1), s.mean});
        }
        for (auto& ds : dot_series) data.push_back(std::move(ds));
        for (auto& tr : lines) data.push_back(std::move(tr));
        if (mean_line.points.size() >= 2) data.push_back(std::move(mean_line));
    } else if (g.kind == PlotKind::grouped_dots) {
        const auto groups = series_groups(t, cols);
        for (const auto& group : groups) data.push_back({group.first});
        if (groups.empty()) return data;
        const auto slot = .8 / groups.size();
        for (std::size_t r = 0; r < t.rows.size(); ++r) {
            std::vector<std::vector<double>> reps(groups.size());
            bool any = false;
            for (std::size_t i = 0; i < groups.size(); ++i) {
                for (auto col : groups[i].second) {
                    const double v = cell_number(t, r, col);
                    if (finite(v)) { reps[i].push_back(v); any = true; }
                }
            }
            if (!any) continue;
            const double position = labels.size() + 1.;
            labels.push_back(t.row_label(r));
            for (std::size_t i = 0; i < groups.size(); ++i) {
                if (reps[i].empty()) continue;
                const auto s = summarize(reps[i]);
                Datum d{position + (i + .5 - groups.size() / 2.) * slot, s.mean,
                        row_error(t, r, groups[i].second, s, g.error), 0., 0.};
                d.tick_width = slot * .8;
                d.raw_dots = std::move(reps[i]);
                data[i].points.push_back(std::move(d));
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
            if (g.kind == PlotKind::bars || g.kind == PlotKind::bars_dots) {
                const auto s = summarize(y);
                if (s.n) {
                    Datum d{static_cast<double>(labels.size()), s.mean, error_value(s, g.error), 0, .65};
                    if (g.kind == PlotKind::bars_dots) {
                        for (auto v : y) if (finite(v)) d.raw_dots.push_back(v);
                    }
                    out.points.push_back(std::move(d));
                }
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
    text(f, 28, 16, short_label(g.title, 90), std::clamp(g.title_size, 10, 36), ink);
    const auto* table = project.find_table(g.table);
    if (!table || width < 220 || height < 170) return f;
    const float stroke_w = std::clamp(g.stroke_width, .5f, 6.f);
    const double marker_r = std::clamp(static_cast<double>(g.marker_radius), 1., 12.);
    const float axis_w = g.preset == GraphPresetKind::presentation_contrast ? 1.6f
                       : g.preset == GraphPresetKind::publication_minimal ? 1.1f : 1.3f;
    try {
        if (g.kind == PlotKind::heatmap) return heatmap(*table, g, width, height);
        if (g.kind == PlotKind::pie || g.kind == PlotKind::donut) return pie(*table, g, width, height);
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
        const bool y_labels = !labels.empty() && (g.kind == PlotKind::forest || g.kind == PlotKind::horizontal_bars);
        const bool x_labels = !labels.empty() && !y_labels;
        const bool log_x = !x_labels && g.log_x && g.kind != PlotKind::roc && g.kind != PlotKind::volcano && g.kind != PlotKind::qq_plot;
        const bool log_y = !y_labels && g.log_y && !probability && g.kind != PlotKind::bland_altman && g.kind != PlotKind::volcano;
        double minx = INFINITY, maxx = -INFINITY, miny = INFINITY, maxy = -INFINITY;
        for (const auto& item : data) for (const auto& p : item.points) {
            if (p.horizontal) {
                const auto x = transform(p.x, log_x), y = p.y;
                if (!finite(x) || !finite(y)) continue;
                const auto low = transform(p.x - p.error, log_x), high = transform(p.x + p.error, log_x);
                minx = std::min(minx, finite(low) ? low : x);
                maxx = std::max(maxx, finite(high) ? high : x);
                if (!log_x) {
                    minx = std::min(minx, p.base);
                    maxx = std::max(maxx, p.base);
                }
                miny = std::min(miny, y - p.width / 2);
                maxy = std::max(maxy, y + p.width / 2);
                continue;
            }
            if (p.has_ci) {
                const auto x = transform(p.x, log_x), y = p.y;
                if (!finite(x) || !finite(y)) continue;
                const auto lo = transform(p.ci_low, log_x), hi = transform(p.ci_high, log_x);
                minx = std::min(minx, finite(lo) ? std::min(x, lo) : x);
                maxx = std::max(maxx, finite(hi) ? std::max(x, hi) : x);
                miny = std::min(miny, y);
                maxy = std::max(maxy, y);
                continue;
            }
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
            if (item.area && !log_y) {
                miny = std::min(miny, 0.);
                maxy = std::max(maxy, 0.);
            }
            for (const double dv : p.raw_dots) {
                const auto dy_val = transform(dv, log_y);
                if (finite(dy_val)) {
                    miny = std::min(miny, dy_val);
                    maxy = std::max(maxy, dy_val);
                }
            }
        }
        for (const auto& item : data) {
            if (item.band.empty() || item.band.size() != item.points.size()) continue;
            for (std::size_t j = 0; j < item.band.size(); ++j) {
                const auto& point = item.points[j];
                const auto lo = transform(point.y - item.band[j], log_y), hi = transform(point.y + item.band[j], log_y);
                if (finite(transform(point.x, log_x)) && finite(lo) && finite(hi)) {
                    miny = std::min(miny, lo);
                    maxy = std::max(maxy, hi);
                }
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
            if (sample.density.empty()) continue;
            for (const auto& point : sample.density) {
                minx = std::min(minx, sample.x - point.half_width);
                maxx = std::max(maxx, sample.x + point.half_width);
            }
            const auto lo = transform(sample.density.front().value, log_y);
            const auto hi = transform(sample.density.back().value, log_y);
            if (finite(lo)) miny = std::min(miny, lo);
            if (finite(hi)) maxy = std::max(maxy, hi);
        }
        if (maxx < minx || maxy < miny || !finite(minx) || !finite(maxx) || !finite(miny) || !finite(maxy)) {
            text(f, 28, 65, L"Adicione valores compatíveis com a escala dos eixos.");
            return f;
        }
        if (g.kind == PlotKind::forest && !log_x) { minx = std::min(minx, 0.); maxx = std::max(maxx, 0.); }
        if (g.kind == PlotKind::volcano) {
            minx = std::min(minx, -1.2); maxx = std::max(maxx, 1.2);
            miny = std::min(miny, 0.); maxy = std::max(maxy, 1.5);
        }
        const auto dx = std::max(.04 * (maxx - minx), maxx == minx ? .5 : 0.);
        const auto dy = std::max(.06 * (maxy - miny), maxy == miny ? .5 : 0.);
        minx -= dx; maxx += dx;
        miny -= dy; maxy += dy;
        if (x_labels) { minx = .25; maxx = labels.size() + .75; }
        if (y_labels) { miny = .25; maxy = labels.size() + .75; }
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
        if (!x_labels) apply_range(g.x_range, log_x, minx, maxx);
        if (!y_labels) apply_range(g.y_range, log_y, miny, maxy);
        const double left = y_labels ? 112. : 72., right = width - 26., top = g.legend ? 89. : 55., bottom = height - 60.;
        const auto xpos = [&](double x) { return left + (x - minx) / (maxx - minx) * (right - left); };
        const auto ypos = [&](double y) { return bottom - (y - miny) / (maxy - miny) * (bottom - top); };
        const auto fmt = [](double value, bool log) { return number_text(log ? std::pow(10., value) : value, 4); };
        if (!y_labels) {
            for (auto y : axis_ticks(miny, maxy, g.kind == PlotKind::violin && !log_y,
                                     g.y_range ? g.y_range->interval : std::nullopt)) {
                const auto sy = ypos(y);
                if (g.grid) line(f, left, sy, right, sy, grid, 1.f);
                text(f, 12, sy - 6, fmt(y, log_y), 11);
            }
        } else {
            const auto stride = std::max<std::size_t>(1, (labels.size() + 11) / 12);
            for (std::size_t i = 0; i < labels.size(); i += stride) {
                const auto sy = ypos(static_cast<double>(labels.size() - i));
                if (g.grid) line(f, left, sy, right, sy, grid, 1.f);
                text(f, 12, sy - 6, short_label(labels[i], 14), 11);
            }
        }
        if (!x_labels) {
            for (auto x : axis_ticks(minx, maxx, g.kind == PlotKind::violin && !log_x,
                                     g.x_range ? g.x_range->interval : std::nullopt)) {
                const auto sx = xpos(x);
                if (g.grid) line(f, sx, top, sx, bottom, grid, 1.f);
                text(f, sx - 12, bottom + 9, fmt(x, log_x), 11);
            }
        } else {
            const auto stride = std::max<std::size_t>(1, (labels.size() + 7) / 8);
            for (std::size_t i = 0; i < labels.size(); i += stride) {
                text(f, xpos(i + 1) - 14, bottom + 10, short_label(labels[i], 13), 11);
            }
        }
        line(f, left, top, left, bottom, muted, axis_w);
        line(f, left, bottom, right, bottom, muted, axis_w);
        const auto x = table->role_column(Role::x);
        const auto xlabel = !g.xlabel.empty() ? g.xlabel :
            distribution ? (distribution->width ? L"Centro da classe" : L"Valor") :
            g.kind == PlotKind::volcano ? L"log₂(Razão de variação)" :
            g.kind == PlotKind::qq_plot ? L"Quantis teóricos (z)" :
            g.kind == PlotKind::forest ? L"Estimativa (IC 95%)" :
            x && !y_labels ? table->columns[*x].name :
            g.kind == PlotKind::roc ? L"1 − Especificidade" : g.kind == PlotKind::bland_altman ? L"Média do par" :
            g.kind == PlotKind::p_distribution ? L"Posição ordenada" : L"";
        const auto ylabel = !g.ylabel.empty() ? g.ylabel : distribution ? frequency_axis(*distribution) :
                           g.kind == PlotKind::volcano ? L"−log₁₀(p)" :
                           g.kind == PlotKind::qq_plot ? L"Valores observados" :
                           g.kind == PlotKind::roc ? L"Sensibilidade" :
                           g.kind == PlotKind::p_distribution ? L"Valor de p" :
                           g.kind == PlotKind::bland_altman ? L"Diferença A − B" : L"";
        text(f, (left + right) / 2. - xlabel.size() * 3.2, bottom + 35, short_label(xlabel, 58));
        if (!ylabel.empty()) text(f, left, top - 18, short_label(ylabel, 58));
        const auto data_start = f.shapes.size();
        if (g.kind == PlotKind::forest && !log_x) {
            const double zero_x = transform(0., log_x);
            if (finite(zero_x) && zero_x >= minx && zero_x <= maxx) {
                dashed_line(f, xpos(zero_x), top, xpos(zero_x), bottom, muted, 1.2f, true);
            }
        }
        if (g.kind == PlotKind::volcano) {
            const double y_thresh = -std::log10(.05);
            if (y_thresh >= miny && y_thresh <= maxy) {
                dashed_line(f, left, ypos(y_thresh), right, ypos(y_thresh), muted, 1.1f, true);
            }
            for (const double xt : {-1., 1.}) {
                if (xt >= minx && xt <= maxx) {
                    dashed_line(f, xpos(xt), top, xpos(xt), bottom, muted, 1.1f, true);
                }
            }
        }
        for (std::size_t i = 0; i < data.size(); ++i) {
            const auto& item = data[i];
            if (item.band.empty() || item.band.size() != item.points.size()) continue;
            const auto color = item.fixed_color.value_or(series_color(g.palette, i));
            const auto fill = RGB((GetRValue(color) + 6 * 255) / 7, (GetGValue(color) + 6 * 255) / 7,
                                  (GetBValue(color) + 6 * 255) / 7);
            std::vector<Point> upper, lower;
            const auto flush = [&] {
                if (upper.size() > 1) {
                    upper.insert(upper.end(), lower.rbegin(), lower.rend());
                    Shape region{K::polygon, 0, 0, 0, 0, fill};
                    region.path = std::move(upper);
                    region.fill = fill;
                    region.stroke = stroke_w;
                    region.data_mark = true;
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
            const auto color = item.fixed_color.value_or(series_color(g.palette, i));
            const float series_stroke = stroke_w * item.stroke_scale;
            for (const auto& sample : item.violins) {
                draw_violin(f, sample, g, color, xpos, [&](double y) { return ypos(transform(y, log_y)); });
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
                    line(f, sx, tip, sx, edge, color, series_stroke, true);
                    line(f, sx - half * .48, tip, sx + half * .48, tip, color, series_stroke, true);
                }
                if (q1 != q3) {
                    box(f, sx - half, q3, sx + half, q1, fill, true, 4);
                    line(f, sx - half, q3, sx - half, q1, color, series_stroke, true);
                    line(f, sx + half, q3, sx + half, q1, color, series_stroke, true);
                    line(f, sx - half, q3, sx + half, q3, color, series_stroke, true);
                    line(f, sx - half, q1, sx + half, q1, color, series_stroke, true);
                }
                line(f, sx - half, median, sx + half, median, ink, series_stroke, true);
                for (std::size_t j = 0; j < sample.dots.size(); ++j) {
                    const auto y = screen_y(sample.dots[j]);
                    if (!finite(y)) continue;
                    const auto offset = ((static_cast<int>((j * 13) % 11) - 5) / 5.) * half * .6;
                    Shape dot{K::dot, sx + offset, y, std::max(1.5, marker_r * .8), 0, color};
                    dot.data_mark = true;
                    f.shapes.push_back(std::move(dot));
                }
                if (sample.mean) {
                    const auto y = screen_y(*sample.mean);
                    if (finite(y)) {
                        const auto radius = std::min(4., half * .72);
                        line(f, sx - radius, y, sx + radius, y, ink, series_stroke, true);
                        line(f, sx, y - radius, sx, y + radius, ink, series_stroke, true);
                    }
                }
            }
            if (item.area) {
                const double base_val = log_y ? miny : std::clamp(0., miny, maxy);
                const double base_sy = ypos(base_val);
                std::vector<Point> poly;
                const auto flush_area = [&] {
                    if (poly.size() >= 2) {
                        std::vector<Point> closed;
                        closed.reserve(poly.size() + 2);
                        closed.push_back({poly.front().x, base_sy});
                        closed.insert(closed.end(), poly.begin(), poly.end());
                        closed.push_back({poly.back().x, base_sy});
                        Shape region{K::polygon, 0, 0, 0, 0, color};
                        region.path = std::move(closed);
                        region.fill = color;
                        region.stroke = 0.f;
                        region.alpha = 64;
                        region.data_mark = true;
                        f.shapes.push_back(std::move(region));
                    }
                    poly.clear();
                };
                for (const auto& p : item.points) {
                    const auto x = transform(p.x, log_x), y = transform(p.y, log_y);
                    if (!finite(x) || !finite(y)) { flush_area(); continue; }
                    poly.push_back({xpos(x), ypos(y)});
                }
                flush_area();
            }
            std::optional<Point> last;
            for (const auto& p : item.points) {
                if (p.horizontal) {
                    const auto x = transform(p.x, log_x), y = p.y;
                    if (!finite(x) || !finite(y)) continue;
                    const auto sx = xpos(x), sy = ypos(y);
                    const auto base_x = xpos(log_x ? minx : p.base);
                    const auto half_h = std::abs(ypos(y - p.width / 2) - ypos(y + p.width / 2)) * .5;
                    box(f, base_x, sy - half_h, sx, sy + half_h, color, true, sx >= base_x ? 1 : 3);
                    if (p.error > 0) {
                        const auto lo = transform(p.x - p.error, log_x), hi = transform(p.x + p.error, log_x);
                        if (finite(lo) && finite(hi)) {
                            line(f, xpos(lo), sy, xpos(hi), sy, ink, series_stroke, true);
                            line(f, xpos(lo), sy - 4, xpos(lo), sy + 4, ink, series_stroke, true);
                            line(f, xpos(hi), sy - 4, xpos(hi), sy + 4, ink, series_stroke, true);
                        }
                    }
                    continue;
                }
                if (p.has_ci) {
                    const auto x = transform(p.x, log_x), y = p.y;
                    if (!finite(x) || !finite(y)) continue;
                    const auto sx = xpos(x), sy = ypos(y);
                    const auto lo = transform(p.ci_low, log_x), hi = transform(p.ci_high, log_x);
                    if (finite(lo) && finite(hi)) {
                        line(f, xpos(lo), sy, xpos(hi), sy, color, series_stroke, true);
                        line(f, xpos(lo), sy - 4, xpos(lo), sy + 4, color, series_stroke, true);
                        line(f, xpos(hi), sy - 4, xpos(hi), sy + 4, color, series_stroke, true);
                    }
                    Shape dot{K::dot, sx, sy, std::max(3., marker_r * 1.15), 0, color};
                    dot.data_mark = true;
                    f.shapes.push_back(std::move(dot));
                    continue;
                }
                const auto x = transform(p.x, log_x), y = transform(p.y, log_y);
                if (!finite(x) || !finite(y)) { last.reset(); continue; }
                const auto sx = xpos(x), sy = ypos(y);
                const COLORREF pt_color = p.point_color.value_or(color);
                if (p.width) {
                    const auto a = transform(p.x - p.width / 2, log_x), b = transform(p.x + p.width / 2, log_x);
                    const double base_sy = ypos(log_y ? miny : p.base);
                    if (finite(a) && finite(b)) {
                        box(f, xpos(a), sy, xpos(b), base_sy, color, true, sy <= base_sy ? 13 : 2);
                    }
                } else if (!item.fit && !item.stepped && p.raw_dots.empty()) {
                    Shape dot{K::dot, sx, sy, marker_r, 0, pt_color};
                    dot.data_mark = true;
                    f.shapes.push_back(std::move(dot));
                }
                if (item.joined && last) {
                    if (item.stepped) {
                        line(f, last->x, last->y, sx, last->y, color, series_stroke, true);
                        line(f, sx, last->y, sx, sy, color, series_stroke, true);
                    } else {
                        line(f, last->x, last->y, sx, sy, color, series_stroke, true);
                    }
                }
                if (p.censored) line(f, sx, sy - 4, sx, sy + 4, color, series_stroke, true);
                if (!p.raw_dots.empty()) {
                    const double spread = p.width
                        ? (xpos(p.x + p.width * .32) - sx)
                        : (xpos(p.x + p.tick_width * .45) - sx);
                    const COLORREF dot_color = p.width ? ink : color;
                    for (std::size_t j = 0; j < p.raw_dots.size(); ++j) {
                        const auto dy_val = transform(p.raw_dots[j], log_y);
                        if (!finite(dy_val)) continue;
                        const double jitter = ((static_cast<int>((j * 37) % 19) - 9) / 9.) * std::max(2., spread);
                        Shape dot{K::dot, sx + jitter, ypos(dy_val), std::max(1.8, marker_r * .85), 0, dot_color};
                        dot.data_mark = true;
                        f.shapes.push_back(std::move(dot));
                    }
                    if (!p.width && p.tick_width > 0.) {
                        const double half_tick = xpos(p.x + p.tick_width * .38) - sx;
                        line(f, sx - half_tick, sy, sx + half_tick, sy, ink, series_stroke * 1.3f, true);
                    }
                }
                if (p.error > 0) {
                    const auto low = transform(p.y - p.error, log_y), high = transform(p.y + p.error, log_y);
                    if (finite(low) && finite(high)) {
                        const COLORREF err_color = !p.raw_dots.empty() && p.width ? ink : color;
                        line(f, sx, ypos(low), sx, ypos(high), err_color, series_stroke, true);
                        line(f, sx - 4, ypos(low), sx + 4, ypos(low), err_color, series_stroke, true);
                        line(f, sx - 4, ypos(high), sx + 4, ypos(high), err_color, series_stroke, true);
                    }
                }
                last = Point{sx, sy};
            }
        }
        if (g.kind == PlotKind::volcano) {
            std::vector<std::tuple<double, double, double, std::wstring>> sig_labels;
            for (const auto& item : data) {
                for (const auto& p : item.points) {
                    if (!p.label.empty() && (p.point_color == accent_cobalt || p.point_color == accent_coral)) {
                        sig_labels.emplace_back(p.y, p.x, p.y, p.label);
                    }
                }
            }
            std::sort(sig_labels.begin(), sig_labels.end(),
                      [](const auto& a, const auto& b) { return std::get<0>(a) > std::get<0>(b); });
            const std::size_t max_labels = std::min<std::size_t>(12, sig_labels.size());
            for (std::size_t i = 0; i < max_labels; ++i) {
                const auto& [score, lx, ly, lbl] = sig_labels[i];
                text(f, xpos(lx) + 5, ypos(ly) - 7, short_label(lbl, 16), 10, ink, true);
            }
        }
        const auto data_end = f.shapes.size();
        for (auto i = data_start; i < data_end; ++i) f.shapes[i].data_mark = true;
        if ((!x_labels && g.x_range) || (!y_labels && g.y_range)) {
            for (auto i = data_start; i < data_end; ++i) f.shapes[i].clip = PlotClip{left, top, right, bottom};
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
    if (width <= 0 || height <= 46 || layout.columns == 0 || layout.graphs.empty()) return f;
    const auto columns = std::min<std::size_t>(layout.columns, layout.graphs.size());
    const auto rows = (layout.graphs.size() + columns - 1) / columns;
    const int dx = width / static_cast<int>(columns);
    const int dy = (height - 46) / static_cast<int>(rows);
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

Figure animate_figure(const Figure& target, double progress) {
    if (!finite(progress)) progress = 1.;
    progress = std::clamp(progress, 0., 1.);
    if (progress >= 1.) return target;
    const double eased = 1. - std::pow(1. - progress, 3.);
    Figure out = target;
    for (auto& s : out.shapes) {
        if (!s.data_mark) continue;
        switch (s.kind) {
        case K::box:
            if (s.font == 1) s.a = std::lerp(s.x, s.a, eased);
            else if (s.font == 3) s.x = std::lerp(s.a, s.x, eased);
            else if (s.font == 2) s.b = std::lerp(s.y, s.b, eased);
            else if (s.font == 4) s.alpha = static_cast<std::uint8_t>(std::clamp<long>(std::lround(s.alpha * eased), 0, 255));
            else s.y = std::lerp(s.b, s.y, eased);
            break;
        case K::wedge:
            s.font = std::max(0, static_cast<int>(std::lround(s.font * eased)));
            break;
        case K::line:
        case K::polygon:
        case K::dot:
        case K::text:
            s.alpha = static_cast<std::uint8_t>(std::clamp<long>(std::lround(s.alpha * eased), 0, 255));
            break;
        }
    }
    return out;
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
        const Gdiplus::Color color(s.alpha, GetRValue(s.color), GetGValue(s.color), GetBValue(s.color));
        Gdiplus::SolidBrush fill(color);
        Gdiplus::Pen pen(color, std::max(0.f, s.stroke));
        using R = Gdiplus::REAL;
        const auto x = R(s.x), y = R(s.y), a = R(s.a), b = R(s.b);
        switch (s.kind) {
        case K::text: {
            Gdiplus::Font font(L"Segoe UI", R(s.font), s.font >= 19 ? Gdiplus::FontStyleBold : Gdiplus::FontStyleRegular,
                               Gdiplus::UnitPixel);
            dev.DrawString(s.text.c_str(), static_cast<int>(s.text.size()), &font, Gdiplus::PointF(x, y), &fill);
            break;
        }
        case K::line:
            if (s.stroke > 0.f && s.alpha > 0) dev.DrawLine(&pen, x, y, a, b);
            break;
        case K::box:
            if (s.alpha > 0 && a > x && b > y) dev.FillRectangle(&fill, x, y, a - x, b - y);
            break;
        case K::dot:
            if (s.alpha > 0 && a > 0.f) dev.FillEllipse(&fill, x - a, y - a, 2 * a, 2 * a);
            break;
        case K::wedge:
            if (s.alpha > 0 && s.font > 0 && a > 0.f) {
                dev.FillPie(&fill, x - a, y - a, 2 * a, 2 * a, b * R(180 / pi), R(s.font / 10000. * 180 / pi));
            }
            break;
        case K::polygon: {
            if (s.path.size() < 2 || s.alpha == 0) break;
            std::vector<Gdiplus::PointF> points;
            points.reserve(s.path.size());
            for (const auto& point : s.path) points.emplace_back(R(point.x), R(point.y));
            if (s.fill) {
                const auto rgb = *s.fill;
                Gdiplus::SolidBrush interior(Gdiplus::Color(s.alpha, GetRValue(rgb), GetGValue(rgb), GetBValue(rgb)));
                dev.FillPolygon(&interior, points.data(), static_cast<INT>(points.size()));
            }
            if (s.stroke > 0.f) dev.DrawPolygon(&pen, points.data(), static_cast<INT>(points.size()));
            break;
        }
        }
    }
    dev.Restore(clip_state);
}

void paint_figure(HDC dc, const Figure& f) {
    if (!dc || f.width <= 0 || f.height <= 0) return;
    struct MemoryBuffer {
        HDC mem = nullptr;
        HBITMAP bmp = nullptr;
        HGDIOBJ prev = nullptr;
        ~MemoryBuffer() {
            if (mem) {
                if (prev) SelectObject(mem, prev);
                if (bmp) DeleteObject(bmp);
                DeleteDC(mem);
            } else if (bmp) {
                DeleteObject(bmp);
            }
        }
    } buffer;
    buffer.mem = CreateCompatibleDC(dc);
    if (buffer.mem) buffer.bmp = CreateCompatibleBitmap(dc, f.width, f.height);
    if (buffer.mem && buffer.bmp) {
        buffer.prev = SelectObject(buffer.mem, buffer.bmp);
        {
            Gdiplus::Graphics dev(buffer.mem);
            dev.Clear(Gdiplus::Color::White);
            paint_shapes(dev, f);
        }
        BitBlt(dc, 0, 0, f.width, f.height, buffer.mem, 0, 0, SRCCOPY);
        return;
    }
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
        const bool translucent = s.alpha < 255;
        const double opacity = s.alpha / 255.;
        switch (s.kind) {
        case K::text:
            out << "<text x=\"" << s.x << "\" y=\"" << s.y + s.font << "\" font-family=\"Segoe UI, sans-serif\" font-size=\""
                << s.font << "\" font-weight=\"" << (s.font >= 19 ? "bold" : "normal") << "\" fill=\"" << color << "\"";
            if (translucent) out << " fill-opacity=\"" << opacity << "\"";
            out << ">" << xml(s.text) << "</text>\n";
            break;
        case K::line:
            out << "<line x1=\"" << s.x << "\" y1=\"" << s.y << "\" x2=\"" << s.a << "\" y2=\"" << s.b
                << "\" stroke=\"" << color << "\" stroke-width=\"" << std::max(0.f, s.stroke) << "\"";
            if (translucent) out << " stroke-opacity=\"" << opacity << "\"";
            out << "/>\n";
            break;
        case K::box:
            out << "<rect x=\"" << s.x << "\" y=\"" << s.y << "\" width=\"" << s.a - s.x << "\" height=\""
                << s.b - s.y << "\" fill=\"" << color << "\"";
            if (translucent) out << " fill-opacity=\"" << opacity << "\"";
            out << "/>\n";
            break;
        case K::dot:
            out << "<circle cx=\"" << s.x << "\" cy=\"" << s.y << "\" r=\"" << s.a << "\" fill=\"" << color << "\"";
            if (translucent) out << " fill-opacity=\"" << opacity << "\"";
            out << "/>\n";
            break;
        case K::polygon:
            out << "<polygon points=\"";
            for (const auto& point : s.path) out << point.x << ',' << point.y << ' ';
            out << "\" stroke=\"" << (s.stroke > 0.f ? color : "none") << "\"";
            if (s.stroke > 0.f) {
                out << " stroke-width=\"" << s.stroke << "\"";
                if (translucent) out << " stroke-opacity=\"" << opacity << "\"";
            }
            out << " fill=\"" << (s.fill ? css(*s.fill) : "none") << "\"";
            if (s.fill && translucent) out << " fill-opacity=\"" << opacity << "\"";
            out << "/>\n";
            break;
        case K::wedge: {
            const auto sweep = s.font / 10000.;
            if (sweep >= 2 * pi - .0002) {
                out << "<circle cx=\"" << s.x << "\" cy=\"" << s.y << "\" r=\"" << s.a << "\" fill=\"" << color << "\"";
                if (translucent) out << " fill-opacity=\"" << opacity << "\"";
                out << "/>\n";
            } else {
                const double start = s.b, end = start + sweep;
                out << "<path d=\"M " << s.x << ' ' << s.y << " L " << s.x + s.a * std::cos(start) << ' '
                    << s.y + s.a * std::sin(start) << " A " << s.a << ' ' << s.a << " 0 " << (sweep > pi ? 1 : 0)
                    << " 1 " << s.x + s.a * std::cos(end) << ' ' << s.y + s.a * std::sin(end)
                    << " Z\" fill=\"" << color << "\"";
                if (translucent) out << " fill-opacity=\"" << opacity << "\"";
                out << "/>\n";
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
    if (!finite(scale) || scale <= 0. || scale > 100. || f.width <= 0 || f.height <= 0 || dpi <= 0 ||
        f.width * scale > 16384.5 || f.height * scale > 16384.5) {
        throw std::runtime_error("As dimensões ou a resolução da imagem são inválidas.");
    }
    const auto width = std::lround(f.width * scale), height = std::lround(f.height * scale);
    if (width < 1 || height < 1 || width > 16384 || height > 16384) {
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
