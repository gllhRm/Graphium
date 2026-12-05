#include "analysis.hpp"
#include "analysis_extra.hpp"
#include "equation.hpp"
#include "frequency.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <numbers>
#include <set>
#include <span>
#include <stdexcept>

namespace graphium {
namespace {

constexpr double tiny = 1e-300;
constexpr double tolerance = 2e-14;
constexpr double nan = std::numeric_limits<double>::quiet_NaN();

double beta_fraction(double a, double b, double x) {
    const auto avoid_zero = [](double v) { return std::abs(v) < tiny ? std::copysign(tiny, v) : v; };
    double c = 1;
    double d = 1 / avoid_zero(1 - (a + b) * x / (a + 1));
    double result = d;
    for (int m = 1; m <= 512; ++m) {
        const auto two = 2.0 * m;
        const auto next = [&](double coefficient) {
            d = 1 / avoid_zero(1 + coefficient * d);
            c = avoid_zero(1 + coefficient / c);
            return d * c;
        };
        result *= next(m * (b - m) * x / ((a + two - 1) * (a + two)));
        const auto delta = next(-(a + m) * (a + b + m) * x / ((a + two) * (a + two + 1)));
        result *= delta;
        if (std::abs(delta - 1) <= tolerance) break;
    }
    return result;
}

double beta(double a, double b, double x) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const auto weight = std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) +
                                 a * std::log(x) + b * std::log1p(-x));
    if (x < (a + 1) / (a + b + 2)) return std::clamp(weight * beta_fraction(a, b, x) / a, 0., 1.);
    return std::clamp(1 - weight * beta_fraction(b, a, 1 - x) / b, 0., 1.);
}

double gamma_tail(double a, double x) {
    if (x <= 0) return 1;
    if (!std::isfinite(x)) return 0;
    const auto scale = std::exp(a * std::log(x) - x - std::lgamma(a));
    if (x < a + 1) {
        double term = 1 / a;
        double sum = term;
        for (int n = 1; n < 4096; ++n) {
            term *= x / (a + n);
            sum += term;
            if (std::abs(term) <= tolerance * std::abs(sum)) break;
        }
        return std::clamp(1 - scale * sum, 0., 1.);
    }
    double b = x + 1 - a;
    double c = 1 / tiny;
    double d = 1 / b;
    double h = d;
    for (int n = 1; n < 4096; ++n) {
        const auto an = n * (a - n);
        b += 2;
        d = 1 / std::max(tiny, an * d + b);
        c = std::max(tiny, b + an / c);
        const auto delta = d * c;
        h *= delta;
        if (std::abs(delta - 1) < tolerance) break;
    }
    return std::clamp(scale * h, 0., 1.);
}

double p_student(double t, double df) {
    if (std::isnan(t) || !(df > 0)) return nan;
    return beta(df / 2, .5, df / (df + t * t));
}

template<class Survival>
double upper_critical(const Survival& survival, double tail) {
    double low = 0., high = 4.;
    while (survival(high) > tail && high < 1e12) high *= 2.;
    for (int iteration = 0; iteration < 40; ++iteration) {
        const auto middle = (low + high) / 2;
        if (survival(middle) > tail) low = middle;
        else high = middle;
    }
    return (low + high) / 2;
}

double t_975(double df) {
    if (!(df > 0)) return nan;
    return upper_critical([&](double value) { return p_student(value, df); }, .05);
}

template<class Integrand>
double gauss_legendre(const Integrand& integrand, double low, double high) {
    constexpr std::array nodes{.0950125098376374, .281603550779259, .458016777657227, .617876244402644,
                               .755404408355003, .865631202387832, .944575023073233, .989400934991650};
    constexpr std::array weights{.189450610455069, .182603415044924, .169156519395003, .149595988816577,
                                 .124628971255534, .095158511682493, .062253523938648, .027152459411754};
    const auto center = std::midpoint(low, high);
    const auto half_width = (high - low) / 2.;
    double integral = 0.;
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        integral += weights[i] * (integrand(center - half_width * nodes[i]) + integrand(center + half_width * nodes[i]));
    }
    return integral * half_width;
}

constexpr double sqrt_two = std::numbers::sqrt2_v<double>;
double normal_survival(double z) { return .5 * std::erfc(z / sqrt_two); }
double normal_pdf(double z) { return std::exp(-z * z / 2.) / std::sqrt(2. * std::numbers::pi_v<double>); }

double sidak_probability(double probability, double comparisons) {
    return -std::expm1(comparisons * std::log1p(-probability));
}

template<class Conditional>
double studentized_survival(double statistic, double df, const Conditional& conditional) {
    if (!std::isfinite(statistic)) return std::isinf(statistic) ? 0. : nan;
    if (statistic <= 0.) return 1.;
    const auto shape = df / 2.;
    const auto normalization = std::log(2.) + shape * std::log(shape) - shape - std::lgamma(shape);
    const auto width = 12. / std::sqrt(df);
    const auto low = std::max(0., 1. - width), high = 1. + width;
    std::array breaks{low, high, 1., std::clamp(4. / statistic, low, high),
                     std::clamp(8. / statistic, low, high), std::clamp(16. / statistic, low, high)};
    std::sort(breaks.begin(), breaks.end());
    double result = 0.;
    for (std::size_t i = 1; i < breaks.size(); ++i) {
        if (breaks[i] == breaks[i - 1]) continue;
        for (int segment = 0; segment < 4; ++segment) {
            result += gauss_legendre([&](double s) {
                const auto centered = s - 1.;
                const auto density = std::exp(normalization +
                    shape * (2. * std::log(s) - centered * (s + 1.)) - std::log(s));
                return density * conditional(statistic * s);
            }, std::lerp(breaks[i - 1], breaks[i], segment / 4.),
               std::lerp(breaks[i - 1], breaks[i], (segment + 1) / 4.));
        }
    }
    return std::clamp(result, 0., 1.);
}

double tukey_probability(double t, double df, std::size_t means) {
    if (means == 2) return p_student(t, df);
    return studentized_survival(std::abs(t) * sqrt_two, df, [&](double q) {
        // Condition on the minimum of the independent normal variates.
        const auto exceedance = [&](double minimum) {
            const auto retained = normal_survival(minimum);
            const auto outside = normal_survival(minimum + q) / retained;
            return means * normal_pdf(minimum) * std::pow(retained, means - 1) *
                   sidak_probability(outside, means - 1);
        };
        constexpr std::array breaks{-14., -9., -6., -4., -2., 0., 2., 6., 10.};
        double integral = 0.;
        for (std::size_t i = 1; i < breaks.size(); ++i) integral += gauss_legendre(exceedance, breaks[i - 1], breaks[i]);
        return integral;
    });
}

double dunnett_probability(double t, double df, std::span<const double> control_fractions) {
    if (control_fractions.size() == 1) return p_student(t, df);
    return studentized_survival(std::abs(t), df, [&](double limit) {
        const auto exceedance = [&](double control) {
            double log_inside = 0.;
            for (auto fraction : control_fractions) {
                const auto shift = std::sqrt(fraction) * control, sd = std::sqrt(1. - fraction);
                const auto outside = std::min(1., normal_survival((limit - shift) / sd) + normal_survival((limit + shift) / sd));
                log_inside += std::log1p(-outside);
            }
            return -2. * normal_pdf(control) * std::expm1(log_inside);
        };
        constexpr std::array breaks{0., 1., 2., 3., 4., 6., 9., 13.};
        double integral = 0.;
        for (std::size_t i = 1; i < breaks.size(); ++i) integral += gauss_legendre(exceedance, breaks[i - 1], breaks[i]);
        return integral;
    });
}

double smm_probability(double t, double df, std::size_t comparisons) {
    if (comparisons <= 1) return p_student(t, df);
    return studentized_survival(std::abs(t), df, [&](double limit) {
        return sidak_probability(2. * normal_survival(limit), comparisons);
    });
}

double quotient(double numerator, double denominator) {
    if (denominator > 0) return numerator / denominator;
    return numerator == 0 ? nan : std::copysign(std::numeric_limits<double>::infinity(), numerator);
}

std::vector<double> observed(std::vector<double> values) {
    std::erase_if(values, [](double x) { return !std::isfinite(x); });
    return values;
}

double median_sorted(const std::vector<double>& sorted) {
    if (sorted.empty()) return nan;
    const auto middle = sorted.size() / 2;
    return sorted.size() % 2 ? sorted[middle] : (sorted[middle - 1] + sorted[middle]) / 2;
}

double percentile_sorted(const std::vector<double>& sorted, double fraction) {
    if (sorted.empty()) return nan;
    const auto index = std::clamp(fraction * (sorted.size() + 1.) - 1., 0., sorted.size() - 1.);
    const auto lower = static_cast<std::size_t>(index);
    return std::lerp(sorted[lower], sorted[std::min(lower + 1, sorted.size() - 1)], index - lower);
}

std::vector<Point> pairs(const Table& t, std::size_t a, std::size_t b) {
    const auto x = numeric_column(t, a);
    const auto y = numeric_column(t, b);
    std::vector<Point> result;
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (std::isfinite(x[i]) && std::isfinite(y[i])) result.push_back({x[i], y[i]});
    }
    return result;
}

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

std::wstring ntext(std::size_t count) { return std::to_wstring(count); }
std::wstring num(double value) { return number_text(value); }

struct TTest { double delta, t, df, p, low, high; };
TTest finish_t(double delta, double standard_error, double df) {
    const auto t = quotient(delta, standard_error);
    const auto confidence = t_975(df) * standard_error;
    return {delta, t, df, p_student(t, df), delta - confidence, delta + confidence};
}

TTest two_sample(const SampleSummary& a, const SampleSummary& b, bool pool) {
    require(a.n >= 2 && b.n >= 2, "Cada amostra precisa de ao menos dois valores.");
    if (pool) {
        const double df = a.n + b.n - 2;
        const double s2 = ((a.n - 1) * a.sd * a.sd + (b.n - 1) * b.sd * b.sd) / df;
        return finish_t(a.mean - b.mean, std::sqrt(s2 * (1. / a.n + 1. / b.n)), df);
    }
    const double v1 = a.sd * a.sd / a.n;
    const double v2 = b.sd * b.sd / b.n;
    const double df = v1 + v2 == 0 ? a.n + b.n - 2. :
                      (v1 + v2) * (v1 + v2) / (v1 * v1 / (a.n - 1) + v2 * v2 / (b.n - 1));
    return finish_t(a.mean - b.mean, std::sqrt(v1 + v2), df);
}

std::vector<std::wstring> t_row(std::wstring name, std::size_t n1, std::size_t n2, const TTest& result) {
    return {std::move(name), ntext(n1), n2 ? ntext(n2) : L"—", num(result.delta), num(result.t), num(result.df),
            num(result.p), num(result.low), num(result.high)};
}

std::vector<double> holm_adjust(const std::vector<double>& probabilities) {
    std::vector<std::size_t> order;
    for (std::size_t i = 0; i < probabilities.size(); ++i) if (std::isfinite(probabilities[i])) order.push_back(i);
    std::sort(order.begin(), order.end(), [&](auto a, auto b) { return probabilities[a] < probabilities[b]; });
    std::vector<double> adjusted(probabilities.size(), nan);
    double last = 0;
    for (std::size_t i = 0; i < order.size(); ++i) {
        last = std::clamp(probabilities[order[i]] * (order.size() - i), last, 1.);
        adjusted[order[i]] = last;
    }
    return adjusted;
}

AnalysisResult tests(const Table& table, Method method, const std::vector<std::size_t>& cols, double parameter) {
    AnalysisResult result{{L"Amostra", L"n₁", L"n₂", L"Diferença", L"t", L"gl", L"p bilateral",
                           L"IC95% inf.", L"IC95% sup."}};
    if (method == Method::one_sample) {
        for (auto col : cols) {
            const auto sample = summarize(numeric_column(table, col));
            require(sample.n >= 2, "Cada amostra precisa de ao menos dois valores.");
            result.rows.push_back(t_row(table.columns[col].name, sample.n, 0,
                finish_t(sample.mean - parameter, sample.sem(), sample.n - 1)));
        }
    } else if (method == Method::nested_welch) {
        const auto selected = series_groups(table, cols);
        require(selected.size() == 2, "Selecione dois grupos de unidades.");
        std::array<SampleSummary, 2> groups;
        for (std::size_t i = 0; i < selected.size(); ++i) {
            std::vector<double> means;
            for (auto col : selected[i].second) {
                const auto amount = summarize(numeric_column(table, col));
                if (amount.n) means.push_back(amount.mean);
            }
            groups[i] = summarize(means);
        }
        result.rows.push_back(t_row(selected[0].first + L" × " + selected[1].first,
            groups[0].n, groups[1].n, two_sample(groups[0], groups[1], false)));
        result.note = L"Cada subcoluna representa uma unidade independente.";
    } else {
        require(cols.size() == 2, "Selecione exatamente duas colunas.");
        const auto label = table.columns[cols[0]].name + L" × " + table.columns[cols[1]].name;
        if (method == Method::paired) {
            std::vector<double> deltas;
            for (const auto& pair : pairs(table, cols[0], cols[1])) deltas.push_back(pair.x - pair.y);
            const auto sample = summarize(deltas);
            require(sample.n >= 2, "São necessários ao menos dois pares completos.");
            result.rows.push_back(t_row(label, sample.n, sample.n, finish_t(sample.mean, sample.sem(), sample.n - 1)));
        } else {
            const auto a = summarize(numeric_column(table, cols[0]));
            const auto b = summarize(numeric_column(table, cols[1]));
            result.rows.push_back(t_row(label, a.n, b.n, two_sample(a, b, method == Method::student)));
        }
    }
    return result;
}

std::vector<double> ranks(const std::vector<double>& values) {
    std::vector<std::size_t> order(values.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](auto a, auto b) { return values[a] < values[b]; });
    std::vector<double> result(values.size());
    for (std::size_t i = 0; i < order.size();) {
        std::size_t next = i + 1;
        while (next < order.size() && values[order[i]] == values[order[next]]) ++next;
        const auto rank = .5 * (i + next + 1);
        while (i < next) result[order[i++]] = rank;
    }
    return result;
}

double ties_sum(std::vector<double> values) {
    std::sort(values.begin(), values.end());
    double result = 0;
    for (std::size_t i = 0; i < values.size();) {
        std::size_t next = i + 1;
        while (next < values.size() && values[next] == values[i]) ++next;
        const double size = next - i;
        result += size * size * size - size;
        i = next;
    }
    return result;
}

std::vector<int> doubled(const std::vector<double>& scores) {
    std::vector<int> weights;
    for (auto score : scores) weights.push_back(static_cast<int>(2 * score));
    return weights;
}

double two_tails(const std::vector<long double>& counts, int observed) {
    long double left = 0, right = 0, total = 0;
    for (int i = 0; i < static_cast<int>(counts.size()); ++i) {
        const auto n = counts[i];
        if (i <= observed) left += n;
        if (i >= observed) right += n;
        total += n;
    }
    return static_cast<double>(std::min(1.L, 2 * std::min(left, right) / total));
}

double exact_selection(const std::vector<int>& weights, std::size_t k, int observed) {
    const auto maximum = std::accumulate(weights.begin(), weights.end(), 0);
    std::vector<std::vector<long double>> counts(k + 1, std::vector<long double>(maximum + 1));
    counts[0][0] = 1;
    std::size_t used = 0;
    int available = 0;
    for (auto weight : weights) {
        ++used;
        available += weight;
        for (std::size_t n = std::min(used, k); n > 0; --n) {
            for (int sum = available; sum >= weight; --sum) counts[n][sum] += counts[n - 1][sum - weight];
        }
    }
    return two_tails(counts[k], observed);
}

AnalysisResult mann_whitney(const Table& table, const std::vector<std::size_t>& cols) {
    require(cols.size() == 2, "Selecione exatamente duas amostras independentes.");
    auto a = observed(numeric_column(table, cols[0]));
    const auto b = observed(numeric_column(table, cols[1]));
    const auto n1 = a.size(), n2 = b.size();
    require(n1 > 0 && n2 > 0, "Cada amostra precisa conter ao menos um valor.");
    a.insert(a.end(), b.begin(), b.end());
    const auto scores = ranks(a);
    const auto rank_total = std::accumulate(scores.begin(), scores.begin() + n1, 0.);
    const auto u1 = rank_total - n1 * (n1 + 1.) / 2;
    const auto u2 = n1 * static_cast<double>(n2) - u1;
    const double n = a.size();
    const bool exact = n <= 40;
    double p = 1;
    if (exact) {
        p = exact_selection(doubled(scores), n1, static_cast<int>(2 * rank_total));
    } else {
        const auto variance = n1 * static_cast<double>(n2) / 12 *
                              (n + 1 - ties_sum(a) / (n * (n - 1)));
        if (variance > 0) p = std::erfc(std::max(0., std::abs(u1 - u2) / 2 - .5) / std::sqrt(2 * variance));
    }
    return {{L"n₁", L"n₂", L"U₁", L"U₂", L"p bilateral", L"Método"},
            {{ntext(n1), ntext(n2), num(u1), num(u2), num(p), exact ? L"Exato" : L"Normal aproximado"}},
            L"Postos médios para empates. O cálculo exato permuta as observações entre grupos."};
}

AnalysisResult signed_rank(const Table& table, Method method, const std::vector<std::size_t>& cols, double median) {
    const bool paired = method == Method::wilcoxon_paired;
    require(paired ? cols.size() == 2 : cols.size() == 1,
            paired ? "Selecione duas colunas pareadas." : "Selecione uma amostra.");
    std::vector<double> differences;
    if (paired) {
        for (auto [x, y] : pairs(table, cols[0], cols[1])) differences.push_back(x - y);
    } else {
        for (auto x : observed(numeric_column(table, cols[0]))) differences.push_back(x - median);
    }
    require(!differences.empty(), "São necessários valores numéricos completos.");
    const auto count = differences.size();
    std::erase(differences, 0.);
    const auto n = differences.size();
    std::vector<double> magnitudes;
    for (auto value : differences) magnitudes.push_back(std::abs(value));
    const auto scores = ranks(magnitudes);
    double positive = 0, negative = 0, variance = 0;
    for (std::size_t i = 0; i < n; ++i) {
        (differences[i] > 0 ? positive : negative) += scores[i];
        variance += scores[i] * scores[i] / 4;
    }
    double p = 1;
    if (n && n <= 60) {
        const auto weights = doubled(scores);
        const auto maximum = std::accumulate(weights.begin(), weights.end(), 0);
        std::vector<long double> counts(maximum + 1);
        counts[0] = 1;
        int available = 0;
        for (const auto weight : weights) {
            available += weight;
            for (int sum = available; sum >= weight; --sum) counts[sum] += counts[sum - weight];
        }
        p = two_tails(counts, static_cast<int>(2 * positive));
    } else if (n) {
        p = std::erfc(std::max(0., std::abs(positive - negative) / 2 - .5) / std::sqrt(2 * variance));
    }
    return {{L"n", L"Zeros excluídos", L"W+", L"W−", L"p bilateral", L"Método"},
            {{ntext(n), ntext(count - n), num(positive), num(negative), num(p),
              n <= 60 ? L"Exato" : L"Normal aproximado"}},
            L"Postos médios para empates. O cálculo exato permuta os sinais das diferenças."};
}

ComparisonResult dunn_comparisons(const Table& table, const std::vector<std::size_t>& cols,
                                  const std::vector<double>& rank_sums, const std::vector<std::size_t>& sizes,
                                  double scale, bool paired, const ComparisonOptions& options);

AnalysisResult kruskal_wallis(const Table& table, const std::vector<std::size_t>& cols,
                             const std::optional<ComparisonOptions>& comparisons) {
    require(cols.size() >= 3, "Selecione três ou mais amostras independentes.");
    std::vector<double> values;
    std::vector<std::size_t> sizes;
    for (auto col : cols) {
        const auto sample = observed(numeric_column(table, col));
        require(!sample.empty(), "Cada amostra precisa conter ao menos um valor.");
        sizes.push_back(sample.size());
        values.insert(values.end(), sample.begin(), sample.end());
    }
    const auto scores = ranks(values);
    const double n = values.size();
    double statistic = 0;
    auto from = scores.begin();
    std::vector<double> rank_sums;
    for (auto size : sizes) {
        const auto sum = std::accumulate(from, from + size, 0.);
        from += size;
        statistic += sum * sum / size;
        if (comparisons) rank_sums.push_back(sum);
    }
    const auto correction = 1 - ties_sum(values) / (n * n * n - n);
    require(correction > 0, "São necessários valores distintos para comparar postos.");
    statistic = std::max(0., (12 * statistic / (n * (n + 1)) - 3 * (n + 1)) / correction);
    const auto df = cols.size() - 1;
    const auto p = gamma_tail(df / 2., statistic / 2);
    AnalysisResult result{{L"Grupos", L"N", L"H", L"gl", L"p"},
                          {{ntext(cols.size()), ntext(values.size()), num(statistic), ntext(df), num(p)}},
                          L"Postos médios para empates. Valor p pela aproximação qui-quadrado."};
    if (comparisons) {
        result.comparisons = dunn_comparisons(table, cols, rank_sums, sizes, n * (n + 1) * correction / 12., false, *comparisons);
    }
    return result;
}

double analysis_cell(const Table& table, std::size_t row, std::size_t col) {
    const auto& cell = table.at(row, col);
    return cell.excluded ? nan : number(cell.text).value_or(nan);
}

AnalysisResult friedman(const Table& table, const std::vector<std::size_t>& cols,
                        const std::optional<ComparisonOptions>& comparisons) {
    require(cols.size() >= 3, "Selecione três ou mais medidas pareadas.");
    const double k = cols.size();
    std::vector<double> sums(cols.size());
    std::size_t n = 0;
    double ties = 0;
    for (std::size_t row = 0; row < table.rows.size(); ++row) {
        std::vector<double> values;
        for (auto col : cols) values.push_back(analysis_cell(table, row, col));
        if (!std::all_of(values.begin(), values.end(), [](auto v) { return std::isfinite(v); })) continue;
        const auto scores = ranks(values);
        for (std::size_t c = 0; c < scores.size(); ++c) sums[c] += scores[c];
        ties += ties_sum(values);
        ++n;
    }
    require(n >= 2, "São necessários ao menos dois blocos de medidas completas.");
    const auto correction = 1 - ties / (n * (k * k * k - k));
    require(correction > 0, "Os blocos precisam conter valores distintos.");
    const auto squares = std::inner_product(sums.begin(), sums.end(), sums.begin(), 0.);
    const auto statistic = std::max(0., (12 * squares / (n * k * (k + 1)) - 3 * n * (k + 1)) / correction);
    const auto df = cols.size() - 1;
    AnalysisResult result{{L"Medidas", L"Blocos completos", L"χ²", L"gl", L"p"},
                          {{ntext(cols.size()), ntext(n), num(statistic), ntext(df), num(gamma_tail(df / 2., statistic / 2))}},
                          L"Casos completos. Postos médios para empates e valor p pela aproximação qui-quadrado."};
    if (comparisons) {
        const std::vector<std::size_t> sizes(cols.size(), n);
        result.comparisons = dunn_comparisons(table, cols, sums, sizes, k * (k + 1.) / (6. * n), true, *comparisons);
    }
    return result;
}

AnalysisResult roc_analysis(const Table& table, const std::vector<std::size_t>& cols) {
    require(cols.size() == 2, "Selecione a amostra negativa seguida da positiva.");
    auto negative = observed(numeric_column(table, cols[0]));
    auto positive = observed(numeric_column(table, cols[1]));
    require(!negative.empty() && !positive.empty(), "As duas amostras precisam conter valores.");
    std::sort(negative.begin(), negative.end());
    std::sort(positive.begin(), positive.end());
    const auto compare = [](const auto& sample, double x) {
        const auto [low, high] = std::equal_range(sample.begin(), sample.end(), x);
        return ((low - sample.begin()) + (high - low) / 2.) / sample.size();
    };
    std::vector<double> by_positive, by_negative;
    for (auto x : positive) by_positive.push_back(compare(negative, x));
    for (auto x : negative) by_negative.push_back(1 - compare(positive, x));
    const auto a = summarize(by_positive), b = summarize(by_negative);
    const auto auc = a.mean;
    AnalysisResult result{{L"Limiar ≥", L"Sensibilidade", L"Especificidade", L"Falsos positivos", L"VP", L"FP"}};
    result.note = L"AUC = " + num(auc) + L" · Negativa: " + table.columns[cols[0]].name + L" · Positiva: " +
                  table.columns[cols[1]].name + L". Valores maiores indicam a classe positiva.";
    if (a.n > 1 && b.n > 1) {
        const auto se = std::hypot(a.sem(), b.sem());
        const auto half = 1.95996398454005 * se;
        result.note += L" EP (DeLong) = " + num(se) + L" · IC95% [" + num(std::max(0., auc - half)) +
                       L"; " + num(std::min(1., auc + half)) + L"].";
    }
    const auto n1 = negative.size(), n2 = positive.size();
    auto& curve = result.curves.emplace_back(Line{L"ROC", {{0., 0.}}});
    result.rows.push_back({L"∞", L"0", L"1", L"0", L"0", L"0"});
    std::size_t i = n1, j = n2;
    while (i || j) {
        const auto cut = !i ? positive[j - 1] : !j ? negative[i - 1] : std::max(negative[i - 1], positive[j - 1]);
        while (j && positive[j - 1] == cut) --j;
        while (i && negative[i - 1] == cut) --i;
        const double sensitive = (n2 - j) / static_cast<double>(n2);
        const double false_positive = (n1 - i) / static_cast<double>(n1);
        curve.points.push_back({false_positive, sensitive});
        result.rows.push_back({num(cut), num(sensitive), num(1 - false_positive), num(false_positive),
                               ntext(n2 - j), ntext(n1 - i)});
    }
    return result;
}

AnalysisResult correlation(const Table& table, Method method, const std::vector<std::size_t>& cols) {
    require(cols.size() > 1, "Selecione pelo menos duas colunas.");
    AnalysisResult result{{L"Série A", L"Série B", L"n", method == Method::pearson ? L"r" : L"ρ", L"p bilateral"}};
    for (std::size_t i = 0; i < cols.size(); ++i) for (std::size_t j = i + 1; j < cols.size(); ++j) {
        const auto data = pairs(table, cols[i], cols[j]);
        std::vector<double> x, y;
        for (auto point : data) { x.push_back(point.x); y.push_back(point.y); }
        if (method == Method::spearman) { x = ranks(x); y = ranks(y); }
        const auto a = summarize(x), b = summarize(y);
        double r = nan, p = nan;
        if (a.n >= 3 && a.sd > 0 && b.sd > 0) {
            double covariance = 0;
            for (std::size_t k = 0; k < a.n; ++k) covariance += (x[k] - a.mean) * (y[k] - b.mean);
            r = std::clamp(covariance / ((a.n - 1) * a.sd * b.sd), -1., 1.);
            const auto df = a.n - 2.;
            p = p_student(quotient(r * std::sqrt(df), std::sqrt(1 - r * r)), df);
        }
        result.rows.push_back({table.columns[cols[i]].name, table.columns[cols[j]].name, ntext(data.size()), num(r), num(p)});
    }
    if (method == Method::spearman) result.note = L"Empates recebem postos médios. Valor p assintótico.";
    return result;
}

double log_choose(double n, double k) {
    return std::lgamma(n + 1) - std::lgamma(k + 1) - std::lgamma(n - k + 1);
}

AnalysisResult count_test(const Table& table, Method method, const std::vector<std::size_t>& cols) {
    if (method != Method::parts) require(cols.size() >= 2, "Selecione pelo menos duas colunas de contagem.");
    std::vector<std::vector<double>> rows;
    std::vector<std::wstring> labels;
    for (std::size_t row = 0; row < table.rows.size(); ++row) {
        std::vector<double> data;
        for (auto col : cols) {
            const auto& cell = table.at(row, col);
            data.push_back(cell.excluded ? nan : number(cell.text).value_or(nan));
        }
        if (!std::any_of(data.begin(), data.end(), [](auto v) { return std::isfinite(v); })) continue;
        require(std::all_of(data.begin(), data.end(), [method](auto v) {
            return std::isfinite(v) && v >= 0 && (method == Method::parts || std::floor(v) == v);
        }), "Use contagens completas e não negativas, inteiras para os testes.");
        rows.push_back(std::move(data));
        labels.push_back(table.row_label(row));
    }
    require(!rows.empty(), "Insira valores para calcular.");
    std::vector<double> totals(cols.size());
    std::vector<double> margins;
    for (const auto& row : rows) {
        margins.push_back(std::accumulate(row.begin(), row.end(), 0.));
        for (std::size_t i = 0; i < cols.size(); ++i) totals[i] += row[i];
    }
    if (method == Method::parts) {
        AnalysisResult result{{L"Categoria", L"Série", L"Valor", L"Fração", L"%"}};
        for (std::size_t i = 0; i < cols.size(); ++i) for (std::size_t row = 0; row < rows.size(); ++row) {
            const auto fraction = totals[i] ? rows[row][i] / totals[i] : nan;
            result.rows.push_back({labels[row], table.columns[cols[i]].name, num(rows[row][i]),
                                   num(fraction), num(100 * fraction)});
        }
        return result;
    }
    require(rows.size() >= 2 && *std::min_element(margins.begin(), margins.end()) > 0 &&
            *std::min_element(totals.begin(), totals.end()) > 0, "São necessárias margens positivas.");
    const auto total = std::accumulate(totals.begin(), totals.end(), 0.);
    if (method == Method::fisher || method == Method::odds) {
        require(rows.size() == 2 && cols.size() == 2, "O método usa uma tabela 2 × 2.");
        const double a = rows[0][0], b = rows[0][1], c = rows[1][0], d = rows[1][1];
        const auto ratio = quotient(a * d, b * c);
        if (method == Method::odds) {
            const auto lower = a && b && c && d ? ratio * std::exp(-1.959964 * std::sqrt(1 / a + 1 / b + 1 / c + 1 / d)) : nan;
            const auto upper = a && b && c && d ? ratio * std::exp(1.959964 * std::sqrt(1 / a + 1 / b + 1 / c + 1 / d)) : nan;
            return {{L"Razão de chances", L"IC95% inf.", L"IC95% sup."}, {{num(ratio), num(lower), num(upper)}},
                    L"Intervalo aproximado de Wald."};
        }
        const auto min = std::max(0., margins[0] - totals[1]);
        const auto max = std::min(totals[0], margins[0]);
        require(total < 1e12 && max - min <= 1e6, "Contagens grandes demais para a enumeração de Fisher.");
        const auto prob = [&](double k) {
            return log_choose(totals[0], k) + log_choose(totals[1], margins[0] - k) - log_choose(total, margins[0]);
        };
        const auto target = prob(a);
        double p = 0;
        for (double k = min; k <= max; ++k) {
            const auto logp = prob(k);
            if (logp <= target + 1e-8) p += std::exp(logp);
        }
        return {{L"Razão de chances", L"p bilateral"}, {{num(ratio), num(std::min(1., p))}}};
    }
    double chi = 0, lowest = total;
    for (std::size_t r = 0; r < rows.size(); ++r) for (std::size_t c = 0; c < cols.size(); ++c) {
        const auto expected = margins[r] * (totals[c] / total);
        const auto delta = rows[r][c] - expected;
        chi += delta * delta / expected;
        lowest = std::min(lowest, expected);
    }
    const auto df = (rows.size() - 1) * (cols.size() - 1);
    return {{L"χ²", L"gl", L"p", L"Menor esperado"}, {{num(chi), ntext(df), num(gamma_tail(df / 2., chi / 2)), num(lowest)}},
            L"Qui-quadrado de Pearson sem correção de continuidade."};
}

std::vector<double> solve(std::vector<std::vector<double>> a, std::vector<double> b) {
    const auto n = a.size();
    for (std::size_t j = 0; j < n; ++j) {
        auto pivot = j;
        for (std::size_t i = j + 1; i < n; ++i) if (std::abs(a[i][j]) > std::abs(a[pivot][j])) pivot = i;
        require(std::abs(a[pivot][j]) > 1e-13, "O modelo não tem informação suficiente para o cálculo.");
        std::swap(a[j], a[pivot]);
        std::swap(b[j], b[pivot]);
        const auto diagonal = a[j][j];
        for (std::size_t k = j; k < n; ++k) a[j][k] /= diagonal;
        b[j] /= diagonal;
        for (std::size_t i = 0; i < n; ++i) if (i != j) {
            const auto factor = a[i][j];
            for (std::size_t k = j; k < n; ++k) a[i][k] -= factor * a[j][k];
            b[i] -= factor * b[j];
        }
    }
    return b;
}

AnalysisResult anova_table(std::wstring note = {}) {
    return {{L"Fonte", L"SQ", L"gl", L"QM", L"F", L"p"}, {}, std::move(note)};
}

void anova_term(AnalysisResult& result, std::wstring title, double ss, std::size_t df,
                double residual, std::size_t residual_df, double epsilon = 1.) {
    const auto ms = ss / df;
    const auto f = quotient(ms, residual / residual_df);
    const auto p = std::isnan(f) ? nan : beta(epsilon * residual_df / 2., epsilon * df / 2.,
                                             residual_df / (residual_df + df * f));
    result.rows.push_back({std::move(title), num(ss), num(epsilon * df), num(ms), num(f), num(p)});
}

void anova_error(AnalysisResult& result, std::wstring title, double ss, std::size_t df) {
    result.rows.push_back({std::move(title), num(ss), ntext(df), num(ss / df), L"", L""});
}

std::pair<std::wstring, std::wstring> factor_labels(std::wstring_view group) {
    const auto divider = group.find_first_of(L"|\n");
    require(divider != group.npos, "Nomeie cada grupo «nível B | nível C» ou use uma quebra de linha.");
    auto first = trim(group.substr(0, divider)), second = trim(group.substr(divider + 1));
    require(!first.empty() && !second.empty(), "Informe os níveis dos fatores B e C.");
    return {std::move(first), std::move(second)};
}

struct ComparisonLevel {
    std::wstring name;
    double mean, variance, df = 0.;
};

struct ComparisonBlock {
    std::wstring name;
    std::vector<ComparisonLevel> levels;
};

struct ComparisonEntry {
    const ComparisonBlock* block;
    const ComparisonLevel *first, *second;
    double df, error, t, p;
    double adjusted = nan, critical = nan;
};

using ComparisonFamily = std::vector<ComparisonEntry>;

std::vector<std::array<std::size_t, 2>> comparison_pairs(std::size_t levels, const ComparisonOptions& options) {
    require(levels >= 2, "Cada conjunto de comparações precisa de pelo menos duas médias.");
    if (options.pairs == ComparisonPairs::selected) {
        require(!options.selected.empty() && options.selected.size() <= 40, "Informe de um a 40 pares para a comparação.");
        std::set<std::array<std::size_t, 2>> unique;
        for (const auto& [a, b] : options.selected) {
            require(a < levels && b < levels && a != b, "Cada par deve indicar duas médias distintas que existem no conjunto.");
            require(unique.insert({std::min(a, b), std::max(a, b)}).second, "Não repita o mesmo par de médias.");
        }
        return options.selected;
    }
    std::vector<std::array<std::size_t, 2>> pairs;
    if (options.pairs == ComparisonPairs::control) {
        require(options.control < levels, "A posição do controle precisa existir no conjunto.");
        for (std::size_t i = 0; i < levels; ++i) if (i != options.control) pairs.push_back({options.control, i});
    } else {
        for (std::size_t i = 0; i < levels; ++i) for (std::size_t j = i + 1; j < levels; ++j) pairs.push_back({i, j});
    }
    return pairs;
}

struct AdjustedProbabilities {
    std::vector<double> values;
    std::vector<std::size_t> order;
    std::optional<std::size_t> null_count;
};

AdjustedProbabilities adjust_probabilities(std::span<const double> raw, ComparisonTest test, double alpha) {
    using T = ComparisonTest;
    AdjustedProbabilities result{std::vector<double>(raw.size(), nan)};
    for (std::size_t i = 0; i < raw.size(); ++i) if (std::isfinite(raw[i])) result.order.push_back(i);
    std::stable_sort(result.order.begin(), result.order.end(), [&](auto a, auto b) { return raw[a] < raw[b]; });
    const auto count = result.order.size();
    if (controls_fdr(test)) {
        std::vector<double> ranked(count, 1.);
        for (std::size_t i = count; i > 0; --i) {
            const auto scaled = raw[result.order[i - 1]] * (static_cast<double>(count) / i);
            ranked[i - 1] = i == count ? scaled : std::min(ranked[i], scaled);
        }
        auto multiplier = 1.;
        if (test == T::benjamini_yekutieli) {
            for (std::size_t i = 2; i <= count; ++i) multiplier += 1. / i;
        }
        if (test == T::benjamini_krieger_yekutieli) {
            const auto first = std::upper_bound(ranked.begin(), ranked.end(), alpha / (1. + alpha));
            result.null_count = static_cast<std::size_t>(ranked.end() - first);
        }
        for (std::size_t i = 0; i < count; ++i) {
            auto value = ranked[i] * multiplier;
            if (test == T::benjamini_krieger_yekutieli) {
                // Invert the two-stage test. For r first-stage discoveries, the
                // minimum first-stage level is the larger of these two terms.
                const auto first_stage = [&](std::size_t r) { return r ? ranked[r - 1] : 0.; };
                const auto second_stage = [&](std::size_t r) { return ranked[i] * (static_cast<double>(count - r) / count); };
                std::size_t low = 0, high = count;
                while (low < high) {
                    const auto r = std::midpoint(low, high);
                    if (first_stage(r) < second_stage(r)) low = r + 1;
                    else high = r;
                }
                auto level = std::max(first_stage(low), second_stage(low));
                if (low) level = std::min(level, std::max(first_stage(low - 1), second_stage(low - 1)));
                value = level >= .5 ? 1. : level / (1. - level);
            }
            result.values[result.order[i]] = std::min(1., value);
        }
        return result;
    }
    double previous = 0.;
    for (std::size_t i = 0; i < count; ++i) {
        const auto index = result.order[i];
        auto value = raw[index];
        if (test == T::bonferroni || test == T::dunn) value = std::min(1., value * count);
        if (test == T::sidak || test == T::tamhane_t2) value = sidak_probability(value, count);
        if (test == T::holm_sidak) {
            value = std::max(previous, sidak_probability(value, count - i));
            previous = value;
        }
        result.values[index] = value;
    }
    return result;
}

ComparisonResult dunn_comparisons(const Table& table, const std::vector<std::size_t>& cols,
                                  const std::vector<double>& rank_sums, const std::vector<std::size_t>& sizes,
                                  double scale, bool paired, const ComparisonOptions& options) {
    using T = ComparisonTest;
    require(options.scope == ComparisonScope::groups && options.alpha > 0. && options.alpha < 1.,
            "Defina os grupos e um nível de comparação entre zero e um.");
    require(options.test == T::dunn || options.test == T::dunn_unadjusted || controls_fdr(options.test),
            "Escolha um teste de Dunn para comparar os postos.");
    const auto pairs = comparison_pairs(cols.size(), options);
    struct PairResult { double a, b, z; };
    std::vector<PairResult> ranks_by_pair;
    std::vector<double> raw;
    for (const auto& [a, b] : pairs) {
        const auto first = rank_sums[a] / sizes[a], second = rank_sums[b] / sizes[b];
        const auto error = std::sqrt(paired ? scale : scale * (1. / sizes[a] + 1. / sizes[b]));
        const auto z = std::abs(first - second) / error;
        ranks_by_pair.push_back({first, second, z});
        raw.push_back(2. * normal_survival(z));
    }
    const auto corrected = adjust_probabilities(raw, options.test, options.alpha);
    const bool fdr = controls_fdr(options.test);
    const bool adjusted = options.test != T::dunn_unadjusted;
    ComparisonResult result{{L"Grupo A", L"Grupo B", L"Posto médio A", L"Posto médio B", L"Diferença A − B", L"z", L"p bruto"}, {},
        (fdr ? L"Dunn · " : L"") + comparison_test_label(options.test) + L" · " + ntext(pairs.size()) +
        L" comparações · " + (fdr ? L"FDR " : L"α ") + num(options.alpha)};
    if (adjusted) result.headings.push_back(fdr ? L"q" : L"p ajustado");
    result.headings.push_back(fdr ? L"Descoberta" : L"Significativo");
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        const auto [a, b] = pairs[i];
        const auto [first, second, z] = ranks_by_pair[i];
        auto& row = result.rows.emplace_back(std::vector<std::wstring>{
            table.columns[cols[a]].name, table.columns[cols[b]].name, num(first), num(second), num(first - second),
            num(z), num(raw[i])});
        if (adjusted) row.push_back(num(corrected.values[i]));
        row.push_back(corrected.values[i] <= options.alpha ? L"Sim" : L"Não");
    }
    return result;
}

AnalysisResult analyze_p_values(const Table& table, const std::vector<std::size_t>& cols, const ComparisonOptions& options) {
    using T = ComparisonTest;
    require(cols.size() == 1, "Selecione uma coluna que contenha os valores de p.");
    const auto test = options.test;
    const bool fdr = controls_fdr(test);
    require(fdr || test == T::bonferroni || test == T::sidak || test == T::holm_sidak,
            "Selecione um método para ajustar os valores de p.");
    require(options.alpha > 0. && options.alpha < 1., "O nível de decisão deve ficar entre zero e um.");
    std::vector<std::size_t> source_rows;
    std::vector<double> raw;
    for (std::size_t i = 0; i < table.rows.size(); ++i) {
        const auto& cell = table.at(i, cols.front());
        if (cell.excluded || trim(cell.text).empty()) continue;
        const auto value = number(cell.text);
        if (!value || *value < 0. || *value > 1.) {
            throw std::runtime_error("Valor de p inválido na linha " + std::to_string(i + 1) + ". Use números de 0 a 1.");
        }
        source_rows.push_back(i);
        raw.push_back(*value);
    }
    require(!raw.empty(), "Informe pelo menos um valor de p.");
    const auto adjusted = adjust_probabilities(raw, test, options.alpha);
    const auto flagged = std::count_if(adjusted.values.begin(), adjusted.values.end(),
                                       [&](auto value) { return value <= options.alpha; });
    AnalysisResult result{{L"Linha", L"Posição ordenada", L"p bruto", fdr ? L"q" : L"p ajustado",
                           fdr ? L"Descoberta" : L"Significativo"}, {},
                          comparison_test_label(test) + L" · " + ntext(raw.size()) + L" testes · " +
                          ntext(flagged) + (fdr ? L" descoberta(s) · FDR " : L" significativos · α ") + num(options.alpha)};
    if (adjusted.null_count) result.note += L" · Nulas estimadas: " + ntext(*adjusted.null_count);
    std::vector<std::size_t> ranks(raw.size());
    auto& curve = result.curves.emplace_back(Line{L"Valores de p por ordem", {}});
    for (std::size_t i = 0; i < adjusted.order.size(); ++i) {
        const auto index = adjusted.order[i];
        ranks[index] = i + 1;
        curve.points.push_back({static_cast<double>(i + 1), raw[index]});
    }
    for (std::size_t i = 0; i < raw.size(); ++i) {
        result.rows.push_back({table.row_label(source_rows[i]), ntext(ranks[i]), num(raw[i]), num(adjusted.values[i]),
                               adjusted.values[i] <= options.alpha ? L"Sim" : L"Não"});
    }
    auto& decisions = result.comparisons.emplace(ComparisonResult{result.headings, {}, result.note,
        fdr ? L"Descobertas" : L"Significativos"});
    for (auto index : adjusted.order) {
        if (adjusted.values[index] <= options.alpha) decisions.rows.push_back(result.rows[index]);
    }
    return result;
}

AnalysisResult summarize_frequency(const Table& table, const std::vector<std::size_t>& cols, const FrequencyOptions& options) {
    const auto distribution = frequency_distribution(table, cols, options);
    AnalysisResult result{{distribution.width ? L"Centro da classe" : L"Valor"}, {}, frequency_axis(distribution)};
    if (distribution.width) result.note += L" · Largura " + num(distribution.width);
    else result.note += L" · Distribuição exata";
    auto& observations = result.comparisons.emplace(ComparisonResult{
        {L"Série", L"Incluídos", L"Fora do intervalo"}, {}, result.note, L"Observações"});
    for (const auto& data : distribution.series) {
        result.headings.push_back(data.name);
        observations.rows.push_back({data.name, ntext(data.included), ntext(data.omitted)});
    }
    result.rows.reserve(distribution.positions.size());
    for (std::size_t i = 0; i < distribution.positions.size(); ++i) {
        auto& row = result.rows.emplace_back();
        row.reserve(distribution.series.size() + 1);
        row.push_back(num(distribution.positions[i]));
        for (const auto& data : distribution.series) row.push_back(num(data.values[i]));
    }
    return result;
}

void adjust_comparisons(ComparisonFamily& family, const ComparisonOptions& options, double common_df) {
    using T = ComparisonTest;
    const auto test = options.test;
    std::vector<ComparisonEntry*> ranked;
    for (auto& entry : family) if (std::isfinite(entry.p)) ranked.push_back(&entry);
    if (ranked.empty()) return;
    const auto count = ranked.size();
    if (controls_fdr(test) || test == T::holm_sidak) {
        std::vector<double> raw;
        for (auto* entry : ranked) raw.push_back(entry->p);
        const auto corrected = adjust_probabilities(raw, test, options.alpha);
        for (std::size_t i = 0; i < count; ++i) ranked[i]->adjusted = corrected.values[i];
        return;
    }
    const auto level_count = family.front().block->levels.size();
    std::vector<double> control_fractions;
    if (test == T::dunnett) {
        for (const auto& entry : family) {
            const auto total = entry.first->variance + entry.second->variance;
            control_fractions.push_back(total ? entry.first->variance / total : .5);
        }
    }
    if (test == T::newman_keuls) {
        const auto& levels = family.front().block->levels;
        const auto k = levels.size();
        std::vector<const ComparisonLevel*> order;
        order.reserve(k);
        for (const auto& lvl : levels) order.push_back(&lvl);
        std::sort(order.begin(), order.end(), [](const auto* a, const auto* b) {
            return a->mean != b->mean ? a->mean < b->mean : a < b;
        });
        std::map<const ComparisonLevel*, std::size_t> pos;
        for (std::size_t i = 0; i < k; ++i) pos.emplace(order[i], i);

        std::vector<std::vector<double>> snk(k, std::vector<double>(k, 0.));
        std::vector<std::vector<ComparisonEntry*>> entries(k, std::vector<ComparisonEntry*>(k, nullptr));
        for (auto* entry : ranked) {
            const auto a = pos.at(entry->first), b = pos.at(entry->second);
            const auto lo = std::min(a, b), hi = std::max(a, b);
            const auto span = hi - lo + 1;
            snk[lo][hi] = tukey_probability(entry->t, entry->df, span);
            entries[lo][hi] = entry;
        }
        std::vector<std::vector<double>> adjusted(k, std::vector<double>(k, 0.));
        for (std::size_t span = k; span >= 2; --span) {
            for (std::size_t lo = 0; lo + span <= k; ++lo) {
                const auto hi = lo + span - 1;
                double p = snk[lo][hi];
                if (lo > 0) p = std::max(p, adjusted[lo - 1][hi]);
                if (hi + 1 < k) p = std::max(p, adjusted[lo][hi + 1]);
                adjusted[lo][hi] = p;
                if (entries[lo][hi]) entries[lo][hi]->adjusted = p;
            }
        }
        return;
    }
    if (test == T::tukey || test == T::dunnett || test == T::games_howell || test == T::dunnett_t3) {
        const auto tail = [&](double statistic, double df) {
            if (test == T::dunnett) return dunnett_probability(statistic, df, control_fractions);
            if (test == T::dunnett_t3) return smm_probability(statistic, df, count);
            return tukey_probability(statistic, df, level_count);
        };
        const auto critical = common_df ? upper_critical([&](double statistic) { return tail(statistic, common_df); }, options.alpha) : nan;
        for (auto* entry : ranked) {
            entry->adjusted = tail(entry->t, entry->df);
            entry->critical = common_df ? critical :
                upper_critical([&](double statistic) { return tail(statistic, entry->df); }, options.alpha);
        }
        return;
    }
    auto alpha = options.alpha;
    if (test == T::bonferroni) alpha /= count;
    if (test == T::sidak || test == T::tamhane_t2) alpha = sidak_probability(alpha, 1. / count);
    const auto critical = common_df ? upper_critical([&](double statistic) { return p_student(statistic, common_df); }, alpha) : nan;
    for (auto* entry : ranked) {
        entry->adjusted = entry->p;
        if (test == T::bonferroni) entry->adjusted = std::min(1., entry->p * count);
        if (test == T::sidak || test == T::tamhane_t2) entry->adjusted = sidak_probability(entry->p, count);
        entry->critical = common_df ? critical :
            upper_critical([&](double statistic) { return p_student(statistic, entry->df); }, alpha);
    }
}

ComparisonResult compare_means(const std::vector<ComparisonBlock>& blocks, const ComparisonOptions& options,
                               double pooled, double common_df) {
    using T = ComparisonTest;
    using P = ComparisonPairs;
    require(options.alpha > 0. && options.alpha < 1., "Informe um nível de significância maior que zero e menor que um.");
    require(options.test != T::dunn && options.test != T::dunn_unadjusted, "O teste de Dunn compara postos, não médias.");
    require(options.test != T::dunnett || options.pairs == P::control, "O teste de Dunnett compara cada média com o controle.");
    const bool range_test = options.test == T::tukey || options.test == T::games_howell || options.test == T::newman_keuls;
    require(!range_test || options.pairs == P::all, "O teste de amplitude compara todas as médias entre si.");
    require(options.test != T::dunnett_t3 || options.pairs == P::all, "O teste Dunnett T3 compara todas as médias entre si.");
    require(!(range_test || options.test == T::dunnett || options.test == T::dunnett_t3) || options.separate || blocks.size() == 1,
            "Use famílias separadas para comparar as médias em cada linha ou grupo com este teste.");
    require(common_df ? options.test != T::games_howell && options.test != T::tamhane_t2 && options.test != T::dunnett_t3 :
                options.test != T::tukey && options.test != T::dunnett && options.test != T::newman_keuls,
            "Selecione um teste de comparações compatível com a hipótese sobre as variâncias.");
    std::vector<ComparisonFamily> families(options.separate ? blocks.size() : 1);
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        const auto& block = blocks[i];
        auto& family = families[options.separate ? i : 0];
        for (const auto& [a, b] : comparison_pairs(block.levels.size(), options)) {
            const auto& first = block.levels[a];
            const auto& second = block.levels[b];
            const auto variance = first.variance + second.variance;
            const auto df = common_df ? common_df : variance > 0. ? variance * variance /
                (first.variance * first.variance / first.df + second.variance * second.variance / second.df) : first.df + second.df;
            const auto error = std::sqrt((common_df ? pooled : 1.) * variance);
            const auto difference = first.mean - second.mean;
            const auto statistic = difference == 0. ? 0. : quotient(difference, error);
            family.push_back({&block, &first, &second, df, error, statistic, p_student(statistic, df)});
        }
    }
    const auto fdr = controls_fdr(options.test);
    const bool has_intervals = options.test != T::holm_sidak && options.test != T::newman_keuls && !fdr;
    ComparisonResult result{{L"Família", L"Grupo A", L"Grupo B", L"Diferença A − B",
        L"EP", L"t", L"gl", L"p bruto", fdr ? L"q" : L"p ajustado", fdr ? L"Descoberta" : L"Significativo"}, {},
        comparison_test_label(options.test) + L" · " + ntext(families.size()) + L" família(s) · " +
        (fdr ? L"FDR " : L"α ") + num(options.alpha)};
    if (has_intervals) result.headings.insert(result.headings.end(), {L"IC inferior", L"IC superior"});
    result.headings.insert(result.headings.end(), {L"Média A", L"Média B"});
    for (auto& family : families) {
        adjust_comparisons(family, options, common_df);
        for (const auto& entry : family) {
            auto first = entry.first->name, second = entry.second->name;
            if (!options.separate && blocks.size() > 1) {
                first = entry.block->name + L" · " + first;
                second = entry.block->name + L" · " + second;
            }
            const auto difference = entry.first->mean - entry.second->mean;
            auto& row = result.rows.emplace_back(std::vector<std::wstring>{
                options.separate ? entry.block->name : L"Todas", std::move(first), std::move(second), num(difference),
                num(entry.error), num(entry.t), num(entry.df), num(entry.p), num(entry.adjusted),
                entry.adjusted <= options.alpha ? L"Sim" : L"Não"});
            if (has_intervals) {
                const auto margin = entry.critical * entry.error;
                row.insert(row.end(), {num(difference - margin), num(difference + margin)});
            }
            row.insert(row.end(), {num(entry.first->mean), num(entry.second->mean)});
        }
    }
    return result;
}

ComparisonResult repeated_one_way_comparisons(const Table& table, const std::vector<std::size_t>& cols,
                                              const std::vector<std::vector<double>>& subjects, const ComparisonOptions& options,
                                              double pooled = 0., double common_df = 0.) {
    using T = ComparisonTest;
    using P = ComparisonPairs;
    require(options.scope == ComparisonScope::groups, "Use as colunas selecionadas como medidas da comparação.");
    require(options.alpha > 0. && options.alpha < 1., "Informe um nível de significância maior que zero e menor que um.");
    require(options.test != T::dunn && options.test != T::dunn_unadjusted, "O teste de Dunn compara postos, não médias.");
    require(options.test != T::dunnett || options.pairs == P::control, "O teste de Dunnett compara cada média com o controle.");
    require((options.test != T::tukey && options.test != T::newman_keuls) || options.pairs == P::all,
            "O teste de amplitude compara todas as médias entre si.");
    require(options.test != T::games_howell && options.test != T::tamhane_t2 && options.test != T::dunnett_t3,
            "Selecione um teste de comparações compatível com medidas repetidas.");
    std::vector<ComparisonBlock> blocks{{L"Medidas", {}}};
    auto& levels = blocks.front().levels;
    for (std::size_t i = 0; i < cols.size(); ++i) {
        double sum = 0.;
        std::size_t count = 0;
        for (const auto& s : subjects) if (std::isfinite(s[i])) { sum += s[i]; ++count; }
        require(count >= 2, "Cada condição precisa de pelo menos dois valores observados.");
        levels.push_back({table.columns[cols[i]].name, sum / count, common_df ? 1. / subjects.size() : .5, 0.});
    }
    if (common_df > 0.) return compare_means(blocks, options, pooled, common_df);
    ComparisonFamily family;
    for (const auto& [a, b] : comparison_pairs(levels.size(), options)) {
        std::vector<double> diffs;
        for (const auto& s : subjects) {
            if (std::isfinite(s[a]) && std::isfinite(s[b])) diffs.push_back(s[a] - s[b]);
        }
        require(diffs.size() >= 2, "Cada par precisa de ao menos dois sujeitos observados em ambas as condições.");
        const auto s = summarize(diffs);
        const auto df = static_cast<double>(s.n - 1);
        const auto error = s.sem();
        const auto statistic = s.mean == 0. ? 0. : quotient(s.mean, error);
        family.push_back({&blocks.front(), &levels[a], &levels[b], df, error, statistic, p_student(statistic, df)});
    }
    const auto fdr = controls_fdr(options.test);
    const bool has_intervals = options.test != T::holm_sidak && options.test != T::newman_keuls && !fdr;
    ComparisonResult result{{L"Família", L"Condição A", L"Condição B", L"Diferença A − B",
        L"EP", L"t", L"gl", L"p bruto", fdr ? L"q" : L"p ajustado", fdr ? L"Descoberta" : L"Significativo"}, {},
        comparison_test_label(options.test) + L" · 1 família · " + (fdr ? L"FDR " : L"α ") + num(options.alpha)};
    if (has_intervals) result.headings.insert(result.headings.end(), {L"IC inferior", L"IC superior"});
    result.headings.insert(result.headings.end(), {L"Média A", L"Média B"});
    adjust_comparisons(family, options, 0.);
    for (const auto& entry : family) {
        const auto difference = entry.first->mean - entry.second->mean;
        auto& row = result.rows.emplace_back(std::vector<std::wstring>{
            blocks.front().name, entry.first->name, entry.second->name, num(difference),
            num(entry.error), num(entry.t), num(entry.df), num(entry.p), num(entry.adjusted),
            entry.adjusted <= options.alpha ? L"Sim" : L"Não"});
        if (has_intervals) {
            const auto margin = entry.critical * entry.error;
            row.insert(row.end(), {num(difference - margin), num(difference + margin)});
        }
        row.insert(row.end(), {num(entry.first->mean), num(entry.second->mean)});
    }
    return result;
}

ComparisonResult one_way_comparisons(const Table& table, const std::vector<std::size_t>& cols,
                                     const std::vector<SampleSummary>& samples, const ComparisonOptions& options,
                                     double pooled = 0., double df = 0.) {
    require(options.scope == ComparisonScope::groups, "Use as colunas selecionadas como grupos da comparação.");
    std::vector<ComparisonBlock> blocks{{L"Grupos", {}}};
    auto& levels = blocks.front().levels;
    for (std::size_t i = 0; i < cols.size(); ++i) {
        const auto& sample = samples[i];
        require(sample.n >= 2, "Cada grupo precisa de ao menos dois valores.");
        const auto variance = df ? 1. / sample.n : sample.sd * sample.sd / sample.n;
        levels.push_back({table.columns[cols[i]].name, sample.mean, variance, static_cast<double>(sample.n - 1)});
    }
    return compare_means(blocks, options, pooled, df);
}

std::vector<ComparisonBlock> factorial_comparison_blocks(const std::vector<std::wstring>& row_names,
    const std::vector<NumericGroup>& groups, const std::vector<SampleSummary>& summaries, ComparisonScope scope) {
    using S = ComparisonScope;
    const auto rows = row_names.size(), columns = groups.size();
    if (scope == S::cells) {
        std::vector<ComparisonBlock> result{{L"Células", {}}};
        for (std::size_t row = 0; row < rows; ++row) for (std::size_t col = 0; col < columns; ++col) {
            const auto& cell = summaries[row * columns + col];
            result.front().levels.push_back({row_names[row] + L" · " + groups[col].first, cell.mean, 1. / cell.n});
        }
        return result;
    }
    const bool by_row = scope == S::rows || scope == S::rows_in_groups;
    const bool marginal = scope == S::groups || scope == S::rows;
    const auto levels = by_row ? rows : columns, strata = by_row ? columns : rows;
    std::vector<ComparisonBlock> blocks(marginal ? 1 : strata);
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        blocks[i].name = marginal ? (by_row ? L"Linhas" : L"Grupos") :
                         by_row ? groups[i].first : row_names[i];
        for (std::size_t j = 0; j < levels; ++j) {
            auto& level = blocks[i].levels.emplace_back(ComparisonLevel{by_row ? row_names[j] : groups[j].first, 0., 0.});
            for (std::size_t s = 0; s < (marginal ? strata : 1); ++s) {
                const auto other = marginal ? s : i;
                const auto& cell = summaries[by_row ? j * columns + other : other * columns + j];
                level.mean += cell.mean;
                level.variance += 1. / cell.n;
            }
            if (marginal) {
                level.mean /= strata;
                level.variance /= static_cast<double>(strata) * strata;
            }
        }
    }
    return blocks;
}

AnalysisResult factorial(const Table& table, const std::vector<std::size_t>& cols, bool three_way,
                         const std::optional<ComparisonOptions>& comparisons) {
    const auto groups = series_groups(table, cols);
    require(groups.size() > 1, "Selecione subcolunas de pelo menos dois grupos.");
    struct DesignCell {
        std::array<std::size_t, 3> levels;
        SampleSummary summary;
    };
    std::vector<DesignCell> cells;
    std::vector<std::wstring> row_names;
    std::map<std::wstring, std::size_t> levels_b, levels_c;
    std::vector<std::pair<std::size_t, std::size_t>> group_levels;
    std::set<std::pair<std::size_t, std::size_t>> combinations;
    for (const auto& [name, replicates] : groups) {
        const auto [b, c] = three_way ? factor_labels(name) : std::make_pair(name, std::wstring{});
        const auto b_index = levels_b.try_emplace(b, levels_b.size()).first->second;
        const auto c_index = levels_c.try_emplace(c, levels_c.size()).first->second;
        require(combinations.emplace(b_index, c_index).second, "As combinações de fatores precisam ser únicas.");
        group_levels.emplace_back(b_index, c_index);
        for (const auto& column : table.columns) {
            require(column.role != Role::auxiliary || column.group != name,
                    "Esta ANOVA exige observações brutas em cada célula, sem colunas de médias e erros pré-calculados.");
        }
    }
    require(groups.size() == levels_b.size() * levels_c.size() && levels_b.size() > 1 &&
            (!three_way || levels_c.size() > 1), "Inclua todas as combinações dos fatores entre grupos.");
    std::size_t row_level = 0, count = 0;
    double residual = 0;
    for (std::size_t r = 0; r < table.rows.size(); ++r) {
        const auto& row = table.rows[r];
        std::vector<SampleSummary> summaries;
        for (const auto& [name, replicates] : groups) {
            std::vector<double> values;
            for (auto index : replicates) {
                const auto& cell = row[index];
                if (!cell.excluded) values.push_back(number(cell.text).value_or(nan));
            }
            summaries.push_back(summarize(values));
        }
        if (std::none_of(summaries.begin(), summaries.end(), [](auto s) { return s.n > 0; })) continue;
        if (comparisons) row_names.push_back(table.row_label(r));
        for (std::size_t i = 0; i < groups.size(); ++i) {
            const auto summary = summaries[i];
            require(summary.n > 0, "Cada combinação precisa ter pelo menos uma observação.");
            cells.push_back({{row_level, group_levels[i].first, group_levels[i].second}, summary});
            if (summary.n > 1) residual += (summary.n - 1) * summary.sd * summary.sd;
            count += summary.n;
        }
        ++row_level;
    }
    require(row_level > 1 && count > cells.size(), "São necessários dois níveis nas linhas e graus de liberdade residuais.");
    const auto residual_df = count - cells.size();
    const std::array sizes{row_level, levels_b.size(), levels_c.size()};
    auto result = anova_table(L"Efeitos fixos. SQ tipo III, com pesos iguais para níveis dos outros fatores.");
    const std::array factor_names{L"Linhas (A)", L"Grupos (B)", L"Grupos (C)"};
    for (unsigned mask : {1u, 2u, 4u, 3u, 5u, 6u, 7u}) {
        if (!three_way && (mask & 4u)) continue;
        std::size_t df = 1;
        std::wstring title;
        for (unsigned i = 0; i < 3; ++i) if (mask & (1u << i)) {
            df *= sizes[i] - 1;
            if (!title.empty()) title += L" × ";
            title += factor_names[i];
        }
        // Test the tensor products of level-vs-last contrasts on the cell means.
        std::vector<double> contrast_means(df);
        std::vector<std::vector<double>> covariance(df, std::vector<double>(df));
        for (const auto& cell : cells) {
            std::vector<double> weights(df);
            for (std::size_t index = 0; index < df; ++index) {
                auto term = index;
                double weight = 1;
                for (unsigned factor = 0; factor < 3; ++factor) {
                    if (!(mask & (1u << factor))) {
                        weight /= sizes[factor];
                        continue;
                    }
                    const auto level = term % (sizes[factor] - 1);
                    term /= sizes[factor] - 1;
                    if (cell.levels[factor] == sizes[factor] - 1) weight = -weight;
                    else if (cell.levels[factor] != level) { weight = 0; break; }
                }
                weights[index] = weight;
                contrast_means[index] += weight * cell.summary.mean;
            }
            for (std::size_t i = 0; i < df; ++i) if (weights[i] != 0) {
                for (std::size_t j = 0; j < df; ++j) {
                    covariance[i][j] += weights[i] * weights[j] / cell.summary.n;
                }
            }
        }
        const auto significance = solve(std::move(covariance), contrast_means);
        const auto ss = std::inner_product(contrast_means.begin(), contrast_means.end(), significance.begin(), 0.);
        anova_term(result, std::move(title), std::max(0., ss), df, residual, residual_df);
    }
    anova_error(result, L"Resíduo", residual, residual_df);
    if (comparisons) {
        std::vector<SampleSummary> summaries;
        for (const auto& cell : cells) summaries.push_back(cell.summary);
        result.comparisons = compare_means(
            factorial_comparison_blocks(row_names, groups, summaries, comparisons->scope),
            *comparisons, residual / residual_df, residual_df);
    }
    return result;
}

using Observations = std::vector<std::vector<double>>;

double cholesky(Observations& matrix) {
    double log_determinant = 0;
    for (std::size_t i = 0; i < matrix.size(); ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            auto value = matrix[i][j];
            for (std::size_t k = 0; k < j; ++k) value -= matrix[i][k] * matrix[j][k];
            if (i == j) {
                require(value > 0, "O modelo não tem informação suficiente para o cálculo.");
                matrix[i][j] = std::sqrt(value);
                log_determinant += std::log(value);
            } else {
                matrix[i][j] = value / matrix[j][j];
            }
        }
    }
    return log_determinant;
}

void forward_substitute(const Observations& lower, std::vector<double>& values) {
    for (std::size_t i = 0; i < values.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) values[i] -= lower[i][j] * values[j];
        values[i] /= lower[i][i];
    }
}

void backward_substitute(const Observations& lower, std::vector<double>& values) {
    for (auto i = values.size(); i-- > 0;) {
        for (std::size_t j = i + 1; j < values.size(); ++j) values[i] -= lower[j][i] * values[j];
        values[i] /= lower[i][i];
    }
}

using SubjectMeasures = std::vector<std::pair<std::size_t, double>>;

struct MixedFit {
    double criterion;
    double error_variance;
    double subject_variance;
    Observations means;
    std::vector<Observations> information_factors;
};

MixedFit mixed_profile(const std::vector<std::vector<SubjectMeasures>>& groups, std::size_t conditions,
                       std::size_t residual_count, double log_ratio) {
    const double ratio = std::expm1(log_ratio);
    double log_determinant = 0, squared_error = 0;
    MixedFit fit{};
    for (const auto& subjects : groups) {
        auto& means = fit.means.emplace_back(conditions);
        auto& information = fit.information_factors.emplace_back(conditions, std::vector<double>(conditions));
        for (const auto& subject : subjects) {
            const auto n = subject.size();
            // Invert I + ratio * J for the observations available for this subject.
            const double intercept_weight = 1 / (1 + ratio * n);
            const double correction = ratio * intercept_weight;
            log_determinant += std::log1p(ratio * n);
            double sum = 0;
            for (const auto& entry : subject) sum += entry.second;
            const double average = sum / n;
            for (const auto& [i, y] : subject) {
                means[i] += (y - average) + average * intercept_weight;
                information[i][i] += (1. - 1. / n) + intercept_weight / n;
                for (const auto& entry : subject) {
                    if (entry.first < i) information[i][entry.first] -= correction;
                }
            }
        }
        log_determinant += cholesky(information);
        forward_substitute(information, means);
        backward_substitute(information, means);
        for (const auto& subject : subjects) {
            double sum = 0;
            for (const auto& [c, y] : subject) sum += y - means[c];
            const auto average = sum / subject.size();
            squared_error += sum * average / (1 + ratio * subject.size());
            for (const auto& [c, y] : subject) {
                const auto deviation = y - means[c] - average;
                squared_error += deviation * deviation;
            }
        }
    }
    fit.error_variance = std::max(1e-300, squared_error / residual_count);
    fit.subject_variance = ratio * fit.error_variance;
    fit.criterion = log_determinant + residual_count * std::log(fit.error_variance);
    return fit;
}

AnalysisResult mixed_model(const std::vector<Observations>& samples, const std::vector<std::wstring>& group_names,
                           const std::vector<std::wstring>& condition_names) {
    const auto treatments = group_names.size(), conditions = condition_names.size();
    std::size_t observations = 0, subjects = 0;
    bool has_repeats = false;
    double origin = nan;
    std::vector<std::vector<SubjectMeasures>> groups(treatments);
    for (std::size_t g = 0; g < treatments; ++g) {
        std::vector<bool> represented(conditions);
        for (const auto& row : samples[g]) {
            auto& subject = groups[g].emplace_back();
            for (std::size_t c = 0; c < conditions; ++c) if (std::isfinite(row[c])) {
                if (!std::isfinite(origin)) origin = row[c];
                subject.emplace_back(c, row[c] - origin);
                represented[c] = true;
            }
            observations += subject.size();
            has_repeats |= subject.size() > 1;
            ++subjects;
        }
        require(std::all_of(represented.begin(), represented.end(), [](bool value) { return value; }),
                "Cada combinação de grupo e medida deve ter pelo menos um valor observado.");
    }
    const auto parameters = treatments * conditions;
    require(has_repeats && observations > parameters && subjects > treatments,
            "São necessárias medidas pareadas e sujeitos suficientes para estimar as duas variâncias.");
    const auto residual_count = observations - parameters;
    const auto evaluate = [&](double log_ratio) {
        return mixed_profile(groups, conditions, residual_count, log_ratio);
    };
    // Profile the nonnegative variance ratio, checking the zero-variance boundary explicitly.
    constexpr int limit = 24;
    int best_step = 0;
    auto fit = evaluate(0);
    require(fit.error_variance > 0 && std::isfinite(fit.criterion),
            "O modelo exige variabilidade residual positiva.");
    const auto unpaired_criterion = fit.criterion;
    for (int step = 1; step <= limit; ++step) {
        auto candidate = evaluate(step);
        if (candidate.criterion < fit.criterion) {
            best_step = step;
            fit = std::move(candidate);
        }
    }
    double low = std::max(0, best_step - 1), high = std::min(limit, best_step + 1);
    constexpr double shrink = 0.6180339887498949;
    auto x = high - shrink * (high - low), y = low + shrink * (high - low);
    auto left = evaluate(x), right = evaluate(y);
    for (int iteration = 0; iteration < 48; ++iteration) {
        if (left.criterion < right.criterion) {
            high = y;
            y = x;
            right = std::move(left);
            x = high - shrink * (high - low);
            left = evaluate(x);
        } else {
            low = x;
            x = y;
            left = std::move(right);
            y = low + shrink * (high - low);
            right = evaluate(y);
        }
    }
    auto& candidate = left.criterion < right.criterion ? left : right;
    if (candidate.criterion < fit.criterion) fit = std::move(candidate);
    require(low < limit - 1e-6 && fit.error_variance > 0 && std::isfinite(fit.criterion),
            "Não foi possível estimar uma variância residual positiva com precisão.");

    AnalysisResult result{{L"Fonte", L"Estimativa", L"EP", L"F", L"gl num.", L"gl den.", L"p"}, {},
        L"REML com intercepto aleatório por sujeito e simetria composta. " +
        ntext(observations) + L" valores de " + ntext(subjects) +
        L" sujeitos. Testes F com graus de liberdade dos estratos do desenho."};
    const auto subject_df = subjects - treatments;
    const auto error_df = residual_count > subject_df ? residual_count - subject_df : 0;

    // A contrast is a sparse set of weights on the group-by-condition means.
    using Contrast = std::vector<std::pair<std::size_t, double>>;
    const auto test = [&](const wchar_t* name, const std::vector<Contrast>& contrasts, std::size_t den_df) {
        const auto rank = contrasts.size();
        if (!den_df) {
            result.rows.push_back({name, L"", L"", L"—", ntext(rank), L"0", L"—"});
            return;
        }
        Observations covariance(rank, std::vector<double>(rank));
        std::vector<double> effects(rank);
        for (std::size_t g = 0; g < treatments; ++g) {
            Observations weights(rank, std::vector<double>(conditions));
            for (std::size_t i = 0; i < rank; ++i) {
                for (const auto& [index, weight] : contrasts[i]) if (index / conditions == g) {
                    const auto c = index % conditions;
                    effects[i] += fit.means[g][c] * weight;
                    weights[i][c] = weight;
                }
                forward_substitute(fit.information_factors[g], weights[i]);
                for (std::size_t j = 0; j <= i; ++j) {
                    covariance[i][j] += std::inner_product(weights[i].begin(), weights[i].end(),
                                                           weights[j].begin(), 0.);
                }
            }
        }
        cholesky(covariance);
        forward_substitute(covariance, effects);
        const auto f = std::inner_product(effects.begin(), effects.end(), effects.begin(), 0.) /
                       fit.error_variance / rank;
        const auto p = beta(den_df / 2., rank / 2., den_df / (den_df + rank * f));
        result.rows.push_back({name, L"", L"", num(f), ntext(rank), ntext(den_df), num(p)});
    };
    const auto last_group = (treatments - 1) * conditions, last = conditions - 1;
    std::vector<Contrast> between(treatments - 1), within(last), interaction;
    for (std::size_t g = 0; g + 1 < treatments; ++g) {
        const auto offset = g * conditions;
        for (std::size_t c = 0; c < conditions; ++c) {
            between[g].emplace_back(offset + c, 1. / conditions);
            between[g].emplace_back(last_group + c, -1. / conditions);
        }
        for (std::size_t c = 0; c < last; ++c) {
            interaction.push_back({{offset + c, 1}, {offset + last, -1},
                                   {last_group + c, -1}, {last_group + last, 1}});
        }
    }
    for (std::size_t g = 0; g < treatments; ++g) for (std::size_t c = 0; c < last; ++c) {
        within[c].emplace_back(g * conditions + c, 1. / treatments);
        within[c].emplace_back(g * conditions + last, -1. / treatments);
    }
    if (treatments > 1) test(L"Entre sujeitos", between, subject_df);
    test(L"Medida repetida", within, error_df);
    if (treatments > 1) test(L"Interação", interaction, error_df);
    result.rows.push_back({L"Variância entre sujeitos", num(fit.subject_variance)});
    result.rows.push_back({L"Variância residual", num(fit.error_variance)});
    for (std::size_t g = 0; g < treatments; ++g) for (std::size_t c = 0; c < conditions; ++c) {
        auto label = treatments > 1 ? group_names[g] + L" · " + condition_names[c] : condition_names[c];
        std::vector<double> weights(conditions);
        weights[c] = 1;
        forward_substitute(fit.information_factors[g], weights);
        const auto variance = fit.error_variance *
            std::inner_product(weights.begin(), weights.end(), weights.begin(), 0.);
        result.rows.push_back({std::move(label), num(fit.means[g][c] + origin), num(std::sqrt(variance))});
    }
    const auto matching = unpaired_criterion - fit.criterion;
    result.rows.push_back({L"Teste de pareamento (χ²)", num(matching), L"", L"", L"1", L"",
                           num(gamma_tail(.5, matching / 2))});
    return result;
}

AnalysisResult repeated_model(std::vector<Observations> groups, bool correct) {
    const auto treatments = groups.size();
    const auto conditions = groups.front().front().size();
    const auto subjects = std::accumulate(groups.begin(), groups.end(), std::size_t{0},
        [](auto count, const auto& group) { return count + group.size(); });
    require(conditions > 1 && subjects > treatments, "São necessários níveis distintos e sujeitos completos.");
    require(std::all_of(groups.begin(), groups.end(), [&](const auto& g) { return g.size() == groups.front().size(); }),
            "Esta ANOVA requer o mesmo número de sujeitos completos por grupo.");
    std::vector<double> group_means(treatments), condition_means(conditions);
    Observations cell_means(treatments, std::vector<double>(conditions));
    double overall = 0;
    for (std::size_t g = 0; g < treatments; ++g) {
        for (const auto& subject : groups[g]) for (std::size_t c = 0; c < conditions; ++c) {
            cell_means[g][c] += subject[c];
        }
        for (std::size_t c = 0; c < conditions; ++c) {
            overall += cell_means[g][c];
            condition_means[c] += cell_means[g][c];
            cell_means[g][c] /= groups[g].size();
            group_means[g] += cell_means[g][c] / conditions;
        }
    }
    overall /= subjects * conditions;
    for (auto& mean : condition_means) mean /= subjects;
    double between = 0, within = 0, interaction = 0, individuals = 0, residual = 0;
    Observations scatter;
    if (correct) scatter.assign(conditions, std::vector<double>(conditions));
    const auto square = [](double value) { return value * value; };
    for (auto mean : condition_means) within += subjects * square(mean - overall);
    for (std::size_t g = 0; g < treatments; ++g) {
        between += conditions * groups[g].size() * square(group_means[g] - overall);
        for (std::size_t c = 0; c < conditions; ++c) {
            interaction += groups[g].size() * square(cell_means[g][c] - group_means[g] - condition_means[c] + overall);
        }
        for (const auto& subject : groups[g]) {
            const auto mean = std::accumulate(subject.begin(), subject.end(), 0.) / conditions;
            individuals += conditions * square(mean - group_means[g]);
            std::vector<double> deviations;
            deviations.reserve(conditions);
            for (std::size_t c = 0; c < conditions; ++c) {
                deviations.push_back(subject[c] - mean - cell_means[g][c] + group_means[g]);
                residual += square(deviations.back());
            }
            if (correct) for (std::size_t c = 0; c < conditions; ++c) {
                for (std::size_t d = 0; d < conditions; ++d) scatter[c][d] += deviations[c] * deviations[d];
            }
        }
    }
    const auto subject_df = subjects - treatments, error_df = subject_df * (conditions - 1);
    double epsilon = 1.;
    if (correct && conditions > 2) {
        double trace = 0, squared = 0;
        for (std::size_t c = 0; c < conditions; ++c) {
            trace += scatter[c][c];
            for (auto value : scatter[c]) squared += square(value);
        }
        require(squared > 0, "A correção de esfericidade exige variabilidade nas diferenças pareadas.");
        epsilon = std::clamp(square(trace) / ((conditions - 1) * squared), 1. / (conditions - 1), 1.);
    }
    auto result = anova_table(correct ?
        L"Somente sujeitos completos. Geisser–Greenhouse: ε = " + num(epsilon) +
        L" · gl do denominador para efeitos repetidos = " + num(epsilon * error_df) +
        L". O QM usa os graus de liberdade originais." :
        L"Somente sujeitos completos. Testes F sem correção de esfericidade.");
    if (treatments > 1) anova_term(result, L"Entre sujeitos", between, treatments - 1, individuals, subject_df);
    anova_term(result, L"Medida repetida", within, conditions - 1, residual, error_df, epsilon);
    if (treatments > 1) anova_term(result, L"Interação", interaction, (treatments - 1) * (conditions - 1),
                                  residual, error_df, epsilon);
    anova_error(result, L"Sujeito dentro do grupo", individuals, subject_df);
    anova_error(result, L"Resíduo da medida", residual, error_df);
    return result;
}

struct CrossedMeasures {
    std::vector<std::wstring> row_names, column_names;
    Observations subjects;
};

CrossedMeasures read_crossed_measures(const Table& table, const std::vector<std::size_t>& columns) {
    const std::set<std::size_t> selected(columns.begin(), columns.end());
    require(selected.size() == columns.size(), "Selecione cada subcoluna uma só vez.");
    CrossedMeasures design;
    std::vector<std::vector<std::size_t>> groups;
    std::vector<std::size_t> positions;
    for (const auto& [name, indices] : series_groups(table, table.value_columns())) {
        std::vector<std::size_t> group, ordinals;
        for (std::size_t i = 0; i < indices.size(); ++i) if (selected.contains(indices[i])) {
            group.push_back(indices[i]);
            ordinals.push_back(i);
        }
        if (group.empty()) continue;
        if (groups.empty()) positions = ordinals;
        require(ordinals == positions, "Selecione as mesmas posições de sujeito em todos os grupos.");
        const auto& key = table.columns[group.front()].group;
        for (const auto& column : table.columns) {
            require(key.empty() || column.group != key || column.role != Role::auxiliary,
                    "O pareamento exige medidas individuais nas subcolunas.");
        }
        groups.push_back(std::move(group));
        design.column_names.push_back(name);
    }
    require(groups.size() > 1 && positions.size() > 1, "São necessários dois grupos e dois sujeitos ou mais.");
    design.subjects.resize(positions.size());
    for (std::size_t r = 0; r < table.rows.size(); ++r) {
        if (std::none_of(columns.begin(), columns.end(), [&](auto c) { return std::isfinite(analysis_cell(table, r, c)); })) continue;
        design.row_names.push_back(table.row_label(r));
        for (const auto& group : groups) {
            for (std::size_t s = 0; s < group.size(); ++s) {
                design.subjects[s].push_back(analysis_cell(table, r, group[s]));
            }
        }
    }
    require(design.row_names.size() > 1, "São necessárias duas linhas com observações ou mais.");
    std::erase_if(design.subjects, [](const auto& subject) {
        return std::none_of(subject.begin(), subject.end(), [](auto value) { return std::isfinite(value); });
    });
    return design;
}

struct RepeatedStratum {
    double effect = 0, error = 0, epsilon = 1.;
};

double residual_epsilon(Observations& scores, std::size_t rank, double error) {
    if (rank == 1 || error == 0.) return 1.;
    const auto subjects = scores.size(), dimensions = scores.front().size();
    const auto norm = std::sqrt(error);
    for (auto& score : scores) for (auto& value : score) value /= norm;
    // The normalized scatter has trace one. Use the smaller Gram matrix.
    double norm_squared = 0.;
    if (dimensions <= subjects) {
        for (std::size_t a = 0; a < dimensions; ++a) for (std::size_t b = 0; b <= a; ++b) {
            double entry = 0.;
            for (const auto& score : scores) entry += score[a] * score[b];
            norm_squared += (a == b ? 1. : 2.) * entry * entry;
        }
    } else {
        for (std::size_t a = 0; a < subjects; ++a) for (std::size_t b = 0; b <= a; ++b) {
            const auto entry = std::inner_product(scores[a].begin(), scores[a].end(), scores[b].begin(), 0.);
            norm_squared += (a == b ? 1. : 2.) * entry * entry;
        }
    }
    return std::clamp(1. / (rank * norm_squared), 1. / rank, 1.);
}

RepeatedStratum repeated_stratum(Observations scores, std::size_t rank, bool correct) {
    const auto subjects = scores.size();
    const auto dimensions = scores.front().size();
    std::vector<double> means(dimensions);
    for (const auto& score : scores) {
        for (std::size_t j = 0; j < dimensions; ++j) means[j] += score[j] / subjects;
    }
    const auto square = [](double x) { return x * x; };
    RepeatedStratum result{subjects * std::inner_product(means.begin(), means.end(), means.begin(), 0.)};
    for (auto& score : scores) {
        for (std::size_t j = 0; j < dimensions; ++j) {
            score[j] -= means[j];
            result.error += square(score[j]);
        }
    }
    if (correct) result.epsilon = residual_epsilon(scores, rank, result.error);
    return result;
}

constexpr std::array crossed_terms{L"Fator das linhas", L"Fator das colunas", L"Interação"};
constexpr std::array crossed_errors{L"Sujeito × linhas", L"Sujeito × colunas", L"Sujeito × linhas × colunas"};

AnalysisResult crossed_anova(CrossedMeasures design, bool correct) {
    const auto before = design.subjects.size();
    std::erase_if(design.subjects, [](const auto& subject) {
        return !std::all_of(subject.begin(), subject.end(), [](auto value) { return std::isfinite(value); });
    });
    const auto n = design.subjects.size(), a = design.row_names.size(), b = design.column_names.size();
    require(n > 1, "A ANOVA exige pelo menos dois sujeitos com medidas em todas as combinações.");
    const auto cells = a * b;
    const auto origin = design.subjects.front().front();
    const auto scale_rows = std::sqrt(static_cast<double>(b)), scale_cols = std::sqrt(static_cast<double>(a));
    std::array<Observations, 3> projections;
    std::vector<double> subjects;
    for (auto& subject : design.subjects) {
        std::vector<double> rows(a), columns(b);
        for (std::size_t r = 0; r < a; ++r) for (std::size_t c = 0; c < b; ++c) {
            auto& value = subject[r * b + c];
            value -= origin;
            rows[r] += value / b;
            columns[c] += value / a;
        }
        const auto mean = std::accumulate(rows.begin(), rows.end(), 0.) / a;
        subjects.push_back(scale_rows * scale_cols * mean);
        for (std::size_t r = 0; r < a; ++r) for (std::size_t c = 0; c < b; ++c) {
            subject[r * b + c] -= rows[r] + columns[c] - mean;
        }
        for (auto& value : rows) value = scale_rows * (value - mean);
        for (auto& value : columns) value = scale_cols * (value - mean);
        projections[0].push_back(std::move(rows));
        projections[1].push_back(std::move(columns));
        projections[2].push_back(std::move(subject));
    }
    std::wstring note = ntext(n) + L" sujeitos completos em " + ntext(cells) + L" combinações.";
    if (n != before) note += L" Sujeitos com medidas parciais omitidos = " + ntext(before - n) + L".";
    note += correct ? L" Geisser–Greenhouse por efeito. O QM usa os gl originais." :
                      L" Esfericidade assumida para os três efeitos.";
    auto result = anova_table(std::move(note));
    result.headings.insert(result.headings.end(), {L"gl F num.", L"gl F den.", L"ε", L"% SQ total"});
    const std::array ranks{a - 1, b - 1, (a - 1) * (b - 1)};
    std::array<RepeatedStratum, 3> strata;
    for (std::size_t i = 0; i < strata.size(); ++i) {
        const auto df = ranks[i], error_df = (n - 1) * df;
        const auto stratum = repeated_stratum(std::move(projections[i]), df, correct);
        strata[i] = stratum;
        anova_term(result, crossed_terms[i], stratum.effect, df, stratum.error, error_df, stratum.epsilon);
        auto& row = result.rows.back();
        row[2] = ntext(df);
        row.push_back(num(stratum.epsilon * df));
        row.push_back(num(stratum.epsilon * error_df));
        row.push_back(correct ? num(stratum.epsilon) : L"");
    }
    const auto between = summarize(subjects);
    const auto subject_ss = between.sd * between.sd * (n - 1);
    anova_error(result, L"Sujeito", subject_ss, n - 1);
    for (std::size_t i = 0; i < strata.size(); ++i) {
        anova_error(result, crossed_errors[i], strata[i].error, (n - 1) * ranks[i]);
    }
    const std::array sums{strata[0].effect, strata[1].effect, strata[2].effect, subject_ss,
                          strata[0].error, strata[1].error, strata[2].error};
    const auto total = std::accumulate(sums.begin(), sums.end(), 0.);
    for (std::size_t i = 0; i < sums.size(); ++i) {
        result.rows[i].resize(result.headings.size() - 1);
        result.rows[i].push_back(num(100 * quotient(sums[i], total)));
    }
    return result;
}

struct CovarianceProfile {
    double criterion = std::numeric_limits<double>::infinity();
    double residual_variance = 0.;
    std::vector<double> means;
    Observations information;
};

using ObservationPatterns = std::map<std::vector<std::size_t>, Observations>;

template<class RandomCovariance>
CovarianceProfile covariance_profile(const ObservationPatterns& patterns, std::size_t n, std::size_t residual_count,
                                     const RandomCovariance& random_covariance) {
    CovarianceProfile fit;
    fit.means.resize(n);
    fit.information.assign(n, std::vector<double>(n));
    std::vector<Observations> factors;
    double log_determinant = 0.;
    for (const auto& [indices, subjects] : patterns) {
        const auto count = indices.size();
        auto& covariance = factors.emplace_back(count, std::vector<double>(count));
        for (std::size_t i = 0; i < count; ++i) for (std::size_t j = 0; j <= i; ++j) {
            covariance[i][j] = random_covariance(indices[i], indices[j]) + (i == j ? 1. : 0.);
        }
        log_determinant += subjects.size() * cholesky(covariance);
        std::vector<double> sum(count);
        for (const auto& measurements : subjects) {
            for (std::size_t i = 0; i < count; ++i) sum[i] += measurements[i];
        }
        forward_substitute(covariance, sum);
        backward_substitute(covariance, sum);
        for (std::size_t i = 0; i < count; ++i) {
            fit.means[indices[i]] += sum[i];
            std::vector<double> unit(count);
            unit[i] = 1.;
            forward_substitute(covariance, unit);
            backward_substitute(covariance, unit);
            for (std::size_t j = i; j < count; ++j) {
                fit.information[indices[j]][indices[i]] += subjects.size() * unit[j];
            }
        }
    }
    log_determinant += cholesky(fit.information);
    forward_substitute(fit.information, fit.means);
    backward_substitute(fit.information, fit.means);
    std::size_t pattern = 0;
    double squared_error = 0.;
    for (const auto& [indices, subjects] : patterns) {
        const auto& covariance = factors[pattern++];
        std::vector<double> residuals(indices.size());
        for (const auto& measurements : subjects) {
            for (std::size_t i = 0; i < indices.size(); ++i) residuals[i] = measurements[i] - fit.means[indices[i]];
            forward_substitute(covariance, residuals);
            squared_error += std::inner_product(residuals.begin(), residuals.end(), residuals.begin(), 0.);
        }
    }
    fit.residual_variance = squared_error / residual_count;
    if (fit.residual_variance > 0.) {
        fit.criterion = log_determinant + residual_count * std::log(fit.residual_variance);
    }
    return fit;
}

CovarianceProfile crossed_profile(const ObservationPatterns& patterns, std::size_t rows, std::size_t columns,
                                  std::size_t residual_count, const std::array<double, 3>& log_ratios) {
    const auto subject_ratio = std::expm1(log_ratios[0]);
    const auto row_ratio = std::expm1(log_ratios[1]);
    const auto column_ratio = std::expm1(log_ratios[2]);
    return covariance_profile(patterns, rows * columns, residual_count, [&](std::size_t a, std::size_t b) {
        return subject_ratio + (a / columns == b / columns ? row_ratio : 0.) +
               (a % columns == b % columns ? column_ratio : 0.);
    });
}

template<std::size_t N>
struct CovariancePoint {
    std::array<double, N> log_ratios;
    double criterion;
};

constexpr double maximum_log_ratio = 22.;

template<std::size_t N, class Objective>
CovariancePoint<N> search_covariance(const Objective& objective, const std::vector<std::size_t>& active,
                                     double initial = .6) {
    const auto dimension = active.size();
    const auto evaluate = [&](std::array<double, N> point) {
        for (auto& coordinate : point) coordinate = std::clamp(coordinate, 0., maximum_log_ratio);
        return CovariancePoint{point, objective(point)};
    };
    std::array<double, N> start{};
    for (auto i : active) start[i] = initial;
    std::vector points{evaluate(start)};
    for (auto i : active) {
        auto vertex = start;
        vertex[i] += .8;
        points.push_back(evaluate(vertex));
    }
    if (!dimension) return points.front();
    const auto order = [](auto a, auto b) { return a.criterion < b.criterion; };
    for (std::size_t iteration = 0; iteration < std::max<std::size_t>(360, 100 * dimension); ++iteration) {
        std::sort(points.begin(), points.end(), order);
        auto& worst = points.back();
        double extent = 0.;
        std::array<double, N> center{};
        for (auto i : active) {
            for (std::size_t j = 0; j < dimension; ++j) center[i] += points[j].log_ratios[i] / dimension;
            for (const auto& point : points) extent = std::max(extent, std::abs(point.log_ratios[i] - points.front().log_ratios[i]));
        }
        if (extent < 1e-7) return points.front();
        const auto along = [&](double amount) {
            auto point = center;
            for (auto i : active) point[i] += amount * (center[i] - worst.log_ratios[i]);
            return evaluate(point);
        };
        const auto reflected = along(1.);
        if (order(reflected, points.front())) {
            const auto expanded = along(2.);
            worst = order(expanded, reflected) ? expanded : reflected;
        } else if (order(reflected, points[dimension - 1])) {
            worst = reflected;
        } else {
            const bool outside = order(reflected, worst);
            const auto contracted = along(outside ? .5 : -.5);
            if (order(contracted, outside ? reflected : worst)) {
                worst = contracted;
            } else {
                for (std::size_t j = 1; j < points.size(); ++j) {
                    auto vertex = points[j].log_ratios;
                    for (auto i : active) vertex[i] = std::midpoint(points.front().log_ratios[i], vertex[i]);
                    points[j] = evaluate(vertex);
                }
            }
        }
    }
    return *std::min_element(points.begin(), points.end(), order);
}

template<std::size_t N, class Objective>
CovariancePoint<N> refine_covariance(const Objective& objective, CovariancePoint<N> fit,
                                     const std::vector<std::size_t>& terms) {
    for (unsigned sweep = 0; sweep < 160; ++sweep) {
        const auto previous = fit.criterion;
        for (auto term : terms) {
            const auto probe = [&](double coordinate) {
                auto ratios = fit.log_ratios;
                ratios[term] = coordinate;
                return CovariancePoint<N>{ratios, objective(ratios)};
            };
            const auto current = fit.log_ratios[term];
            auto left = std::max(0., current - .6), right = std::min(maximum_log_ratio, current + .6);
            while (left > 0. && probe(left).criterion < fit.criterion) left = std::max(0., left - 1.);
            while (right < maximum_log_ratio && probe(right).criterion < fit.criterion) {
                right = std::min(maximum_log_ratio, right + 1.);
            }
            auto a = probe(std::lerp(left, right, .3819660112501051));
            auto b = probe(std::lerp(left, right, .6180339887498949));
            while (right - left > 1e-7) {
                if (a.criterion < b.criterion) {
                    right = b.log_ratios[term];
                    b = a;
                    a = probe(std::lerp(left, right, .3819660112501051));
                } else {
                    left = a.log_ratios[term];
                    a = b;
                    b = probe(std::lerp(left, right, .6180339887498949));
                }
            }
            const auto zero = probe(0.);
            const auto candidate = a.criterion < b.criterion ? a : b;
            if (candidate.criterion < fit.criterion) fit = candidate;
            if (zero.criterion <= fit.criterion + 1e-11) fit = zero;
        }
        if (previous - fit.criterion < 1e-10) break;
    }
    return fit;
}

double projected_epsilon(Observations covariance, std::size_t rows, std::size_t columns,
                         std::size_t effect, std::size_t rank) {
    if (rank == 1) return 1.;
    std::vector<double> row_means(rows), column_means(columns);
    const auto project = [&](std::vector<double>& values) {
        std::fill(row_means.begin(), row_means.end(), 0.);
        std::fill(column_means.begin(), column_means.end(), 0.);
        for (std::size_t r = 0; r < rows; ++r) for (std::size_t c = 0; c < columns; ++c) {
            const auto value = values[r * columns + c];
            row_means[r] += value / columns;
            column_means[c] += value / rows;
        }
        const auto mean = std::accumulate(row_means.begin(), row_means.end(), 0.) / rows;
        for (std::size_t r = 0; r < rows; ++r) for (std::size_t c = 0; c < columns; ++c) {
            auto& value = values[r * columns + c];
            if (effect == 0) value = row_means[r] - mean;
            else if (effect == 1) value = column_means[c] - mean;
            else value -= row_means[r] + column_means[c] - mean;
        }
    };
    for (auto& row : covariance) project(row);
    for (std::size_t i = 0; i < covariance.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) std::swap(covariance[i][j], covariance[j][i]);
    }
    double trace = 0., norm = 0.;
    for (std::size_t i = 0; i < covariance.size(); ++i) {
        auto& row = covariance[i];
        project(row);
        trace += row[i];
        for (auto value : row) norm = std::hypot(norm, value);
    }
    return norm ? std::clamp(std::pow(trace / norm, 2) / rank, 1. / rank, 1.) : nan;
}

std::array<double, 3> crossed_epsilon(const CrossedMeasures& design) {
    const auto rows = design.row_names.size(), columns = design.column_names.size(), cells = rows * columns;
    const std::array ranks{rows - 1, columns - 1, (rows - 1) * (columns - 1)};
    std::vector<double> means(cells);
    for (std::size_t i = 0; i < cells; ++i) {
        std::size_t count = 0;
        for (const auto& subject : design.subjects) if (std::isfinite(subject[i])) {
            means[i] = std::lerp(means[i], subject[i], 1. / ++count);
        }
    }
    // Use each cell's marginal mean, then divide each cross-product by its
    // own number of observed subject pairs.
    Observations covariance(cells, std::vector<double>(cells));
    for (std::size_t i = 0; i < cells; ++i) for (std::size_t j = 0; j <= i; ++j) {
        std::size_t pairs = 0;
        double product = 0.;
        for (const auto& subject : design.subjects) if (std::isfinite(subject[i]) && std::isfinite(subject[j])) {
            product += (subject[i] - means[i]) * (subject[j] - means[j]);
            ++pairs;
        }
        if (!pairs) return {ranks[0] == 1 ? 1. : nan, ranks[1] == 1 ? 1. : nan, ranks[2] == 1 ? 1. : nan};
        covariance[i][j] = covariance[j][i] = product / pairs;
    }
    std::array<double, 3> result;
    for (std::size_t i = 0; i < result.size(); ++i) result[i] = projected_epsilon(covariance, rows, columns, i, ranks[i]);
    return result;
}

AnalysisResult crossed_mixed(const CrossedMeasures& design, bool correct) {
    const auto rows = design.row_names.size(), columns = design.column_names.size(), subjects = design.subjects.size();
    const auto cells = rows * columns;
    require(subjects > 1, "O modelo misto exige pelo menos dois sujeitos com observações.");
    ObservationPatterns patterns;
    std::vector<bool> covered(cells);
    double origin = nan;
    std::size_t observations = 0;
    for (const auto& subject : design.subjects) {
        std::vector<std::size_t> indices;
        std::vector<double> values;
        for (std::size_t i = 0; i < cells; ++i) if (std::isfinite(subject[i])) {
            if (!std::isfinite(origin)) origin = subject[i];
            indices.push_back(i);
            values.push_back(subject[i] - origin);
            covered[i] = true;
        }
        observations += indices.size();
        patterns[std::move(indices)].push_back(std::move(values));
    }
    require(observations > cells && std::all_of(covered.begin(), covered.end(), [](bool present) { return present; }),
            "Todas as combinações precisam de observações e o modelo precisa de graus de liberdade residuais.");
    unsigned pair_types = 0;
    for (const auto& [indices, measurements] : patterns) {
        for (std::size_t i = 0; i < indices.size() && pair_types != 7; ++i) {
            for (std::size_t j = 0; j < i && pair_types != 7; ++j) {
                const auto a = indices[i], b = indices[j];
                pair_types |= a / columns == b / columns ? 1u : a % columns == b % columns ? 2u : 4u;
            }
        }
        if (pair_types == 7) break;
    }
    require(pair_types == 7, "As medições disponíveis não identificam separadamente as três variâncias de pareamento.");
    const auto residual_count = observations - cells;
    const auto profile = [&](const std::array<double, 3>& ratios) {
        return crossed_profile(patterns, rows, columns, residual_count, ratios);
    };
    const auto objective = [&](const auto& ratios) { return profile(ratios).criterion; };
    const auto null = objective(std::array<double, 3>{});
    require(std::isfinite(null), "O modelo misto exige variabilidade residual positiva.");
    CovariancePoint<3> best{{}, null};
    // Fit the boundaries too, so an unneeded random effect can have exactly zero variance.
    for (unsigned mask = 1; mask < 8; ++mask) {
        std::vector<std::size_t> active;
        for (std::size_t i = 0; i < 3; ++i) if (mask & (1u << i)) active.push_back(i);
        const auto point = search_covariance<3>(objective, active);
        if (point.criterion + 1e-9 < best.criterion) best = point;
    }
    require(*std::max_element(best.log_ratios.begin(), best.log_ratios.end()) < maximum_log_ratio - 1e-6,
            "Não foi possível estimar uma variância residual positiva com precisão.");
    const auto fit = profile(best.log_ratios);
    AnalysisResult result{{L"Fonte", L"Estimativa", L"EP", L"F", L"gl num.", L"gl den.", L"p"}, {},
        L"REML com sujeito, sujeito × linhas e sujeito × colunas. " + ntext(observations) + L" medidas de " +
        ntext(subjects) + L" sujeitos. Testes F com graus de liberdade dos estratos do desenho."};
    const auto epsilon = correct ? crossed_epsilon(design) : std::array{1., 1., 1.};
    if (correct) {
        result.headings.push_back(L"ε");
        result.note += L" Correção de Geisser–Greenhouse baseada nos pares observados.";
        if (std::any_of(epsilon.begin(), epsilon.end(), [](double value) { return !std::isfinite(value); })) {
            result.note += L" Sem p corrigido quando a covariância do efeito não pode ser estimada.";
        }
    }
    const auto subject_df = subjects - 1;
    const auto row_df = subject_df * (rows - 1), column_df = subject_df * (columns - 1);
    const auto accounted = subject_df + row_df + column_df;
    const auto interaction_df = residual_count > accounted ? residual_count - accounted : 0;
    using Contrast = std::vector<std::pair<std::size_t, double>>;
    std::array<std::vector<Contrast>, 3> contrasts;
    for (std::size_t r = 0; r + 1 < rows; ++r) {
        auto& compare = contrasts[0].emplace_back();
        for (std::size_t c = 0; c < columns; ++c) {
            compare.emplace_back(r * columns + c, 1. / columns);
            compare.emplace_back((rows - 1) * columns + c, -1. / columns);
        }
    }
    for (std::size_t c = 0; c + 1 < columns; ++c) {
        auto& compare = contrasts[1].emplace_back();
        for (std::size_t r = 0; r < rows; ++r) {
            compare.emplace_back(r * columns + c, 1. / rows);
            compare.emplace_back(r * columns + columns - 1, -1. / rows);
        }
    }
    for (std::size_t r = 0; r + 1 < rows; ++r) for (std::size_t c = 0; c + 1 < columns; ++c) {
        contrasts[2].push_back({{r * columns + c, 1.}, {r * columns + columns - 1, -1.},
                               {(rows - 1) * columns + c, -1.}, {cells - 1, 1.}});
    }
    const std::array denominators{row_df, column_df, interaction_df};
    for (std::size_t effect = 0; effect < contrasts.size(); ++effect) {
        const auto rank = contrasts[effect].size(), den = denominators[effect];
        Observations weights(rank, std::vector<double>(cells)), covariance(rank, std::vector<double>(rank));
        std::vector<double> estimates(rank);
        for (std::size_t i = 0; i < rank; ++i) {
            for (const auto& [index, weight] : contrasts[effect][i]) {
                weights[i][index] = weight;
                estimates[i] += weight * fit.means[index];
            }
            forward_substitute(fit.information, weights[i]);
            for (std::size_t j = 0; j <= i; ++j) {
                covariance[i][j] = std::inner_product(weights[i].begin(), weights[i].end(), weights[j].begin(), 0.);
            }
        }
        cholesky(covariance);
        forward_substitute(covariance, estimates);
        const auto f = std::inner_product(estimates.begin(), estimates.end(), estimates.begin(), 0.) / (rank * fit.residual_variance);
        const auto df1 = rank * epsilon[effect], df2 = den * epsilon[effect];
        const auto p = den && std::isfinite(df2) ? beta(df2 / 2., df1 / 2., den / (den + rank * f)) : nan;
        result.rows.push_back({crossed_terms[effect], L"", L"", num(f), num(df1), num(df2), num(p)});
        if (correct) result.rows.back().push_back(num(epsilon[effect]));
    }
    constexpr std::array random_terms{L"Variância entre sujeitos", L"Variância sujeito × linhas", L"Variância sujeito × colunas"};
    for (std::size_t i = 0; i < random_terms.size(); ++i) {
        result.rows.push_back({random_terms[i], num(std::expm1(best.log_ratios[i]) * fit.residual_variance)});
    }
    result.rows.push_back({L"Variância residual", num(fit.residual_variance)});
    for (std::size_t r = 0; r < rows; ++r) for (std::size_t c = 0; c < columns; ++c) {
        const auto cell = r * columns + c;
        std::vector<double> unit(cells);
        unit[cell] = 1.;
        forward_substitute(fit.information, unit);
        const auto variance = fit.residual_variance * std::inner_product(unit.begin(), unit.end(), unit.begin(), 0.);
        result.rows.push_back({design.row_names[r] + L" · " + design.column_names[c],
                               num(fit.means[cell] + origin), num(std::sqrt(variance))});
    }
    const auto matching = null - fit.criterion;
    result.rows.push_back({L"Teste de pareamento (χ²)", num(matching), L"", L"", L"3", L"",
                           num(gamma_tail(1.5, matching / 2.))});
    return result;
}

using FactorLevels = std::array<std::size_t, 3>;

struct FactorGrid {
    FactorLevels levels;

    std::size_t count() const { return levels[0] * levels[1] * levels[2]; }

    std::size_t index(const FactorLevels& cell) const {
        std::size_t result = 0;
        for (std::size_t i = 0; i < levels.size(); ++i) result = result * levels[i] + cell[i] % levels[i];
        return result;
    }

    FactorLevels coordinates(std::size_t index) const {
        FactorLevels result;
        for (std::size_t i = levels.size(); i-- > 0;) {
            result[i] = index % levels[i];
            index /= levels[i];
        }
        return result;
    }
};

FactorGrid factor_grid(const FactorLevels& dimensions, unsigned mask) {
    FactorGrid grid{{1, 1, 1}};
    for (std::size_t axis = 0; axis < dimensions.size(); ++axis) {
        if (mask & (1u << axis)) grid.levels[axis] = dimensions[axis];
    }
    return grid;
}

struct RepeatedFactorial {
    FactorGrid between, within;
    std::vector<Observations> cohorts;
    std::vector<std::wstring> cell_names;
};

RepeatedFactorial read_repeated_factorial(const Table& table, const std::vector<std::size_t>& columns, unsigned mask) {
    const std::set<std::size_t> selected(columns.begin(), columns.end());
    require(selected.size() == columns.size(), "Selecione cada subcoluna uma só vez.");
    auto groups = series_groups(table, table.value_columns());
    std::erase_if(groups, [&](const auto& group) {
        return std::none_of(group.second.begin(), group.second.end(), [&](auto col) { return selected.contains(col); });
    });
    require(groups.size() == 4, "Selecione quatro grupos para representar as combinações dos fatores B e C.");
    const auto named = std::any_of(groups.begin(), groups.end(), [](const auto& group) {
        return group.first.find_first_of(L"|\n") != std::wstring::npos;
    });
    std::map<std::wstring, std::size_t> b_levels, c_levels;
    std::set<std::pair<std::size_t, std::size_t>> combinations;
    std::vector<std::pair<std::size_t, std::size_t>> positions;
    for (const auto& [name, replicates] : groups) {
        const auto& key = table.columns[replicates.front()].group;
        require(key.empty() || std::none_of(table.columns.begin(), table.columns.end(), [&](const auto& column) {
            return column.role == Role::auxiliary && column.group == key;
        }), "A ANOVA de medidas repetidas exige medições individuais.");
        if (!named) {
            const auto index = positions.size();
            positions.emplace_back(index / 2, index % 2);
        } else {
            const auto [b, c] = factor_labels(name);
            const auto i = b_levels.try_emplace(b, b_levels.size()).first->second;
            const auto j = c_levels.try_emplace(c, c_levels.size()).first->second;
            require(combinations.emplace(i, j).second, "Cada combinação B × C precisa de um grupo distinto.");
            positions.emplace_back(i, j);
        }
    }
    require(!named || (b_levels.size() == 2 && c_levels.size() == 2),
            "Os fatores B e C precisam de dois níveis cada.");
    std::vector<std::size_t> rows;
    for (std::size_t r = 0; r < table.rows.size(); ++r) {
        if (std::any_of(columns.begin(), columns.end(), [&](auto c) { return std::isfinite(analysis_cell(table, r, c)); })) {
            rows.push_back(r);
        }
    }
    require(rows.size() > 1, "São necessárias duas linhas com observações ou mais.");
    const FactorLevels dimensions{rows.size(), 2, 2};
    RepeatedFactorial design{factor_grid(dimensions, 7 ^ mask), factor_grid(dimensions, mask)};
    design.cell_names.resize(design.between.count() * design.within.count());
    std::vector<std::map<std::size_t, std::vector<double>>> subject_positions(design.between.count());
    for (std::size_t r = 0; r < rows.size(); ++r) {
        for (std::size_t group = 0; group < groups.size(); ++group) {
            const auto [b, c] = positions[group];
            const FactorLevels level{r, b, c};
            const auto cohort = design.between.index(level);
            auto& subjects = subject_positions[cohort];
            const auto measurement = design.within.index(level);
            auto name = groups[group].first;
            std::replace(name.begin(), name.end(), L'\n', L' ');
            design.cell_names[cohort * design.within.count() + measurement] = table.row_label(rows[r]) + L" · " + name;
            const auto& subcolumns = groups[group].second;
            for (std::size_t s = 0; s < subcolumns.size(); ++s) if (selected.contains(subcolumns[s])) {
                const auto value = analysis_cell(table, rows[r], subcolumns[s]);
                if (!std::isfinite(value)) continue;
                auto& subject = subjects.try_emplace(s, design.within.count(), nan).first->second;
                subject[measurement] = value;
            }
        }
    }
    for (auto& subjects : subject_positions) {
        auto& cohort = design.cohorts.emplace_back();
        for (auto& [ordinal, values] : subjects) cohort.push_back(std::move(values));
    }
    return design;
}

void helmert_scores(const FactorGrid& grid, std::vector<double>& values) {
    std::size_t stride = 1;
    for (auto axis = grid.levels.size(); axis-- > 0;) {
        const auto levels = grid.levels[axis];
        const auto section = stride * levels;
        if (levels > 1) {
            for (std::size_t start = 0; start < values.size(); start += section) {
                for (std::size_t offset = start; offset < start + stride; ++offset) {
                    double prefix = values[offset];
                    for (std::size_t level = 1; level < levels; ++level) {
                        auto& current = values[offset + stride * level];
                        const auto next = prefix + current;
                        current = (prefix - level * current) / std::sqrt(static_cast<double>(level) * (level + 1));
                        prefix = next;
                    }
                    values[offset] = prefix / std::sqrt(static_cast<double>(levels));
                }
            }
        }
        stride = section;
    }
}

Observations marginal_contrasts(const FactorGrid& grid, unsigned effect) {
    auto contrast_levels = grid.levels;
    for (std::size_t axis = 0; axis < contrast_levels.size(); ++axis) {
        contrast_levels[axis] = (effect & (1u << axis)) ? grid.levels[axis] - 1 : 1;
    }
    const FactorGrid contrasts{contrast_levels};
    Observations weights(contrasts.count(), std::vector<double>(grid.count()));
    for (std::size_t i = 0; i < weights.size(); ++i) {
        const auto levels = contrasts.coordinates(i);
        for (std::size_t cell = 0; cell < grid.count(); ++cell) {
            const auto coordinates = grid.coordinates(cell);
            auto weight = 1.;
            for (std::size_t axis = 0; axis < levels.size(); ++axis) {
                if (!(effect & (1u << axis))) weight /= grid.levels[axis];
                else if (coordinates[axis] == grid.levels[axis] - 1) weight = -weight;
                else if (coordinates[axis] != levels[axis]) weight = 0.;
            }
            weights[i][cell] = weight;
        }
    }
    return weights;
}

constexpr std::array factorial_names{L"", L"Linhas (A)", L"Grupos (B)", L"A × B",
                                      L"Grupos (C)", L"A × C", L"B × C", L"A × B × C"};
constexpr std::array factorial_order{1u, 2u, 4u, 3u, 5u, 6u, 7u};

using FactorialStrata = std::array<std::vector<std::size_t>, 8>;

FactorialStrata factorial_strata(const FactorGrid& grid) {
    FactorialStrata strata;
    for (std::size_t i = 0; i < grid.count(); ++i) {
        const auto levels = grid.coordinates(i);
        unsigned effect = 0;
        for (std::size_t axis = 0; axis < levels.size(); ++axis) if (levels[axis]) effect |= 1u << axis;
        strata[effect].push_back(i);
    }
    return strata;
}

std::array<double, 8> factorial_pair_epsilon(const RepeatedFactorial& design, const FactorialStrata& strata) {
    const auto conditions = design.within.count();
    Observations covariance(conditions, std::vector<double>(conditions));
    std::vector<std::vector<std::size_t>> counts(conditions, std::vector<std::size_t>(conditions));
    for (const auto& cohort : design.cohorts) {
        std::vector<double> means(conditions);
        for (std::size_t i = 0; i < conditions; ++i) {
            std::size_t n = 0;
            for (const auto& subject : cohort) if (std::isfinite(subject[i])) {
                means[i] = std::lerp(means[i], subject[i], 1. / ++n);
            }
        }
        for (const auto& subject : cohort) {
            for (std::size_t i = 0; i < conditions; ++i) if (std::isfinite(subject[i])) {
                for (std::size_t j = 0; j <= i; ++j) if (std::isfinite(subject[j])) {
                    covariance[i][j] += (subject[i] - means[i]) * (subject[j] - means[j]);
                    ++counts[i][j];
                }
            }
        }
    }
    std::array<double, 8> epsilons;
    for (std::size_t i = 0; i < strata.size(); ++i) epsilons[i] = strata[i].size() <= 1 ? 1. : nan;
    for (std::size_t i = 0; i < conditions; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            if (!counts[i][j]) return epsilons;
            covariance[i][j] /= counts[i][j];
            covariance[j][i] = covariance[i][j];
        }
    }
    for (auto& row : covariance) helmert_scores(design.within, row);
    for (std::size_t i = 0; i < conditions; ++i) {
        for (std::size_t j = 0; j < i; ++j) std::swap(covariance[i][j], covariance[j][i]);
    }
    for (auto& row : covariance) helmert_scores(design.within, row);
    for (std::size_t effect = 1; effect < strata.size(); ++effect) if (strata[effect].size() > 1) {
        const auto rank = strata[effect].size();
        double trace = 0., norm = 0.;
        for (auto i : strata[effect]) {
            trace += covariance[i][i];
            for (auto j : strata[effect]) norm = std::hypot(norm, covariance[i][j]);
        }
        if (norm) epsilons[effect] = std::clamp(std::pow(trace / norm, 2) / rank, 1. / rank, 1.);
    }
    return epsilons;
}

AnalysisResult mixed_factorial(const RepeatedFactorial& design, unsigned mask, bool correct) {
    const auto conditions = design.within.count(), cells = design.cohorts.size() * conditions;
    const auto strata = factorial_strata(design.within);
    std::vector<std::size_t> random_terms;
    for (unsigned subset = 0; subset < mask; ++subset) {
        if ((subset & mask) == subset) random_terms.push_back(subset);
    }
    std::vector<FactorLevels> coordinates;
    for (std::size_t i = 0; i < conditions; ++i) coordinates.push_back(design.within.coordinates(i));
    std::vector<std::vector<unsigned>> shared(conditions, std::vector<unsigned>(conditions));
    for (std::size_t i = 0; i < conditions; ++i) for (std::size_t j = 0; j < conditions; ++j) {
        for (std::size_t axis = 0; axis < coordinates[i].size(); ++axis) {
            if (coordinates[i][axis] == coordinates[j][axis]) shared[i][j] |= mask & (1u << axis);
        }
    }
    ObservationPatterns patterns;
    std::vector<bool> covered(cells);
    unsigned observed_pairs = 0;
    std::size_t observations = 0, subjects = 0;
    double origin = nan;
    for (std::size_t group = 0; group < design.cohorts.size(); ++group) {
        for (const auto& subject : design.cohorts[group]) {
            std::vector<std::size_t> indices;
            std::vector<double> values;
            for (std::size_t i = 0; i < conditions; ++i) if (std::isfinite(subject[i])) {
                if (!std::isfinite(origin)) origin = subject[i];
                covered[group * conditions + i] = true;
                for (auto j : indices) observed_pairs |= 1u << shared[i][j % conditions];
                indices.push_back(group * conditions + i);
                values.push_back(subject[i] - origin);
            }
            observations += indices.size();
            ++subjects;
            patterns[std::move(indices)].push_back(std::move(values));
        }
    }
    require(observations > cells && std::all_of(covered.begin(), covered.end(), [](bool value) { return value; }),
            "Todas as combinações precisam de observações e o modelo precisa de graus de liberdade residuais.");
    for (auto term : random_terms) {
        require(observed_pairs & (1u << term), "As medidas disponíveis não identificam todas as variâncias de pareamento.");
    }
    const auto residual_count = observations - cells;
    const auto profile = [&](const std::array<double, 8>& log_ratios) {
        std::array<double, 8> covariance_by_match{};
        for (std::size_t match = 0; match < covariance_by_match.size(); ++match) {
            for (auto term : random_terms) if ((match & term) == term) {
                covariance_by_match[match] += std::expm1(log_ratios[term]);
            }
        }
        return covariance_profile(patterns, cells, residual_count, [&](std::size_t a, std::size_t b) {
            return covariance_by_match[shared[a % conditions][b % conditions]];
        });
    };
    const auto objective = [&](const auto& log_ratios) { return profile(log_ratios).criterion; };
    const auto null = objective(std::array<double, 8>{});
    require(std::isfinite(null), "O modelo misto exige variabilidade residual positiva.");
    CovariancePoint<8> best{{}, null};
    const auto compare = [&](const CovariancePoint<8>& point) {
        if (point.criterion + 1e-9 < best.criterion) best = point;
    };
    if (random_terms.size() <= 3) {
        for (unsigned subset = 1; subset < (1u << random_terms.size()); ++subset) {
            std::vector<std::size_t> active;
            for (std::size_t i = 0; i < random_terms.size(); ++i) {
                if (subset & (1u << i)) active.push_back(random_terms[i]);
            }
            compare(search_covariance<8>(objective, active));
        }
    } else {
        for (double start : {.05, .6, 2.}) compare(search_covariance<8>(objective, random_terms, start));
        best = refine_covariance(objective, best, random_terms);
    }
    require(*std::max_element(best.log_ratios.begin(), best.log_ratios.end()) < maximum_log_ratio - 1e-6,
            "Não foi possível estimar uma variância residual positiva com precisão.");
    const auto fit = profile(best.log_ratios);
    const auto active_count = std::count_if(best.log_ratios.begin(), best.log_ratios.end(),
                                           [](double value) { return value > 1e-7; });
    const auto subject_df = subjects - design.cohorts.size();
    const auto allocated = subject_df * (conditions - strata[mask].size());
    const auto residual_df = residual_count > allocated ? residual_count - allocated : 0;
    const FactorGrid full{{design.between.levels[0] * design.within.levels[0],
                           design.between.levels[1] * design.within.levels[1],
                           design.between.levels[2] * design.within.levels[2]}};
    std::vector<std::size_t> fixed_cells;
    for (std::size_t i = 0; i < full.count(); ++i) {
        const auto levels = full.coordinates(i);
        fixed_cells.push_back(design.between.index(levels) * conditions + design.within.index(levels));
    }
    std::array<double, 8> epsilons;
    epsilons.fill(1.);
    if (correct && active_count) epsilons = factorial_pair_epsilon(design, strata);
    AnalysisResult result{{L"Fonte", L"Estimativa", L"EP", L"F", L"gl num.", L"gl den.", L"p"}, {},
        L"REML tipo III com " + ntext(observations) + L" medidas de " + ntext(subjects) +
        L" sujeitos. Graus de liberdade por estrato do desenho."};
    if (correct) result.headings.push_back(L"ε");
    if (!active_count) result.note += L" Variâncias de pareamento iguais a zero. Usado o erro residual do modelo independente.";
    else if (correct) result.note += L" Geisser–Greenhouse calculado com os pares observados.";
    for (auto effect : factorial_order) {
        auto weights = marginal_contrasts(full, effect);
        const auto rank = weights.size();
        const auto within = effect & mask;
        Observations covariance(rank, std::vector<double>(rank));
        std::vector<double> estimates(rank);
        for (std::size_t i = 0; i < rank; ++i) {
            std::vector<double> reordered(cells);
            for (std::size_t j = 0; j < cells; ++j) {
                const auto cell = fixed_cells[j];
                reordered[cell] = weights[i][j];
                estimates[i] += weights[i][j] * fit.means[cell];
            }
            forward_substitute(fit.information, reordered);
            weights[i] = std::move(reordered);
            for (std::size_t j = 0; j <= i; ++j) {
                covariance[i][j] = std::inner_product(weights[i].begin(), weights[i].end(), weights[j].begin(), 0.);
            }
        }
        cholesky(covariance);
        forward_substitute(covariance, estimates);
        const auto f = std::inner_product(estimates.begin(), estimates.end(), estimates.begin(), 0.) /
                       (rank * fit.residual_variance);
        const auto den = !active_count ? residual_count : within == mask ? residual_df : subject_df * strata[within].size();
        const auto epsilon = !active_count || (mask == 1 && effect != 1) ? 1. : epsilons[within];
        const auto df1 = rank * epsilon, df2 = den * epsilon;
        const auto p = den && std::isfinite(df2) ? beta(df2 / 2., df1 / 2., den / (den + rank * f)) : nan;
        result.rows.push_back({factorial_names[effect], L"", L"", num(f), num(df1), num(df2), num(p)});
        if (correct) result.rows.back().push_back(num(epsilon));
    }
    for (auto term : random_terms) {
        const auto name = term ? L"Variância sujeito × " + std::wstring(factorial_names[term]) : L"Variância entre sujeitos";
        result.rows.push_back({name, num(std::expm1(best.log_ratios[term]) * fit.residual_variance)});
    }
    result.rows.push_back({L"Variância residual", num(fit.residual_variance)});
    for (auto cell : fixed_cells) {
        std::vector<double> unit(cells);
        unit[cell] = 1.;
        forward_substitute(fit.information, unit);
        const auto variance = fit.residual_variance * std::inner_product(unit.begin(), unit.end(), unit.begin(), 0.);
        result.rows.push_back({design.cell_names[cell], num(fit.means[cell] + origin), num(std::sqrt(variance))});
    }
    const auto matching = null - fit.criterion;
    result.rows.push_back({L"Teste de pareamento (χ²)", active_count ? num(matching) : L"", L"", L"",
                           ntext(active_count), L"", active_count ? num(gamma_tail(active_count / 2., matching / 2.)) : L""});
    return result;
}

AnalysisResult repeated_factorial(RepeatedFactorial design, unsigned mask, bool correct) {
    const bool row_correction = correct && mask == 1;
    std::vector<std::size_t> counts;
    std::size_t complete = 0, omitted = 0;
    for (auto& cohort : design.cohorts) {
        omitted += std::erase_if(cohort, [](const auto& subject) {
            return std::any_of(subject.begin(), subject.end(), [](double value) { return !std::isfinite(value); });
        });
        require(!cohort.empty(), "Cada grupo independente precisa de pelo menos um sujeito com medidas completas.");
        counts.push_back(cohort.size());
        complete += cohort.size();
    }
    require(complete > counts.size(), "São necessários graus de liberdade para o erro entre sujeitos.");
    const auto origin = design.cohorts.front().front().front();
    const auto conditions = design.within.count();
    Observations averages(counts.size(), std::vector<double>(conditions)), residuals;
    for (std::size_t group = 0; group < counts.size(); ++group) {
        for (auto& subject : design.cohorts[group]) {
            for (auto& value : subject) value -= origin;
            helmert_scores(design.within, subject);
            for (std::size_t i = 0; i < conditions; ++i) averages[group][i] += subject[i] / counts[group];
        }
        for (auto& subject : design.cohorts[group]) {
            for (std::size_t i = 0; i < conditions; ++i) subject[i] -= averages[group][i];
            residuals.push_back(std::move(subject));
        }
    }
    const auto indices = factorial_strata(design.within);
    std::array<double, 8> errors{}, epsilons{};
    for (std::size_t effect = 0; effect < indices.size(); ++effect) {
        epsilons[effect] = 1.;
        for (const auto& subject : residuals) for (auto i : indices[effect]) errors[effect] += subject[i] * subject[i];
        if (correct && indices[effect].size() > 1) {
            Observations projected;
            for (const auto& subject : residuals) {
                auto& row = projected.emplace_back();
                for (auto i : indices[effect]) row.push_back(subject[i]);
            }
            epsilons[effect] = residual_epsilon(projected, indices[effect].size(), errors[effect]);
        }
    }
    std::wstring note = ntext(complete) + L" sujeitos completos em " + ntext(counts.size()) + L" grupos independentes.";
    if (omitted) note += L" Sujeitos parciais omitidos = " + ntext(omitted) + L".";
    if (row_correction) {
        note += L" Geisser–Greenhouse no efeito das linhas conforme o Prism 8.0.2.";
    } else {
        note += correct ? L" Geisser–Greenhouse por estrato de medidas repetidas." : L" Esfericidade assumida.";
    }
    auto result = anova_table(std::move(note));
    result.headings.insert(result.headings.end(), {L"gl F num.", L"gl F den.", L"ε"});
    for (auto effect : factorial_order) {
        const auto within = effect & mask, between = effect & (7 ^ mask);
        const auto weights = marginal_contrasts(design.between, between);
        const auto rank = indices[within].size(), count = weights.size();
        Observations covariance(count, std::vector<double>(count));
        for (std::size_t i = 0; i < count; ++i) for (std::size_t j = 0; j <= i; ++j) {
            for (std::size_t group = 0; group < counts.size(); ++group) {
                covariance[i][j] += weights[i][group] * weights[j][group] / counts[group];
            }
        }
        cholesky(covariance);
        double squares = 0.;
        for (auto coordinate : indices[within]) {
            std::vector<double> estimates(count);
            for (std::size_t i = 0; i < count; ++i) for (std::size_t group = 0; group < counts.size(); ++group) {
                estimates[i] += weights[i][group] * averages[group][coordinate];
            }
            forward_substitute(covariance, estimates);
            squares += std::inner_product(estimates.begin(), estimates.end(), estimates.begin(), 0.);
        }
        const auto num_df = rank * count, den_df = (complete - counts.size()) * rank;
        const auto epsilon = row_correction && effect != mask ? 1. : epsilons[within];
        anova_term(result, factorial_names[effect], squares, num_df, errors[within], den_df, epsilon);
        auto& row = result.rows.back();
        row[2] = ntext(num_df);
        row.insert(row.end(), {num(epsilon * num_df), num(epsilon * den_df), correct ? num(epsilon) : L""});
    }
    for (std::size_t i = 0; i < indices.size(); ++i) if (!indices[i].empty()) {
        anova_error(result, i ? L"Sujeito × " + std::wstring(factorial_names[i]) : L"Sujeito dentro dos grupos",
                    errors[i], (complete - counts.size()) * indices[i].size());
    }
    return result;
}

AnalysisResult rowwise(const Table& table, const std::vector<std::size_t>& cols) {
    const auto groups = series_groups(table, cols);
    require(groups.size() == 2, "Selecione exatamente dois grupos de subcolunas para comparar em cada linha.");
    AnalysisResult result{{L"Linha", L"n₁", L"n₂", L"Diferença", L"t", L"gl", L"p", L"p de Holm"},
        {}, L"Testes t independentes de Welch, um por linha, com correção de Holm para os testes válidos. "
            + groups[0].first + L" − " + groups[1].first + L"."};
    std::vector<double> probabilities;
    for (std::size_t r = 0; r < table.rows.size(); ++r) {
        std::array<SampleSummary, 2> summaries;
        for (std::size_t group = 0; group < groups.size(); ++group) {
            std::vector<double> values;
            for (auto col : groups[group].second) values.push_back(analysis_cell(table, r, col));
            summaries[group] = summarize(values);
        }
        const auto [a, b] = summaries;
        if (!a.n && !b.n) continue;
        if (a.n < 2 || b.n < 2) {
            result.rows.push_back({table.row_label(r), ntext(a.n), ntext(b.n), L"—", L"—", L"—", L"—"});
            probabilities.push_back(nan);
        } else {
            const auto test = two_sample(a, b, false);
            result.rows.push_back({table.row_label(r), ntext(a.n), ntext(b.n), num(test.delta),
                                   num(test.t), num(test.df), num(test.p)});
            probabilities.push_back(test.p);
        }
    }
    require(std::any_of(probabilities.begin(), probabilities.end(), [](auto p) { return std::isfinite(p); }),
            "Nenhuma linha contém dados suficientes para comparar os dois grupos.");
    const auto adjusted = holm_adjust(probabilities);
    for (std::size_t i = 0; i < result.rows.size(); ++i) result.rows[i].push_back(num(adjusted[i]));
    return result;
}

AnalysisResult repeated(const Table& table, const std::vector<std::size_t>& cols, Method method,
                         const std::optional<ComparisonOptions>& comparisons = std::nullopt) {
    require(cols.size() >= 2, "Selecione pelo menos duas medidas.");
    const bool correct = method == Method::repeated_gg || method == Method::repeated_rows_gg ||
                         method == Method::repeated_columns_gg;
    const bool mixed = method == Method::mixed_one_way || method == Method::mixed_rows || method == Method::mixed_columns;
    const auto usable = [mixed](const auto& subject) {
        const auto available = std::count_if(subject.begin(), subject.end(), [](auto value) { return std::isfinite(value); });
        return mixed ? available > 0 : static_cast<std::size_t>(available) == subject.size();
    };
    if (method == Method::repeated_anova || method == Method::repeated_gg || method == Method::mixed_one_way) {
        Observations subjects;
        for (std::size_t r = 0; r < table.rows.size(); ++r) {
            std::vector<double> subject;
            for (auto col : cols) subject.push_back(analysis_cell(table, r, col));
            if (usable(subject)) subjects.push_back(std::move(subject));
        }
        if (mixed) {
            std::vector<std::wstring> names;
            for (auto col : cols) names.push_back(table.columns[col].name);
            auto result = mixed_model({subjects}, {L"Sujeitos"}, names);
            if (comparisons) result.comparisons = repeated_one_way_comparisons(table, cols, subjects, *comparisons);
            return result;
        }
        require(subjects.size() >= 2, "São necessários pelo menos dois sujeitos completos.");
        auto result = repeated_model({subjects}, correct);
        if (comparisons) {
            const auto ms_error = *number(result.rows.back()[3]);
            const auto df_error = *number(result.rows.back()[2]);
            result.comparisons = repeated_one_way_comparisons(
                table, cols, subjects, *comparisons, correct ? 0. : ms_error, correct ? 0. : df_error);
        }
        return result;
    }
    const auto groups = series_groups(table, cols);
    require(groups.size() >= 2, "Selecione pelo menos dois grupos de subcolunas.");
    std::vector<std::size_t> rows;
    for (std::size_t r = 0; r < table.rows.size(); ++r) {
        if (std::any_of(cols.begin(), cols.end(), [&](auto c) { return std::isfinite(analysis_cell(table, r, c)); })) {
            rows.push_back(r);
        }
    }
    require(rows.size() >= 2, "São necessárias pelo menos duas linhas com dados.");
    std::vector<Observations> subject_groups;
    std::vector<std::wstring> group_names, condition_names;
    if (method == Method::repeated_rows || method == Method::repeated_rows_gg || method == Method::mixed_rows) {
        const auto subject_count = groups.front().second.size();
        require(std::all_of(groups.begin(), groups.end(), [&](const auto& g) { return g.second.size() == subject_count; }),
                "Use o mesmo número de subcolunas por condição e mantenha os sujeitos na mesma ordem.");
        for (const auto& group : groups) condition_names.push_back(group.first);
        for (auto r : rows) {
            group_names.push_back(table.row_label(r));
            auto& subjects = subject_groups.emplace_back();
            for (std::size_t i = 0; i < subject_count; ++i) {
                std::vector<double> subject;
                for (const auto& group : groups) subject.push_back(analysis_cell(table, r, group.second[i]));
                if (usable(subject)) subjects.push_back(std::move(subject));
            }
        }
    } else {
        for (auto r : rows) condition_names.push_back(table.row_label(r));
        for (const auto& [name, indices] : groups) {
            group_names.push_back(name);
            auto& subjects = subject_groups.emplace_back();
            for (auto c : indices) {
                std::vector<double> subject;
                for (auto r : rows) subject.push_back(analysis_cell(table, r, c));
                if (usable(subject)) subjects.push_back(std::move(subject));
            }
        }
    }
    if (mixed) return mixed_model(subject_groups, group_names, condition_names);
    require(std::all_of(subject_groups.begin(), subject_groups.end(), [](const auto& g) { return g.size() >= 2; }),
            "São necessários dois ou mais sujeitos completos em cada grupo.");
    return repeated_model(std::move(subject_groups), correct);
}

AnalysisResult unequal_anova(const Table& table, const std::vector<std::size_t>& cols,
                             const std::optional<ComparisonOptions>& comparisons) {
    require(cols.size() >= 2, "Selecione pelo menos duas amostras independentes.");
    std::vector<SampleSummary> samples;
    std::vector<double> weights;
    double sum = 0, weighted_mean = 0;
    for (auto col : cols) {
        const auto s = summarize(numeric_column(table, col));
        require(s.n >= 2 && s.sd > 0, "Cada grupo precisa de ao menos dois valores e variância positiva.");
        const auto w = (s.n / s.sd) / s.sd;
        require(std::isfinite(w), "As variâncias são pequenas demais para calcular os pesos.");
        samples.push_back(s);
        weights.push_back(w);
        sum += w;
        weighted_mean += w * s.mean;
    }
    weighted_mean /= sum;
    double dispersion = 0, correction = 0;
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const auto delta = samples[i].mean - weighted_mean;
        const auto relative = 1 - weights[i] / sum;
        dispersion += weights[i] * delta * delta;
        correction += relative * relative / (samples[i].n - 1);
    }
    const auto k = static_cast<double>(samples.size());
    const auto df1 = k - 1, df2 = (k * k - 1) / (3 * correction);
    const auto f = (dispersion / df1) / (1 + 2 * (k - 2) * correction / (k * k - 1));
    const auto p = beta(df2 / 2, df1 / 2, df2 / (df2 + df1 * f));
    std::size_t count = 0;
    double grand = 0.;
    for (const auto& sample : samples) {
        count += sample.n;
        grand = std::lerp(grand, sample.mean, static_cast<double>(sample.n) / count);
    }
    double between = 0., variance_sum = 0., squared_variance_sum = 0.;
    for (const auto& sample : samples) {
        const auto difference = sample.mean - grand;
        const auto variance = (1. - static_cast<double>(sample.n) / count) * sample.sd * sample.sd;
        between += sample.n * difference * difference;
        variance_sum += variance;
        squared_variance_sum += variance * variance / (sample.n - 1);
    }
    const auto bf = between / variance_sum, bf_df = variance_sum * variance_sum / squared_variance_sum;
    const auto bf_p = beta(bf_df / 2., df1 / 2., bf_df / (bf_df + df1 * bf));
    AnalysisResult result{{L"Grupos", L"F", L"gl numerador", L"gl denominador", L"p", L"Método"},
                          {{ntext(cols.size()), num(f), num(df1), num(df2), num(p), L"Welch"},
                           {ntext(cols.size()), num(bf), num(df1), num(bf_df), num(bf_p), L"Brown–Forsythe"}},
                          L"ANOVA de uma via para amostras independentes, com variâncias distintas."};
    if (comparisons) result.comparisons = one_way_comparisons(table, cols, samples, *comparisons);
    return result;
}

struct QrFit {
    std::vector<double> coefficients;
    Observations upper;
    double error;

    double variance_factor(std::vector<double> contrast) const {
        double norm = 0.;
        for (std::size_t j = 0; j < contrast.size(); ++j) {
            // Solve Rᵀ z = contrast, so zᵀz is the variance multiplier for this coefficient.
            for (std::size_t l = 0; l < j; ++l) contrast[j] -= upper[j][l] * contrast[l];
            contrast[j] /= upper[j][j];
            norm += contrast[j] * contrast[j];
        }
        return norm;
    }
};

QrFit least_squares(Observations predictors, std::vector<double> response, bool allow_interpolation = false) {
    const auto n = response.size(), k = predictors.size();
    require(n > k || (allow_interpolation && n == k), "Use mais casos completos que coeficientes.");
    for (std::size_t j = 0; j < k; ++j) {
        auto& pivot = predictors[j];
        auto norm = 0.;
        for (std::size_t r = j; r < n; ++r) norm = std::hypot(norm, pivot[r]);
        require(norm > 1e-12 * std::sqrt(static_cast<double>(n)), "Os preditores são colineares ou constantes.");
        const auto sign = std::copysign(norm, pivot[j]);
        pivot[j] += sign;
        const auto scale = 1 / (norm * std::abs(pivot[j]));
        const auto reflect = [&](auto& values) {
            const auto multiplier = scale * std::inner_product(pivot.begin() + j, pivot.end(), values.begin() + j, 0.);
            for (std::size_t r = j; r < n; ++r) values[r] -= multiplier * pivot[r];
        };
        for (std::size_t i = j + 1; i < k; ++i) reflect(predictors[i]);
        reflect(response);
        pivot[j] = -sign;
    }
    std::vector<double> coefficients(k);
    for (std::size_t j = k; j-- > 0;) {
        auto coefficient = response[j];
        for (std::size_t i = j + 1; i < k; ++i) coefficient -= predictors[i][j] * coefficients[i];
        coefficients[j] = coefficient / predictors[j][j];
    }
    const auto error = std::inner_product(response.begin() + k, response.end(), response.begin() + k, 0.);
    return {std::move(coefficients), std::move(predictors), error};
}

AnalysisResult multiple_regression(const Table& table, const std::vector<std::size_t>& cols) {
    require(cols.size() >= 2, "Selecione a resposta seguida dos preditores.");
    Observations data(cols.size());
    for (std::size_t r = 0; r < table.rows.size(); ++r) {
        std::vector<double> values;
        for (auto col : cols) values.push_back(analysis_cell(table, r, col));
        if (!std::all_of(values.begin(), values.end(), [](auto x) { return std::isfinite(x); })) continue;
        for (std::size_t i = 0; i < values.size(); ++i) data[i].push_back(values[i]);
    }
    const auto n = data[0].size(), k = data.size();
    require(n > k, "Use mais linhas numéricas completas do que coeficientes.");
    const auto response = summarize(data[0]);
    require(response.sd > 0, "A resposta precisa variar.");
    std::vector<SampleSummary> model_columns(1);
    for (std::size_t i = 1; i < k; ++i) {
        const auto summary = summarize(data[i]);
        require(summary.sd > 0, "Os preditores precisam variar.");
        model_columns.push_back(summary);
        for (auto& value : data[i]) value = (value - summary.mean) / summary.sd;
    }
    auto y = std::move(data[0]);
    data[0].assign(n, 1.);
    for (auto& value : y) value -= response.mean;
    const auto fit = least_squares(std::move(data), std::move(y));
    const auto df = n - k;
    const auto variance = fit.error / df;
    const auto total = (n - 1) * response.sd * response.sd;
    const auto r2 = 1 - fit.error / total;
    const auto adjusted = 1 - (1 - r2) * (n - 1) / df;
    const auto critical = t_975(df);
    AnalysisResult result{{L"Termo", L"Coeficiente", L"EP", L"t", L"p", L"IC95% inf.", L"IC95% sup."}};
    for (std::size_t i = 0; i < k; ++i) {
        std::vector<double> contrast(k);
        if (i == 0) {
            contrast[0] = 1;
            for (std::size_t j = 1; j < k; ++j) contrast[j] = -model_columns[j].mean / model_columns[j].sd;
        } else contrast[i] = 1 / model_columns[i].sd;
        const auto estimate = (i ? 0. : response.mean) +
                              std::inner_product(contrast.begin(), contrast.end(), fit.coefficients.begin(), 0.);
        const auto se = std::sqrt(variance * fit.variance_factor(std::move(contrast))), t = quotient(estimate, se);
        result.rows.push_back({i ? table.columns[cols[i]].name : L"Intercepto", num(estimate), num(se), num(t),
                               num(p_student(t, df)), num(estimate - critical * se), num(estimate + critical * se)});
    }
    result.note = L"Resposta: " + table.columns[cols.front()].name + L" · n = " + ntext(n) +
                  L" · R² = " + num(r2) + L" · R² ajustado = " + num(adjusted) + L" · Somente casos completos.";
    return result;
}

struct CurveObservation {
    double x, y;
    double sd = nan;
};

struct CurveSample {
    std::wstring name;
    std::vector<CurveObservation> data;
    std::vector<double> coordinates;
    std::vector<double> root_seeds;
};

struct Prediction {
    double value;
    std::array<double, max_builtin_fit_parameters> derivatives;
};

enum class ParameterScale { identity, positive, geometric_deviation, base_ten, fraction };

bool is_dose_response(Method method) {
    return method == Method::dose_response || method == Method::log_dose_response;
}

bool is_cumulative_gaussian(Method method) {
    return method == Method::cumulative_gaussian_fraction || method == Method::cumulative_gaussian_percent ||
           method == Method::cumulative_gaussian_count;
}

bool is_distribution_fit(Method method) {
    return method >= Method::gaussian && method <= Method::cumulative_gaussian_count;
}

bool is_double_peak(Method method) {
    return method == Method::two_gaussians || method == Method::two_lorentzians;
}

bool is_steep_dose_model(Method method) {
    return is_dose_response(method) || method == Method::dose_response_5p ||
           method == Method::bell_shaped_dose_response || method == Method::biphasic_dose_response;
}

std::vector<std::pair<std::size_t, std::wstring>> ec50_parameter_indices(Method method) {
    using M = Method;
    if (method == M::dose_response || method == M::log_dose_response ||
        method == M::log_dose_response_3p || method == M::dose_response_5p) {
        return {{2, L"EC50"}};
    }
    if (method == M::one_site_competition) return {{2, L"IC50"}};
    if (method == M::bell_shaped_dose_response || method == M::biphasic_dose_response) {
        return {{3, L"EC50_1"}, {4, L"EC50_2"}};
    }
    if (method == M::two_site_competition) return {{3, L"IC50Hi"}, {4, L"IC50Lo"}};
    return {};
}

ParameterScale parameter_scale(Method method, std::size_t index) {
    using M = Method;
    if (method == M::lognormal && index == 2) return ParameterScale::geometric_deviation;
    if ((method == M::biphasic_dose_response || method == M::two_site_competition) && index == 2) {
        return ParameterScale::fraction;
    }
    if ((is_dose_response(method) && index == 3) ||
        ((method == M::exponential_decay || method == M::exponential_association ||
          method == M::logistic_growth || method == M::gompertz_growth) && index == 2) ||
        ((method == M::exponential_growth || method == M::michaelis_menten ||
          method == M::one_site_binding || method == M::lognormal) && index == 1) ||
        (method == M::sine_wave && index <= 1) ||
        ((method == M::logistic_growth || method == M::gompertz_growth) && index == 0) ||
        (method == M::gompertz_growth && index == 1) ||
        (is_cumulative_gaussian(method) && index >= 1) ||
        (is_distribution_fit(method) && (index == 2 || (index == 5 && is_double_peak(method)))) ||
        ((method == M::two_phase_decay || method == M::two_phase_association) && (index == 2 || index == 4)) ||
        (method == M::plateau_then_decay && index == 2) ||
        (method == M::dose_response_5p && (index == 3 || index == 4)) ||
        ((method == M::bell_shaped_dose_response || method == M::biphasic_dose_response) && index == 5) ||
        (method == M::one_site_total_ns && index == 1) ||
        (method == M::two_site_specific && (index == 1 || index == 3)) ||
        ((method == M::one_site_hill || method == M::allosteric_sigmoidal || method == M::substrate_inhibition) && (index == 1 || index == 2)) ||
        method == M::competitive_inhibition ||
        method == M::beta_growth ||
        (method == M::damped_sine_wave && index <= 2) ||
        (method == M::exponential_plateau && (index == 0 || index == 2))) {
        return ParameterScale::positive;
    }
    return ParameterScale::identity;
}

double from_fit_scale(double x, ParameterScale scale) {
    if (scale == ParameterScale::geometric_deviation) return std::exp(std::exp(x));
    if (scale == ParameterScale::base_ten) return std::pow(10., x);
    if (scale == ParameterScale::fraction) return x >= 0. ? 1. / (1. + std::exp(-x)) : std::exp(x) / (1. + std::exp(x));
    return scale == ParameterScale::positive ? std::exp(x) : x;
}

double scale_derivative(double x, ParameterScale scale) {
    if (scale == ParameterScale::geometric_deviation) return std::exp(x) * from_fit_scale(x, scale);
    if (scale == ParameterScale::base_ten) return std::log(10.) * from_fit_scale(x, scale);
    if (scale == ParameterScale::fraction) {
        const auto f = from_fit_scale(x, scale);
        return f * (1. - f);
    }
    return scale == ParameterScale::positive ? std::exp(x) : 1.;
}

double to_fit_scale(double x, ParameterScale scale) {
    if (scale == ParameterScale::geometric_deviation) return std::log(std::log(x));
    if (scale == ParameterScale::fraction) return std::log(x / (1. - x));
    return scale == ParameterScale::positive ? std::log(x) : x;
}

Prediction peak_prediction(double coordinate, std::span<const double> p, bool lorentzian) {
    const auto inverse_width = std::exp(-p[2]);
    const auto z = (coordinate - p[1]) * inverse_width;
    const auto response = lorentzian ? 1. / (1. + z * z) : std::exp(-.5 * z * z);
    const auto value = p[0] * response;
    const auto gradient = response > 0. && std::isfinite(z) ?
        (lorentzian ? 2. * (z * response) * value : z * value) : 0.;
    const auto width_gradient = std::isfinite(z) ? gradient * z : 0.;
    return {value, {response, gradient * inverse_width, width_gradient}};
}

Prediction distribution_prediction(Method method, double x, const std::array<double, max_builtin_fit_parameters>& p) {
    if (is_cumulative_gaussian(method)) {
        const auto inverse_width = std::exp(-p[1]);
        const auto z = (x - p[0]) * inverse_width;
        const auto fraction = .5 * std::erfc(-z / std::numbers::sqrt2);
        const auto scale = method == Method::cumulative_gaussian_count ? std::exp(p[2]) :
                           method == Method::cumulative_gaussian_percent ? 100. : 1.;
        const auto density = scale * std::exp(-.5 * z * z) / std::sqrt(2. * std::numbers::pi);
        return {scale * fraction, {-inverse_width * density, std::isfinite(z) ? -z * density : 0.,
                                   scale * fraction}};
    }
    if (method == Method::lognormal) {
        if (x == 0.) return {};
        auto peak = peak_prediction(std::log(x), p, false);
        peak.value /= x;
        for (auto& partial : peak.derivatives) partial /= x;
        return peak;
    }
    const bool lorentzian = method == Method::lorentzian || method == Method::two_lorentzians;
    auto first = peak_prediction(x, p, lorentzian);
    if (is_double_peak(method)) {
        const auto second = peak_prediction(x, std::span(p).subspan(3), lorentzian);
        first.value += second.value;
        std::copy_n(second.derivatives.begin(), 3, first.derivatives.begin() + 3);
    }
    return first;
}

Prediction evaluate(Method method, double x, double anchor, const std::array<double, max_builtin_fit_parameters>& p) {
    if (is_distribution_fit(method)) return distribution_prediction(method, x, p);
    if (method == Method::exponential_decay) {
        const auto age = std::exp(p[2]) * (x - anchor);
        const auto decay = std::exp(-age);
        const auto slope = std::isfinite(age) ? -p[1] * decay * age : 0.;
        return {p[0] + p[1] * decay, {1, decay, slope, 0}};
    }
    if (method == Method::exponential_association) {
        const auto age = std::exp(p[2]) * (x - anchor);
        const auto decay = std::exp(-age);
        const auto factor = 1. - decay;
        const auto slope = std::isfinite(age) ? (p[1] - p[0]) * decay * age : 0.;
        return {p[0] + (p[1] - p[0]) * factor, {decay, factor, slope, 0}};
    }
    if (method == Method::exponential_growth) {
        const auto age = std::exp(p[1]) * (x - anchor);
        const auto factor = std::exp(age);
        const auto value = p[0] * factor;
        return {value, {factor, std::isfinite(age) ? value * age : 0., 0, 0}};
    }
    if (method == Method::logistic_growth) {
        const auto ym = std::exp(p[0]);
        const auto k = std::exp(p[2]);
        const auto age = k * (x - anchor);
        const auto decay = std::exp(-age);
        const auto den = (ym - p[1]) * decay + p[1];
        const auto value = den != 0. ? ym * p[1] / den : 0.;
        const auto dym = den != 0. ? ym * p[1] * p[1] * (1. - decay) / (den * den) : 0.;
        const auto dy0 = den != 0. ? ym * ym * decay / (den * den) : 0.;
        const auto dk = den != 0. && std::isfinite(age) ? ym * p[1] * (ym - p[1]) * age * decay / (den * den) : 0.;
        return {value, {dym, dy0, dk, 0}};
    }
    if (method == Method::gompertz_growth) {
        const auto ym = std::exp(p[0]);
        const auto y0 = std::exp(p[1]);
        const auto age = std::exp(p[2]) * (x - anchor);
        const auto decay = std::exp(-age);
        const auto ratio = std::log(y0 / ym);
        const auto value = ym * std::exp(ratio * decay);
        const auto dym = value * (1. - decay);
        const auto dy0 = value * decay;
        const auto dk = std::isfinite(age) ? -value * ratio * age * decay : 0.;
        return {value, {dym, dy0, dk, 0}};
    }
    if (method == Method::sine_wave) {
        const auto amp = std::exp(p[0]);
        const auto wavelength = std::exp(p[1]);
        const auto angle = 2. * std::numbers::pi * x / wavelength + p[2];
        const auto s = std::sin(angle), c = std::cos(angle);
        return {amp * s, {amp * s, -amp * c * (2. * std::numbers::pi * x / wavelength), amp * c, 0}};
    }
    if (method == Method::michaelis_menten || method == Method::one_site_binding) {
        const auto fraction = x > 0 ? 1 / (1 + std::exp(p[1] - std::log(x))) : 0.;
        return {p[0] * fraction, {fraction, -p[0] * fraction * (1 - fraction), 0, 0}};
    }
    if (method == Method::two_phase_decay) {
        const auto a1 = std::exp(p[2]) * (x - anchor), d1 = std::exp(-a1);
        const auto a2 = std::exp(p[4]) * (x - anchor), d2 = std::exp(-a2);
        return {p[0] + p[1] * d1 + p[3] * d2,
                {1., d1, std::isfinite(a1) ? -p[1] * d1 * a1 : 0., d2, std::isfinite(a2) ? -p[3] * d2 * a2 : 0., 0.}};
    }
    if (method == Method::two_phase_association) {
        const auto a1 = std::exp(p[2]) * (x - anchor), d1 = std::exp(-a1), f1 = 1. - d1;
        const auto a2 = std::exp(p[4]) * (x - anchor), d2 = std::exp(-a2), f2 = 1. - d2;
        return {p[0] + p[1] * f1 + p[3] * f2,
                {1., f1, std::isfinite(a1) ? p[1] * d1 * a1 : 0., f2, std::isfinite(a2) ? p[3] * d2 * a2 : 0., 0.}};
    }
    if (method == Method::plateau_then_decay) {
        if (x <= p[3]) return {p[0], {1., 0., 0., 0., 0., 0.}};
        const auto k = std::exp(p[2]);
        const auto a = k * (x - p[3]), d = std::exp(-a);
        return {p[1] + (p[0] - p[1]) * d,
                {d, 1. - d, std::isfinite(a) ? -(p[0] - p[1]) * d * a : 0., (p[0] - p[1]) * k * d, 0., 0.}};
    }
    if (method == Method::log_dose_response_3p) {
        const double steepness = std::numbers::ln10;
        const auto z = (p[2] - x) * steepness;
        const double exponent = std::exp(-std::abs(z)), den = 1. + exponent;
        const auto fraction = z >= 0. ? exponent / den : 1. / den;
        const auto grad = (p[0] - p[1]) * exponent / (den * den);
        return {std::lerp(p[0], p[1], fraction), {1. - fraction, fraction, grad * steepness, 0., 0., 0.}};
    }
    if (method == Method::dose_response_5p) {
        const double h = std::exp(p[3]), s = std::exp(p[4]);
        const double l2_over_s = std::numbers::ln2 / s;
        const double log_u = l2_over_s > 40. ? l2_over_s : std::log(std::expm1(l2_over_s));
        const double inv_u_plus_1 = l2_over_s > 40. ? 1. : 1. + 1. / std::expm1(l2_over_s);
        const double w = log_u + (p[2] - x) * h * std::numbers::ln10;
        const double log1p_exp_w = w > 0. ? w + std::log1p(std::exp(-w)) : std::log1p(std::exp(w));
        const double f = std::exp(-s * log1p_exp_w);
        const double q = w >= 0. ? 1. / (1. + std::exp(-w)) : std::exp(w) / (1. + std::exp(w));
        const double span = p[1] - p[0];
        const double df_dw = -s * f * q;
        return {p[0] + span * f,
                {1. - f, f, span * df_dw * h * std::numbers::ln10,
                 std::isfinite(w) ? span * df_dw * (p[2] - x) * h * std::numbers::ln10 : 0.,
                 std::isfinite(log1p_exp_w) ? span * f * (-s * log1p_exp_w + q * std::numbers::ln2 * inv_u_plus_1) : 0., 0.}};
    }
    if (method == Method::bell_shaped_dose_response) {
        const double steep = std::numbers::ln10 * std::exp(p[5]);
        const double z1 = (x - p[3]) * steep, z2 = (p[4] - x) * steep;
        const double e1 = std::exp(-std::abs(z1)), d1 = 1. + e1, f1 = z1 >= 0. ? e1 / d1 : 1. / d1;
        const double e2 = std::exp(-std::abs(z2)), d2 = 1. + e2, f2 = z2 >= 0. ? e2 / d2 : 1. / d2;
        const double g1 = -e1 / (d1 * d1), g2 = -e2 / (d2 * d2);
        const double span1 = p[0] - p[1], span2 = p[2] - p[1];
        const double dn = (std::isfinite(z1) ? span1 * g1 * z1 : 0.) + (std::isfinite(z2) ? span2 * g2 * z2 : 0.);
        return {p[1] + span1 * f1 + span2 * f2,
                {f1, 1. - f1 - f2, f2, -span1 * g1 * steep, span2 * g2 * steep, dn}};
    }
    if (method == Method::biphasic_dose_response) {
        const double frac = from_fit_scale(p[2], ParameterScale::fraction);
        const double steep = std::numbers::ln10 * std::exp(p[5]);
        const double z1 = (p[3] - x) * steep, z2 = (p[4] - x) * steep;
        const double e1 = std::exp(-std::abs(z1)), d1 = 1. + e1, f1 = z1 >= 0. ? e1 / d1 : 1. / d1;
        const double e2 = std::exp(-std::abs(z2)), d2 = 1. + e2, f2 = z2 >= 0. ? e2 / d2 : 1. / d2;
        const double g1 = -e1 / (d1 * d1), g2 = -e2 / (d2 * d2);
        const double f = std::lerp(f2, f1, frac), span = p[1] - p[0];
        const double dn = (std::isfinite(z1) ? frac * g1 * z1 : 0.) + (std::isfinite(z2) ? (1. - frac) * g2 * z2 : 0.);
        return {p[0] + span * f,
                {1. - f, f, span * (f1 - f2) * frac * (1. - frac),
                 span * frac * g1 * steep, span * (1. - frac) * g2 * steep, span * dn}};
    }
    if (method == Method::one_site_total_ns) {
        if (x < 0.) return {nan, {}};
        const auto frac = x > 0. ? 1. / (1. + std::exp(p[1] - std::log(x))) : 0.;
        return {p[0] * frac + p[2] * x + p[3], {frac, -p[0] * frac * (1. - frac), x, 1., 0., 0.}};
    }
    if (method == Method::two_site_specific) {
        if (x < 0.) return {nan, {}};
        const auto f1 = x > 0. ? 1. / (1. + std::exp(p[1] - std::log(x))) : 0.;
        const auto f2 = x > 0. ? 1. / (1. + std::exp(p[3] - std::log(x))) : 0.;
        return {p[0] * f1 + p[2] * f2,
                {f1, -p[0] * f1 * (1. - f1), f2, -p[2] * f2 * (1. - f2), 0., 0.}};
    }
    if (method == Method::one_site_hill || method == Method::allosteric_sigmoidal) {
        if (x < 0.) return {nan, {}};
        if (x == 0.) return {0., {}};
        const double h = std::exp(p[2]), z = h * (std::log(x) - p[1]);
        const double frac = z >= 0. ? 1. / (1. + std::exp(-z)) : std::exp(z) / (1. + std::exp(z));
        const double g = frac * (1. - frac);
        return {p[0] * frac, {frac, -p[0] * g * h, std::isfinite(z) ? p[0] * g * z : 0., 0., 0., 0.}};
    }
    if (method == Method::one_site_competition) {
        const double z = (x - p[2]) * std::numbers::ln10;
        const double e = std::exp(-std::abs(z)), d = 1. + e, f = z >= 0. ? e / d : 1. / d;
        const double span = p[1] - p[0];
        return {p[0] + span * f, {1. - f, f, span * (e / (d * d)) * std::numbers::ln10, 0., 0., 0.}};
    }
    if (method == Method::two_site_competition) {
        const double frac = from_fit_scale(p[2], ParameterScale::fraction);
        const double z1 = (x - p[3]) * std::numbers::ln10, z2 = (x - p[4]) * std::numbers::ln10;
        const double e1 = std::exp(-std::abs(z1)), d1 = 1. + e1, f1 = z1 >= 0. ? e1 / d1 : 1. / d1;
        const double e2 = std::exp(-std::abs(z2)), d2 = 1. + e2, f2 = z2 >= 0. ? e2 / d2 : 1. / d2;
        const double f = std::lerp(f2, f1, frac), span = p[1] - p[0];
        return {p[0] + span * f,
                {1. - f, f, span * (f1 - f2) * frac * (1. - frac),
                 span * frac * (e1 / (d1 * d1)) * std::numbers::ln10,
                 span * (1. - frac) * (e2 / (d2 * d2)) * std::numbers::ln10, 0.}};
    }
    if (method == Method::substrate_inhibition) {
        if (x < 0.) return {nan, {}};
        const double km = std::exp(p[1]), ki = std::exp(p[2]);
        const double den = km + x * (1. + x / ki);
        const double value = den > 0. ? p[0] * x / den : 0.;
        return {value, {den > 0. ? x / den : 0., den > 0. ? -value * km / den : 0.,
                        den > 0. ? value * (x * x / ki) / den : 0., 0., 0., 0.}};
    }
    if (method == Method::competitive_inhibition) {
        if (x < 0.) return {nan, {}};
        const double vmax = std::exp(p[0]), km = std::exp(p[1]), ki = std::exp(p[2]), inh = std::exp(p[3]);
        const double app_km = km * (1. + inh / ki), den = app_km + x;
        const double value = den > 0. ? vmax * x / den : 0.;
        const double term = den > 0. ? value * (km * inh / ki) / den : 0.;
        return {value, {value, den > 0. ? -value * app_km / den : 0., term, -term, 0., 0.}};
    }
    if (method == Method::line_through_origin) return {p[0] * x, {x, 0., 0., 0., 0., 0.}};
    if (method == Method::segmental_linear) {
        if (x <= p[2]) return {p[0] + p[1] * x, {1., x, 0., 0., 0., 0.}};
        return {p[0] + p[1] * p[2] + p[3] * (x - p[2]), {1., p[2], p[1] - p[3], x - p[2], 0., 0.}};
    }
    if (method == Method::semilog_line) {
        if (!(x > 0.)) return {nan, {}};
        const double lx = std::log10(x);
        return {p[0] + p[1] * lx, {1., lx, 0., 0., 0., 0.}};
    }
    if (method == Method::beta_growth) {
        const double ym = std::exp(p[0]), te = std::exp(p[1]), tm = std::exp(p[2]);
        if (!(te > tm && tm > 0. && x >= 0. && x <= te)) return {nan, {}};
        if (x == 0.) return {0., {0., 0., 0., 0., 0., 0.}};
        if (x == te) return {ym, {ym, 0., 0., 0., 0., 0.}};
        const double d = te - tm, a = 1. + (te - x) / d, r = x / te, lr = std::log(r);
        const double value = ym * a * std::exp((te / d) * lr);
        const double dy_dte = value * ((x - tm) / (a * d * d) - (tm / (d * d)) * lr - 1. / d) * te;
        const double dy_dtm = value * ((te - x) / (a * d * d) + (te / (d * d)) * lr) * tm;
        return {value, {value, dy_dte, dy_dtm, 0., 0., 0.}};
    }
    if (method == Method::damped_sine_wave) {
        const double amp = std::exp(p[0]), k = std::exp(p[1]), wl = std::exp(p[2]);
        const double decay = std::exp(-k * x), ang = 2. * std::numbers::pi * x / wl + p[3];
        const double s = std::sin(ang), c = std::cos(ang), value = amp * decay * s;
        return {value, {value, std::isfinite(k * x) ? -value * k * x : 0.,
                        -amp * decay * c * (2. * std::numbers::pi * x / wl), amp * decay * c, 0., 0.}};
    }
    if (method == Method::exponential_plateau) {
        const double ym = std::exp(p[0]), k = std::exp(p[2]), age = k * (x - anchor), decay = std::exp(-age);
        return {ym * (1. - decay) + p[1] * decay,
                {ym * (1. - decay), decay, std::isfinite(age) ? (ym - p[1]) * decay * age : 0., 0., 0., 0.}};
    }
    if (method == Method::linear_quadratic_survival) {
        const double arg = -(p[1] * x + p[2] * x * x);
        if (arg > 700. || !std::isfinite(arg)) return {nan, {}};
        const double e = std::exp(arg), value = p[0] * e;
        return {value, {e, -value * x, -value * x * x, 0., 0., 0.}};
    }
    if (method == Method::dose_response && x == 0) return {p[0], {1, 0, 0, 0}};
    const double scaled = method == Method::dose_response ? std::log10(x) : x;
    const double steepness = std::log(10.) * std::exp(p[3]);
    const auto z = (p[2] - scaled) * steepness;
    const double exponent = std::exp(-std::abs(z));
    const double den = 1 + exponent;
    const auto fraction = z >= 0 ? exponent / den : 1 / den;
    const auto logistic_gradient = (p[0] - p[1]) * exponent / (den * den);
    return {std::lerp(p[0], p[1], fraction),
            {1 - fraction, fraction, logistic_gradient * steepness, std::isfinite(z) ? logistic_gradient * z : 0.}};
}

std::vector<CurveObservation> mean_profile(const CurveSample& sample, bool lognormal) {
    std::vector<CurveObservation> profile;
    std::size_t replicates = 0;
    for (const auto& point : sample.data) {
        if (lognormal && point.x == 0.) continue;
        const auto coordinate = lognormal ? std::log(point.x) : point.x;
        const auto response = lognormal ? point.x * point.y : point.y;
        require(std::isfinite(coordinate) && std::isfinite(response), "O ajuste lognormal exige X positivo e Y × X finito.");
        if (!profile.empty() && profile.back().x == coordinate) {
            profile.back().y = std::lerp(profile.back().y, response, 1. / ++replicates);
        } else {
            profile.push_back({coordinate, response});
            replicates = 1;
        }
    }
    return profile;
}

std::size_t largest_peak(std::span<const CurveObservation> points) {
    const auto peak = std::max_element(points.begin(), points.end(), [](const auto& left, const auto& right) {
        return std::abs(left.y) < std::abs(right.y);
    });
    return static_cast<std::size_t>(peak - points.begin());
}

std::array<double, 3> peak_initial(std::span<const CurveObservation> points, double fallback, bool lorentzian) {
    const auto at = largest_peak(points);
    const auto center = points[at].x;
    const auto amplitude = points[at].y;
    const auto half_height = amplitude / 2.;
    double half_width = 0.;
    std::size_t crossings = 0;
    const auto add_crossing = [&](std::size_t below, std::size_t above) {
        const auto& a = points[above];
        const auto& b = points[below];
        half_width += std::abs(std::lerp(a.x, b.x, (half_height - a.y) / (b.y - a.y)) - center);
        ++crossings;
    };
    if (amplitude != 0.) {
        for (auto i = at; i > 0; --i) {
            if (points[i - 1].y / amplitude <= .5) {
                add_crossing(i - 1, i);
                break;
            }
        }
        for (auto i = at + 1; i < points.size(); ++i) {
            if (points[i].y / amplitude <= .5) {
                add_crossing(i, i - 1);
                break;
            }
        }
    }
    const auto width = std::max(1e-12, crossings ? (half_width / crossings) / (lorentzian ? 1. : std::sqrt(2. * std::log(2.))) : fallback);
    return {amplitude, center, std::log(width)};
}

std::vector<double> initial_distribution(Method method, const CurveSample& sample) {
    const auto profile = mean_profile(sample, method == Method::lognormal);
    require(profile.size() > 1, "São necessários valores X distintos por série.");
    const auto lo = profile.front().x, hi = profile.back().x;
    const auto span = hi - lo;
    if (is_cumulative_gaussian(method)) {
        const auto maximum = std::max_element(profile.begin(), profile.end(), [](auto a, auto b) { return a.y < b.y; })->y;
        const auto total = method == Method::cumulative_gaussian_count ? std::max(1., maximum) :
                           method == Method::cumulative_gaussian_percent ? 100. : 1.;
        const auto crossing = std::find_if(profile.begin(), profile.end(), [&](auto p) { return p.y >= .5 * total; });
        const auto width = std::log(span / 4.);
        const auto center = crossing == profile.begin() || crossing == profile.end() ? std::midpoint(lo, hi) :
            std::lerp((crossing - 1)->x, crossing->x, (.5 * total - (crossing - 1)->y) / (crossing->y - (crossing - 1)->y));
        if (method == Method::cumulative_gaussian_count) return {center, width, std::log(total)};
        return {center, width};
    }
    const bool lorentzian = method == Method::lorentzian || method == Method::two_lorentzians;
    if (!is_double_peak(method)) {
        const auto initial = peak_initial(profile, span / 6., lorentzian);
        return {initial.begin(), initial.end()};
    }
    auto split = profile.size() / 2;
    const auto primary = largest_peak(profile);
    std::optional<std::size_t> secondary;
    for (std::size_t i = 1; i + 1 < profile.size(); ++i) {
        const auto height = std::abs(profile[i].y);
        if (i == primary || std::abs(profile[i].x - profile[primary].x) < span / 12. ||
            height <= std::abs(profile[i - 1].y) || height < std::abs(profile[i + 1].y)) continue;
        if (!secondary || height > std::abs(profile[*secondary].y)) secondary = i;
    }
    if (secondary) {
        const auto pair = std::minmax(primary, *secondary);
        const auto trough = std::min_element(profile.begin() + pair.first + 1, profile.begin() + pair.second,
            [](auto a, auto b) { return std::abs(a.y) < std::abs(b.y); });
        split = static_cast<std::size_t>(trough - profile.begin());
    }
    const auto left = peak_initial(std::span(profile).first(split), span / 10., lorentzian);
    const auto right = peak_initial(std::span(profile).subspan(split), span / 10., lorentzian);
    return {left[0], left[1], left[2], right[0], right[1], right[2]};
}

std::vector<double> initial_curve(Method method, const CurveSample& sample, double anchor) {
    const auto& points = sample.data;
    require(!points.empty(), "A série não contém observações.");
    const auto first_x = points.front().x, last_x = points.back().x;
    require(first_x < last_x, "São necessários valores X distintos por série.");
    if (is_distribution_fit(method)) return initial_distribution(method, sample);
    const auto first = points.front().y, last = points.back().y;
    if (method == Method::exponential_decay) {
        const auto rate = 1 / (last_x - first_x);
        const auto offset = std::min(12., rate * (first_x - anchor));
        return {last, (first - last) * std::exp(offset), std::log(rate)};
    }
    if (method == Method::exponential_association) {
        const auto rate = 1. / (last_x - first_x);
        return {first, last, std::log(rate)};
    }
    if (method == Method::exponential_growth) {
        const auto rate = std::max(1e-4, 1. / (last_x - first_x));
        return {first != 0. ? first : 1., std::log(rate)};
    }
    if (method == Method::logistic_growth || method == Method::gompertz_growth) {
        const auto high = std::max_element(points.begin(), points.end(), [](auto a, auto b) { return a.y < b.y; })->y;
        const auto ym = std::max(1e-6, high * 1.05);
        const auto y0 = std::max(1e-6, first > 0. ? first : ym * .05);
        const auto rate = std::max(1e-4, 2. / (last_x - first_x));
        return {std::log(ym), method == Method::gompertz_growth ? std::log(y0) : y0, std::log(rate)};
    }
    if (method == Method::sine_wave || method == Method::damped_sine_wave) {
        const auto [low, high] = std::minmax_element(points.begin(), points.end(), [](auto a, auto b) { return a.y < b.y; });
        const auto amp = std::max(1e-6, .5 * (high->y - low->y));
        const auto mid = method == Method::damped_sine_wave ? 0. : std::midpoint(low->y, high->y);
        std::vector<double> crossings;
        for (std::size_t i = 1; i < points.size(); ++i) {
            if (points[i - 1].y <= mid && points[i].y > mid) {
                const auto t = (mid - points[i - 1].y) / (points[i].y - points[i - 1].y);
                crossings.push_back(std::lerp(points[i - 1].x, points[i].x, t));
            }
        }
        const auto period = crossings.size() >= 2 ? (crossings.back() - crossings.front()) / (crossings.size() - 1) :
                            std::max(1e-6, last_x - first_x);
        if (method == Method::damped_sine_wave) {
            const auto k = std::max(1e-4, .5 / (last_x - first_x));
            return {std::log(amp), std::log(k), std::log(std::max(1e-6, period)), 0.};
        }
        return {std::log(amp), std::log(std::max(1e-6, period)), 0.};
    }
    const auto span_x = std::max(1e-12, last_x - first_x);
    if (method == Method::two_phase_decay) {
        const double k1 = 5. / span_x, k2 = .5 / span_x, delta = first - last;
        const double s1 = .5 * delta * std::exp(std::min(12., k1 * (first_x - anchor)));
        const double s2 = .5 * delta * std::exp(std::min(12., k2 * (first_x - anchor)));
        return {last, s1, std::log(k1), s2, std::log(k2)};
    }
    if (method == Method::two_phase_association) {
        const double k1 = 5. / span_x, k2 = .5 / span_x, delta = last - first;
        return {first, .5 * delta, std::log(k1), .5 * delta, std::log(k2)};
    }
    if (method == Method::plateau_then_decay) {
        double x0 = std::lerp(first_x, last_x, .25);
        const double thresh = .05 * std::abs(last - first);
        if (thresh > 0.) {
            for (std::size_t i = 1; i < points.size(); ++i) {
                if (std::abs(points[i].y - first) > thresh) {
                    x0 = std::min(points[i - 1].x, std::lerp(first_x, last_x, .8));
                    break;
                }
            }
        }
        const double k = std::max(1e-4, 2. / std::max(1e-12, last_x - x0));
        return {first, last, std::log(k), x0};
    }
    if (method == Method::exponential_plateau) {
        const auto high = std::max_element(points.begin(), points.end(), [](auto a, auto b) { return a.y < b.y; })->y;
        const double ym = std::max(1e-6, std::max(last, high));
        const double k = std::max(1e-4, 1. / span_x);
        return {std::log(ym), first, std::log(k)};
    }
    if (method == Method::linear_quadratic_survival) {
        const double y0 = first != 0. ? first : 1.;
        const double a = (first > 0. && last > 0. && last < first) ? std::log(first / last) / span_x : .01;
        return {y0, a, 0.};
    }
    if (method == Method::line_through_origin) {
        double sxy = 0., sxx = 0.;
        for (const auto& pt : points) { sxy += pt.x * pt.y; sxx += pt.x * pt.x; }
        return {sxx > 0. ? sxy / sxx : 1.};
    }
    if (method == Method::segmental_linear) {
        const auto mid = points.size() / 2;
        const double x0 = points[mid].x > first_x && points[mid].x < last_x ? points[mid].x : std::midpoint(first_x, last_x);
        const double overall = (last - first) / span_x;
        const double m1 = (points[mid].x > first_x) ? (points[mid].y - first) / (points[mid].x - first_x) : overall;
        const double m2 = (last_x > points[mid].x) ? (last - points[mid].y) / (last_x - points[mid].x) : overall;
        return {first - m1 * first_x, m1, x0, m2};
    }
    if (method == Method::semilog_line) {
        require(first_x > 0., "O modelo semilogarítmico exige valores X positivos.");
        const double slope = (last - first) / (std::log10(last_x) - std::log10(first_x));
        return {first - slope * std::log10(first_x), slope};
    }
    const bool allow_negative_x = method == Method::log_dose_response || method == Method::log_dose_response_3p ||
                                  method == Method::dose_response_5p || method == Method::bell_shaped_dose_response ||
                                  method == Method::biphasic_dose_response || method == Method::one_site_competition ||
                                  method == Method::two_site_competition;
    require(allow_negative_x || first_x >= 0., "O modelo exige valores X não negativos.");
    if (method == Method::michaelis_menten || method == Method::one_site_binding) {
        return {last, std::log(std::max(1e-6, last_x / 2.))};
    }
    const auto [low, high] = std::minmax_element(points.begin(), points.end(),
        [](auto a, auto b) { return a.y < b.y; });
    if (method == Method::one_site_total_ns) {
        double ns = 0.;
        if (points.size() >= 3 && points.back().x > points[points.size() - 2].x) {
            ns = std::max(0., (points.back().y - points[points.size() - 2].y) / (points.back().x - points[points.size() - 2].x));
        }
        const double bmax = std::max(1e-6, last - first - ns * last_x);
        return {bmax, std::log(std::max(1e-6, last_x * .25)), ns, first};
    }
    if (method == Method::two_site_specific) {
        return {.5 * last, std::log(std::max(1e-6, last_x * .05)), .5 * last, std::log(std::max(1e-6, last_x * .8))};
    }
    if (method == Method::one_site_hill || method == Method::allosteric_sigmoidal) {
        return {last, std::log(std::max(1e-6, last_x / 2.)), 0.};
    }
    if (method == Method::substrate_inhibition) {
        const double vmax = std::max(1e-6, high->y * 1.5);
        const double km = std::max(1e-6, high->x > 0. ? high->x * .3 : last_x * .2);
        const double ki = std::max(1e-6, last_x * 1.5);
        return {vmax, std::log(km), std::log(ki)};
    }
    if (method == Method::competitive_inhibition) {
        const double vmax = std::max(1e-6, high->y * 1.2);
        const double km = std::max(1e-6, last_x * .3);
        return {std::log(vmax), std::log(km), std::log(km), 0.};
    }
    if (method == Method::beta_growth) {
        const double ym = std::max(1e-12, high->y);
        const double te = std::max(1e-12, last_x * 1.15);
        const double tm = std::clamp(.6 * last_x, 0.1 * te, .85 * te);
        return {std::log(ym), std::log(te), std::log(tm)};
    }
    if (method == Method::log_dose_response_3p) {
        return {first <= last ? low->y : high->y, first <= last ? high->y : low->y, std::midpoint(first_x, last_x)};
    }
    if (method == Method::dose_response_5p) {
        return {first <= last ? low->y : high->y, first <= last ? high->y : low->y, std::midpoint(first_x, last_x), 0., 0.};
    }
    if (method == Method::bell_shaped_dose_response) {
        const double mid_ends = std::midpoint(first, last);
        const bool upward = (high->y - mid_ends) >= (mid_ends - low->y);
        const double dip = upward ? high->y : low->y;
        const double peak_x = upward ? high->x : low->x;
        const double ec1 = peak_x > first_x ? std::midpoint(first_x, peak_x) : std::lerp(first_x, last_x, .33);
        const double ec2 = peak_x < last_x ? std::midpoint(peak_x, last_x) : std::lerp(first_x, last_x, .67);
        return {first, dip, last, ec1, ec2, 0.};
    }
    if (method == Method::biphasic_dose_response) {
        return {first <= last ? low->y : high->y, first <= last ? high->y : low->y, 0.,
                std::lerp(first_x, last_x, .3), std::lerp(first_x, last_x, .7), 0.};
    }
    if (method == Method::one_site_competition) {
        return {low->y, high->y, std::midpoint(first_x, last_x)};
    }
    if (method == Method::two_site_competition) {
        return {low->y, high->y, 0., std::lerp(first_x, last_x, .3), std::lerp(first_x, last_x, .7)};
    }
    double middle = std::midpoint(first_x, last_x);
    if (method == Method::dose_response) {
        const auto positive = std::find_if(points.begin(), points.end(), [](auto p) { return p.x > 0; });
        require(positive != points.end() && last_x > 0., "O modelo dose-resposta exige ao menos um valor X positivo.");
        middle = std::midpoint(std::log10(positive->x), std::log10(last_x));
    }
    return {first <= last ? low->y : high->y, first <= last ? high->y : low->y, middle, 0.};
}

struct CurveFit {
    std::vector<double> parameters;
    double sse = 0;
    Observations covariance;
};

struct ParameterSlot {
    std::optional<std::size_t> free;
    double fixed = 0;

    double value(const std::vector<double>& estimates) const { return free ? estimates[*free] : fixed; }
};

struct CurveDefinition {
    Method method;
    std::vector<EquationParameter> settings;
    std::optional<Equation> equation;

    bool requires_curve_solver() const { return equation && equation->type() != EquationType::explicit_value; }
    bool reports_local_intervals() const { return equation || is_distribution_fit(method); }

    bool shared() const {
        return std::any_of(settings.begin(), settings.end(), [](const auto& p) { return p.mode == ParameterMode::shared; });
    }
};

CurveDefinition curve_definition(Method method, const Analysis& options) {
    CurveDefinition model{method};
    if (method != Method::custom_curve) {
        if (method == Method::competitive_inhibition) {
            require(options.fixed_parameters[3].has_value() && *options.fixed_parameters[3] > 0.,
                    "O parâmetro [I] deve ser fixado em um valor positivo na inibição competitiva.");
        }
        for (const auto& name : nonlinear_parameter_labels(method)) model.settings.push_back({name});
        for (std::size_t i = 0; i < model.settings.size(); ++i) {
            if (const auto fixed = options.fixed_parameters[i]) {
                model.settings[i].initial = *fixed;
                model.settings[i].mode = ParameterMode::fixed;
            } else if (options.shared_parameters & (1u << i)) {
                model.settings[i].mode = ParameterMode::shared;
            }
        }
        return model;
    }
    require(options.equation.has_value(), "Configure uma equação para o ajuste.");
    model.equation.emplace(options.equation->definition, options.equation->type, options.equation->x0);
    validate_equation_settings(*model.equation, options.equation->parameters);
    model.settings = options.equation->parameters;
    return model;
}

std::vector<double> equation_starts(const CurveDefinition& model, const CurveSample& sample) {
    const auto xmin = sample.data.front().x, xmax = sample.data.back().x;
    const auto [low, high] = std::minmax_element(sample.data.begin(), sample.data.end(),
                                                [](auto a, auto b) { return a.y < b.y; });
    double mean = 0;
    for (const auto& point : sample.data) mean += point.y / sample.data.size();
    const auto ymin = low->y, ymax = high->y;
    const std::array scale{1., xmin, xmax, std::midpoint(xmin, xmax), xmax - xmin,
                           ymin, ymax, std::midpoint(ymin, ymax), ymax - ymin, mean};
    std::vector<double> starts;
    for (const auto& parameter : model.settings) {
        const auto value = parameter.initial * scale[static_cast<unsigned>(parameter.basis)];
        require(std::isfinite(value), "A regra de valor inicial produziu um valor inválido.");
        starts.push_back(value);
    }
    return starts;
}

struct ParameterBounds {
    double lower = -std::numeric_limits<double>::infinity();
    double upper = std::numeric_limits<double>::infinity();

    bool hits(double value) const { return value == lower || value == upper; }
};

struct CurveProblem {
    const CurveDefinition& model;
    double anchor;
    std::span<const CurveSample> samples;
    std::vector<std::vector<ParameterSlot>> mapping;
    std::vector<double> initial;
    std::vector<ParameterBounds> bounds;
    std::size_t observations = 0;

    std::vector<double> series_parameters(std::size_t s, const std::vector<double>& values) const {
        std::vector<double> parameters;
        for (const auto& slot : mapping[s]) parameters.push_back(slot.value(values));
        return parameters;
    }

    Prediction built_in(double x, const std::vector<double>& values) const {
        std::array<double, max_builtin_fit_parameters> parameters{};
        std::copy(values.begin(), values.end(), parameters.begin());
        return evaluate(model.method, x, anchor, parameters);
    }

    double prediction(double x, const std::vector<double>& values) const {
        return model.equation ? model.equation->value(x, values) : built_in(x, values).value;
    }

    std::vector<double> solve_series(std::size_t series, std::span<const double> values,
                                     std::span<const double> reference = {}) const {
        const auto& sample = samples[series];
        return model.equation->values(sample.coordinates, values,
                                      reference.empty() ? std::span(sample.root_seeds) : reference);
    }

    bool on_boundary(const std::vector<double>& values) const {
        if (!model.reports_local_intervals()) return false;
        for (std::size_t i = 0; i < bounds.size(); ++i) if (bounds[i].hits(values[i])) return true;
        return false;
    }
};

CurveProblem curve_problem(const CurveDefinition& model, std::span<const CurveSample> samples, bool share) {
    require(!samples.empty(), "Selecione pelo menos uma série de dados.");
    for (const auto& sample : samples) require(!sample.data.empty(), "Uma série não contém observações.");
    const auto anchor = std::min_element(samples.begin(), samples.end(),
        [](const auto& a, const auto& b) { return a.data.front().x < b.data.front().x; })->data.front().x;
    CurveProblem result{model, anchor, samples};
    std::map<std::size_t, std::size_t> shared_indices;
    std::vector<std::size_t> counts;
    for (const auto& sample : samples) {
        const auto proposed = model.equation ? equation_starts(model, sample) : initial_curve(model.method, sample, anchor);
        auto& indices = result.mapping.emplace_back();
        for (std::size_t i = 0; i < proposed.size(); ++i) {
            const auto& setting = model.settings[i];
            const auto scale = parameter_scale(model.method, i);
            if (setting.mode == ParameterMode::fixed) {
                indices.push_back({std::nullopt, to_fit_scale(setting.initial, scale)});
                continue;
            }
            const auto available = result.initial.size();
            const auto index = share && setting.mode == ParameterMode::shared ?
                shared_indices.try_emplace(i, available).first->second : available;
            if (index == available) {
                result.initial.push_back(0);
                counts.push_back(0);
                ParameterBounds limits;
                if (scale == ParameterScale::geometric_deviation) {
                    limits = {-30., 6.};
                } else if (scale == ParameterScale::fraction) {
                    limits = {-20., 20.};
                } else if (scale == ParameterScale::positive) {
                    const auto limit = is_steep_dose_model(model.method) ? 8. : is_distribution_fit(model.method) ? 300. : 45.;
                    limits = {-limit, limit};
                }
                if (setting.lower) limits.lower = *setting.lower;
                if (setting.upper) limits.upper = *setting.upper;
                result.bounds.push_back(limits);
            }
            result.initial[index] += proposed[i];
            ++counts[index];
            indices.push_back({index});
        }
        result.observations += sample.data.size();
    }
    for (std::size_t i = 0; i < counts.size(); ++i) {
        auto& estimate = result.initial[i];
        estimate /= counts[i];
        if (model.reports_local_intervals()) estimate = std::clamp(estimate, result.bounds[i].lower, result.bounds[i].upper);
    }
    return result;
}

double equation_gradient(const CurveProblem& problem, double x, std::vector<double>& values,
                         std::size_t parameter, double prediction, const ParameterBounds& limits) {
    const auto original = values[parameter];
    double delta = 6e-6 * std::max(1e-4, std::abs(original));
    for (int attempt = 0; attempt < 8; ++attempt, delta /= 4) {
        const auto lower = std::max(limits.lower, original - delta), upper = std::min(limits.upper, original + delta);
        values[parameter] = lower;
        const auto a = problem.prediction(x, values);
        values[parameter] = upper;
        const auto b = problem.prediction(x, values);
        values[parameter] = original;
        if (lower < original && original < upper && std::isfinite(a) && std::isfinite(b)) {
            return (b - a) / (upper - lower);
        }
        if (lower == original && original == upper) return 0;
        if (std::isfinite(b) && upper > original) return (b - prediction) / (upper - original);
        if (std::isfinite(a) && original > lower) return (prediction - a) / (original - lower);
    }
    return nan;
}

Observations numerical_curve_gradients(const CurveProblem& problem, std::size_t series,
                                      std::vector<double> values, const std::vector<double>& prediction) {
    Observations derivatives(values.size());
    const bool implicit = problem.model.equation->type() == EquationType::implicit_value;
    const auto reference = implicit ? std::span(prediction) : std::span<const double>{};
    for (std::size_t p = 0; p < values.size(); ++p) {
        const auto slot = problem.mapping[series][p].free;
        if (!slot) continue;
        const auto original = values[p];
        const auto& limits = problem.bounds[*slot];
        auto& partial = derivatives[p];
        partial.assign(prediction.size(), nan);
        auto delta = 6e-6 * std::max(1e-4, std::abs(original));
        for (int attempt = 0; attempt < 8; ++attempt, delta /= 4) {
            const auto low = std::max(limits.lower, original - delta), high = std::min(limits.upper, original + delta);
            if (low != original) values[p] = low;
            const auto left = low == original ? prediction : problem.solve_series(series, values, reference);
            values[p] = high;
            const auto right = high == original ? prediction : problem.solve_series(series, values, reference);
            bool complete = true;
            for (std::size_t i = 0; i < partial.size(); ++i) {
                if (std::isfinite(partial[i])) continue;
                if (high == low) {
                    partial[i] = 0.;
                } else if (std::isfinite(left[i]) && std::isfinite(right[i])) {
                    partial[i] = (right[i] - left[i]) / (high - low);
                } else if (high != original && std::isfinite(right[i])) {
                    partial[i] = (right[i] - prediction[i]) / (high - original);
                } else if (low != original && std::isfinite(left[i])) {
                    partial[i] = (prediction[i] - left[i]) / (original - low);
                }
                complete &= std::isfinite(partial[i]);
            }
            values[p] = original;
            if (complete) break;
        }
        require(std::all_of(partial.begin(), partial.end(), [](double value) { return std::isfinite(value); }),
                "Não foi possível calcular a derivada numérica dos valores previstos.");
    }
    return derivatives;
}

struct FitEquations {
    Observations normal;
    std::vector<double> score;
};

bool fitted_weighting(FitWeighting weighting) {
    return weighting == FitWeighting::fitted_y || weighting == FitWeighting::fitted_y_squared;
}

Observations curve_weights(const CurveProblem& problem, FitWeighting weighting, const std::vector<double>& parameters) {
    Observations weights;
    for (std::size_t i = 0; i < problem.samples.size(); ++i) {
        const auto p = problem.series_parameters(i, parameters);
        const auto& data = problem.samples[i].data;
        const auto solved = problem.model.requires_curve_solver() && fitted_weighting(weighting) ?
            problem.solve_series(i, p) : std::vector<double>{};
        auto& row = weights.emplace_back();
        for (std::size_t j = 0; j < data.size(); ++j) {
            const auto& observation = data[j];
            auto scale = 1.;
            switch (weighting) {
            case FitWeighting::uniform: break;
            case FitWeighting::inverse_x:
                scale = observation.x;
                break;
            case FitWeighting::inverse_x_squared:
                scale = std::abs(observation.x);
                break;
            case FitWeighting::fitted_y:
            case FitWeighting::fitted_y_squared:
                scale = std::abs(solved.empty() ? problem.prediction(observation.x, p) : solved[j]);
                break;
            case FitWeighting::inverse_sd_squared:
                scale = observation.sd;
                break;
            }
            require(std::isfinite(scale) && scale > 0, "A ponderação encontrou um denominador ausente, não positivo ou inválido.");
            auto weight = 1 / scale;
            if (weighting == FitWeighting::inverse_x_squared || weighting == FitWeighting::fitted_y_squared ||
                weighting == FitWeighting::inverse_sd_squared) weight *= weight;
            require(std::isfinite(weight) && weight > 0, "Um peso está fora da faixa numérica.");
            row.push_back(weight);
        }
    }
    return weights;
}

FitEquations equations(const CurveProblem& problem, const std::vector<double>& parameters, const Observations& weights) {
    const auto count = parameters.size();
    FitEquations system{Observations(count, std::vector<double>(count)), std::vector<double>(count)};
    for (std::size_t s = 0; s < problem.samples.size(); ++s) {
        auto p = problem.series_parameters(s, parameters);
        const auto& slots = problem.mapping[s];
        const auto& data = problem.samples[s].data;
        const auto solved = problem.model.requires_curve_solver() ? problem.solve_series(s, p) : std::vector<double>{};
        const auto gradients = solved.empty() ? Observations{} : numerical_curve_gradients(problem, s, p, solved);
        std::vector<double> derivatives(slots.size());
        for (std::size_t observation = 0; observation < data.size(); ++observation) {
            const auto& point = data[observation];
            double predicted;
            if (!solved.empty()) {
                predicted = solved[observation];
                for (std::size_t i = 0; i < slots.size(); ++i) if (slots[i].free) derivatives[i] = gradients[i][observation];
            } else if (problem.model.equation) {
                predicted = problem.prediction(point.x, p);
                for (std::size_t i = 0; i < slots.size(); ++i) if (const auto index = slots[i].free) {
                    derivatives[i] = equation_gradient(problem, point.x, p, i, predicted, problem.bounds[*index]);
                    require(std::isfinite(derivatives[i]), "Não foi possível calcular a derivada da equação.");
                }
            } else {
                const auto prediction = problem.built_in(point.x, p);
                predicted = prediction.value;
                std::copy_n(prediction.derivatives.begin(), slots.size(), derivatives.begin());
            }
            const auto root_weight = std::sqrt(weights[s][observation]);
            const auto residual = root_weight * (point.y - predicted);
            for (std::size_t i = 0; i < slots.size(); ++i) if (slots[i].free) {
                const auto derivative = derivatives[i] * root_weight;
                system.score[*slots[i].free] += derivative * residual;
                for (std::size_t j = 0; j < slots.size(); ++j) if (slots[j].free) {
                    system.normal[*slots[i].free][*slots[j].free] += derivative * (derivatives[j] * root_weight);
                }
            }
        }
    }
    return system;
}

double residual_squares(const CurveProblem& problem, const std::vector<double>& parameters, const Observations& weights = {}) {
    double sse = 0;
    for (std::size_t s = 0; s < problem.samples.size(); ++s) {
        const auto p = problem.series_parameters(s, parameters);
        const auto& data = problem.samples[s].data;
        const auto solved = problem.model.requires_curve_solver() ? problem.solve_series(s, p) : std::vector<double>{};
        for (std::size_t i = 0; i < data.size(); ++i) {
            const auto& point = data[i];
            const auto root_weight = weights.empty() ? 1. : std::sqrt(weights[s][i]);
            const auto predicted = solved.empty() ? problem.prediction(point.x, p) : solved[i];
            const auto residual = root_weight * (point.y - predicted);
            sse += residual * residual;
        }
    }
    return sse;
}

std::vector<double> equilibrate(Observations& normal) {
    std::vector<double> scales;
    for (std::size_t i = 0; i < normal.size(); ++i) {
        const auto diag = normal[i][i];
        scales.push_back(std::sqrt(std::isfinite(diag) && diag > 1e-24 ? diag : 1e-24));
    }
    for (std::size_t i = 0; i < normal.size(); ++i) for (std::size_t j = 0; j < normal.size(); ++j) {
        normal[i][j] /= scales[i] * scales[j];
    }
    return scales;
}

CurveFit weighted_step(const CurveProblem& problem, std::vector<double> parameters, const Observations& weights) {
    const auto count = parameters.size();
    require(problem.observations > count, "O ajuste precisa de mais observações do que parâmetros livres.");
    auto sse = residual_squares(problem, parameters, weights);
    require(std::isfinite(sse), "O modelo não produz valores finitos com os valores iniciais.");
    double damping = .001;
    bool converged = !count || sse < tolerance;
    for (int step = 0; step < 360 && !converged; ++step) {
        auto system = equations(problem, parameters, weights);
        if (problem.model.reports_local_intervals()) for (std::size_t i = 0; i < count; ++i) {
            const auto& limits = problem.bounds[i];
            if ((parameters[i] == limits.lower && system.score[i] < 0) ||
                (parameters[i] == limits.upper && system.score[i] > 0)) {
                system.score[i] = 0;
                for (std::size_t j = 0; j < count; ++j) system.normal[i][j] = system.normal[j][i] = 0;
                system.normal[i][i] = 1;
            }
        }
        const auto scales = equilibrate(system.normal);
        for (std::size_t i = 0; i < count; ++i) {
            system.normal[i][i] += damping;
            system.score[i] /= scales[i];
        }
        bool finite_system = true;
        for (std::size_t i = 0; i < count && finite_system; ++i) {
            if (!std::isfinite(system.score[i])) finite_system = false;
            for (std::size_t j = 0; j < count && finite_system; ++j) {
                if (!std::isfinite(system.normal[i][j])) finite_system = false;
            }
        }
        if (!finite_system) {
            damping *= 6;
            if (damping > 1e13) break;
            continue;
        }
        const auto delta = solve(std::move(system.normal), std::move(system.score));
        auto trial = parameters;
        for (std::size_t i = 0; i < count; ++i) {
            trial[i] = std::clamp(trial[i] + delta[i] / scales[i], problem.bounds[i].lower, problem.bounds[i].upper);
        }
        const auto candidate = residual_squares(problem, trial, weights);
        if (std::isfinite(candidate) && (candidate <= sse ||
            (problem.model.reports_local_intervals() && candidate - sse <= 1e-13 * std::max(1., sse)))) {
            converged = sse - candidate <= 1e-11 * std::max(1., candidate);
            parameters = std::move(trial);
            sse = candidate;
            damping = std::max(1e-12, damping * .4);
        } else {
            damping *= 6;
            if (damping > 1e13) break;
        }
    }
    require(converged && std::isfinite(sse), "O ajuste não convergiu.");
    return {std::move(parameters), sse};
}

CurveFit minimize(const CurveProblem& problem, FitWeighting weighting, bool infer) {
    auto weights = curve_weights(problem, fitted_weighting(weighting) ? FitWeighting::uniform : weighting, problem.initial);
    auto fit = weighted_step(problem, problem.initial, weights);
    if (fitted_weighting(weighting)) {
        bool converged = false;
        for (int i = 0; i < 100 && !converged; ++i) {
            weights = curve_weights(problem, weighting, fit.parameters);
            auto next = weighted_step(problem, fit.parameters, weights);
            converged = true;
            for (std::size_t index = 0; index < fit.parameters.size(); ++index) {
                if (std::abs(next.parameters[index] - fit.parameters[index]) >
                    1e-9 * std::max(1., std::abs(fit.parameters[index]))) converged = false;
            }
            fit = std::move(next);
        }
        require(converged, "Os pesos calculados pela curva não estabilizaram.");
        weights = curve_weights(problem, weighting, fit.parameters);
        fit.sse = residual_squares(problem, fit.parameters, weights);
    }
    const auto count = fit.parameters.size();
    if (infer && count && !problem.on_boundary(fit.parameters)) {
        auto information = equations(problem, fit.parameters, weights).normal;
        const auto scales = equilibrate(information);
        const auto variance = fit.sse / (problem.observations - count);
        try {
            for (std::size_t i = 0; i < count; ++i) {
                std::vector<double> unit(count);
                unit[i] = 1;
                auto inverse = solve(information, std::move(unit));
                for (std::size_t j = 0; j < count; ++j) inverse[j] *= variance / (scales[i] * scales[j]);
                fit.covariance.push_back(std::move(inverse));
            }
        } catch (const std::runtime_error&) {
            fit.covariance.clear();
        }
    }
    return fit;
}

void require_identifiable_series(const CurveSample& sample, std::size_t parameters) {
    std::size_t distinct = 0;
    std::optional<double> previous;
    for (auto point : sample.data) if (!previous || *previous != point.x) {
        ++distinct;
        previous = point.x;
    }
    require(sample.data.size() > parameters && distinct >= parameters, "Há poucos X distintos para o ajuste individual.");
}

Line display_curve(const CurveProblem& problem, std::size_t index, const CurveFit& fit) {
    const auto& sample = problem.samples[index];
    Line line{sample.name, {}};
    const auto p = problem.series_parameters(index, fit.parameters);
    const auto xmin = sample.data.front().x, xmax = sample.data.back().x;
    if (problem.model.requires_curve_solver()) {
        std::vector<double> coordinates, guesses;
        for (int i = 0; i <= 150; ++i) coordinates.push_back(std::lerp(xmin, xmax, i / 150.));
        if (problem.model.equation->type() == EquationType::implicit_value) {
            const auto fitted = problem.solve_series(index, p);
            for (auto x : coordinates) {
                const auto nearest = std::lower_bound(sample.coordinates.begin(), sample.coordinates.end(), x);
                const auto position = static_cast<std::size_t>(nearest - sample.coordinates.begin());
                guesses.push_back(fitted[std::min(position, fitted.size() - 1)]);
            }
        }
        const auto y = problem.model.equation->values(coordinates, p, guesses);
        for (std::size_t i = 0; i < y.size(); ++i) line.points.push_back({coordinates[i], y[i]});
        return line;
    }
    const auto add = [&](double x) { line.points.push_back({x, problem.prediction(x, p)}); };
    if (problem.model.method == Method::dose_response || problem.model.method == Method::lognormal ||
        problem.model.method == Method::semilog_line) {
        if (xmin == 0) add(0);
        const auto positive = std::find_if(sample.data.begin(), sample.data.end(), [](auto point) { return point.x > 0; });
        if (positive != sample.data.end() && xmax > 0.) {
            for (int i = 0; i <= 150; ++i) add(std::exp(std::lerp(std::log(positive->x), std::log(xmax), i / 150.)));
        }
    } else {
        for (int i = 0; i <= 150; ++i) add(std::lerp(xmin, xmax, i / 150.));
    }
    return line;
}

AnalysisResult global_fit(const CurveDefinition& model, std::span<const CurveSample> samples, const Analysis& options) {
    const auto method = model.method;
    require(samples.size() >= 2, "O ajuste global exige pelo menos duas séries distintas.");
    const auto problem = curve_problem(model, samples, true);
    const auto fit = minimize(problem, options.weighting, true);
    const auto df = problem.observations - fit.parameters.size();
    const auto critical = t_975(df);
    AnalysisResult result{{L"Série", L"Termo", L"Estimativa", L"EP", L"IC95% inf.", L"IC95% sup."}};
    const auto add = [&](std::wstring name, std::wstring term, double estimate, double se,
                         ParameterScale scale = ParameterScale::identity) {
        const auto half = critical * se;
        result.rows.push_back({std::move(name), std::move(term), num(from_fit_scale(estimate, scale)),
                               num(se * scale_derivative(estimate, scale)),
                               num(from_fit_scale(estimate - half, scale)), num(from_fit_scale(estimate + half, scale))});
    };
    const auto standard_error = [&](const ParameterSlot& slot) {
        return !slot.free || fit.covariance.empty() ? nan : std::sqrt(std::max(0., fit.covariance[*slot.free][*slot.free]));
    };
    const auto metric = [&](std::wstring what, double value) {
        result.rows.push_back({L"Ajuste", std::move(what), num(value), L"", L"", L""});
    };
    const auto ec50_indices = ec50_parameter_indices(method);
    for (std::size_t s = 0; s < samples.size(); ++s) {
        for (std::size_t p = 0; p < model.settings.size(); ++p) {
            const auto& setting = model.settings[p];
            const bool common = setting.mode == ParameterMode::shared;
            const auto slot = problem.mapping[s][p];
            if ((common || !slot.free) && s) continue;
            const auto series_name = !slot.free ? L"Fixo" : common ? L"Compartilhado" : samples[s].name;
            auto label = setting.name;
            if (model.reports_local_intervals() && slot.free && problem.bounds[*slot.free].hits(fit.parameters[*slot.free])) label += L" (limite)";
            add(series_name, std::move(label), slot.value(fit.parameters), standard_error(slot), parameter_scale(method, p));
            for (const auto& [idx, ec_label] : ec50_indices) {
                if (p == idx) {
                    add(series_name, ec_label, slot.value(fit.parameters), standard_error(slot), ParameterScale::base_ten);
                }
            }
        }
        result.curves.push_back(display_curve(problem, s, fit));
    }
    if (ec50_indices.size() == 1 && samples.size() == 2 &&
        model.settings[ec50_indices[0].first].mode == ParameterMode::independent) {
        const auto p_idx = ec50_indices[0].first;
        const auto a = *problem.mapping[0][p_idx].free, b = *problem.mapping[1][p_idx].free;
        const auto variance = fit.covariance.empty() ? nan :
            std::max(0., fit.covariance[a][a] + fit.covariance[b][b] - 2 * fit.covariance[a][b]);
        const auto shift = fit.parameters[b] - fit.parameters[a];
        const auto pair = samples[1].name + L" / " + samples[0].name;
        const bool is_ic50 = method == Method::one_site_competition;
        add(pair, is_ic50 ? L"Δ log₁₀(IC50)" : L"Δ log₁₀(EC50)", shift, std::sqrt(variance));
        add(pair, is_ic50 ? L"Razão IC50" : L"Razão EC50", shift, std::sqrt(variance), ParameterScale::base_ten);
    }
    metric(L"Observações", problem.observations);
    metric(L"Parâmetros livres", fit.parameters.size());
    metric(L"gl residual", df);
    metric(options.weighting == FitWeighting::uniform ? L"SQ residual global" : L"SQ residual global ponderada", fit.sse);
    if (fitted_weighting(options.weighting)) {
        result.rows.push_back({L"Ajuste", L"Comparação F", L"Pesos dependem da curva", L"", L"", L""});
    } else if (problem.on_boundary(fit.parameters)) {
        result.rows.push_back({L"Ajuste", L"Comparação F", L"Ajuste no limite", L"", L"", L""});
    } else {
        try {
            auto individual = curve_problem(model, samples, false);
            const auto free_per_sample = individual.initial.size() / samples.size();
            for (const auto& sample : samples) require_identifiable_series(sample, free_per_sample);
            for (std::size_t s = 0; s < samples.size(); ++s) for (std::size_t i = 0; i < model.settings.size(); ++i) {
                if (const auto slot = individual.mapping[s][i].free) {
                    individual.initial[*slot] = problem.mapping[s][i].value(fit.parameters);
                }
            }
            const auto local = minimize(individual, options.weighting, false);
            require(!individual.on_boundary(local.parameters), "Ajuste individual no limite.");
            const auto residual_df = individual.observations - local.parameters.size();
            const auto differences = local.parameters.size() - fit.parameters.size();
            require(local.sse <= fit.sse + 1e-8 * std::max(1., fit.sse), "Instabilidade na comparação dos ajustes.");
            const auto f = quotient(std::max(0., fit.sse - local.sse) / differences, local.sse / residual_df);
            const auto p = std::isnan(f) ? nan : beta(residual_df / 2., differences / 2.,
                                                      residual_df / (residual_df + differences * f));
            metric(L"SQ residual independente", local.sse);
            metric(L"gl numerador do teste F", differences);
            metric(L"gl denominador do teste F", residual_df);
            metric(L"F para compartilhar", f);
            metric(L"p para compartilhar", p);
        } catch (const std::runtime_error&) {
            result.rows.push_back({L"Ajuste", L"Comparação F", L"Indisponível", L"", L"", L""});
        }
    }
    result.note = fit_weighting_label(options.weighting) + L". Intervalos de 95% pela aproximação local";
    if (problem.on_boundary(fit.parameters)) result.note += L" · intervalos indisponíveis no limite";
    else if (fit.covariance.empty()) result.note += L" · matriz de covariância singular";
    result.note += L".";
    if (method == Method::exponential_decay) result.note += L" Amplitude no X inicial comum = " + num(problem.anchor) + L".";
    return result;
}

std::optional<double> interpolate_unknown_x(const auto& fn, double left, double right, double target_y) {
    if (!(left < right) || !std::isfinite(target_y)) return std::nullopt;
    constexpr int steps = 400;
    double prev_x = left, prev_f = fn(left) - target_y;
    for (int i = 1; i <= steps; ++i) {
        const double x = std::lerp(left, right, static_cast<double>(i) / steps);
        const double f = fn(x) - target_y;
        if (!std::isfinite(f)) { prev_x = x; prev_f = f; continue; }
        if (f == 0.) return x;
        if (std::isfinite(prev_f) && ((prev_f < 0. && f > 0.) || (prev_f > 0. && f < 0.))) {
            double lo = prev_x, hi = x, flo = prev_f;
            for (int iter = 0; iter < 60; ++iter) {
                const double mid = std::midpoint(lo, hi);
                const double fmid = fn(mid) - target_y;
                if (!std::isfinite(fmid) || fmid == 0.) return mid;
                if ((flo < 0. && fmid < 0.) || (flo > 0. && fmid > 0.)) { lo = mid; flo = fmid; }
                else hi = mid;
            }
            return std::midpoint(lo, hi);
        }
        prev_x = x;
        prev_f = f;
    }
    return std::nullopt;
}

AnalysisResult nonlinear(const Table& table, Method method, const Analysis& options) {
    const auto model = curve_definition(method, options);
    const auto xcol = table.role_column(Role::x);
    require(xcol.has_value(), "Marque uma coluna como X.");
    std::vector<CurveSample> samples;
    for (const auto& [name, group] : series_groups(table, options.columns)) {
        auto& sample = samples.emplace_back(CurveSample{name, {}});
        auto sd_col = table.columns.size(), sem_col = sd_col, n_col = sd_col;
        if (options.weighting == FitWeighting::inverse_sd_squared) {
            for (std::size_t c = 0; c < table.columns.size(); ++c) {
                const auto& column = table.columns[c];
                if (column.role != Role::auxiliary || column.group != name) continue;
                if (column.name == name + L" · DP") sd_col = c;
                else if (column.name == name + L" · EPM") sem_col = c;
                else if (column.name == name + L" · n") n_col = c;
            }
        }
        for (std::size_t r = 0; r < table.rows.size(); ++r) {
            const auto x = analysis_cell(table, r, *xcol);
            if (!std::isfinite(x)) continue;
            std::vector<double> responses;
            for (auto col : group) {
                const auto y = analysis_cell(table, r, col);
                if (std::isfinite(y)) responses.push_back(y);
            }
            if (responses.empty()) continue;
            auto sd = nan;
            if (options.weighting == FitWeighting::inverse_sd_squared) {
                if (sd_col < table.columns.size()) sd = analysis_cell(table, r, sd_col);
                else if (sem_col < table.columns.size() && n_col < table.columns.size()) {
                    const auto count = analysis_cell(table, r, n_col);
                    if (count >= 2 && std::floor(count) == count) sd = analysis_cell(table, r, sem_col) * std::sqrt(count);
                } else if (responses.size() > 1) sd = summarize(responses).sd;
            }
            for (auto y : responses) sample.data.push_back({x, y, sd});
        }
        std::stable_sort(sample.data.begin(), sample.data.end(), [](const auto& a, const auto& b) { return a.x < b.x; });
        if (model.requires_curve_solver()) {
            sample.coordinates.reserve(sample.data.size());
            for (const auto& point : sample.data) sample.coordinates.push_back(point.x);
        }
        if (model.equation && model.equation->type() == EquationType::implicit_value) {
            for (std::size_t begin = 0; begin < sample.data.size();) {
                std::size_t end = begin + 1;
                double average = sample.data[begin].y;
                while (end < sample.data.size() && sample.data[end].x == sample.data[begin].x) {
                    average = std::lerp(average, sample.data[end].y, 1. / (end - begin + 1));
                    ++end;
                }
                sample.root_seeds.insert(sample.root_seeds.end(), end - begin, average);
                begin = end;
            }
        }
    }
    if (model.shared()) return global_fit(model, samples, options);
    const auto uniform = options.weighting == FitWeighting::uniform;
    AnalysisResult result{{L"Série", L"Parâmetro", L"Estimativa", L"n", uniform ? L"R²" : L"R² sem pesos",
        uniform ? L"SQ residual" : L"SQ residual ponderada"}};
    const bool infer = model.reports_local_intervals();
    if (infer) result.headings.insert(result.headings.end(), {L"EP", L"IC95% inf.", L"IC95% sup."});
    std::wstring skipped;
    for (const auto& sample : samples) {
        try {
            const auto problem = curve_problem(model, std::span(&sample, 1), false);
            require_identifiable_series(sample, problem.initial.size());
            const auto fit = minimize(problem, options.weighting, infer);
            auto parameters = problem.series_parameters(0, fit.parameters);
            std::vector<std::wstring> labels;
            std::vector<std::size_t> param_indices;
            for (std::size_t i = 0; i < model.settings.size(); ++i) {
                auto label = model.settings[i].name;
                const auto free = problem.mapping[0][i].free;
                if (!free) label += L" (fixo)";
                else if (infer && problem.bounds[*free].hits(fit.parameters[*free])) label += L" (limite)";
                labels.push_back(std::move(label));
                param_indices.push_back(i);
            }
            for (const auto& [idx, ec_label] : ec50_parameter_indices(method)) {
                labels.push_back(ec_label);
                parameters.push_back(parameters[idx]);
                param_indices.push_back(idx);
            }
            std::vector<double> values;
            for (auto point : sample.data) values.push_back(point.y);
            const auto summary = summarize(values);
            const auto sse = uniform ? fit.sse : residual_squares(problem, fit.parameters);
            const auto r2 = summary.sd > 0 ? 1 - sse / ((summary.n - 1) * summary.sd * summary.sd) : nan;
            const auto critical = infer ? t_975(problem.observations - fit.parameters.size()) : nan;
            for (std::size_t i = 0; i < parameters.size(); ++i) {
                const auto scale = i >= model.settings.size() ? ParameterScale::base_ten : parameter_scale(method, i);
                const auto estimate = parameters[i];
                auto& row = result.rows.emplace_back(TextRows::value_type{sample.name, labels[i], num(from_fit_scale(estimate, scale)),
                                                    ntext(sample.data.size()), num(r2), num(fit.sse)});
                if (infer) {
                    const auto free = problem.mapping[0][param_indices[i]].free;
                    const auto se = free && !fit.covariance.empty() ?
                        std::sqrt(std::max(0., fit.covariance[*free][*free])) : nan;
                    row.insert(row.end(), {num(se * scale_derivative(estimate, scale)),
                        num(from_fit_scale(estimate - critical * se, scale)),
                        num(from_fit_scale(estimate + critical * se, scale))});
                }
            }
            result.curves.push_back(display_curve(problem, 0, fit));
            if (!model.requires_curve_solver()) {
                const auto left = sample.data.front().x, right = sample.data.back().x;
                const auto group_cols = series_groups(table, options.columns);
                for (const auto& [gname, gcols] : group_cols) {
                    if (gname != sample.name) continue;
                    for (std::size_t r = 0; r < table.rows.size(); ++r) {
                        if (std::isfinite(analysis_cell(table, r, *xcol))) continue;
                        for (auto c : gcols) {
                            const auto uy = analysis_cell(table, r, c);
                            if (!std::isfinite(uy)) continue;
                            const auto ix = interpolate_unknown_x(
                                [&](double vx) { return problem.prediction(vx, parameters); }, left, right, uy);
                            auto& row = result.rows.emplace_back(TextRows::value_type{
                                sample.name, L"Interpolado X (Y=" + num(uy) + L")",
                                ix ? num(*ix) : L"Fora da curva", ntext(sample.data.size()), L"", L""});
                            if (infer) row.insert(row.end(), {L"", L"", L""});
                        }
                    }
                }
            }
        } catch (const std::runtime_error& ex) {
            if (!skipped.empty()) skipped += L"; ";
            skipped += sample.name + L" · " + wide(ex.what());
        }
    }
    if (result.rows.empty()) throw std::runtime_error(skipped.empty() ? "Nenhuma série disponível." : utf8(skipped));
    result.note = fit_weighting_label(options.weighting) + (infer ?
        L". Intervalos locais de 95% em ajustes identificáveis no interior dos limites." : L". Estimativas pontuais.");
    if (!skipped.empty()) result.note += L" Sem ajuste: " + skipped;
    return result;
}

std::size_t polynomial_terms(Method method) {
    if (method == Method::linear) return 2;
    if (method == Method::quadratic) return 3;
    if (method >= Method::cubic && method <= Method::sextic) {
        return 4 + static_cast<unsigned>(method) - static_cast<unsigned>(Method::cubic);
    }
    return 0;
}

std::vector<double> polynomial_basis(std::span<const double> normalized, double scale, double offset) {
    std::vector<double> coefficients{normalized.back()};
    for (std::size_t i = normalized.size() - 1; i-- > 0;) {
        coefficients.push_back(0.);
        for (std::size_t j = coefficients.size(); --j > 0;) {
            coefficients[j] = std::fma(offset, coefficients[j], coefficients[j - 1] / scale);
        }
        coefficients.front() = std::fma(offset, coefficients.front(), normalized[i]);
    }
    return coefficients;
}

AnalysisResult fit_xy(const Table& table, Method method, const std::vector<std::size_t>& cols, bool centered) {
    const auto xc = table.role_column(Role::x);
    require(xc.has_value(), "Marque uma coluna como X.");
    AnalysisResult result;
    if (method == Method::area) result.headings = {L"Série", L"Pontos X", L"X início", L"X fim", L"AUC"};
    else result.headings = {L"Série", L"Termo", L"Coeficiente", L"n", L"R²", L"SQ residual",
                            L"EP", L"IC95% inf.", L"IC95% sup.", L"gl residual"};
    for (const auto& [name, group] : series_groups(table, cols)) {
        std::map<double, std::vector<double>> by_x;
        for (auto col : group) for (auto point : pairs(table, *xc, col)) by_x[point.x].push_back(point.y);
        const auto order = std::max<std::size_t>(2, polynomial_terms(method));
        if (by_x.size() < order) continue;
        if (method == Method::area) {
            double area = 0;
            std::optional<Point> before;
            for (const auto& [x, y] : by_x) {
                const Point current{x, summarize(y).mean};
                if (before) area += (current.x - before->x) * (current.y + before->y) / 2;
                before = current;
            }
            result.rows.push_back({name, ntext(by_x.size()), num(by_x.begin()->first), num(by_x.rbegin()->first), num(area)});
            continue;
        }
        const auto left = by_x.begin()->first;
        const auto right = by_x.rbegin()->first;
        const auto center = std::midpoint(left, right);
        const auto scale = std::max(right - center, center - left);
        Observations predictors(order);
        std::vector<double> values;
        for (const auto& [x, observations] : by_x) {
            const auto scaled = (x - center) / scale;
            for (double y : observations) {
                double power = 1.;
                for (std::size_t i = 0; i < order; ++i) {
                    predictors[i].push_back(power);
                    power *= scaled;
                }
                values.push_back(y);
            }
        }
        const auto samples = summarize(values);
        const auto fit = least_squares(std::move(predictors), std::move(values), true);
        const auto& parameters = fit.coefficients;
        const auto predict = [&](double x) {
            const auto s = (x - center) / scale;
            return std::accumulate(parameters.rbegin(), parameters.rend(), 0.,
                                   [&](double y, double coefficient) { return std::fma(y, s, coefficient); });
        };
        const auto error = fit.error;
        const auto r2 = samples.sd > 0 ? 1 - error / ((samples.n - 1) * samples.sd * samples.sd) : nan;
        double mean_x = 0.;
        if (centered) {
            std::size_t count = 0;
            for (std::size_t row = 0; row < table.rows.size(); ++row) {
                const auto x = analysis_cell(table, row, *xc);
                if (std::isfinite(x) && std::ranges::any_of(group, [&](auto col) {
                    return std::isfinite(analysis_cell(table, row, col));
                })) mean_x = std::lerp(mean_x, x, 1. / ++count);
            }
        }
        const auto offset = (mean_x - center) / scale;
        const auto orig = polynomial_basis(parameters, scale, offset);
        const auto df = samples.n - order;
        const auto critical = df ? t_975(df) : nan;
        Observations contrasts(order, std::vector<double>(order));
        if (df) {
            for (std::size_t j = 0; j < order; ++j) {
                std::vector<double> unit(order);
                unit[j] = 1.;
                const auto basis = polynomial_basis(unit, scale, offset);
                for (std::size_t i = 0; i < order; ++i) contrasts[i][j] = basis[i];
            }
        }
        constexpr std::array factor{L"Intercepto", L"Linear", L"Quadrático", L"Cúbico", L"Quártico", L"Quíntico", L"Sêxtico"};
        for (std::size_t i = 0; i < order; ++i) {
            const auto se = df ? std::sqrt((error / df) * fit.variance_factor(std::move(contrasts[i]))) : nan;
            result.rows.push_back({name, factor[i], num(orig[i]), ntext(samples.n), num(r2), num(error),
                                   num(se), num(orig[i] - critical * se), num(orig[i] + critical * se), ntext(df)});
        }
        if (centered) result.rows.push_back({name, L"Média de X", num(mean_x), L"", L"", L"", L"", L"", L"", L""});
        for (std::size_t r = 0; r < table.rows.size(); ++r) {
            if (std::isfinite(analysis_cell(table, r, *xc))) continue;
            for (auto col : group) {
                const auto uy = analysis_cell(table, r, col);
                if (!std::isfinite(uy)) continue;
                std::optional<double> ix;
                if (method == Method::linear && std::abs(orig[1]) > 1e-15) {
                    ix = mean_x + (uy - orig[0]) / orig[1];
                } else {
                    const auto span = right - left;
                    ix = interpolate_unknown_x(predict, left - span, right + span, uy);
                }
                result.rows.push_back({name, L"Interpolado X (Y=" + num(uy) + L")",
                                       ix ? num(*ix) : L"Fora da curva", ntext(samples.n), L"", L"", L"", L"", L"", L""});
            }
        }
        auto& line = result.curves.emplace_back(Line{name, {}});
        for (int i = 0; i <= 100; ++i) {
            const auto x = std::lerp(left, right, i / 100.);
            line.points.push_back({x, predict(x)});
            if (df) {
                const auto normalized_x = (x - center) / scale;
                std::vector<double> contrast(order, 1.);
                for (std::size_t j = 1; j < order; ++j) contrast[j] = contrast[j - 1] * normalized_x;
                const auto leverage = fit.variance_factor(std::move(contrast));
                const auto residual_sd = std::sqrt(error / df);
                line.intervals.push_back({critical * residual_sd * std::sqrt(leverage),
                                          critical * residual_sd * std::sqrt(1. + leverage)});
            }
        }
    }
    require(!result.rows.empty(), "Não há pontos X distintos suficientes.");
    result.note = method == Method::area ? L"Regra dos trapézios, com média das réplicas a cada X." :
                                          L"Mínimos quadrados sem pesos, com as observações disponíveis.";
    if (centered) result.note += L" Os coeficientes usam X menos a média de X das linhas válidas de cada série.";
    return result;
}

struct Event { std::size_t group; bool observed; };
using EventTimes = std::map<double, std::vector<Event>>;

EventTimes read_survival(const Table& table, const std::vector<std::size_t>& cols, std::vector<int>& totals) {
    const auto xcol = table.role_column(Role::x);
    require(xcol.has_value(), "Marque a coluna de tempo como X.");
    const auto times = numeric_column(table, *xcol);
    EventTimes data;
    totals.resize(cols.size());
    for (std::size_t i = 0; i < cols.size(); ++i) {
        const auto status = numeric_column(table, cols[i]);
        for (std::size_t row = 0; row < status.size(); ++row) if (std::isfinite(status[row])) {
            require((status[row] == 0 || status[row] == 1) && std::isfinite(times[row]) && times[row] >= 0,
                    "Use tempo não negativo e 1 para evento ou 0 para censura.");
            data[times[row]].push_back({i, status[row] == 1});
            ++totals[i];
        }
    }
    return data;
}

AnalysisResult compare_survival(const Table& table, const std::vector<std::size_t>& cols) {
    require(cols.size() >= 2 && cols.size() <= 32, "Selecione de 2 a 32 grupos.");
    std::vector<int> risks;
    const auto data = read_survival(table, cols, risks);
    const auto k = cols.size();
    require(*std::min_element(risks.begin(), risks.end()) > 0, "Cada grupo precisa conter observações.");
    std::vector<double> totals(k - 1);
    std::vector<std::vector<double>> covariance(k - 1, std::vector<double>(k - 1));
    for (const auto& [time, at_time] : data) {
        const double n = std::accumulate(risks.begin(), risks.end(), 0.0);
        std::vector<int> events(k), removed(k);
        for (auto event : at_time) {
            ++removed[event.group];
            if (event.observed) ++events[event.group];
        }
        const double d = std::accumulate(events.begin(), events.end(), 0.0);
        if (d && n > 1) {
            const double factor = d * (n - d) / (n - 1);
            for (std::size_t i = 0; i + 1 < k; ++i) {
                const auto p = risks[i] / n;
                totals[i] += events[i] - d * p;
                for (std::size_t j = 0; j + 1 < k; ++j) {
                    covariance[i][j] += factor * ((i == j ? p : 0) - p * (risks[j] / n));
                }
            }
        }
        for (std::size_t i = 0; i < k; ++i) risks[i] -= removed[i];
    }
    const auto coefficient = solve(covariance, totals);
    const auto chi = std::inner_product(coefficient.begin(), coefficient.end(), totals.begin(), 0.);
    return {{L"Grupos", L"χ²", L"gl", L"p"}, {{ntext(k), num(chi), ntext(k - 1), num(gamma_tail((k - 1) / 2., chi / 2))}}};
}

}

double SampleSummary::sem() const { return n > 1 ? sd / std::sqrt(static_cast<double>(n)) : nan; }

SampleSummary summarize(const std::vector<double>& values) {
    SampleSummary result;
    double m2 = 0;
    for (auto x : values) if (std::isfinite(x)) {
        ++result.n;
        const auto delta = x - result.mean;
        result.mean += delta / result.n;
        m2 += delta * (x - result.mean);
    }
    if (!result.n) result.mean = nan;
    result.sd = result.n > 1 ? std::sqrt(std::max(0., m2) / (result.n - 1)) : nan;
    return result;
}

std::wstring method_label(Method method) {
    static constexpr std::array names{
        L"Estatística descritiva", L"Teste t de uma amostra", L"Teste t de Welch", L"Teste t de Student",
        L"Teste t pareado", L"ANOVA de uma via", L"Correlação de Pearson", L"Correlação de Spearman",
        L"Regressão linear", L"Regressão quadrática", L"Área sob a curva", L"Comparações de Welch · Holm",
        L"Qui-quadrado de independência", L"Teste exato de Fisher", L"Frações do total", L"Kaplan–Meier",
        L"Log-rank", L"Welch sobre as médias por unidade", L"Razão de chances", L"Bland–Altman",
        L"Decaimento exponencial", L"Michaelis–Menten", L"Dose–resposta (4 parâmetros)", L"Log-dose–resposta (4 parâmetros)",
        L"ANOVA de duas vias", L"ANOVA de três vias", L"ANOVA de uma via com medidas repetidas",
        L"ANOVA de duas vias · pareamento na linha", L"ANOVA de duas vias · pareamento na coluna",
        L"Regressão linear múltipla", L"Testes t por linha · Welch com Holm",
        L"Mann–Whitney", L"Wilcoxon pareado", L"Wilcoxon de uma amostra", L"Kruskal–Wallis", L"Friedman",
        L"Curva ROC", L"ANOVA de Welch", L"ANOVA de uma via repetida · Geisser–Greenhouse",
        L"ANOVA pareada na linha · Geisser–Greenhouse", L"ANOVA pareada na coluna · Geisser–Greenhouse",
        L"Simulação com ruído gaussiano", L"Modelo misto de uma via · REML",
        L"Modelo misto de duas vias · pareamento na linha", L"Modelo misto de duas vias · pareamento na coluna",
        L"Regressão não linear · Equação personalizada", L"ANOVA de duas vias · dois fatores repetidos",
        L"ANOVA · dois fatores repetidos · Geisser–Greenhouse", L"Modelo misto · dois fatores repetidos",
        L"Modelo misto · dois fatores repetidos · Geisser–Greenhouse", L"ANOVA de três vias · medidas repetidas",
        L"Modelo misto de três vias (REML)", L"Ajustar valores de p", L"Distribuição de frequências",
        L"Gaussiana", L"Soma de duas gaussianas", L"Lognormal", L"Lorentziana", L"Soma de duas lorentzianas",
        L"Gaussiana acumulada · Frações", L"Gaussiana acumulada · Percentuais", L"Gaussiana acumulada · Contagens",
        L"Regressão polinomial · 3º grau", L"Regressão polinomial · 4º grau",
        L"Regressão polinomial · 5º grau", L"Regressão polinomial · 6º grau",
        L"Associação exponencial", L"Crescimento exponencial", L"Crescimento logístico",
        L"Crescimento de Gompertz", L"Ligação em um sítio", L"Onda senoidal",
        L"Testes de normalidade e lognormalidade", L"Identificar outliers (ROUT / Grubbs)",
        L"Kolmogorov–Smirnov (duas amostras)", L"Teste t pareado por razão",
        L"ANOVA de Brown–Forsythe", L"ANOVA hierárquica de uma via",
        L"Qui-quadrado de tendência", L"Teste diagnóstico (2 × 2)",
        L"Qui-quadrado de aderência", L"Teste binomial",
        L"Gehan–Breslow–Wilcoxon", L"Log-rank de tendência",
        L"Matriz de correlação", L"Comparar inclinações e interceptos",
        L"Regressão de Deming (Modelo II)", L"Regressão logística binária",
        L"Regressão de Poisson", L"Spline cúbica / Akima / LOWESS",
        L"Suavizar / Derivar / Integrar", L"Estatísticas por linha",
        L"Decaimento exponencial em duas fases", L"Associação exponencial em duas fases",
        L"Platô seguido de decaimento", L"Log-dose–resposta (3 parâmetros)",
        L"Dose–resposta assimétrica (5 parâmetros)", L"Dose–resposta em sino",
        L"Dose–resposta bifásica", L"Ligação em um sítio · total e inespecífica",
        L"Ligação específica em dois sítios", L"Ligação em um sítio com Hill",
        L"Competição em um sítio", L"Competição em dois sítios",
        L"Cinética alostérica sigmoidal", L"Inibição pelo substrato",
        L"Inibição competitiva", L"Reta pela origem",
        L"Regressão linear segmentada", L"Reta semilogarítmica",
        L"Crescimento beta", L"Onda senoidal amortecida",
        L"Platô exponencial", L"Sobrevivência linear-quadrática"};
    static_assert(names.size() == static_cast<std::size_t>(Method::linear_quadratic_survival) + 1);
    return names.at(static_cast<std::size_t>(method));
}

std::wstring comparison_test_label(ComparisonTest test) {
    static constexpr std::array labels{L"Tukey", L"Dunnett", L"Bonferroni", L"Šídák", L"Holm–Šídák",
        L"LSD de Fisher / t sem ajuste", L"Benjamini–Hochberg", L"Benjamini–Yekutieli", L"Games–Howell", L"Tamhane T2",
        L"Dunn", L"Dunn sem ajuste", L"Benjamini–Krieger–Yekutieli", L"Dunnett T3", L"Newman–Keuls"};
    return labels.at(static_cast<std::size_t>(test));
}

bool supports_multiple_comparisons(Method method) {
    return method == Method::anova || method == Method::welch_anova || method == Method::brown_forsythe_anova ||
           method == Method::nested_one_way_anova || method == Method::two_way ||
           method == Method::three_way || method == Method::kruskal_wallis || method == Method::friedman ||
           method == Method::p_values || method == Method::repeated_anova || method == Method::repeated_gg ||
           method == Method::mixed_one_way;
}

bool controls_fdr(ComparisonTest test) {
    return test == ComparisonTest::benjamini_hochberg || test == ComparisonTest::benjamini_yekutieli ||
           test == ComparisonTest::benjamini_krieger_yekutieli;
}

std::optional<Method> linked_plot_method(PlotKind kind) {
    if (kind == PlotKind::roc) return Method::roc;
    if (kind == PlotKind::bland_altman) return Method::bland_altman;
    if (kind == PlotKind::p_distribution) return Method::p_values;
    if (kind == PlotKind::histogram) return Method::frequency_distribution;
    if (kind == PlotKind::qq_plot) return Method::normality_tests;
    return std::nullopt;
}

std::vector<Method> compatible_methods(TableKind kind) {
    using M = Method;
    switch (kind) {
    case TableKind::xy: return {M::describe, M::linear, M::quadratic, M::cubic, M::quartic, M::quintic, M::sextic,
                                M::line_through_origin, M::segmental_linear, M::semilog_line,
                                M::compare_linear_slopes, M::deming_regression, M::logistic_regression, M::poisson_regression,
                                M::fit_spline_lowess, M::smooth_differentiate_integrate, M::row_statistics,
                                M::exponential_decay, M::two_phase_decay, M::exponential_association, M::two_phase_association,
                                M::plateau_then_decay, M::exponential_growth, M::exponential_plateau,
                                M::logistic_growth, M::gompertz_growth, M::beta_growth,
                                M::michaelis_menten, M::allosteric_sigmoidal, M::substrate_inhibition, M::competitive_inhibition,
                                M::one_site_binding, M::one_site_total_ns, M::two_site_specific, M::one_site_hill,
                                M::one_site_competition, M::two_site_competition,
                                M::dose_response, M::log_dose_response, M::log_dose_response_3p, M::dose_response_5p,
                                M::bell_shaped_dose_response, M::biphasic_dose_response,
                                M::sine_wave, M::damped_sine_wave, M::linear_quadratic_survival,
                                M::gaussian, M::two_gaussians, M::lognormal, M::lorentzian, M::two_lorentzians,
                                M::cumulative_gaussian_fraction, M::cumulative_gaussian_percent, M::cumulative_gaussian_count,
                                M::custom_curve, M::area, M::frequency_distribution, M::normality_tests, M::identify_outliers};
    case TableKind::contingency: return {M::contingency, M::fisher, M::odds, M::chi_square_trend, M::diagnostic_test, M::parts};
    case TableKind::parts: return {M::parts, M::parts_goodness_of_fit, M::binomial_test};
    case TableKind::survival: return {M::kaplan_meier, M::log_rank, M::gehan_breslow_wilcoxon, M::log_rank_trend};
    case TableKind::nested: return {M::nested_one_way_anova, M::nested_welch, M::describe};
    case TableKind::grouped: return {M::describe, M::row_statistics, M::normality_tests, M::two_way, M::three_way,
                                    M::repeated_rows, M::repeated_columns, M::repeated_rows_gg, M::repeated_columns_gg,
                                    M::mixed_rows, M::mixed_columns, M::repeated_both, M::repeated_both_gg,
                                    M::mixed_both, M::mixed_both_gg, M::repeated_three_way, M::mixed_three_way,
                                    M::rowwise_welch, M::holm_welch, M::frequency_distribution};
    case TableKind::variables: return {M::describe, M::normality_tests, M::identify_outliers, M::multiple_linear,
        M::logistic_regression, M::poisson_regression, M::correlation_matrix, M::one_sample, M::welch, M::student, M::paired,
        M::ratio_paired_t, M::anova, M::repeated_anova, M::holm_welch, M::pearson, M::spearman, M::bland_altman, M::roc,
        M::mann_whitney, M::kolmogorov_smirnov_2sample, M::wilcoxon_paired, M::wilcoxon_one_sample,
        M::kruskal_wallis, M::friedman, M::welch_anova, M::brown_forsythe_anova, M::repeated_gg, M::mixed_one_way,
        M::p_values, M::frequency_distribution};
    default: return {M::describe, M::normality_tests, M::identify_outliers, M::one_sample, M::welch, M::student, M::paired,
        M::ratio_paired_t, M::anova, M::repeated_anova, M::holm_welch, M::pearson, M::spearman, M::correlation_matrix,
        M::bland_altman, M::roc, M::mann_whitney, M::kolmogorov_smirnov_2sample, M::wilcoxon_paired,
        M::wilcoxon_one_sample, M::kruskal_wallis, M::friedman, M::welch_anova, M::brown_forsythe_anova,
        M::repeated_gg, M::mixed_one_way, M::p_values, M::frequency_distribution};
    }
}

std::size_t default_column_count(Method method, std::size_t available) {
    using M = Method;
    if (method == M::wilcoxon_one_sample || method == M::p_values ||
        method == M::binomial_test || method == M::parts_goodness_of_fit) {
        return std::min<std::size_t>(available, 1);
    }
    if (method == M::welch || method == M::student || method == M::paired || method == M::ratio_paired_t ||
        method == M::bland_altman || method == M::mann_whitney || method == M::kolmogorov_smirnov_2sample ||
        method == M::wilcoxon_paired || method == M::roc || method == M::fisher || method == M::odds ||
        method == M::diagnostic_test || method == M::deming_regression ||
        method == M::logistic_regression || method == M::poisson_regression) {
        return std::min<std::size_t>(available, 2);
    }
    return available;
}

bool is_fit(Method method) {
    using M = Method;
    return polynomial_terms(method) || method == M::exponential_decay ||
           method == M::exponential_association || method == M::exponential_growth ||
           method == M::logistic_growth || method == M::gompertz_growth ||
           method == M::michaelis_menten || method == M::one_site_binding ||
           method == M::sine_wave || is_dose_response(method) || method == M::custom_curve ||
           is_distribution_fit(method) ||
           (method >= M::two_phase_decay && method <= M::linear_quadratic_survival);
}

bool is_polynomial_fit(Method method) { return polynomial_terms(method) != 0; }

std::vector<std::wstring> nonlinear_parameter_labels(Method method) {
    using M = Method;
    if (method == M::exponential_decay) return {L"Platô", L"Amplitude inicial", L"k"};
    if (method == M::two_phase_decay) return {L"Platô", L"Amplitude rápida", L"k rápido", L"Amplitude lenta", L"k lento"};
    if (method == M::exponential_association) return {L"Y0", L"Platô", L"k"};
    if (method == M::two_phase_association) return {L"Y0", L"Amplitude rápida", L"k rápido", L"Amplitude lenta", L"k lento"};
    if (method == M::plateau_then_decay) return {L"Y0", L"Platô", L"k", L"X0"};
    if (method == M::exponential_growth) return {L"Y0", L"k"};
    if (method == M::logistic_growth || method == M::gompertz_growth || method == M::exponential_plateau) return {L"YM", L"Y0", L"k"};
    if (method == M::beta_growth) return {L"YM", L"Te", L"Tm"};
    if (method == M::michaelis_menten) return {L"Vmax", L"Km"};
    if (method == M::allosteric_sigmoidal) return {L"Vmax", L"Khalf", L"h"};
    if (method == M::substrate_inhibition) return {L"Vmax", L"Km", L"Ki"};
    if (method == M::competitive_inhibition) return {L"Vmax", L"Km", L"Ki", L"[I]"};
    if (method == M::one_site_binding) return {L"Bmax", L"Kd"};
    if (method == M::one_site_total_ns) return {L"Bmax", L"Kd", L"NS", L"Fundo"};
    if (method == M::two_site_specific) return {L"BmaxHi", L"KdHi", L"BmaxLo", L"KdLo"};
    if (method == M::one_site_hill) return {L"Bmax", L"Kd", L"h"};
    if (method == M::one_site_competition) return {L"Platô inferior", L"Platô superior", L"log₁₀(IC50)"};
    if (method == M::two_site_competition) {
        return {L"Platô inferior", L"Platô superior", L"Fração alta afinidade", L"log₁₀(IC50) alto", L"log₁₀(IC50) baixo"};
    }
    if (method == M::sine_wave) return {L"Amplitude", L"Comprimento de onda", L"Fase"};
    if (method == M::damped_sine_wave) return {L"Amplitude", L"k", L"Comprimento de onda", L"Fase"};
    if (is_dose_response(method)) return {L"Platô à esquerda", L"Platô à direita", L"log₁₀(EC50)", L"Hill"};
    if (method == M::log_dose_response_3p) return {L"Platô à esquerda", L"Platô à direita", L"log₁₀(EC50)"};
    if (method == M::dose_response_5p) return {L"Platô à esquerda", L"Platô à direita", L"log₁₀(EC50)", L"Hill", L"Assimetria (S)"};
    if (method == M::bell_shaped_dose_response) {
        return {L"Platô 1", L"Vale", L"Platô 2", L"log₁₀(EC50) 1", L"log₁₀(EC50) 2", L"nH"};
    }
    if (method == M::biphasic_dose_response) {
        return {L"Platô à esquerda", L"Platô à direita", L"Fração", L"log₁₀(EC50) 1", L"log₁₀(EC50) 2", L"nH"};
    }
    if (method == M::line_through_origin) return {L"Inclinação"};
    if (method == M::segmental_linear) return {L"Intercepto 1", L"Inclinação 1", L"X0", L"Inclinação 2"};
    if (method == M::semilog_line) return {L"Intercepto", L"Inclinação"};
    if (method == M::linear_quadratic_survival) return {L"Y0", L"A", L"B"};
    if (method == M::gaussian) return {L"Amplitude", L"Média", L"DP"};
    if (method == M::two_gaussians) return {L"Amplitude 1", L"Média 1", L"DP 1", L"Amplitude 2", L"Média 2", L"DP 2"};
    if (method == M::lognormal) return {L"A", L"Média geométrica", L"DP geométrico"};
    if (method == M::lorentzian) return {L"Amplitude", L"Centro", L"Largura"};
    if (method == M::two_lorentzians) return {L"Amplitude 1", L"Centro 1", L"Largura 1", L"Amplitude 2", L"Centro 2", L"Largura 2"};
    if (method == M::cumulative_gaussian_count) return {L"Média", L"DP", L"N"};
    if (is_cumulative_gaussian(method)) return {L"Média", L"DP"};
    return {};
}

std::wstring fit_weighting_label(FitWeighting weighting) {
    static const std::array labels{
        L"Sem pesos", L"1/X", L"1/X²", L"1/|Y ajustado|", L"1/(Y ajustado)²", L"1/DP²"
    };
    return labels.at(static_cast<std::size_t>(weighting));
}

std::vector<SurvivalCurve> survival_curves(const Table& table, const std::vector<std::size_t>& cols) {
    std::vector<int> risks;
    const auto data = read_survival(table, cols, risks);
    std::vector<SurvivalCurve> curves;
    std::vector<double> survival(cols.size(), 1.);
    for (auto col : cols) curves.push_back({table.columns[col].name, {}});
    for (const auto& [time, at_time] : data) {
        std::vector<int> observed(cols.size()), censored(cols.size());
        for (auto status : at_time) {
            if (status.observed) ++observed[status.group];
            else ++censored[status.group];
        }
        for (std::size_t i = 0; i < cols.size(); ++i) if (observed[i] || censored[i]) {
            survival[i] *= 1 - observed[i] / static_cast<double>(risks[i]);
            curves[i].points.push_back({time, survival[i], risks[i], observed[i], censored[i]});
            risks[i] -= observed[i] + censored[i];
        }
    }
    return curves;
}

std::uint32_t add_simulation(Project& project, std::uint32_t source_id, std::wstring title, double sd, std::uint32_t seed) {
    const auto* source = project.find_table(source_id);
    require(source && !source->value_columns().empty(), "Selecione uma origem com colunas de valor.");
    require(!title.empty(), "Informe um nome para a simulação.");
    Table simulated;
    simulated.name = title;
    simulated.transform = TableTransform{source_id, TransformOperation::gaussian_noise, TransformTarget::values, sd, seed};
    calculate_transform(simulated, *source);
    simulated.id = project.id();
    const auto analysis_id = project.id();
    project.analyses.push_back({analysis_id, simulated.id, std::move(title), static_cast<unsigned>(Method::simulation)});
    project.tables.push_back(std::move(simulated));
    return analysis_id;
}

void regenerate_simulation(Project& project, std::uint32_t analysis_id) {
    const auto* analysis = project.find_analysis(analysis_id);
    require(analysis && analysis->method == static_cast<unsigned>(Method::simulation),
            "Selecione o resultado de uma simulação para regenerá-la.");
    const auto simulated = std::find_if(project.tables.begin(), project.tables.end(),
        [&](const auto& table) { return table.id == analysis->table; });
    require(simulated != project.tables.end() && simulated->transform &&
            simulated->transform->operation == TransformOperation::gaussian_noise,
            "A tabela da simulação está ausente.");
    ++simulated->transform->seed;
    project.refresh_transforms();
}

AnalysisResult analyze(const Table& table, const Analysis& command) {
    using M = Method;
    require(!command.comparisons || supports_multiple_comparisons(static_cast<M>(command.method)),
            "Este método de análise ainda não oferece comparações múltiplas.");
    const auto method = static_cast<M>(command.method);
    require(!command.frequency || method == M::frequency_distribution, "Configuração de frequência incompatível com o método.");
    if (method == M::simulation) {
        require(table.transform && table.transform->operation == TransformOperation::gaussian_noise,
                "A tabela da simulação está ausente.");
        AnalysisResult result;
        for (const auto& column : table.columns) result.headings.push_back(column.name);
        for (const auto& row : table.rows) {
            auto& destination = result.rows.emplace_back();
            for (const auto& cell : row) destination.push_back(cell.excluded ? L"" : cell.text);
        }
        result.note = table.transform_status + L" · DP = " + num(table.transform->parameter);
        return result;
    }
    const auto compatible = compatible_methods(table.kind);
    require(std::find(compatible.begin(), compatible.end(), method) != compatible.end(), "Método indisponível.");
    const auto model_parameters = nonlinear_parameter_labels(method).size();
    require(static_cast<unsigned>(command.weighting) <= static_cast<unsigned>(FitWeighting::inverse_sd_squared) &&
            (model_parameters || method == M::custom_curve || command.weighting == FitWeighting::uniform),
            "Ponderação inválida para este método.");
    require(!command.equation || method == M::custom_curve, "Use a equação com o método de ajuste personalizado.");
    require((command.shared_parameters >> model_parameters) == 0, "Parâmetros compartilhados inválidos para este método.");
    for (std::size_t i = 0; i < command.fixed_parameters.size(); ++i) if (command.fixed_parameters[i]) {
        const auto value = *command.fixed_parameters[i];
        require(i < model_parameters && !(command.shared_parameters & (1u << i)) && std::isfinite(value),
                "Parâmetro fixo inválido para este método.");
        const auto scale = parameter_scale(method, i);
        require(scale != ParameterScale::positive || value > 0., "O parâmetro fixo deve ser positivo.");
        require(scale != ParameterScale::geometric_deviation || value > 1., "O DP geométrico fixo deve ser maior que 1.");
        require(scale != ParameterScale::fraction || (value > 0. && value < 1.), "A fração fixa deve ficar entre 0 e 1.");
    }
    const auto& cols = command.columns;
    require(!cols.empty() && std::all_of(cols.begin(), cols.end(), [&](auto col) {
        return col < table.columns.size() && table.columns[col].role == Role::value;
    }), "Selecione colunas do tipo Valor.");
    if (method == M::describe) {
        AnalysisResult result{{L"Série", L"n", L"Média", L"Mediana", L"DP", L"EPM", L"Mínimo", L"Máximo",
                               L"IC95% inf.", L"IC95% sup.", L"Q1", L"Q3", L"IQR", L"CV (%)", L"Média geométrica"}};
        for (auto col : cols) {
            auto values = observed(numeric_column(table, col));
            std::sort(values.begin(), values.end());
            const auto s = summarize(values);
            const auto ci = s.n > 1 ? t_975(s.n - 1.) * s.sem() : nan;
            const auto q1 = percentile_sorted(values, .25);
            const auto q3 = percentile_sorted(values, .75);
            const auto iqr = q3 - q1;
            const auto cv = (s.n > 1 && s.mean != 0.) ? 100. * s.sd / std::abs(s.mean) : nan;
            double geom = nan;
            if (!values.empty() && values.front() > 0.) {
                double log_sum = 0.;
                for (auto v : values) log_sum += std::log(v);
                geom = std::exp(log_sum / values.size());
            }
            result.rows.push_back({table.columns[col].name, ntext(s.n), num(s.mean), num(median_sorted(values)),
                num(s.sd), num(s.sem()), num(values.empty() ? nan : values.front()),
                num(values.empty() ? nan : values.back()), num(s.mean - ci), num(s.mean + ci),
                num(q1), num(q3), num(iqr), num(cv), num(geom)});
        }
        return result;
    }
    if (method >= M::normality_tests && method <= M::row_statistics) {
        auto result = analyze_extra(table, command);
        if (command.comparisons) {
            if (method == M::brown_forsythe_anova) {
                std::vector<SampleSummary> bf_samples;
                for (auto col : cols) bf_samples.push_back(summarize(numeric_column(table, col)));
                result.comparisons = one_way_comparisons(table, cols, bf_samples, *command.comparisons);
            } else if (method == M::nested_one_way_anova) {
                require(command.comparisons->scope == ComparisonScope::groups,
                        "Use os grupos selecionados para comparações após ANOVA hierárquica.");
                const auto nested = nested_comparison_input(table, cols);
                std::vector<ComparisonBlock> blocks{{L"Grupos", {}}};
                for (std::size_t i = 0; i < nested.group_names.size(); ++i) {
                    blocks.front().levels.push_back({nested.group_names[i], nested.group_means[i],
                                                     1. / nested.group_counts[i], nested.df_error});
                }
                result.comparisons = compare_means(blocks, *command.comparisons, nested.ms_error, nested.df_error);
            }
        }
        return result;
    }
    if (method == M::one_sample || method == M::welch || method == M::student || method == M::paired ||
        method == M::nested_welch) return tests(table, method, cols, command.parameter);
    if (method == M::pearson || method == M::spearman) return correlation(table, method, cols);
    if (method == M::mann_whitney) return mann_whitney(table, cols);
    if (method == M::wilcoxon_one_sample || method == M::wilcoxon_paired) return signed_rank(table, method, cols, command.parameter);
    if (method == M::kruskal_wallis) return kruskal_wallis(table, cols, command.comparisons);
    if (method == M::friedman) return friedman(table, cols, command.comparisons);
    if (method == M::p_values) {
        return analyze_p_values(table, cols, command.comparisons.value_or(ComparisonOptions{ComparisonTest::benjamini_krieger_yekutieli}));
    }
    if (method == M::frequency_distribution) return summarize_frequency(table, cols, command.frequency.value_or(FrequencyOptions{}));
    if (method == M::roc) return roc_analysis(table, cols);
    if (method == M::two_way || method == M::three_way) return factorial(table, cols, method == M::three_way, command.comparisons);
    if (method == M::repeated_three_way || method == M::mixed_three_way) {
        require(command.parameter >= 1. && command.parameter <= 31. && std::trunc(command.parameter) == command.parameter,
                "Escolha quais fatores têm medidas repetidas.");
        const auto settings = static_cast<unsigned>(command.parameter), mask = settings & 7u;
        require(mask, "Escolha pelo menos um fator com medidas repetidas.");
        auto design = read_repeated_factorial(table, cols, mask);
        const auto incomplete = [&] {
            return std::any_of(design.cohorts.begin(), design.cohorts.end(), [&](const auto& cohort) {
                return cohort.size() != design.cohorts.front().size() ||
                    std::any_of(cohort.begin(), cohort.end(), [](const auto& subject) {
                        return std::any_of(subject.begin(), subject.end(), [](double value) { return !std::isfinite(value); });
                    });
            });
        };
        if (method == M::mixed_three_way || ((settings & 16u) && incomplete())) {
            return mixed_factorial(design, mask, settings & 8u);
        }
        return repeated_factorial(std::move(design), mask, settings & 8u);
    }
    if (method == M::repeated_both || method == M::repeated_both_gg ||
        method == M::mixed_both || method == M::mixed_both_gg) {
        auto design = read_crossed_measures(table, cols);
        if (method == M::mixed_both || method == M::mixed_both_gg) return crossed_mixed(design, method == M::mixed_both_gg);
        return crossed_anova(std::move(design), method == M::repeated_both_gg);
    }
    if (method == M::repeated_anova || method == M::repeated_rows || method == M::repeated_columns ||
        method == M::repeated_gg || method == M::repeated_rows_gg || method == M::repeated_columns_gg ||
        method == M::mixed_one_way || method == M::mixed_rows || method == M::mixed_columns) {
        return repeated(table, cols, method, command.comparisons);
    }
    if (method == M::welch_anova) return unequal_anova(table, cols, command.comparisons);
    if (method == M::multiple_linear) return multiple_regression(table, cols);
    if (method == M::rowwise_welch) return rowwise(table, cols);
    if (is_polynomial_fit(method) || method == M::area) {
        return fit_xy(table, method, cols, method != M::area && command.parameter == 1.);
    }
    if (is_fit(method)) return nonlinear(table, method, command);
    if (method == M::contingency || method == M::fisher || method == M::parts || method == M::odds) {
        return count_test(table, method, cols);
    }
    if (method == M::log_rank) return compare_survival(table, cols);
    if (method == M::kaplan_meier) {
        AnalysisResult result{{L"Grupo", L"Tempo", L"Sobrevivência", L"Em risco", L"Eventos", L"Censuras"}};
        for (const auto& curve : survival_curves(table, cols)) for (auto point : curve.points) {
            result.rows.push_back({curve.name, num(point.time), num(point.probability), ntext(point.risk),
                                   ntext(point.events), ntext(point.censored)});
        }
        require(!result.rows.empty(), "Não há observações de sobrevivência.");
        return result;
    }
    if (method == M::bland_altman) {
        require(cols.size() == 2, "Selecione duas colunas.");
        std::vector<double> deltas;
        Line points{L"Diferenças", {}};
        for (auto [x, y] : pairs(table, cols[0], cols[1])) {
            deltas.push_back(x - y);
            points.points.push_back({std::midpoint(x, y), x - y});
        }
        const auto s = summarize(deltas);
        require(s.n > 1, "São necessários ao menos dois pares completos.");
        const auto low = s.mean - 1.96 * s.sd, high = s.mean + 1.96 * s.sd;
        const auto [left, right] = std::minmax_element(points.points.begin(), points.points.end(),
            [](auto a, auto b) { return a.x < b.x; });
        const auto xmin = left->x, xmax = right->x;
        return {{L"n", L"Viés", L"DP", L"Limite inf.", L"Limite sup."},
                {{ntext(s.n), num(s.mean), num(s.sd), num(low), num(high)}},
                L"Diferença A − B. Limites de concordância de 95%.",
                {std::move(points), {L"Viés", {{xmin, s.mean}, {xmax, s.mean}}},
                 {L"Limite inferior", {{xmin, low}, {xmax, low}}}, {L"Limite superior", {{xmin, high}, {xmax, high}}}}};
    }
    require(cols.size() >= 2, "Selecione pelo menos duas amostras.");
    std::vector<SampleSummary> samples;
    for (auto col : cols) samples.push_back(summarize(numeric_column(table, col)));
    if (method == M::holm_welch) {
        struct Comparison { std::size_t a, b; TTest test; };
        std::vector<Comparison> comparisons;
        std::vector<double> probabilities;
        for (std::size_t a = 0; a < cols.size(); ++a) for (std::size_t b = a + 1; b < cols.size(); ++b) {
            comparisons.push_back({a, b, two_sample(samples[a], samples[b], false)});
            probabilities.push_back(comparisons.back().test.p);
        }
        const auto adjusted = holm_adjust(probabilities);
        AnalysisResult result{{L"Série A", L"Série B", L"Diferença", L"t", L"gl", L"p", L"p de Holm"}};
        for (std::size_t i = 0; i < comparisons.size(); ++i) {
            const auto& c = comparisons[i];
            result.rows.push_back({table.columns[cols[c.a]].name, table.columns[cols[c.b]].name,
                num(c.test.delta), num(c.test.t), num(c.test.df), num(c.test.p), num(adjusted[i])});
        }
        return result;
    }
    std::size_t n = 0;
    double grand_sum = 0, within = 0, between = 0;
    for (const auto& s : samples) {
        require(s.n >= 2, "Cada grupo precisa de ao menos dois valores.");
        n += s.n;
        grand_sum += s.mean * s.n;
        within += (s.n - 1) * s.sd * s.sd;
    }
    const auto grand = grand_sum / n;
    for (const auto& s : samples) between += s.n * (s.mean - grand) * (s.mean - grand);
    const auto d1 = cols.size() - 1, d2 = n - cols.size();
    const auto f = quotient(between / d1, within / d2);
    const auto p = std::isnan(f) ? nan : beta(d2 / 2., d1 / 2., d2 / (d2 + d1 * f));
    AnalysisResult result{{L"Fonte", L"SQ", L"gl", L"QM", L"F", L"p"},
                          {{L"Entre grupos", num(between), ntext(d1), num(between / d1), num(f), num(p)},
                           {L"Resíduo", num(within), ntext(d2), num(within / d2), L"", L""}}};
    if (command.comparisons) result.comparisons = one_way_comparisons(table, cols, samples, *command.comparisons, within / d2, d2);
    return result;
}

}
