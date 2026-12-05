#include "analysis_extra.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <numbers>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace graphium {
namespace {

constexpr double tiny = 1e-300;
constexpr double tol = 2e-14;
constexpr double nan = std::numeric_limits<double>::quiet_NaN();
constexpr double sqrt_two = std::numbers::sqrt2_v<double>;
constexpr double z_975 = 1.9599639845400542;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

std::wstring ntext(std::size_t count) { return std::to_wstring(count); }
std::wstring num(double value) { return number_text(value); }

double quotient(double numerator, double denominator) {
    if (denominator > 0.) return numerator / denominator;
    return numerator == 0. ? nan : std::copysign(std::numeric_limits<double>::infinity(), numerator);
}

double analysis_cell(const Table& table, std::size_t row, std::size_t col) {
    const auto& cell = table.at(row, col);
    return cell.excluded ? nan : number(cell.text).value_or(nan);
}

std::vector<double> observed(std::vector<double> values) {
    std::erase_if(values, [](double x) { return !std::isfinite(x); });
    return values;
}

std::vector<std::pair<double, double>> pairs(const Table& t, std::size_t a, std::size_t b) {
    const auto x = numeric_column(t, a);
    const auto y = numeric_column(t, b);
    std::vector<std::pair<double, double>> result;
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (std::isfinite(x[i]) && std::isfinite(y[i])) result.emplace_back(x[i], y[i]);
    }
    return result;
}

double median_sorted(const std::vector<double>& sorted) {
    if (sorted.empty()) return nan;
    const auto middle = sorted.size() / 2;
    return sorted.size() % 2 ? sorted[middle] : 0.5 * (sorted[middle - 1] + sorted[middle]);
}

double beta_fraction(double a, double b, double x) {
    const auto avoid_zero = [](double v) { return std::abs(v) < tiny ? std::copysign(tiny, v) : v; };
    double c = 1.;
    double d = 1. / avoid_zero(1. - (a + b) * x / (a + 1.));
    double result = d;
    for (int m = 1; m <= 512; ++m) {
        const double two = 2.0 * m;
        const auto next = [&](double coefficient) {
            d = 1. / avoid_zero(1. + coefficient * d);
            c = avoid_zero(1. + coefficient / c);
            return d * c;
        };
        result *= next(m * (b - m) * x / ((a + two - 1.) * (a + two)));
        const double delta = next(-(a + m) * (a + b + m) * x / ((a + two) * (a + two + 1.)));
        result *= delta;
        if (std::abs(delta - 1.) <= tol) break;
    }
    return result;
}

double beta_cdf(double a, double b, double x) {
    if (x <= 0.) return 0.;
    if (x >= 1.) return 1.;
    const double weight = std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) +
                                   a * std::log(x) + b * std::log1p(-x));
    if (x < (a + 1.) / (a + b + 2.)) return std::clamp(weight * beta_fraction(a, b, x) / a, 0., 1.);
    return std::clamp(1. - weight * beta_fraction(b, a, 1. - x) / b, 0., 1.);
}

double gamma_tail(double a, double x) {
    if (std::isnan(x) || !(a > 0.)) return nan;
    if (x <= 0.) return 1.;
    if (!std::isfinite(x)) return 0.;
    const double scale = std::exp(a * std::log(x) - x - std::lgamma(a));
    if (x < a + 1.) {
        double term = 1. / a;
        double sum = term;
        for (int n = 1; n < 4096; ++n) {
            term *= x / (a + n);
            sum += term;
            if (std::abs(term) <= tol * std::abs(sum)) break;
        }
        return std::clamp(1. - scale * sum, 0., 1.);
    }
    double b = x + 1. - a;
    double c = 1. / tiny;
    double d = 1. / b;
    double h = d;
    for (int n = 1; n < 4096; ++n) {
        const double an = n * (a - n);
        b += 2.;
        d = 1. / std::max(tiny, an * d + b);
        c = std::max(tiny, b + an / c);
        const double delta = d * c;
        h *= delta;
        if (std::abs(delta - 1.) < tol) break;
    }
    return std::clamp(scale * h, 0., 1.);
}

double f_tail(double f, double df1, double df2) {
    if (std::isnan(f) || !(df1 > 0.) || !(df2 > 0.)) return nan;
    if (f <= 0.) return 1.;
    if (!std::isfinite(f)) return 0.;
    return beta_cdf(df2 / 2., df1 / 2., df2 / (df2 + df1 * f));
}

double p_student(double t, double df) {
    if (std::isnan(t) || !(df > 0.)) return nan;
    return beta_cdf(df / 2., 0.5, df / (df + t * t));
}

template<class Survival>
double upper_critical(const Survival& survival, double tail) {
    double low = 0., high = 4.;
    while (survival(high) > tail && high < 1e12) high *= 2.;
    for (int i = 0; i < 48; ++i) {
        const double mid = 0.5 * (low + high);
        if (survival(mid) > tail) low = mid;
        else high = mid;
    }
    return 0.5 * (low + high);
}

double t_critical(double two_tailed_alpha, double df) {
    if (!(df > 0.) || !(two_tailed_alpha > 0. && two_tailed_alpha < 1.)) return nan;
    return upper_critical([&](double v) { return p_student(v, df); }, two_tailed_alpha);
}

double t_975(double df) { return t_critical(0.05, df); }

double normal_survival(double z) { return 0.5 * std::erfc(z / sqrt_two); }
double normal_cdf(double z) { return 0.5 * std::erfc(-z / sqrt_two); }
double normal_pdf(double z) { return std::exp(-0.5 * z * z) / std::sqrt(2. * std::numbers::pi_v<double>); }

double normal_quantile(double p) {
    if (!(p > 0. && p < 1.)) {
        if (p <= 0.) return -std::numeric_limits<double>::infinity();
        if (p >= 1.) return std::numeric_limits<double>::infinity();
        return nan;
    }
    const bool lower = p < 0.5;
    const double q = lower ? p : 1. - p;
    const double t = std::sqrt(-2. * std::log(q));
    double z = t - (2.515517 + 0.802853 * t + 0.010328 * t * t) /
                       (1. + 1.432788 * t + 0.189269 * t * t + 0.001308 * t * t * t);
    for (int iter = 0; iter < 4; ++iter) {
        const double err = normal_survival(z) - q;
        const double pdf = normal_pdf(z);
        if (!(pdf > 0.)) break;
        const double denom = pdf - 0.5 * z * err;
        z += err / (denom != 0. ? denom : pdf);
    }
    return lower ? -z : z;
}

double log_choose(double n, double k) {
    return std::lgamma(n + 1.) - std::lgamma(k + 1.) - std::lgamma(n - k + 1.);
}

std::vector<double> solve_linear(std::vector<std::vector<double>> a, std::vector<double> b) {
    const auto n = a.size();
    for (std::size_t j = 0; j < n; ++j) {
        auto pivot = j;
        for (std::size_t i = j + 1; i < n; ++i) {
            if (std::abs(a[i][j]) > std::abs(a[pivot][j])) pivot = i;
        }
        require(std::isfinite(a[pivot][j]) && std::abs(a[pivot][j]) > 1e-13,
                "O modelo não tem informação suficiente para o cálculo.");
        std::swap(a[j], a[pivot]);
        std::swap(b[j], b[pivot]);
        const double diag = a[j][j];
        for (std::size_t k = j; k < n; ++k) a[j][k] /= diag;
        b[j] /= diag;
        for (std::size_t i = 0; i < n; ++i) {
            if (i == j) continue;
            const double factor = a[i][j];
            for (std::size_t k = j; k < n; ++k) a[i][k] -= factor * a[j][k];
            b[i] -= factor * b[j];
        }
    }
    return b;
}

std::vector<double> ranks_avg(const std::vector<double>& values) {
    std::vector<std::size_t> order(values.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](auto a, auto b) { return values[a] < values[b]; });
    std::vector<double> result(values.size());
    for (std::size_t i = 0; i < order.size();) {
        std::size_t next = i + 1;
        while (next < order.size() && values[order[i]] == values[order[next]]) ++next;
        const double rank = 0.5 * (i + next + 1);
        while (i < next) result[order[i++]] = rank;
    }
    return result;
}

std::pair<double, double> wilson_ci(double k, double n) {
    if (!(n > 0.)) return {nan, nan};
    const double p = k / n;
    const double z2 = z_975 * z_975;
    const double denom = 1. + z2 / n;
    const double center = (p + z2 / (2. * n)) / denom;
    const double half = (z_975 * std::sqrt(p * (1. - p) / n + z2 / (4. * n * n))) / denom;
    return {std::max(0., center - half), std::min(1., center + half)};
}

// ---------------------------------------------------------------------------
// 1. Normality & Lognormality Tests (with Q-Q coordinates)
// ---------------------------------------------------------------------------

std::pair<double, double> shapiro_wilk(const std::vector<double>& sorted, const SampleSummary& s) {
    const auto n = sorted.size();
    if (n < 3 || n > 5000 || !(s.sd > 0.)) return {nan, nan};
    const double ss = (n - 1) * s.sd * s.sd;
    if (!(ss > 0.)) return {nan, nan};

    std::vector<double> m(n);
    double sum_m2 = 0.;
    for (std::size_t i = 0; i < n; ++i) {
        m[i] = normal_quantile((i + 1. - 0.375) / (n + 0.25));
        sum_m2 += m[i] * m[i];
    }

    std::vector<double> a(n, 0.);
    if (n == 3) {
        a[0] = -1. / std::numbers::sqrt2;
        a[1] = 0.;
        a[2] = 1. / std::numbers::sqrt2;
    } else {
        const double u = 1. / std::sqrt(static_cast<double>(n));
        const double inv_sqrt_m = 1. / std::sqrt(sum_m2);
        const auto poly = [&](double c0, double c1, double c2, double c3, double c4, double c5) {
            return c0 + u * (c1 + u * (c2 + u * (c3 + u * (c4 + u * c5))));
        };
        const double an = poly(m[n - 1] * inv_sqrt_m, 0.221157, -0.147981, -2.071190, 4.434685, -2.706056);
        a[n - 1] = an;
        a[0] = -an;
        double phi_num = sum_m2 - 2. * m[n - 1] * m[n - 1];
        double phi_den = 1. - 2. * an * an;
        std::size_t start = 1, end = n - 1;
        if (n > 5) {
            const double an1 = poly(m[n - 2] * inv_sqrt_m, 0.042981, -0.293762, -1.752461, 5.682633, -3.582633);
            a[n - 2] = an1;
            a[1] = -an1;
            phi_num -= 2. * m[n - 2] * m[n - 2];
            phi_den -= 2. * an1 * an1;
            start = 2;
            end = n - 2;
        }
        const double phi_sqrt = std::sqrt(std::max(1e-30, phi_num / std::max(1e-30, phi_den)));
        for (std::size_t i = start; i < end; ++i) a[i] = m[i] / phi_sqrt;
    }

    double num_sum = 0.;
    for (std::size_t i = 0; i < n; ++i) num_sum += a[i] * sorted[i];
    const double w = std::clamp((num_sum * num_sum) / ss, 0., 1.);

    double p = nan;
    if (n == 3) {
        p = std::clamp(6. / std::numbers::pi * std::asin(std::sqrt(std::max(0.75, w))) - 2., 0., 1.);
    } else if (n <= 11) {
        const double dn = static_cast<double>(n);
        const double gamma = 0.459 * dn - 2.273;
        const double lw = std::log(std::max(1e-300, 1. - w));
        if (gamma - lw <= 0.) {
            p = 0.;
        } else {
            const double y = -std::log(gamma - lw);
            const double mu = -0.0006714 * dn * dn * dn + 0.025054 * dn * dn - 0.39978 * dn + 0.5440;
            const double sigma = std::exp(-0.0020322 * dn * dn * dn + 0.062767 * dn * dn - 0.77857 * dn + 1.3822);
            p = normal_survival((y - mu) / sigma);
        }
    } else {
        const double x = std::log(static_cast<double>(n));
        const double y = std::log(std::max(1e-300, 1. - w));
        const double mu = 0.0038915 * x * x * x - 0.083751 * x * x - 0.31082 * x - 1.5861;
        const double sigma = std::exp(0.0030302 * x * x - 0.082676 * x - 0.4803);
        p = normal_survival((y - mu) / sigma);
    }
    return {w, p};
}

std::pair<double, double> dagostino_pearson(const std::vector<double>& sorted, const SampleSummary& s) {
    const auto n = sorted.size();
    if (n < 8 || !(s.sd > 0.)) return {nan, nan};
    const double dn = static_cast<double>(n);
    double m2 = 0., m3 = 0., m4 = 0.;
    for (double x : sorted) {
        const double d = x - s.mean;
        const double d2 = d * d;
        m2 += d2;
        m3 += d2 * d;
        m4 += d2 * d2;
    }
    m2 /= dn;
    m3 /= dn;
    m4 /= dn;
    if (!(m2 > 0.)) return {nan, nan};

    const double g1 = m3 / std::pow(m2, 1.5);
    const double y = g1 * std::sqrt((dn + 1.) * (dn + 3.) / (6. * (dn - 2.)));
    const double beta2 = 3. * (dn * dn + 27. * dn - 70.) * (dn + 1.) * (dn + 3.) /
                         ((dn - 2.) * (dn + 5.) * (dn + 7.) * (dn + 9.));
    const double w2 = -1. + std::sqrt(std::max(0., 2. * (beta2 - 1.)));
    const double delta = 1. / std::sqrt(std::max(1e-30, std::log(std::sqrt(std::max(1. + 1e-12, w2)))));
    const double alpha = std::sqrt(2. / std::max(1e-30, w2 - 1.));
    const double z1 = delta * std::asinh(y / alpha);

    const double b2 = m4 / (m2 * m2);
    const double eb2 = 3. * (dn - 1.) / (dn + 1.);
    const double var_b2 = 24. * dn * (dn - 2.) * (dn - 3.) /
                          ((dn + 1.) * (dn + 1.) * (dn + 3.) * (dn + 5.));
    const double xk = (b2 - eb2) / std::sqrt(var_b2);
    const double sqrt_b1 = (6. * (dn * dn - 5. * dn + 2.) / ((dn + 7.) * (dn + 9.))) *
                           std::sqrt(6. * (dn + 3.) * (dn + 5.) / (dn * (dn - 2.) * (dn - 3.)));
    const double a = 6. + (8. / sqrt_b1) * (2. / sqrt_b1 + std::sqrt(1. + 4. / (sqrt_b1 * sqrt_b1)));
    const double term = (1. - 2. / a) / (1. + xk * std::sqrt(2. / std::max(1e-30, a - 4.)));
    const double z2 = (1. - 2. / (9. * a) - std::cbrt(term)) / std::sqrt(2. / (9. * a));

    const double k2 = z1 * z1 + z2 * z2;
    return {k2, gamma_tail(1.0, 0.5 * k2)};
}

std::pair<double, double> anderson_darling(const std::vector<double>& sorted, const SampleSummary& s) {
    const auto n = sorted.size();
    if (n < 5 || !(s.sd > 0.)) return {nan, nan};
    const double dn = static_cast<double>(n);
    std::vector<double> cdfs(n);
    for (std::size_t i = 0; i < n; ++i) {
        cdfs[i] = std::clamp(normal_cdf((sorted[i] - s.mean) / s.sd), 1e-15, 1. - 1e-15);
    }
    double sum = 0.;
    for (std::size_t i = 0; i < n; ++i) {
        sum += (2. * i + 1.) * (std::log(cdfs[i]) + std::log(1. - cdfs[n - 1 - i]));
    }
    const double a2 = std::max(0., -dn - sum / dn);
    const double a2_star = a2 * (1. + 0.75 / dn + 2.25 / (dn * dn));
    double p = 1.;
    if (a2_star >= 0.6) {
        p = std::exp(1.2937 - 5.709 * a2_star + 0.0186 * a2_star * a2_star);
    } else if (a2_star > 0.34) {
        p = std::exp(0.9177 - 4.279 * a2_star - 1.38 * a2_star * a2_star);
    } else if (a2_star > 0.20) {
        p = 1. - std::exp(-8.318 + 42.796 * a2_star - 59.938 * a2_star * a2_star);
    } else {
        p = 1. - std::exp(-13.436 + 101.14 * a2_star - 223.73 * a2_star * a2_star);
    }
    return {a2_star, std::clamp(p, 0., 1.)};
}

std::pair<double, double> lilliefors_ks(const std::vector<double>& sorted, const SampleSummary& s) {
    const auto n = sorted.size();
    if (n < 5 || !(s.sd > 0.)) return {nan, nan};
    const double dn = static_cast<double>(n);
    double d_stat = 0.;
    for (std::size_t i = 0; i < n; ++i) {
        const double f = normal_cdf((sorted[i] - s.mean) / s.sd);
        d_stat = std::max(d_stat, std::max((i + 1.) / dn - f, f - i / dn));
    }
    const double b1 = n <= 100 ? dn : 100.;
    const double d_adj = n <= 100 ? d_stat : d_stat * std::pow(dn / 100., 0.49);
    const double exp_arg = -7.01256 * d_adj * d_adj * (b1 + 2.78019) +
                           2.99587 * d_adj * std::sqrt(b1 + 2.78019) -
                           0.122119 + 0.974598 / std::sqrt(b1) + 1.67997 / b1;
    // Dallal-Wilkinson formula peaks near d_adj ~= 0.299 / sqrt(b1 + 2.78); for smaller d_adj, p > 0.10.
    const double peak_d = 2.99587 / (2. * 7.01256 * std::sqrt(b1 + 2.78019));
    double p = d_adj <= peak_d ? 1. : std::clamp(std::exp(exp_arg), 0., 1.);
    return {d_stat, p};
}

AnalysisResult run_normality_tests(const Table& table, const std::vector<std::size_t>& cols, bool lognormal) {
    AnalysisResult result{{L"Série", L"Teste", L"Estatística", L"p", L"Passou (α=0,05)", L"n"}};
    std::wstring notes;
    const auto append_note = [&](std::wstring_view msg) {
        if (!notes.empty()) notes += L" · ";
        notes += msg;
    };
    for (auto col : cols) {
        const auto& cname = table.columns[col].name;
        auto values = observed(numeric_column(table, col));
        if (lognormal) {
            if (std::any_of(values.begin(), values.end(), [](double v) { return v <= 0.; })) {
                for (const wchar_t* tname : {L"Shapiro–Wilk (W)", L"D'Agostino–Pearson (K²)", L"Anderson–Darling (A²*)", L"Kolmogorov–Smirnov (D)"}) {
                    result.rows.push_back({cname, tname, L"N/D", L"N/D", L"N/D", ntext(values.size())});
                }
                append_note(cname + L": lognormalidade exige Y > 0");
                continue;
            }
            for (double& v : values) v = std::log(v);
        }
        std::sort(values.begin(), values.end());
        const auto s = summarize(values);
        if (s.n < 3 || !(s.sd > 0.)) {
            for (const wchar_t* tname : {L"Shapiro–Wilk (W)", L"D'Agostino–Pearson (K²)", L"Anderson–Darling (A²*)", L"Kolmogorov–Smirnov (D)"}) {
                result.rows.push_back({cname, tname, L"N/D", L"N/D", L"N/D", ntext(s.n)});
            }
            append_note(cname + (s.n < 3 ? L": n < 3 insuficiente" : L": amostra constante (DP = 0)"));
            continue;
        }
        const auto add_test = [&](const wchar_t* label, std::pair<double, double> stat_p, bool valid, const wchar_t* reason) {
            if (!valid || !std::isfinite(stat_p.first)) {
                result.rows.push_back({cname, label, L"N/D", L"N/D", L"N/D", ntext(s.n)});
                if (reason) append_note(cname + L": " + reason);
            } else {
                result.rows.push_back({cname, label, num(stat_p.first), num(stat_p.second),
                                       stat_p.second >= 0.05 ? L"Sim" : L"Não", ntext(s.n)});
            }
        };
        add_test(L"Shapiro–Wilk (W)", shapiro_wilk(values, s), s.n >= 3 && s.n <= 5000, L"Shapiro–Wilk requer 3 ≤ n ≤ 5000");
        add_test(L"D'Agostino–Pearson (K²)", dagostino_pearson(values, s), s.n >= 8, nullptr);
        add_test(L"Anderson–Darling (A²*)", anderson_darling(values, s), s.n >= 5, nullptr);
        add_test(L"Kolmogorov–Smirnov (D)", lilliefors_ks(values, s), s.n >= 5, nullptr);

        Line qq{cname, {}};
        qq.points.reserve(values.size());
        for (std::size_t i = 0; i < values.size(); ++i) {
            const double p = (i + 1. - 0.375) / (values.size() + 0.25);
            qq.points.push_back({normal_quantile(p), values[i]});
        }
        result.curves.push_back(std::move(qq));
    }
    result.note = lognormal ? L"Testes de lognormalidade (ln Y). " : L"Testes de normalidade (escala original). ";
    result.note += L"Q–Q normal vinculado com quantis teóricos de Blom.";
    if (!notes.empty()) result.note += L" Observações: " + notes + L".";
    return result;
}

// ---------------------------------------------------------------------------
// 2. Identify Outliers (ROUT, Grubbs, Iterative Grubbs)
// ---------------------------------------------------------------------------

struct OutlierItem {
    std::size_t row;
    std::size_t col;
    double value;
    double statistic;
    double p_or_crit;
};

struct OutlierColumnReport {
    std::size_t col;
    std::size_t total_n;
    std::wstring method_name;
    std::vector<OutlierItem> outliers;
    SampleSummary cleaned;
};

std::vector<OutlierColumnReport> detect_outliers(const Table& table, const std::vector<std::size_t>& cols, double parameter) {
    const bool grubbs = parameter == -1.;
    const bool iterative_grubbs = parameter == -2.;
    const double q_percent = (grubbs || iterative_grubbs) ? 0. : (parameter == 0. ? 1. : parameter);
    if (!grubbs && !iterative_grubbs) {
        require(q_percent > 0. && q_percent < 100., "Informe Q entre 0 e 100% para o método ROUT.");
    }

    std::vector<OutlierColumnReport> reports;
    for (auto col : cols) {
        struct Entry { std::size_t row; double val; };
        std::vector<Entry> entries;
        for (std::size_t r = 0; r < table.rows.size(); ++r) {
            const double v = analysis_cell(table, r, col);
            if (std::isfinite(v)) entries.push_back({r, v});
        }
        require(entries.size() >= 3, "Cada coluna precisa de ao menos 3 observações para identificar outliers.");

        OutlierColumnReport report{col, entries.size(),
            grubbs ? L"Grubbs (α=0,05)" : iterative_grubbs ? L"Grubbs iterativo (α=0,05)" : L"ROUT (Q=" + num(q_percent) + L"%)"};
        std::vector<bool> flagged(entries.size(), false);

        if (grubbs || iterative_grubbs) {
            std::vector<std::size_t> active(entries.size());
            std::iota(active.begin(), active.end(), 0);
            while (active.size() >= 3) {
                std::vector<double> vals;
                vals.reserve(active.size());
                for (auto idx : active) vals.push_back(entries[idx].val);
                const auto s = summarize(vals);
                if (!(s.sd > 0.)) break;
                std::size_t max_pos = 0;
                double max_dev = 0.;
                for (std::size_t i = 0; i < active.size(); ++i) {
                    const double dev = std::abs(entries[active[i]].val - s.mean);
                    if (dev > max_dev) { max_dev = dev; max_pos = i; }
                }
                const double g = max_dev / s.sd;
                const double n = static_cast<double>(active.size());
                const double t_crit = t_critical(0.05 / n, n - 2.);
                const double t2 = t_crit * t_crit;
                const double g_crit = ((n - 1.) / std::sqrt(n)) * std::sqrt(t2 / (n - 2. + t2));
                if (g > g_crit) {
                    const auto entry_idx = active[max_pos];
                    flagged[entry_idx] = true;
                    report.outliers.push_back({entries[entry_idx].row, col, entries[entry_idx].val, g, g_crit});
                    active.erase(active.begin() + static_cast<std::ptrdiff_t>(max_pos));
                    if (!iterative_grubbs) break;
                } else {
                    break;
                }
            }
        } else {
            const auto n = entries.size();
            std::vector<double> sorted_vals;
            sorted_vals.reserve(n);
            for (const auto& e : entries) sorted_vals.push_back(e.val);
            std::sort(sorted_vals.begin(), sorted_vals.end());
            const double med = median_sorted(sorted_vals);
            std::vector<double> abs_devs(n);
            for (std::size_t i = 0; i < n; ++i) abs_devs[i] = std::abs(entries[i].val - med);
            auto sorted_devs = abs_devs;
            std::sort(sorted_devs.begin(), sorted_devs.end());
            const double mad = median_sorted(sorted_devs);
            double scale = 1.4826 * mad * std::sqrt(static_cast<double>(n) / (n - 1.));
            if (!(scale > 0.)) {
                const double mean_ad = std::accumulate(abs_devs.begin(), abs_devs.end(), 0.) / n;
                scale = 1.2533141373155 * mean_ad * std::sqrt(static_cast<double>(n) / (n - 1.));
            }
            if (scale > 0.) {
                std::vector<double> pvals(n);
                std::vector<std::size_t> order(n);
                for (std::size_t i = 0; i < n; ++i) {
                    const double t = abs_devs[i] / scale;
                    pvals[i] = p_student(t, static_cast<double>(n - 1));
                    order[i] = i;
                }
                std::sort(order.begin(), order.end(), [&](auto a, auto b) { return pvals[a] < pvals[b]; });
                const double q_thresh = q_percent / 100.;
                std::optional<std::size_t> cutoff;
                for (std::size_t k = 0; k < n; ++k) {
                    const double bh_limit = q_thresh * static_cast<double>(k + 1) / n;
                    if (pvals[order[k]] <= bh_limit) cutoff = k;
                }
                if (cutoff) {
                    for (std::size_t k = 0; k <= *cutoff; ++k) {
                        const auto idx = order[k];
                        flagged[idx] = true;
                        report.outliers.push_back({entries[idx].row, col, entries[idx].val,
                                                   abs_devs[idx] / scale, pvals[idx]});
                    }
                }
            }
        }

        std::vector<double> clean_vals;
        for (std::size_t i = 0; i < entries.size(); ++i) {
            if (!flagged[i]) clean_vals.push_back(entries[i].val);
        }
        report.cleaned = summarize(clean_vals);
        reports.push_back(std::move(report));
    }
    return reports;
}

AnalysisResult run_identify_outliers(const Table& table, const std::vector<std::size_t>& cols, double parameter) {
    const auto reports = detect_outliers(table, cols, parameter);
    AnalysisResult result{{L"Série", L"Linha / Tipo", L"Valor / Resumo", L"Estatística / Média limpa",
                           L"p ou G crit. / DP limpo", L"Status"}};
    std::size_t total_outliers = 0;
    for (const auto& rep : reports) {
        const auto& cname = table.columns[rep.col].name;
        total_outliers += rep.outliers.size();
        result.rows.push_back({
            cname,
            L"Resumo (" + rep.method_name + L")",
            L"n=" + ntext(rep.total_n) + L" · Outliers=" + ntext(rep.outliers.size()),
            num(rep.cleaned.mean),
            num(rep.cleaned.sd),
            rep.outliers.empty() ? L"Sem outliers" : L"Outliers detectados"
        });
        for (const auto& out : rep.outliers) {
            result.rows.push_back({
                cname,
                table.row_label(out.row),
                num(out.value),
                num(out.statistic),
                num(out.p_or_crit),
                L"Outlier"
            });
        }
    }
    result.note = L"Total de outliers detectados: " + ntext(total_outliers) +
                  L". Você pode gerar uma tabela limpa com estes pontos marcados como excluídos.";
    return result;
}

// ---------------------------------------------------------------------------
// 3. Two-Sample Kolmogorov–Smirnov
// ---------------------------------------------------------------------------

AnalysisResult run_ks_2sample(const Table& table, const std::vector<std::size_t>& cols) {
    require(cols.size() == 2, "Selecione exatamente duas amostras.");
    auto a = observed(numeric_column(table, cols[0]));
    auto b = observed(numeric_column(table, cols[1]));
    require(a.size() >= 2 && b.size() >= 2, "Cada amostra precisa de ao menos dois valores.");
    std::sort(a.begin(), a.end());
    std::sort(b.begin(), b.end());
    const double n1 = static_cast<double>(a.size()), n2 = static_cast<double>(b.size());
    std::size_t i = 0, j = 0;
    double d_max = 0.;
    while (i < a.size() || j < b.size()) {
        const double x = i == a.size() ? b[j] : j == b.size() ? a[i] : std::min(a[i], b[j]);
        while (i < a.size() && a[i] == x) ++i;
        while (j < b.size() && b[j] == x) ++j;
        d_max = std::max(d_max, std::abs(i / n1 - j / n2));
    }
    const double ne = (n1 * n2) / (n1 + n2);
    const double sqrt_ne = std::sqrt(ne);
    const double lambda = (sqrt_ne + 0.12 + 0.11 / sqrt_ne) * d_max;
    double p = 1.;
    if (lambda > 0.) {
        double sum = 0.;
        for (int k = 1; k <= 200; ++k) {
            const double term = std::exp(-2. * k * k * lambda * lambda);
            sum += (k % 2 ? 1. : -1.) * term;
            if (term < 1e-16) break;
        }
        p = std::clamp(2. * sum, 0., 1.);
    }
    return {{L"Série A", L"Série B", L"n₁", L"n₂", L"D", L"p bilateral"},
            {{table.columns[cols[0]].name, table.columns[cols[1]].name,
              ntext(a.size()), ntext(b.size()), num(d_max), num(p)}},
            L"Teste de Kolmogorov–Smirnov para duas amostras (valor p assintótico de Smirnov)."};
}

// ---------------------------------------------------------------------------
// 4. Ratio Paired t-Test
// ---------------------------------------------------------------------------

AnalysisResult run_ratio_paired_t(const Table& table, const std::vector<std::size_t>& cols) {
    require(cols.size() == 2, "Selecione exatamente duas colunas pareadas.");
    const auto data = pairs(table, cols[0], cols[1]);
    require(data.size() >= 2, "São necessários ao menos dois pares completos.");
    std::vector<double> logs_a, logs_b, diffs;
    logs_a.reserve(data.size());
    logs_b.reserve(data.size());
    diffs.reserve(data.size());
    for (const auto& [a, b] : data) {
        require(a > 0. && b > 0., "O teste t pareado por razão exige valores estritamente positivos.");
        const double la = std::log(a), lb = std::log(b);
        logs_a.push_back(la);
        logs_b.push_back(lb);
        diffs.push_back(lb - la);
    }
    const auto s = summarize(diffs);
    const double df = static_cast<double>(s.n - 1);
    const double sem = s.sem();
    const double t = s.mean == 0. ? 0. : quotient(s.mean, sem);
    const double p = p_student(t, df);
    const double half = t_975(df) * sem;
    const double geom_ratio = std::exp(s.mean);
    const double ci_low = std::exp(s.mean - half);
    const double ci_high = std::exp(s.mean + half);

    const auto sa = summarize(logs_a), sb = summarize(logs_b);
    double r = nan;
    if (sa.n >= 3 && sa.sd > 0. && sb.sd > 0.) {
        double cov = 0.;
        for (std::size_t i = 0; i < sa.n; ++i) cov += (logs_a[i] - sa.mean) * (logs_b[i] - sb.mean);
        r = std::clamp(cov / ((sa.n - 1) * sa.sd * sb.sd), -1., 1.);
    }
    const auto label = table.columns[cols[1]].name + L" / " + table.columns[cols[0]].name;
    return {{L"Razão", L"n", L"Média geom. razão", L"IC95% inf.", L"IC95% sup.", L"t", L"gl", L"p bilateral", L"r pareamento"},
            {{label, ntext(s.n), num(geom_ratio), num(ci_low), num(ci_high), num(t), num(df), num(p), num(r)}},
            L"Teste t pareado sobre ln(B / A). Média geométrica e intervalo de 95% da razão."};
}

// ---------------------------------------------------------------------------
// 5. Brown–Forsythe ANOVA
// ---------------------------------------------------------------------------

AnalysisResult run_brown_forsythe_anova(const Table& table, const std::vector<std::size_t>& cols) {
    require(cols.size() >= 2, "Selecione pelo menos duas amostras independentes.");
    std::vector<SampleSummary> samples;
    std::vector<std::vector<double>> raw_groups;
    std::size_t count = 0;
    double grand = 0.;
    for (auto col : cols) {
        auto vals = observed(numeric_column(table, col));
        const auto s = summarize(vals);
        require(s.n >= 2 && s.sd > 0., "Cada grupo precisa de ao menos dois valores e variância positiva.");
        count += s.n;
        grand = std::lerp(grand, s.mean, static_cast<double>(s.n) / count);
        samples.push_back(s);
        std::sort(vals.begin(), vals.end());
        raw_groups.push_back(std::move(vals));
    }
    const double df1 = static_cast<double>(cols.size() - 1);
    double between = 0., var_sum = 0., sq_var_sum = 0.;
    for (const auto& s : samples) {
        const double diff = s.mean - grand;
        const double v = (1. - static_cast<double>(s.n) / count) * s.sd * s.sd;
        between += s.n * diff * diff;
        var_sum += v;
        sq_var_sum += v * v / (s.n - 1);
    }
    const double bf_f = quotient(between, var_sum);
    const double bf_df2 = sq_var_sum > 0. ? (var_sum * var_sum) / sq_var_sum : nan;
    const double bf_p = f_tail(bf_f, df1, bf_df2);

    // Median-deviation Levene / Brown-Forsythe test on |y_ij - median_i|
    std::vector<SampleSummary> dev_summaries;
    double dev_grand = 0.;
    for (const auto& grp : raw_groups) {
        const double med = median_sorted(grp);
        std::vector<double> devs;
        devs.reserve(grp.size());
        for (double y : grp) devs.push_back(std::abs(y - med));
        const auto ds = summarize(devs);
        dev_summaries.push_back(ds);
        dev_grand += ds.mean * ds.n;
    }
    dev_grand /= static_cast<double>(count);
    double dev_between = 0., dev_within = 0.;
    for (const auto& ds : dev_summaries) {
        dev_between += ds.n * (ds.mean - dev_grand) * (ds.mean - dev_grand);
        dev_within += (ds.n - 1) * ds.sd * ds.sd;
    }
    const double lev_df2 = static_cast<double>(count - cols.size());
    const double lev_f = quotient(dev_between / df1, dev_within / lev_df2);
    const double lev_p = f_tail(lev_f, df1, lev_df2);

    return {{L"Teste", L"Grupos", L"F", L"gl num.", L"gl den.", L"p"},
            {{L"Brown–Forsythe (médias)", ntext(cols.size()), num(bf_f), num(df1), num(bf_df2), num(bf_p)},
             {L"Brown–Forsythe (medianas / variâncias)", ntext(cols.size()), num(lev_f), num(df1), num(lev_df2), num(lev_p)}},
            L"ANOVA de Brown–Forsythe para variâncias desiguais e teste de homogeneidade baseado nas medianas."};
}

// ---------------------------------------------------------------------------
// 6. Nested One-Way ANOVA
// ---------------------------------------------------------------------------

struct NestedStats {
    std::vector<std::wstring> group_names;
    std::vector<double> group_means;
    std::vector<std::size_t> group_counts;
    std::size_t num_groups = 0;
    std::size_t total_subcols = 0;
    std::size_t total_n = 0;
    double ss_groups = 0., ss_subcol = 0., ss_within = 0.;
    double ms_groups = 0., ms_subcol = 0., ms_within = 0.;
    double f_groups = 0., f_subcol = 0.;
    double p_groups = nan, p_subcol = nan;
    double df1 = 0., df2 = 0., df3 = 0.;
    double var_subcol = 0., var_within = 0., icc = nan;
};

NestedStats compute_nested(const Table& table, const std::vector<std::size_t>& cols) {
    const auto groups = series_groups(table, cols);
    require(groups.size() >= 2, "Selecione ao menos dois grupos de tratamento.");
    NestedStats st;
    st.num_groups = groups.size();

    struct SubcolData { double mean; std::size_t n; std::vector<double> values; };
    struct GroupData { std::wstring name; std::vector<SubcolData> subs; double mean = 0.; std::size_t n = 0; };
    std::vector<GroupData> data;
    double grand_sum = 0.;
    for (const auto& [gname, subcols] : groups) {
        GroupData gd{gname};
        double gsum = 0.;
        for (auto c : subcols) {
            auto vals = observed(numeric_column(table, c));
            if (vals.empty()) continue;
            const auto s = summarize(vals);
            gd.subs.push_back({s.mean, s.n, std::move(vals)});
            gd.n += s.n;
            gsum += s.mean * s.n;
        }
        require(gd.subs.size() >= 2, "Cada grupo precisa de ao menos duas subcolunas (unidades experimentais) com dados.");
        gd.mean = gsum / gd.n;
        st.total_subcols += gd.subs.size();
        st.total_n += gd.n;
        grand_sum += gsum;
        st.group_names.push_back(gd.name);
        st.group_means.push_back(gd.mean);
        st.group_counts.push_back(gd.n);
        data.push_back(std::move(gd));
    }
    require(st.total_n > st.total_subcols, "São necessárias réplicas dentro das subcolunas para estimar o resíduo.");
    const double grand_mean = grand_sum / st.total_n;
    double sum_n2_over_Ng = 0., sum_n2_all = 0.;
    for (const auto& gd : data) {
        st.ss_groups += gd.n * (gd.mean - grand_mean) * (gd.mean - grand_mean);
        double n2_g = 0.;
        for (const auto& sub : gd.subs) {
            st.ss_subcol += sub.n * (sub.mean - gd.mean) * (sub.mean - gd.mean);
            n2_g += static_cast<double>(sub.n) * sub.n;
            for (double y : sub.values) st.ss_within += (y - sub.mean) * (y - sub.mean);
        }
        sum_n2_over_Ng += n2_g / gd.n;
        sum_n2_all += n2_g;
    }
    st.df1 = static_cast<double>(st.num_groups - 1);
    st.df2 = static_cast<double>(st.total_subcols - st.num_groups);
    st.df3 = static_cast<double>(st.total_n - st.total_subcols);
    st.ms_groups = st.ss_groups / st.df1;
    st.ms_subcol = st.ss_subcol / st.df2;
    st.ms_within = st.ss_within / st.df3;
    st.f_groups = quotient(st.ms_groups, st.ms_subcol);
    st.p_groups = f_tail(st.f_groups, st.df1, st.df2);
    st.f_subcol = quotient(st.ms_subcol, st.ms_within);
    st.p_subcol = f_tail(st.f_subcol, st.df2, st.df3);

    const double n0 = (st.total_n - sum_n2_over_Ng) / st.df2;
    st.var_within = st.ms_within;
    st.var_subcol = n0 > 0. ? std::max(0., (st.ms_subcol - st.ms_within) / n0) : 0.;
    const double total_var = st.var_subcol + st.var_within;
    st.icc = total_var > 0. ? st.var_subcol / total_var : nan;
    (void)sum_n2_all;
    return st;
}

AnalysisResult run_nested_one_way_anova(const Table& table, const std::vector<std::size_t>& cols) {
    const auto st = compute_nested(table, cols);
    AnalysisResult result{{L"Fonte", L"SQ", L"gl", L"QM", L"F", L"p"},
                          {{L"Entre grupos", num(st.ss_groups), num(st.df1), num(st.ms_groups), num(st.f_groups), num(st.p_groups)},
                           {L"Subcolunas dentro dos grupos", num(st.ss_subcol), num(st.df2), num(st.ms_subcol), num(st.f_subcol), num(st.p_subcol)},
                           {L"Resíduo (dentro das subcolunas)", num(st.ss_within), num(st.df3), num(st.ms_within), L"", L""},
                           {L"Variância entre subcolunas", num(st.var_subcol), L"", L"", L"", L""},
                           {L"Variância residual", num(st.var_within), L"", L"", L"", L""},
                           {L"ICC (correlação intraclasse)", num(st.icc), L"", L"", L"", L""}},
                          L"ANOVA hierárquica de uma via (" + ntext(st.num_groups) + L" grupos, " +
                          ntext(st.total_subcols) + L" subcolunas, " + ntext(st.total_n) + L" observações)."};
    return result;
}

// ---------------------------------------------------------------------------
// 7. Chi-Square for Trend (Cochran–Armitage) & 8. Diagnostic Test
// ---------------------------------------------------------------------------

std::vector<std::vector<double>> read_contingency(const Table& table, const std::vector<std::size_t>& cols) {
    require(cols.size() >= 2, "Selecione pelo menos duas colunas de contagem.");
    std::vector<std::vector<double>> rows;
    for (std::size_t r = 0; r < table.rows.size(); ++r) {
        std::vector<double> data;
        for (auto c : cols) data.push_back(analysis_cell(table, r, c));
        if (std::none_of(data.begin(), data.end(), [](double v) { return std::isfinite(v); })) continue;
        require(std::all_of(data.begin(), data.end(), [](double v) {
            return std::isfinite(v) && v >= 0. && std::floor(v) == v;
        }), "Use contagens inteiras completas e não negativas.");
        rows.push_back(std::move(data));
    }
    require(rows.size() >= 2, "São necessárias pelo menos duas linhas com contagens.");
    return rows;
}

AnalysisResult run_chi_square_trend(const Table& table, const std::vector<std::size_t>& cols) {
    auto rows = read_contingency(table, cols);
    require(rows.size() == 2 || cols.size() == 2,
            "O teste qui-quadrado de tendência exige uma tabela R × 2 ou 2 × C.");
    std::vector<double> r_vec, n_vec;
    if (cols.size() == 2) {
        for (const auto& row : rows) {
            r_vec.push_back(row[0]);
            n_vec.push_back(row[0] + row[1]);
        }
    } else {
        for (std::size_t c = 0; c < cols.size(); ++c) {
            r_vec.push_back(rows[0][c]);
            n_vec.push_back(rows[0][c] + rows[1][c]);
        }
    }
    const std::size_t k = r_vec.size();
    const double N = std::accumulate(n_vec.begin(), n_vec.end(), 0.);
    const double R_tot = std::accumulate(r_vec.begin(), r_vec.end(), 0.);
    require(N > 0. && R_tot > 0. && R_tot < N &&
            *std::min_element(n_vec.begin(), n_vec.end()) > 0.,
            "São necessárias margens positivas nas linhas e colunas.");

    const double p_bar = R_tot / N;
    double x_bar = 0.;
    for (std::size_t i = 0; i < k; ++i) x_bar += static_cast<double>(i) * n_vec[i] / N;

    double T = 0., sum_n_dx2 = 0., chi_total = 0.;
    for (std::size_t i = 0; i < k; ++i) {
        const double dx = static_cast<double>(i) - x_bar;
        T += r_vec[i] * dx;
        sum_n_dx2 += n_vec[i] * dx * dx;
        const double e1 = n_vec[i] * p_bar;
        const double e2 = n_vec[i] * (1. - p_bar);
        chi_total += (r_vec[i] - e1) * (r_vec[i] - e1) / e1 +
                     ((n_vec[i] - r_vec[i]) - e2) * ((n_vec[i] - r_vec[i]) - e2) / e2;
    }
    const double V = p_bar * (1. - p_bar) * sum_n_dx2;
    const double chi_trend = quotient(T * T, V);
    const double p_trend = gamma_tail(0.5, 0.5 * chi_trend);
    const double chi_dep = std::max(0., chi_total - chi_trend);
    const std::size_t df_dep = k > 2 ? k - 2 : 0;
    const double p_dep = df_dep > 0 ? gamma_tail(0.5 * df_dep, 0.5 * chi_dep) : nan;

    return {{L"Componente", L"χ²", L"gl", L"p"},
            {{L"Tendência linear (Cochran–Armitage)", num(chi_trend), L"1", num(p_trend)},
             {L"Desvio da linearidade", num(chi_dep), ntext(df_dep), num(p_dep)},
             {L"Qui-quadrado total", num(chi_total), ntext(k - 1), num(gamma_tail(0.5 * (k - 1), 0.5 * chi_total))}},
            L"Escores igualmente espaçados (0, 1, …, " + ntext(k - 1) + L")."};
}

AnalysisResult run_diagnostic_test(const Table& table, const std::vector<std::size_t>& cols) {
    require(cols.size() == 2, "O teste diagnóstico exige uma tabela 2 × 2.");
    const auto rows = read_contingency(table, cols);
    require(rows.size() == 2, "O teste diagnóstico exige exatamente duas linhas (Positivo / Negativo).");
    const double tp = rows[0][0], fp = rows[0][1], fn = rows[1][0], tn = rows[1][1];
    const double total = tp + fp + fn + tn;
    require(total > 0., "Insira contagens positivas.");

    AnalysisResult result{{L"Métrica", L"Estimativa", L"IC95% inf.", L"IC95% sup."}};
    const auto add_prop = [&](const wchar_t* label, double k, double n) {
        const auto [lo, hi] = wilson_ci(k, n);
        result.rows.push_back({label, num(n > 0. ? k / n : nan), num(lo), num(hi)});
    };
    add_prop(L"Sensibilidade", tp, tp + fn);
    add_prop(L"Especificidade", tn, tn + fp);
    add_prop(L"Valor preditivo positivo (VPP)", tp, tp + fp);
    add_prop(L"Valor preditivo negativo (VPN)", tn, tn + fn);
    add_prop(L"Prevalência", tp + fn, total);
    add_prop(L"Acurácia", tp + tn, total);

    const double sens = (tp + fn) > 0. ? tp / (tp + fn) : nan;
    const double spec = (tn + fp) > 0. ? tn / (tn + fp) : nan;
    const double lr_pos = (1. - spec) > 0. ? sens / (1. - spec) : nan;
    const double lr_neg = spec > 0. ? (1. - sens) / spec : nan;
    double lrp_lo = nan, lrp_hi = nan, lrn_lo = nan, lrn_hi = nan;
    if (tp > 0. && fp > 0. && (tp + fn) > 0. && (tn + fp) > 0.) {
        const double se = std::sqrt(std::max(0., 1. / tp - 1. / (tp + fn) + 1. / fp - 1. / (tn + fp)));
        lrp_lo = lr_pos * std::exp(-z_975 * se);
        lrp_hi = lr_pos * std::exp(z_975 * se);
    }
    if (fn > 0. && tn > 0. && (tp + fn) > 0. && (tn + fp) > 0.) {
        const double se = std::sqrt(std::max(0., 1. / fn - 1. / (tp + fn) + 1. / tn - 1. / (tn + fp)));
        lrn_lo = lr_neg * std::exp(-z_975 * se);
        lrn_hi = lr_neg * std::exp(z_975 * se);
    }
    result.rows.push_back({L"Razão de verossimilhança positiva (RV+)", num(lr_pos), num(lrp_lo), num(lrp_hi)});
    result.rows.push_back({L"Razão de verossimilhança negativa (RV−)", num(lr_neg), num(lrn_lo), num(lrn_hi)});
    result.note = L"Convenção 2×2: VP=(1,1), FP=(1,2), FN=(2,1), VN=(2,2). Intervalos de 95% de Wilson para proporções.";
    return result;
}

// ---------------------------------------------------------------------------
// 9. Parts Goodness-of-Fit & 10. Binomial Test
// ---------------------------------------------------------------------------

AnalysisResult run_parts_goodness_of_fit(const Table& table, const std::vector<std::size_t>& cols) {
    require(cols.size() == 1 || cols.size() == 2,
            "Selecione a coluna de observados e, opcionalmente, a coluna de esperados.");
    struct Cat { std::wstring label; double obs; double weight; };
    std::vector<Cat> cats;
    double obs_total = 0., weight_total = 0.;
    for (std::size_t r = 0; r < table.rows.size(); ++r) {
        const double o = analysis_cell(table, r, cols[0]);
        if (!std::isfinite(o)) continue;
        require(o >= 0., "As contagens observadas devem ser não negativas.");
        double w = 1.;
        if (cols.size() == 2) {
            const double exp_v = analysis_cell(table, r, cols[1]);
            require(std::isfinite(exp_v) && exp_v > 0., "As proporções/contagens esperadas devem ser positivas.");
            w = exp_v;
        }
        cats.push_back({table.row_label(r), o, w});
        obs_total += o;
        weight_total += w;
    }
    require(cats.size() >= 2 && obs_total > 0., "São necessárias ao menos duas categorias com total observado positivo.");
    double chi2 = 0.;
    AnalysisResult result{{L"Categoria", L"Observado", L"Esperado", L"Resíduo", L"χ² / parcela", L"gl", L"p"}};
    result.rows.emplace_back(); // placeholder for overall summary
    for (const auto& c : cats) {
        const double e = obs_total * (c.weight / weight_total);
        const double diff = c.obs - e;
        const double part = (diff * diff) / e;
        chi2 += part;
        result.rows.push_back({c.label, num(c.obs), num(e), num(diff), num(part), L"", L""});
    }
    const std::size_t df = cats.size() - 1;
    const double p = gamma_tail(0.5 * df, 0.5 * chi2);
    result.rows[0] = {L"Qui-quadrado de aderência", num(obs_total), num(obs_total), L"", num(chi2), ntext(df), num(p)};
    result.note = cols.size() == 2 ? L"Comparação com as proporções esperadas da segunda coluna."
                                   : L"Comparação com proporções iguais entre todas as categorias.";
    return result;
}

AnalysisResult run_binomial_test(const Table& table, const std::vector<std::size_t>& cols, double parameter) {
    require(cols.size() == 1, "Selecione uma coluna para o teste binomial.");
    const double p0 = (parameter > 0. && parameter < 1.) ? parameter : 0.5;
    double k_val = 0., n_val = 0.;
    if (table.kind == TableKind::parts) {
        std::vector<double> counts;
        for (std::size_t r = 0; r < table.rows.size(); ++r) {
            const double v = analysis_cell(table, r, cols[0]);
            if (!std::isfinite(v)) continue;
            require(v >= 0. && std::floor(v) == v, "Use contagens inteiras não negativas.");
            counts.push_back(v);
        }
        require(counts.size() == 2, "O teste binomial em Partes de um Todo exige exatamente duas categorias.");
        k_val = counts[0];
        n_val = counts[0] + counts[1];
    } else {
        for (std::size_t r = 0; r < table.rows.size(); ++r) {
            const double v = analysis_cell(table, r, cols[0]);
            if (!std::isfinite(v)) continue;
            require(v == 0. || v == 1., "Use valores binários 0 e 1.");
            if (v == 1.) k_val += 1.;
            n_val += 1.;
        }
    }
    require(n_val >= 1., "São necessárias observações para o teste binomial.");
    const auto n = static_cast<std::size_t>(std::llround(n_val));
    const auto k = static_cast<std::size_t>(std::llround(k_val));
    require(n <= 1'000'000, "Total grande demais para enumeração binomial exata.");

    const double lp0 = std::log(p0), lq0 = std::log(1. - p0);
    const auto log_pmf = [&](std::size_t i) {
        return log_choose(static_cast<double>(n), static_cast<double>(i)) + i * lp0 + (n - i) * lq0;
    };
    const double target = log_pmf(k);
    double p_two = 0.;
    for (std::size_t i = 0; i <= n; ++i) {
        const double lp = log_pmf(i);
        if (lp <= target + 1e-9) p_two += std::exp(lp);
    }
    p_two = std::clamp(p_two, 0., 1.);
    const auto [ci_lo, ci_hi] = wilson_ci(static_cast<double>(k), static_cast<double>(n));
    return {{L"Sucessos (k)", L"Total (n)", L"Proporção obs.", L"IC95% inf.", L"IC95% sup.", L"Proporção esp. (p₀)", L"p bilateral"},
            {{ntext(k), ntext(n), num(k_val / n_val), num(ci_lo), num(ci_hi), num(p0), num(p_two)}},
            L"Teste binomial exato bilateral (soma das probabilidades ≤ probabilidade observada)."};
}

// ---------------------------------------------------------------------------
// 11. Gehan–Breslow–Wilcoxon & 12. Log-rank for Trend
// ---------------------------------------------------------------------------

struct SurvivalEvent { std::size_t group; bool observed; };
using SurvivalTimes = std::map<double, std::vector<SurvivalEvent>>;

SurvivalTimes read_survival_data(const Table& table, const std::vector<std::size_t>& cols, std::vector<int>& totals) {
    const auto xcol = table.role_column(Role::x);
    require(xcol.has_value(), "Marque a coluna de tempo como X.");
    const auto times = numeric_column(table, *xcol);
    SurvivalTimes data;
    totals.assign(cols.size(), 0);
    for (std::size_t i = 0; i < cols.size(); ++i) {
        const auto status = numeric_column(table, cols[i]);
        for (std::size_t row = 0; row < status.size(); ++row) if (std::isfinite(status[row])) {
            require((status[row] == 0. || status[row] == 1.) && std::isfinite(times[row]) && times[row] >= 0.,
                    "Use tempo não negativo e 1 para evento ou 0 para censura.");
            data[times[row]].push_back({i, status[row] == 1.});
            ++totals[i];
        }
    }
    return data;
}

AnalysisResult run_gehan_breslow_wilcoxon(const Table& table, const std::vector<std::size_t>& cols) {
    require(cols.size() >= 2 && cols.size() <= 32, "Selecione de 2 a 32 grupos.");
    std::vector<int> risks;
    const auto data = read_survival_data(table, cols, risks);
    const auto k = cols.size();
    require(*std::min_element(risks.begin(), risks.end()) > 0, "Cada grupo precisa conter observações.");
    std::vector<double> totals(k - 1, 0.);
    std::vector<std::vector<double>> covariance(k - 1, std::vector<double>(k - 1, 0.));
    for (const auto& [time, at_time] : data) {
        (void)time;
        const double n = std::accumulate(risks.begin(), risks.end(), 0.0);
        std::vector<int> events(k), removed(k);
        for (auto ev : at_time) {
            ++removed[ev.group];
            if (ev.observed) ++events[ev.group];
        }
        const double d = std::accumulate(events.begin(), events.end(), 0.0);
        if (d > 0. && n > 1.) {
            const double w = n;
            const double factor = w * w * d * (n - d) / (n - 1.);
            for (std::size_t i = 0; i + 1 < k; ++i) {
                const double p = risks[i] / n;
                totals[i] += w * (events[i] - d * p);
                for (std::size_t j = 0; j + 1 < k; ++j) {
                    covariance[i][j] += factor * ((i == j ? p : 0.) - p * (risks[j] / n));
                }
            }
        }
        for (std::size_t i = 0; i < k; ++i) risks[i] -= removed[i];
    }
    const auto coeff = solve_linear(covariance, totals);
    const double chi = std::max(0., std::inner_product(coeff.begin(), coeff.end(), totals.begin(), 0.));
    return {{L"Grupos", L"χ²", L"gl", L"p"},
            {{ntext(k), num(chi), ntext(k - 1), num(gamma_tail(0.5 * (k - 1), 0.5 * chi))}},
            L"Teste de Gehan–Breslow–Wilcoxon com peso igual ao total em risco n_j em cada tempo."};
}

AnalysisResult run_log_rank_trend(const Table& table, const std::vector<std::size_t>& cols) {
    require(cols.size() >= 3 && cols.size() <= 32, "O teste log-rank de tendência requer 3 a 32 grupos ordenados.");
    std::vector<int> risks;
    const auto data = read_survival_data(table, cols, risks);
    const auto k = cols.size();
    require(*std::min_element(risks.begin(), risks.end()) > 0, "Cada grupo precisa conter observações.");

    std::vector<double> scores(k, 0.);
    std::vector<std::vector<double>> cov(k, std::vector<double>(k, 0.));
    for (const auto& [time, at_time] : data) {
        (void)time;
        const double n = std::accumulate(risks.begin(), risks.end(), 0.0);
        std::vector<int> events(k), removed(k);
        for (auto ev : at_time) {
            ++removed[ev.group];
            if (ev.observed) ++events[ev.group];
        }
        const double d = std::accumulate(events.begin(), events.end(), 0.0);
        if (d > 0. && n > 1.) {
            const double factor = d * (n - d) / (n - 1.);
            for (std::size_t i = 0; i < k; ++i) {
                const double p = risks[i] / n;
                scores[i] += events[i] - d * p;
                for (std::size_t j = 0; j < k; ++j) {
                    cov[i][j] += factor * ((i == j ? p : 0.) - p * (risks[j] / n));
                }
            }
        }
        for (std::size_t i = 0; i < k; ++i) risks[i] -= removed[i];
    }
    double trend_num = 0., trend_den = 0.;
    for (std::size_t i = 0; i < k; ++i) {
        const double ci = static_cast<double>(i);
        trend_num += ci * scores[i];
        for (std::size_t j = 0; j < k; ++j) trend_den += ci * static_cast<double>(j) * cov[i][j];
    }
    const double chi_trend = quotient(trend_num * trend_num, trend_den);
    const double p_trend = gamma_tail(0.5, 0.5 * chi_trend);

    std::vector<double> sub_scores(scores.begin(), scores.begin() + static_cast<std::ptrdiff_t>(k - 1));
    std::vector<std::vector<double>> sub_cov(k - 1, std::vector<double>(k - 1));
    for (std::size_t i = 0; i + 1 < k; ++i) {
        for (std::size_t j = 0; j + 1 < k; ++j) sub_cov[i][j] = cov[i][j];
    }
    const auto coeff = solve_linear(sub_cov, sub_scores);
    const double chi_total = std::max(0., std::inner_product(coeff.begin(), coeff.end(), sub_scores.begin(), 0.));
    const double p_total = gamma_tail(0.5 * (k - 1), 0.5 * chi_total);

    return {{L"Teste", L"Grupos", L"χ²", L"gl", L"p"},
            {{L"Log-rank de tendência", ntext(k), num(chi_trend), L"1", num(p_trend)},
             {L"Log-rank global", ntext(k), num(chi_total), ntext(k - 1), num(p_total)}},
            L"Tendência linear com escores igualmente espaçados (0, 1, …, " + ntext(k - 1) + L")."};
}

// ---------------------------------------------------------------------------
// 13. Correlation Matrix
// ---------------------------------------------------------------------------

AnalysisResult run_correlation_matrix(const Table& table, const std::vector<std::size_t>& cols, bool spearman) {
    require(cols.size() >= 2, "Selecione pelo menos duas colunas.");
    AnalysisResult result{{L"Série A", L"Série B", L"n", spearman ? L"ρ" : L"r", L"R²", L"IC95% inf.", L"IC95% sup.", L"p bilateral"}};
    for (std::size_t i = 0; i < cols.size(); ++i) {
        for (std::size_t j = i + 1; j < cols.size(); ++j) {
            const auto data = pairs(table, cols[i], cols[j]);
            std::vector<double> x, y;
            x.reserve(data.size());
            y.reserve(data.size());
            for (const auto& pt : data) { x.push_back(pt.first); y.push_back(pt.second); }
            if (spearman) { x = ranks_avg(x); y = ranks_avg(y); }
            const auto sx = summarize(x), sy = summarize(y);
            double r = nan, r2 = nan, ci_lo = nan, ci_hi = nan, p = nan;
            if (sx.n >= 3 && sx.sd > 0. && sy.sd > 0.) {
                double cov = 0.;
                for (std::size_t k = 0; k < sx.n; ++k) cov += (x[k] - sx.mean) * (y[k] - sy.mean);
                r = std::clamp(cov / ((sx.n - 1) * sx.sd * sy.sd), -1., 1.);
                r2 = r * r;
                const double df = static_cast<double>(sx.n - 2);
                p = std::abs(r) >= 1. ? 0. : p_student(r * std::sqrt(df) / std::sqrt(1. - r2), df);
                if (sx.n >= 4 && std::abs(r) < 1.) {
                    const double z = std::atanh(r);
                    const double se_z = 1. / std::sqrt(static_cast<double>(sx.n - 3));
                    ci_lo = std::tanh(z - z_975 * se_z);
                    ci_hi = std::tanh(z + z_975 * se_z);
                }
            }
            result.rows.push_back({table.columns[cols[i]].name, table.columns[cols[j]].name,
                                   ntext(data.size()), num(r), num(r2), num(ci_lo), num(ci_hi), num(p)});
        }
    }
    result.note = spearman ? L"Matriz de correlação de Spearman (ρ). IC95% via transformação z de Fisher."
                           : L"Matriz de correlação de Pearson (r). IC95% via transformação z de Fisher.";
    return result;
}

// ---------------------------------------------------------------------------
// 14. Compare Linear Slopes (ANCOVA) & 15. Deming Regression
// ---------------------------------------------------------------------------

AnalysisResult run_compare_linear_slopes(const Table& table, const std::vector<std::size_t>& cols) {
    const auto xc = table.role_column(Role::x);
    require(xc.has_value(), "Marque uma coluna como X.");
    const auto groups = series_groups(table, cols);
    require(groups.size() >= 2, "Selecione ao menos duas séries XY para comparar inclinações.");

    struct SeriesStats {
        std::wstring name;
        std::size_t n = 0;
        double mx = 0., my = 0., sxx = 0., sxy = 0., syy = 0.;
        double slope = 0., intercept = 0., sse = 0., xmin = 0., xmax = 0.;
    };
    std::vector<SeriesStats> series;
    std::vector<double> all_x, all_y;
    std::size_t N = 0;
    double sum_sxx = 0., sum_sxy = 0., sum_syy = 0., sum_sse_ind = 0.;

    for (const auto& [name, gcols] : groups) {
        std::vector<double> xs, ys;
        for (auto c : gcols) {
            for (const auto& [x, y] : pairs(table, *xc, c)) {
                xs.push_back(x);
                ys.push_back(y);
            }
        }
        require(xs.size() >= 3, "Cada série precisa de ao menos 3 observações.");
        const auto sx = summarize(xs), sy = summarize(ys);
        require(sx.sd > 0., "Cada série precisa ter valores X distintos.");
        SeriesStats st{name, xs.size(), sx.mean, sy.mean};
        st.xmin = *std::min_element(xs.begin(), xs.end());
        st.xmax = *std::max_element(xs.begin(), xs.end());
        for (std::size_t i = 0; i < xs.size(); ++i) {
            const double dx = xs[i] - sx.mean, dy = ys[i] - sy.mean;
            st.sxx += dx * dx;
            st.sxy += dx * dy;
            st.syy += dy * dy;
        }
        st.slope = st.sxy / st.sxx;
        st.intercept = st.my - st.slope * st.mx;
        st.sse = std::max(0., st.syy - st.slope * st.sxy);
        N += st.n;
        sum_sxx += st.sxx;
        sum_sxy += st.sxy;
        sum_syy += st.syy;
        sum_sse_ind += st.sse;
        all_x.insert(all_x.end(), xs.begin(), xs.end());
        all_y.insert(all_y.end(), ys.begin(), ys.end());
        series.push_back(std::move(st));
    }

    const std::size_t k = series.size();
    require(N > 2 * k, "São necessários mais pontos totais do que o dobro do número de séries.");
    const double df_ind = static_cast<double>(N - 2 * k);
    const double df_diff = static_cast<double>(k - 1);
    const double sse_common = std::max(0., sum_syy - (sum_sxy * sum_sxy) / sum_sxx);
    const double df_common = static_cast<double>(N - k - 1);
    const double ss_slopes = std::max(0., sse_common - sum_sse_ind);
    const double f_slopes = quotient(ss_slopes / df_diff, sum_sse_ind / df_ind);
    const double p_slopes = f_tail(f_slopes, df_diff, df_ind);

    const auto tot_sx = summarize(all_x), tot_sy = summarize(all_y);
    double tot_sxx = 0., tot_sxy = 0., tot_syy = 0.;
    for (std::size_t i = 0; i < N; ++i) {
        const double dx = all_x[i] - tot_sx.mean, dy = all_y[i] - tot_sy.mean;
        tot_sxx += dx * dx;
        tot_sxy += dx * dy;
        tot_syy += dy * dy;
    }
    const double sse_total = std::max(0., tot_syy - (tot_sxy * tot_sxy) / tot_sxx);
    const double ss_elev = std::max(0., sse_total - sse_common);
    const double f_elev = quotient(ss_elev / df_diff, sse_common / df_common);
    const double p_elev = f_tail(f_elev, df_diff, df_common);

    AnalysisResult result{{L"Teste / Série", L"Estatística / Inclinação", L"gl num. / Intercepto", L"gl den. / R²", L"p / n"}};
    result.rows.push_back({L"Comparação de inclinações (F)", num(f_slopes), num(df_diff), num(df_ind), num(p_slopes)});
    result.rows.push_back({L"Comparação de interceptos (F)", num(f_elev), num(df_diff), num(df_common), num(p_elev)});
    for (const auto& st : series) {
        const double r2 = st.syy > 0. ? 1. - st.sse / st.syy : nan;
        result.rows.push_back({st.name, num(st.slope), num(st.intercept), num(r2), ntext(st.n)});
        result.curves.push_back({st.name, {{st.xmin, st.intercept + st.slope * st.xmin},
                                           {st.xmax, st.intercept + st.slope * st.xmax}}});
    }
    result.note = p_slopes < 0.05
        ? L"As inclinações diferem significativamente (p < 0,05); o teste de interceptos assume retas paralelas."
        : L"Inclinações compatíveis (p ≥ 0,05); comparação de elevações/interceptos válida sob inclinação comum.";
    return result;
}

std::pair<double, double> deming_fit_pair(std::span<const std::pair<double, double>> pts, double lambda) {
    double mx = 0., my = 0.;
    std::size_t count = 0;
    for (const auto& [x, y] : pts) {
        ++count;
        mx += (x - mx) / count;
        my += (y - my) / count;
    }
    double max_abs = 0.;
    for (const auto& [x, y] : pts) {
        max_abs = std::max({max_abs, std::abs(x - mx), std::abs(y - my)});
    }
    double sxx = 0., syy = 0., sxy = 0.;
    if (max_abs > 0.) {
        for (const auto& [x, y] : pts) {
            const double dx = (x - mx) / max_abs;
            const double dy = (y - my) / max_abs;
            sxx += dx * dx;
            syy += dy * dy;
            sxy += dx * dy;
        }
    }
    double slope = 0.;
    if (sxy != 0.) {
        if (lambda > 1.) {
            const double u = 1. / lambda;
            const double diff_u = syy - u * sxx;
            const double disc_u = std::hypot(diff_u, 2. * std::sqrt(u) * sxy);
            slope = diff_u >= 0. ? (diff_u + disc_u) / (2. * sxy)
                                 : (2. * u * sxy) / (disc_u - diff_u);
        } else {
            const double diff = lambda * syy - sxx;
            const double disc = std::hypot(diff, 2. * std::sqrt(lambda) * sxy);
            slope = (diff >= 0. && 2. * lambda * sxy != 0.)
                        ? (diff + disc) / (2. * lambda * sxy)
                        : (2. * sxy) / (disc - diff);
        }
    }
    const double intercept = my - slope * mx;
    return {slope, intercept};
}

AnalysisResult run_deming_regression(const Table& table, const std::vector<std::size_t>& cols, double parameter) {
    const auto xc = table.role_column(Role::x);
    require(xc.has_value(), "Marque uma coluna como X.");
    const double lambda = parameter > 0. ? parameter : 1.;
    require(std::isfinite(lambda) && lambda > 0., "A razão de variâncias λ deve ser positiva.");
    AnalysisResult result{{L"Série", L"Termo", L"Estimativa", L"EP (Jackknife)", L"IC95% inf.", L"IC95% sup.", L"n"}};
    for (const auto& [name, gcols] : series_groups(table, cols)) {
        std::vector<std::pair<double, double>> pts;
        for (auto c : gcols) {
            for (auto pt : pairs(table, *xc, c)) pts.push_back(pt);
        }
        const std::size_t n = pts.size();
        require(n >= 3, "A regressão de Deming exige ao menos 3 pares completos.");
        const auto [slope, intercept] = deming_fit_pair(pts, lambda);
        require(std::isfinite(slope) && std::isfinite(intercept),
                "A regressão de Deming produziu estimativas não finitas.");
        std::vector<double> jack_slopes(n), jack_ints(n);
        double mean_s = 0., mean_i = 0.;
        std::vector<std::pair<double, double>> sub;
        sub.reserve(n - 1);
        for (std::size_t i = 0; i < n; ++i) {
            sub.clear();
            for (std::size_t j = 0; j < n; ++j) if (j != i) sub.push_back(pts[j]);
            const auto [js, ji] = deming_fit_pair(sub, lambda);
            jack_slopes[i] = js;
            jack_ints[i] = ji;
            mean_s += (js - mean_s) / (i + 1);
            mean_i += (ji - mean_i) / (i + 1);
        }
        double norm_s = 0., norm_i = 0.;
        for (std::size_t i = 0; i < n; ++i) {
            norm_s = std::hypot(norm_s, jack_slopes[i] - mean_s);
            norm_i = std::hypot(norm_i, jack_ints[i] - mean_i);
        }
        const double se_s = std::sqrt((n - 1.) / n) * norm_s;
        const double se_i = std::sqrt((n - 1.) / n) * norm_i;
        const double crit = t_975(static_cast<double>(n - 2));
        result.rows.push_back({name, L"Inclinação", num(slope), num(se_s), num(slope - crit * se_s), num(slope + crit * se_s), ntext(n)});
        result.rows.push_back({name, L"Intercepto Y", num(intercept), num(se_i), num(intercept - crit * se_i), num(intercept + crit * se_i), ntext(n)});

        const auto [min_it, max_it] = std::minmax_element(pts.begin(), pts.end(),
            [](const auto& a, const auto& b) { return a.first < b.first; });
        const double y_min = intercept + slope * min_it->first;
        const double y_max = intercept + slope * max_it->first;
        if (std::isfinite(y_min) && std::isfinite(y_max)) {
            result.curves.push_back({name, {{min_it->first, y_min}, {max_it->first, y_max}}});
        }
    }
    result.note = L"Regressão de Deming (Modelo II) com λ = σx²/σy² = " + num(lambda) + L" e EP por Jackknife.";
    return result;
}

// ---------------------------------------------------------------------------
// 16. Logistic Regression & 17. Poisson Regression
// ---------------------------------------------------------------------------

std::vector<std::pair<std::wstring, std::vector<std::pair<double, double>>>> extract_xy_series(
    const Table& table, const std::vector<std::size_t>& cols) {
    std::vector<std::pair<std::wstring, std::vector<std::pair<double, double>>>> out;
    if (table.kind == TableKind::xy) {
        const auto xc = table.role_column(Role::x);
        require(xc.has_value(), "Marque uma coluna como X.");
        for (const auto& [name, gcols] : series_groups(table, cols)) {
            std::vector<std::pair<double, double>> pts;
            for (auto c : gcols) for (auto pt : pairs(table, *xc, c)) pts.push_back(pt);
            if (!pts.empty()) out.emplace_back(name, std::move(pts));
        }
    } else {
        require(cols.size() == 2, "Selecione a coluna de resposta (Y) seguida da coluna preditora (X).");
        auto pts = pairs(table, cols[1], cols[0]); // (X, Y)
        out.emplace_back(table.columns[cols[0]].name, std::move(pts));
    }
    require(!out.empty(), "Não há pares completos (X, Y) para o ajuste.");
    return out;
}

AnalysisResult run_logistic_regression(const Table& table, const std::vector<std::size_t>& cols) {
    const auto series = extract_xy_series(table, cols);
    AnalysisResult result{{L"Série", L"Termo / Métrica", L"Estimativa", L"EP", L"Wald z", L"p", L"IC95% inf.", L"IC95% sup."}};

    for (const auto& [name, pts] : series) {
        const std::size_t n = pts.size();
        require(n >= 3, "São necessárias ao menos 3 observações.");
        std::vector<double> xs, ys;
        xs.reserve(n); ys.reserve(n);
        std::size_t positives = 0;
        for (const auto& [x, y] : pts) {
            require(y == 0. || y == 1., "A regressão logística exige resposta binária Y ∈ {0, 1}.");
            xs.push_back(x);
            ys.push_back(y);
            if (y == 1.) ++positives;
        }
        require(positives > 0 && positives < n, "A resposta precisa conter casos 0 e 1.");
        const auto sx = summarize(xs);
        require(sx.sd > 0., "O preditor X precisa variar.");

        std::vector<double> z(n);
        for (std::size_t i = 0; i < n; ++i) z[i] = (xs[i] - sx.mean) / sx.sd;

        const auto sigmoid = [](double eta) {
            return eta >= 0. ? 1. / (1. + std::exp(-eta)) : std::exp(eta) / (1. + std::exp(eta));
        };
        const auto loglik = [&](double b0, double b1) {
            double ll = 0.;
            for (std::size_t i = 0; i < n; ++i) {
                const double eta = b0 + b1 * z[i];
                const double log1pe = eta > 0. ? eta + std::log1p(std::exp(-eta)) : std::log1p(std::exp(eta));
                ll += ys[i] * eta - log1pe;
            }
            return ll;
        };

        const double p_null = static_cast<double>(positives) / n;
        double b0 = std::log(p_null / (1. - p_null)), b1 = 0.;
        double ll = loglik(b0, b1);
        const double ll0 = ll;

        for (int iter = 0; iter < 60; ++iter) {
            double g0 = 0., g1 = 0., h00 = 0., h01 = 0., h11 = 0.;
            for (std::size_t i = 0; i < n; ++i) {
                const double p = sigmoid(b0 + b1 * z[i]);
                const double w = p * (1. - p);
                const double r = ys[i] - p;
                g0 += r;
                g1 += r * z[i];
                h00 += w;
                h01 += w * z[i];
                h11 += w * z[i] * z[i];
            }
            const double det = h00 * h11 - h01 * h01;
            require(det > 1e-14 && std::isfinite(det), "Separação completa ou quase completa detectada nos dados.");
            const double d0 = (h11 * g0 - h01 * g1) / det;
            const double d1 = (-h01 * g0 + h00 * g1) / det;
            double step = 1.;
            bool improved = false;
            while (step >= 1e-6) {
                const double nb0 = b0 + step * d0, nb1 = b1 + step * d1;
                const double nll = loglik(nb0, nb1);
                if (std::isfinite(nll) && nll >= ll - 1e-12) {
                    b0 = nb0; b1 = nb1; ll = nll;
                    improved = true;
                    break;
                }
                step *= 0.5;
            }
            require(std::abs(b0) <= 30. && std::abs(b1) <= 30., "Separação completa ou quase completa detectada nos dados.");
            if (!improved || std::hypot(step * d0, step * d1) < 1e-10) break;
        }

        double h00 = 0., h01 = 0., h11 = 0.;
        double sum_p1 = 0., sum_p0 = 0.;
        std::vector<double> probs1, probs0;
        for (std::size_t i = 0; i < n; ++i) {
            const double p = sigmoid(b0 + b1 * z[i]);
            const double w = p * (1. - p);
            h00 += w; h01 += w * z[i]; h11 += w * z[i] * z[i];
            if (ys[i] == 1.) { sum_p1 += p; probs1.push_back(p); }
            else { sum_p0 += p; probs0.push_back(p); }
        }
        const double det = h00 * h11 - h01 * h01;
        require(det > 1e-14, "Separação completa ou quase completa detectada nos dados.");
        const double v00_z = h11 / det, v01_z = -h01 / det, v11_z = h00 / det;

        const double beta1 = b1 / sx.sd;
        const double beta0 = b0 - beta1 * sx.mean;
        const double se_beta1 = std::sqrt(std::max(0., v11_z)) / sx.sd;
        const double j0 = 1., j1 = -sx.mean / sx.sd;
        const double var_beta0 = j0 * j0 * v00_z + 2. * j0 * j1 * v01_z + j1 * j1 * v11_z;
        const double se_beta0 = std::sqrt(std::max(0., var_beta0));

        const double z0 = quotient(beta0, se_beta0);
        const double z1 = quotient(beta1, se_beta1);
        const double p0_val = 2. * normal_survival(std::abs(z0));
        const double p1_val = 2. * normal_survival(std::abs(z1));
        const double or1 = std::exp(beta1);
        const double or_lo = std::exp(beta1 - z_975 * se_beta1);
        const double or_hi = std::exp(beta1 + z_975 * se_beta1);
        const double deviance = -2. * ll;
        const double aic = deviance + 4.;
        const double mcfadden = ll0 != 0. ? 1. - ll / ll0 : nan;
        const double tjur = sum_p1 / positives - sum_p0 / (n - positives);

        double concordant = 0.;
        for (double p1 : probs1) for (double p0_i : probs0) {
            if (p1 > p0_i) concordant += 1.;
            else if (p1 == p0_i) concordant += 0.5;
        }
        const double auc = concordant / (static_cast<double>(probs1.size()) * probs0.size());

        result.rows.push_back({name, L"Intercepto (β₀)", num(beta0), num(se_beta0), num(z0), num(p0_val),
                               num(beta0 - z_975 * se_beta0), num(beta0 + z_975 * se_beta0)});
        result.rows.push_back({name, L"Inclinação (β₁)", num(beta1), num(se_beta1), num(z1), num(p1_val),
                               num(beta1 - z_975 * se_beta1), num(beta1 + z_975 * se_beta1)});
        result.rows.push_back({name, L"Razão de chances (OR)", num(or1), L"", L"", L"", num(or_lo), num(or_hi)});
        result.rows.push_back({name, L"Log-verossimilhança", num(ll), L"", L"", L"", L"", L""});
        result.rows.push_back({name, L"Deviance", num(deviance), L"", L"", L"", L"", L""});
        result.rows.push_back({name, L"R² de McFadden", num(mcfadden), L"", L"", L"", L"", L""});
        result.rows.push_back({name, L"R² de Tjur", num(tjur), L"", L"", L"", L"", L""});
        result.rows.push_back({name, L"AIC", num(aic), L"", L"", L"", L"", L""});
        result.rows.push_back({name, L"AUC classificação", num(auc), L"", L"", L"", L"", L""});

        const auto [xmin_it, xmax_it] = std::minmax_element(xs.begin(), xs.end());
        Line curve{name, {}};
        for (int i = 0; i <= 150; ++i) {
            const double x = std::lerp(*xmin_it, *xmax_it, i / 150.);
            curve.points.push_back({x, sigmoid(beta0 + beta1 * x)});
        }
        result.curves.push_back(std::move(curve));
    }
    result.note = L"Regressão logística binária por máxima verossimilhança (IRLS).";
    return result;
}

AnalysisResult run_poisson_regression(const Table& table, const std::vector<std::size_t>& cols) {
    const auto series = extract_xy_series(table, cols);
    AnalysisResult result{{L"Série", L"Termo / Métrica", L"Estimativa", L"EP", L"Wald z", L"p", L"IC95% inf.", L"IC95% sup."}};

    for (const auto& [name, pts] : series) {
        const std::size_t n = pts.size();
        require(n >= 3, "São necessárias ao menos 3 observações.");
        std::vector<double> xs, ys;
        xs.reserve(n); ys.reserve(n);
        double sum_y = 0.;
        for (const auto& [x, y] : pts) {
            require(y >= 0. && std::floor(y) == y, "A regressão de Poisson exige contagens inteiras não negativas.");
            xs.push_back(x);
            ys.push_back(y);
            sum_y += y;
        }
        require(sum_y > 0., "É necessário ao menos um valor de contagem positivo.");
        const auto sx = summarize(xs);
        require(sx.sd > 0., "O preditor X precisa variar.");

        std::vector<double> z(n);
        for (std::size_t i = 0; i < n; ++i) z[i] = (xs[i] - sx.mean) / sx.sd;

        const auto loglik = [&](double b0, double b1) {
            double ll = 0.;
            for (std::size_t i = 0; i < n; ++i) {
                const double eta = std::clamp(b0 + b1 * z[i], -50., 50.);
                ll += ys[i] * eta - std::exp(eta) - std::lgamma(ys[i] + 1.);
            }
            return ll;
        };

        double b0 = std::log(sum_y / n), b1 = 0.;
        double ll = loglik(b0, b1);

        for (int iter = 0; iter < 60; ++iter) {
            double g0 = 0., g1 = 0., h00 = 0., h01 = 0., h11 = 0.;
            for (std::size_t i = 0; i < n; ++i) {
                const double eta = std::clamp(b0 + b1 * z[i], -50., 50.);
                const double mu = std::exp(eta);
                const double r = ys[i] - mu;
                g0 += r;
                g1 += r * z[i];
                h00 += mu;
                h01 += mu * z[i];
                h11 += mu * z[i] * z[i];
            }
            const double det = h00 * h11 - h01 * h01;
            require(det > 1e-14 && std::isfinite(det), "O modelo de Poisson não convergiu por colinearidade.");
            const double d0 = (h11 * g0 - h01 * g1) / det;
            const double d1 = (-h01 * g0 + h00 * g1) / det;
            double step = 1.;
            bool improved = false;
            while (step >= 1e-6) {
                const double nb0 = b0 + step * d0, nb1 = b1 + step * d1;
                const double nll = loglik(nb0, nb1);
                if (std::isfinite(nll) && nll >= ll - 1e-12) {
                    b0 = nb0; b1 = nb1; ll = nll;
                    improved = true;
                    break;
                }
                step *= 0.5;
            }
            if (!improved || std::hypot(step * d0, step * d1) < 1e-10) break;
        }

        double h00 = 0., h01 = 0., h11 = 0.;
        double deviance = 0., pearson_chi = 0.;
        for (std::size_t i = 0; i < n; ++i) {
            const double mu = std::exp(std::clamp(b0 + b1 * z[i], -50., 50.));
            h00 += mu; h01 += mu * z[i]; h11 += mu * z[i] * z[i];
            deviance += 2. * ((ys[i] > 0. ? ys[i] * std::log(ys[i] / mu) : 0.) - (ys[i] - mu));
            pearson_chi += (ys[i] - mu) * (ys[i] - mu) / mu;
        }
        const double det = h00 * h11 - h01 * h01;
        require(det > 1e-14, "Matriz de informação singular na regressão de Poisson.");
        const double v00_z = h11 / det, v01_z = -h01 / det, v11_z = h00 / det;

        const double beta1 = b1 / sx.sd;
        const double beta0 = b0 - beta1 * sx.mean;
        const double se_beta1 = std::sqrt(std::max(0., v11_z)) / sx.sd;
        const double j0 = 1., j1 = -sx.mean / sx.sd;
        const double var_beta0 = j0 * j0 * v00_z + 2. * j0 * j1 * v01_z + j1 * j1 * v11_z;
        const double se_beta0 = std::sqrt(std::max(0., var_beta0));

        const double z0 = quotient(beta0, se_beta0);
        const double z1 = quotient(beta1, se_beta1);
        const double p0_val = 2. * normal_survival(std::abs(z0));
        const double p1_val = 2. * normal_survival(std::abs(z1));
        const double rr = std::exp(beta1);
        const double rr_lo = std::exp(beta1 - z_975 * se_beta1);
        const double rr_hi = std::exp(beta1 + z_975 * se_beta1);
        const double aic = -2. * ll + 4.;

        result.rows.push_back({name, L"Intercepto (β₀)", num(beta0), num(se_beta0), num(z0), num(p0_val),
                               num(beta0 - z_975 * se_beta0), num(beta0 + z_975 * se_beta0)});
        result.rows.push_back({name, L"Inclinação (β₁)", num(beta1), num(se_beta1), num(z1), num(p1_val),
                               num(beta1 - z_975 * se_beta1), num(beta1 + z_975 * se_beta1)});
        result.rows.push_back({name, L"Razão de taxas (IRR)", num(rr), L"", L"", L"", num(rr_lo), num(rr_hi)});
        result.rows.push_back({name, L"Log-verossimilhança", num(ll), L"", L"", L"", L"", L""});
        result.rows.push_back({name, L"Deviance", num(deviance), L"", L"", L"", L"", L""});
        result.rows.push_back({name, L"χ² de Pearson", num(pearson_chi), L"", L"", L"", L"", L""});
        result.rows.push_back({name, L"AIC", num(aic), L"", L"", L"", L"", L""});

        const auto [xmin_it, xmax_it] = std::minmax_element(xs.begin(), xs.end());
        Line curve{name, {}};
        for (int i = 0; i <= 150; ++i) {
            const double x = std::lerp(*xmin_it, *xmax_it, i / 150.);
            curve.points.push_back({x, std::exp(std::clamp(beta0 + beta1 * x, -50., 50.))});
        }
        result.curves.push_back(std::move(curve));
    }
    result.note = L"Regressão log-linear de Poisson por máxima verossimilhança (IRLS).";
    return result;
}

// ---------------------------------------------------------------------------
// 18. Fit Spline / LOWESS
// ---------------------------------------------------------------------------

std::vector<Point> unique_sorted_xy(const Table& table, std::size_t xcol, const std::vector<std::size_t>& gcols) {
    std::map<double, std::vector<double>> by_x;
    for (auto c : gcols) for (const auto& [x, y] : pairs(table, xcol, c)) by_x[x].push_back(y);
    std::vector<Point> pts;
    pts.reserve(by_x.size());
    for (const auto& [x, ys] : by_x) pts.push_back({x, summarize(ys).mean});
    return pts;
}

std::vector<double> natural_cubic_spline_eval(std::span<const Point> pts, std::span<const double> xq) {
    const std::size_t n = pts.size();
    std::vector<double> h(n - 1), alpha(n - 1);
    for (std::size_t i = 0; i + 1 < n; ++i) h[i] = pts[i + 1].x - pts[i].x;
    for (std::size_t i = 1; i + 1 < n; ++i) {
        alpha[i] = 3. * ((pts[i + 1].y - pts[i].y) / h[i] - (pts[i].y - pts[i - 1].y) / h[i - 1]);
    }
    std::vector<double> l(n, 1.), mu(n, 0.), z(n, 0.), c(n, 0.), b(n - 1, 0.), d(n - 1, 0.);
    for (std::size_t i = 1; i + 1 < n; ++i) {
        l[i] = 2. * (pts[i + 1].x - pts[i - 1].x) - h[i - 1] * mu[i - 1];
        mu[i] = h[i] / l[i];
        z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i];
    }
    for (std::size_t j = n - 1; j-- > 0;) {
        c[j] = z[j] - mu[j] * c[j + 1];
        b[j] = (pts[j + 1].y - pts[j].y) / h[j] - h[j] * (c[j + 1] + 2. * c[j]) / 3.;
        d[j] = (c[j + 1] - c[j]) / (3. * h[j]);
    }
    std::vector<double> out;
    out.reserve(xq.size());
    for (double x : xq) {
        auto it = std::upper_bound(pts.begin(), pts.end(), x, [](double v, const Point& p) { return v < p.x; });
        std::size_t i = it == pts.begin() ? 0 : static_cast<std::size_t>(it - pts.begin() - 1);
        if (i >= n - 1) i = n - 2;
        const double dx = x - pts[i].x;
        out.push_back(pts[i].y + dx * (b[i] + dx * (c[i] + dx * d[i])));
    }
    return out;
}

std::vector<double> akima_spline_eval(std::span<const Point> pts, std::span<const double> xq) {
    const std::size_t n = pts.size();
    std::vector<double> m(n + 3);
    for (std::size_t i = 0; i + 1 < n; ++i) {
        m[i + 2] = (pts[i + 1].y - pts[i].y) / (pts[i + 1].x - pts[i].x);
    }
    m[1] = 2. * m[2] - m[3];
    m[0] = 2. * m[1] - m[2];
    m[n + 1] = 2. * m[n] - m[n - 1];
    m[n + 2] = 2. * m[n + 1] - m[n];

    std::vector<double> t(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double w1 = std::abs(m[i + 3] - m[i + 2]);
        const double w2 = std::abs(m[i + 1] - m[i]);
        t[i] = (w1 + w2) > 0. ? (w1 * m[i + 1] + w2 * m[i + 2]) / (w1 + w2)
                              : 0.5 * (m[i + 1] + m[i + 2]);
    }
    std::vector<double> out;
    out.reserve(xq.size());
    for (double x : xq) {
        auto it = std::upper_bound(pts.begin(), pts.end(), x, [](double v, const Point& p) { return v < p.x; });
        std::size_t i = it == pts.begin() ? 0 : static_cast<std::size_t>(it - pts.begin() - 1);
        if (i >= n - 1) i = n - 2;
        const double h = pts[i + 1].x - pts[i].x;
        const double dx = x - pts[i].x;
        const double slope = m[i + 2];
        const double c = (3. * slope - 2. * t[i] - t[i + 1]) / h;
        const double d = (t[i] + t[i + 1] - 2. * slope) / (h * h);
        out.push_back(pts[i].y + dx * (t[i] + dx * (c + dx * d)));
    }
    return out;
}

std::vector<double> lowess_eval(std::span<const Point> pts, std::span<const double> xq, double span_frac = 0.5) {
    const std::size_t n = pts.size();
    const std::size_t k = std::clamp<std::size_t>(static_cast<std::size_t>(std::ceil(span_frac * n)), 3, n);

    const auto local_fit = [&](double x0, std::span<const double> rob_w) {
        std::vector<std::pair<double, std::size_t>> dists(n);
        for (std::size_t j = 0; j < n; ++j) dists[j] = {std::abs(pts[j].x - x0), j};
        std::nth_element(dists.begin(), dists.begin() + static_cast<std::ptrdiff_t>(k - 1), dists.end());
        double h = 0.;
        for (std::size_t m = 0; m < k; ++m) h = std::max(h, dists[m].first);
        if (!(h > 0.)) {
            double num_y = 0., den_w = 0.;
            for (std::size_t j = 0; j < n; ++j) {
                if (pts[j].x == x0) { num_y += rob_w[j] * pts[j].y; den_w += rob_w[j]; }
            }
            return den_w > 0. ? num_y / den_w : pts[0].y;
        }
        double sw = 0., swx = 0., swy = 0., swxx = 0., swxy = 0.;
        for (std::size_t j = 0; j < n; ++j) {
            const double u = std::abs(pts[j].x - x0) / h;
            if (u >= 1.) continue;
            const double t = 1. - u * u * u;
            const double w = rob_w[j] * t * t * t;
            const double dx = pts[j].x - x0;
            sw += w;
            swx += w * dx;
            swy += w * pts[j].y;
            swxx += w * dx * dx;
            swxy += w * dx * pts[j].y;
        }
        if (!(sw > 0.)) return 0.;
        const double det = sw * swxx - swx * swx;
        if (det <= 1e-18 * sw * std::max(1., swxx)) return swy / sw;
        return (swxx * swy - swx * swxy) / det;
    };

    std::vector<double> rob_w(n, 1.), yhat(n), res(n);
    for (int iter = 0; iter < 3; ++iter) {
        for (std::size_t i = 0; i < n; ++i) {
            yhat[i] = local_fit(pts[i].x, rob_w);
            res[i] = std::abs(pts[i].y - yhat[i]);
        }
        if (iter == 2) break;
        auto sorted_res = res;
        std::sort(sorted_res.begin(), sorted_res.end());
        const double s = 6. * median_sorted(sorted_res);
        if (!(s > 0.)) break;
        for (std::size_t i = 0; i < n; ++i) {
            const double u = res[i] / s;
            rob_w[i] = u < 1. ? (1. - u * u) * (1. - u * u) : 0.;
        }
    }
    std::vector<double> out;
    out.reserve(xq.size());
    for (double x : xq) out.push_back(local_fit(x, rob_w));
    return out;
}

AnalysisResult run_fit_spline_lowess(const Table& table, const std::vector<std::size_t>& cols, double parameter) {
    const auto xc = table.role_column(Role::x);
    require(xc.has_value(), "Marque uma coluna como X.");
    const int mode = parameter == 1. ? 1 : parameter == 2. ? 2 : 0;
    const std::size_t min_pts = mode == 2 ? 6 : 4;
    AnalysisResult result{{L"Série", L"X", L"Y observado", L"Y ajustado", L"Resíduo"}};
    std::wstring notes;
    for (const auto& [name, gcols] : series_groups(table, cols)) {
        const auto pts = unique_sorted_xy(table, *xc, gcols);
        require(pts.size() >= min_pts, mode == 2
            ? "O ajuste LOWESS requer ao menos 6 valores X distintos."
            : "O ajuste por spline requer ao menos 4 valores X distintos.");
        std::vector<double> orig_x, grid_x;
        orig_x.reserve(pts.size());
        for (const auto& pt : pts) orig_x.push_back(pt.x);
        for (int i = 0; i <= 150; ++i) grid_x.push_back(std::lerp(pts.front().x, pts.back().x, i / 150.));

        const auto fit_orig = mode == 0 ? natural_cubic_spline_eval(pts, orig_x)
                            : mode == 1 ? akima_spline_eval(pts, orig_x)
                                        : lowess_eval(pts, orig_x);
        const auto fit_grid = mode == 0 ? natural_cubic_spline_eval(pts, grid_x)
                            : mode == 1 ? akima_spline_eval(pts, grid_x)
                                        : lowess_eval(pts, grid_x);

        double sse = 0.;
        for (std::size_t i = 0; i < pts.size(); ++i) {
            const double r = pts[i].y - fit_orig[i];
            sse += r * r;
            result.rows.push_back({name, num(pts[i].x), num(pts[i].y), num(fit_orig[i]), num(r)});
        }
        Line curve{name, {}};
        curve.points.reserve(grid_x.size());
        for (std::size_t i = 0; i < grid_x.size(); ++i) curve.points.push_back({grid_x[i], fit_grid[i]});
        result.curves.push_back(std::move(curve));
        if (!notes.empty()) notes += L" · ";
        notes += name + L": SQres=" + num(sse) + L", RMSE=" + num(std::sqrt(sse / pts.size()));
    }
    const wchar_t* label = mode == 0 ? L"Spline cúbica natural" : mode == 1 ? L"Spline de Akima" : L"LOWESS (janela 0,5)";
    result.note = std::wstring(label) + L". " + notes + L".";
    return result;
}

// ---------------------------------------------------------------------------
// 19. Smooth / Differentiate / Integrate
// ---------------------------------------------------------------------------

AnalysisResult run_smooth_diff_integrate(const Table& table, const std::vector<std::size_t>& cols, double parameter) {
    const auto xc = table.role_column(Role::x);
    require(xc.has_value(), "Marque uma coluna como X.");
    const int mode = parameter == 1. ? 1 : parameter == 2. ? 2 : parameter == 3. ? 3 : 0;
    const wchar_t* out_label = mode == 0 ? L"Y suavizado (Savitzky–Golay)"
                             : mode == 1 ? L"dY/dX"
                             : mode == 2 ? L"d²Y/dX²"
                                         : L"Integral ∫Y dX";
    AnalysisResult result{{L"Série", L"X", L"Y original", out_label}};
    for (const auto& [name, gcols] : series_groups(table, cols)) {
        const auto pts = unique_sorted_xy(table, *xc, gcols);
        const std::size_t n = pts.size();
        require(n >= (mode == 0 ? 5u : mode == 2 ? 3u : 2u),
                mode == 0 ? "A suavização de Savitzky–Golay de 5 pontos exige ao menos 5 valores X distintos."
              : mode == 2 ? "A segunda derivada exige ao menos 3 valores X distintos."
                          : "São necessários ao menos 2 valores X distintos.");
        std::vector<double> out(n, 0.);
        if (mode == 0) {
            for (std::size_t i = 0; i < n; ++i) {
                const std::size_t start = i < 2 ? 0 : (i + 2 >= n ? n - 5 : i - 2);
                const double x0 = pts[i].x;
                double span = std::max(1e-12, pts[start + 4].x - pts[start].x);
                std::vector<std::vector<double>> ata(3, std::vector<double>(3, 0.));
                std::vector<double> aty(3, 0.);
                for (std::size_t j = 0; j < 5; ++j) {
                    const double u = (pts[start + j].x - x0) / span;
                    const std::array<double, 3> phi{1., u, u * u};
                    for (std::size_t a = 0; a < 3; ++a) {
                        aty[a] += phi[a] * pts[start + j].y;
                        for (std::size_t b = 0; b < 3; ++b) ata[a][b] += phi[a] * phi[b];
                    }
                }
                out[i] = solve_linear(std::move(ata), std::move(aty))[0];
            }
        } else if (mode == 1) {
            out[0] = (pts[1].y - pts[0].y) / (pts[1].x - pts[0].x);
            for (std::size_t i = 1; i + 1 < n; ++i) {
                out[i] = (pts[i + 1].y - pts[i - 1].y) / (pts[i + 1].x - pts[i - 1].x);
            }
            out[n - 1] = (pts[n - 1].y - pts[n - 2].y) / (pts[n - 1].x - pts[n - 2].x);
        } else if (mode == 2) {
            for (std::size_t i = 1; i + 1 < n; ++i) {
                const double d1 = (pts[i + 1].y - pts[i].y) / (pts[i + 1].x - pts[i].x);
                const double d0 = (pts[i].y - pts[i - 1].y) / (pts[i].x - pts[i - 1].x);
                out[i] = 2. * (d1 - d0) / (pts[i + 1].x - pts[i - 1].x);
            }
            out[0] = out[1];
            out[n - 1] = out[n - 2];
        } else {
            out[0] = 0.;
            for (std::size_t i = 1; i < n; ++i) {
                out[i] = out[i - 1] + 0.5 * (pts[i].x - pts[i - 1].x) * (pts[i].y + pts[i - 1].y);
            }
        }
        Line curve{name, {}};
        curve.points.reserve(n);
        for (std::size_t i = 0; i < n; ++i) {
            result.rows.push_back({name, num(pts[i].x), num(pts[i].y), num(out[i])});
            curve.points.push_back({pts[i].x, out[i]});
        }
        result.curves.push_back(std::move(curve));
    }
    result.note = std::wstring(out_label) + L" calculado sobre as médias em cada X distinto.";
    return result;
}

// ---------------------------------------------------------------------------
// 20. Row Statistics
// ---------------------------------------------------------------------------

AnalysisResult run_row_statistics(const Table& table, const std::vector<std::size_t>& cols) {
    const auto groups = series_groups(table, cols);
    require(!groups.empty(), "Selecione ao menos uma série com colunas de valor.");
    AnalysisResult result{{L"Linha", L"Grupo", L"n", L"Média", L"DP", L"EPM", L"IC95% inf.", L"IC95% sup.", L"CV (%)"}};
    for (std::size_t r = 0; r < table.rows.size(); ++r) {
        std::vector<std::pair<std::wstring, SampleSummary>> row_groups;
        bool any = false;
        for (const auto& [name, gcols] : groups) {
            std::vector<double> vals;
            for (auto c : gcols) vals.push_back(analysis_cell(table, r, c));
            const auto s = summarize(vals);
            if (s.n > 0) any = true;
            row_groups.emplace_back(name, s);
        }
        if (!any) continue;
        const auto rlabel = table.row_label(r);
        for (const auto& [name, s] : row_groups) {
            if (!s.n) continue;
            const double sem = s.sem();
            const double ci = s.n > 1 ? t_975(static_cast<double>(s.n - 1)) * sem : nan;
            const double cv = (s.n > 1 && s.mean != 0.) ? 100. * s.sd / std::abs(s.mean) : nan;
            result.rows.push_back({rlabel, name, ntext(s.n), num(s.mean), num(s.sd), num(sem),
                                   num(s.mean - ci), num(s.mean + ci), num(cv)});
        }
    }
    require(!result.rows.empty(), "Nenhuma linha possui valores numéricos válidos.");
    result.note = L"Estatísticas por linha calculadas sobre as réplicas de cada grupo.";
    return result;
}

} // namespace

NestedComparisonInput nested_comparison_input(const Table& table, const std::vector<std::size_t>& cols) {
    const auto st = compute_nested(table, cols);
    return {st.group_names, st.group_means, st.group_counts, st.ms_subcol, st.df2};
}

Table create_cleaned_table_without_outliers(const Table& source, const Analysis& analysis) {
    require(analysis.method == static_cast<std::uint32_t>(Method::identify_outliers),
            "Selecione uma análise de identificação de outliers.");
    require(!analysis.columns.empty(), "Nenhuma coluna selecionada na análise de outliers.");
    for (auto col : analysis.columns) {
        require(col < source.columns.size() && source.columns[col].role == Role::value,
                "A análise referencia uma coluna ausente na tabela.");
    }
    const auto reports = detect_outliers(source, analysis.columns, analysis.parameter);
    Table cleaned = source;
    cleaned.id = 0;
    cleaned.name = source.name + L" (sem outliers)";
    cleaned.transform.reset();
    cleaned.transform_status.clear();
    for (const auto& rep : reports) {
        for (const auto& out : rep.outliers) {
            if (out.row < cleaned.rows.size() && out.col < cleaned.rows[out.row].size()) {
                cleaned.rows[out.row][out.col].excluded = true;
            }
        }
    }
    return cleaned;
}

AnalysisResult analyze_extra(const Table& table, const Analysis& command) {
    using M = Method;
    const auto method = static_cast<M>(command.method);
    const auto& cols = command.columns;
    switch (method) {
    case M::normality_tests: return run_normality_tests(table, cols, command.parameter == 1.);
    case M::identify_outliers: return run_identify_outliers(table, cols, command.parameter);
    case M::kolmogorov_smirnov_2sample: return run_ks_2sample(table, cols);
    case M::ratio_paired_t: return run_ratio_paired_t(table, cols);
    case M::brown_forsythe_anova: return run_brown_forsythe_anova(table, cols);
    case M::nested_one_way_anova: return run_nested_one_way_anova(table, cols);
    case M::chi_square_trend: return run_chi_square_trend(table, cols);
    case M::diagnostic_test: return run_diagnostic_test(table, cols);
    case M::parts_goodness_of_fit: return run_parts_goodness_of_fit(table, cols);
    case M::binomial_test: return run_binomial_test(table, cols, command.parameter);
    case M::gehan_breslow_wilcoxon: return run_gehan_breslow_wilcoxon(table, cols);
    case M::log_rank_trend: return run_log_rank_trend(table, cols);
    case M::correlation_matrix: return run_correlation_matrix(table, cols, command.parameter == 1.);
    case M::compare_linear_slopes: return run_compare_linear_slopes(table, cols);
    case M::deming_regression: return run_deming_regression(table, cols, command.parameter);
    case M::logistic_regression: return run_logistic_regression(table, cols);
    case M::poisson_regression: return run_poisson_regression(table, cols);
    case M::fit_spline_lowess: return run_fit_spline_lowess(table, cols, command.parameter);
    case M::smooth_differentiate_integrate: return run_smooth_diff_integrate(table, cols, command.parameter);
    case M::row_statistics: return run_row_statistics(table, cols);
    default: throw std::runtime_error("Método não suportado.");
    }
}

}
