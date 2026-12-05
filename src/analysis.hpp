#pragma once

#include "project.hpp"

namespace graphium {

enum class Method : std::uint32_t {
    describe, one_sample, welch, student, paired, anova, pearson, spearman, linear, quadratic,
    area, holm_welch, contingency, fisher, parts, kaplan_meier, log_rank, nested_welch, odds, bland_altman,
    exponential_decay, michaelis_menten, dose_response, log_dose_response,
    two_way, three_way, repeated_anova, repeated_rows, repeated_columns, multiple_linear, rowwise_welch,
    mann_whitney, wilcoxon_paired, wilcoxon_one_sample, kruskal_wallis, friedman, roc, welch_anova,
    repeated_gg, repeated_rows_gg, repeated_columns_gg, simulation,
    mixed_one_way, mixed_rows, mixed_columns, custom_curve,
    repeated_both, repeated_both_gg, mixed_both, mixed_both_gg,
    repeated_three_way, mixed_three_way, p_values, frequency_distribution,
    gaussian, two_gaussians, lognormal, lorentzian, two_lorentzians,
    cumulative_gaussian_fraction, cumulative_gaussian_percent, cumulative_gaussian_count,
    cubic, quartic, quintic, sextic,
    exponential_association, exponential_growth, logistic_growth, gompertz_growth, one_site_binding, sine_wave,
    normality_tests, identify_outliers, kolmogorov_smirnov_2sample, ratio_paired_t, brown_forsythe_anova,
    nested_one_way_anova, chi_square_trend, diagnostic_test, parts_goodness_of_fit, binomial_test,
    gehan_breslow_wilcoxon, log_rank_trend, correlation_matrix, compare_linear_slopes, deming_regression,
    logistic_regression, poisson_regression, fit_spline_lowess, smooth_differentiate_integrate, row_statistics,
    two_phase_decay, two_phase_association, plateau_then_decay, log_dose_response_3p, dose_response_5p,
    bell_shaped_dose_response, biphasic_dose_response, one_site_total_ns, two_site_specific, one_site_hill,
    one_site_competition, two_site_competition, allosteric_sigmoidal, substrate_inhibition, competitive_inhibition,
    line_through_origin, segmental_linear, semilog_line, beta_growth, damped_sine_wave,
    exponential_plateau, linear_quadratic_survival
};

struct Point { double x, y; };
struct CurveInterval { double confidence_half, prediction_half; };
struct Line {
    std::wstring name;
    std::vector<Point> points;
    std::vector<CurveInterval> intervals;
};
struct ComparisonResult {
    std::vector<std::wstring> headings;
    TextRows rows;
    std::wstring note;
    std::wstring action_label;
};
struct AnalysisResult {
    std::vector<std::wstring> headings;
    TextRows rows;
    std::wstring note;
    std::vector<Line> curves;
    std::optional<ComparisonResult> comparisons;
};

struct SampleSummary {
    std::size_t n = 0;
    double mean = 0;
    double sd = 0;
    double sem() const;
};

struct SurvivalPoint {
    double time, probability;
    int risk, events, censored;
};
struct SurvivalCurve {
    std::wstring name;
    std::vector<SurvivalPoint> points;
};

std::wstring method_label(Method);
std::vector<Method> compatible_methods(TableKind);
std::size_t default_column_count(Method, std::size_t available);
bool is_fit(Method);
bool is_polynomial_fit(Method);
bool supports_multiple_comparisons(Method);
bool controls_fdr(ComparisonTest);
std::optional<Method> linked_plot_method(PlotKind);
std::vector<std::wstring> nonlinear_parameter_labels(Method);
std::wstring fit_weighting_label(FitWeighting);
std::wstring comparison_test_label(ComparisonTest);
SampleSummary summarize(const std::vector<double>& values);
std::vector<SurvivalCurve> survival_curves(const Table&, const std::vector<std::size_t>&);
AnalysisResult analyze(const Table&, const Analysis&);
std::uint32_t add_simulation(Project&, std::uint32_t source, std::wstring title, double sd, std::uint32_t seed);
void regenerate_simulation(Project&, std::uint32_t analysis);

}
