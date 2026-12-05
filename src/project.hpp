#pragma once

#include <array>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace graphium {

enum class TableKind : std::uint32_t { xy, column, grouped, contingency, survival, parts, variables, nested };
enum class Role : std::uint32_t { value, x, label, auxiliary };
enum class PlotKind : std::uint32_t { scatter, line, dots, bars, grouped, stacked, heatmap, histogram, survival, pie,
                                        roc, bland_altman, boxplot, p_distribution, violin,
                                        before_after, bars_dots, area_plot, donut, forest, volcano, qq_plot, grouped_dots, horizontal_bars };
enum class ErrorBars : std::uint32_t { none, sd, sem };
enum class Whiskers : std::uint32_t { min_max, tukey, p10, p5, p2_5, p1, all_points };
enum class ViolinSmoothing : std::uint32_t { light, medium, heavy };
enum class ViolinLine : std::uint32_t { hidden, solid, dashed, dotted };
enum class ColorScheme : std::uint32_t { classic, okabe_ito, monochrome, pastel };
enum class GraphPresetKind : std::uint32_t { swiss_scientific, publication_minimal, accessible_okabe, presentation_contrast };
enum class FitWeighting : std::uint32_t { uniform, inverse_x, inverse_x_squared, fitted_y, fitted_y_squared, inverse_sd_squared };
enum class StartBasis : std::uint32_t { constant, xmin, xmax, xmid, xrange, ymin, ymax, ymid, yrange, ymean };
enum class ParameterMode : std::uint32_t { independent, shared, fixed };
enum class EquationType : std::uint32_t { explicit_value, implicit_value, differential };
enum class TransformOperation : std::uint32_t {
    offset, scale, divide, power, log10, natural_log, exp10, square_root, reciprocal,
    normalize_range, percent_constant, percent_first, percent_last, subtract_first, subtract_last, z_score, gaussian_noise,
    logit, rank_values, absolute_value, arcsine_sqrt, divide_first_mean, divide_last_mean, percent_diff_baseline, cumulative_sum
};
enum class TransformTarget : std::uint32_t { values, x, both };

struct TableTransform {
    std::uint32_t source = 0;
    TransformOperation operation = TransformOperation::log10;
    TransformTarget target = TransformTarget::values;
    double parameter = 1;
    std::uint32_t seed = 1;
};

struct Column {
    std::wstring name;
    Role role = Role::value;
    std::wstring group;
};

struct Cell {
    std::wstring text;
    bool excluded = false;
};

struct Table {
    std::uint32_t id = 0;
    std::wstring name;
    TableKind kind = TableKind::column;
    std::vector<Column> columns;
    std::vector<std::vector<Cell>> rows;
    std::wstring notes;
    std::optional<TableTransform> transform;
    std::wstring transform_status;

    const Cell& at(std::size_t row, std::size_t col) const;
    Cell& edit(std::size_t row, std::size_t col);
    void add_column(Column column);
    std::vector<std::size_t> value_columns() const;
    std::optional<std::size_t> role_column(Role role) const;
    std::wstring row_label(std::size_t row) const;
};

struct EquationParameter {
    std::wstring name;
    double initial = 1.;
    StartBasis basis = StartBasis::constant;
    ParameterMode mode = ParameterMode::independent;
    std::optional<double> lower, upper;
};

struct UserEquation {
    std::wstring definition;
    std::vector<EquationParameter> parameters;
    EquationType type = EquationType::explicit_value;
    double x0 = 0.;
};

enum class ComparisonTest : std::uint32_t {
    tukey, dunnett, bonferroni, sidak, holm_sidak, fisher_lsd, benjamini_hochberg, benjamini_yekutieli,
    games_howell, tamhane_t2, dunn, dunn_unadjusted, benjamini_krieger_yekutieli, dunnett_t3, newman_keuls
};
enum class ComparisonScope : std::uint32_t { groups, rows, groups_in_rows, rows_in_groups, cells };
enum class ComparisonPairs : std::uint32_t { all, control, selected };

struct ComparisonOptions {
    ComparisonTest test = ComparisonTest::tukey;
    ComparisonScope scope = ComparisonScope::groups;
    ComparisonPairs pairs = ComparisonPairs::all;
    double alpha = .05;
    bool separate = true;
    std::size_t control = 0;
    std::vector<std::array<std::size_t, 2>> selected;
};

enum class FrequencyScale : std::uint32_t { count, fraction, percent };
enum class FrequencyBinning : std::uint32_t { automatic, fixed, exact };

struct FrequencyOptions {
    FrequencyBinning binning = FrequencyBinning::automatic;
    FrequencyScale scale = FrequencyScale::count;
    bool cumulative = false, replicate_means = false;
    double width = 1., first_center = 0.;
    std::optional<double> last_center, maximum;
};

constexpr std::size_t max_builtin_fit_parameters = 6;

struct Analysis {
    std::uint32_t id = 0;
    std::uint32_t table = 0;
    std::wstring title;
    std::uint32_t method = 0;
    std::vector<std::size_t> columns;
    double parameter = 0;
    std::uint32_t shared_parameters = 0;
    FitWeighting weighting = FitWeighting::uniform;
    std::array<std::optional<double>, max_builtin_fit_parameters> fixed_parameters{};
    std::optional<UserEquation> equation;
    std::optional<ComparisonOptions> comparisons;
    std::optional<FrequencyOptions> frequency;
};

struct ViolinOptions {
    ViolinSmoothing smoothing = ViolinSmoothing::medium;
    ViolinLine median = ViolinLine::solid, quartiles = ViolinLine::dashed;
    bool filled = true, points = false;
};

struct AxisRange { std::optional<double> lower, upper, interval; };
bool valid_axis_range(AxisRange range, bool logarithmic);
enum class CurveBand : std::uint32_t { none, confidence, prediction };

struct Graph {
    std::uint32_t id = 0;
    std::uint32_t table = 0;
    std::wstring title;
    PlotKind kind = PlotKind::scatter;
    std::wstring xlabel, ylabel;
    ErrorBars error = ErrorBars::sem;
    bool legend = true, log_x = false, log_y = false;
    std::uint32_t fit = 0;
    Whiskers whiskers = Whiskers::min_max;
    bool box_mean = false;
    ViolinOptions violin;
    std::optional<AxisRange> x_range, y_range;
    CurveBand band = CurveBand::none;
    ColorScheme palette = ColorScheme::classic;
    bool grid = true;
    GraphPresetKind preset = GraphPresetKind::swiss_scientific;
    float stroke_width = 1.4f;
    float marker_radius = 3.2f;
    int title_size = 19;
};

struct Layout {
    std::uint32_t id = 0;
    std::wstring title;
    std::uint32_t columns = 2;
    std::vector<std::uint32_t> graphs;
};

struct Project {
    std::wstring name = L"Projeto sem título";
    std::vector<Table> tables;
    std::vector<Analysis> analyses;
    std::vector<Graph> graphs;
    std::vector<Layout> layouts;
    std::uint32_t next_id = 1;

    std::uint32_t id();
    const Table* find_table(std::uint32_t id) const;
    const Analysis* find_analysis(std::uint32_t id) const;
    const Graph* find_graph(std::uint32_t id) const;
    std::uint32_t duplicate_table(std::uint32_t id, bool family, std::wstring_view prefix, bool clear = false);
    void remove_table(std::uint32_t id);
    void remove_column(Table& table, std::size_t column);
    void remove_graph(std::uint32_t id);
    void remove_analysis(std::uint32_t id);
    void refresh_transforms();
};

using TextRows = std::vector<std::vector<std::wstring>>;
using NumericGroup = std::pair<std::wstring, std::vector<std::size_t>>;

std::wstring table_kind_label(TableKind kind);
std::wstring plot_kind_label(PlotKind kind);
std::vector<PlotKind> compatible_plots(TableKind kind);
std::vector<NumericGroup> series_groups(const Table&, const std::vector<std::size_t>&);
Table new_table(std::wstring name, TableKind kind);
Project example_project();
std::wstring wide(std::string_view text);
std::string utf8(std::wstring_view text);
std::wstring trim(std::wstring_view text);
std::wstring number_text(double number, int precision = 8);
std::optional<double> number(std::wstring_view text);
std::vector<double> numeric_column(const Table&, std::size_t index);
std::wstring transform_label(TransformOperation);
std::wstring transform_parameter_label(TransformOperation);
void validate_transform(const TableTransform&);
void calculate_transform(Table& destination, const Table& source);
Table transpose_table(const Table& source, std::wstring name);
void sort_table_rows(Table& table, std::size_t col_index, bool ascending);
void reverse_table_rows(Table& table);
Table prune_table_rows(const Table& source, std::size_t step, bool average_blocks, std::wstring name);
Table remove_baseline_table(const Table& source, std::size_t baseline_col, int mode, std::wstring name);
Table create_series_table(std::wstring name, double start, double end, std::size_t count, bool logarithmic);
TextRows parse_delimited(std::wstring_view, wchar_t delimiter);
wchar_t detect_delimiter(std::wstring_view);
std::wstring format_delimited(const TextRows&, wchar_t delimiter);
std::wstring read_text(const std::filesystem::path&);
Table import_delimited(const std::filesystem::path&, std::wstring name, TableKind, bool header, wchar_t delimiter);
std::vector<Table> import_prism(const std::filesystem::path&);
void export_prism_xml(const std::filesystem::path&, const Project&);
void write_text(const std::filesystem::path&, std::string_view, bool bom = false);
void save_project(const std::filesystem::path&, const Project&);
Project load_project(const std::filesystem::path&);

}
