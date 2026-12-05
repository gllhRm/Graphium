#pragma once

#include "analysis.hpp"

namespace graphium {

struct NestedComparisonInput {
    std::vector<std::wstring> group_names;
    std::vector<double> group_means;
    std::vector<std::size_t> group_counts;
    double ms_error = 0.;
    double df_error = 0.;
};

AnalysisResult analyze_extra(const Table& table, const Analysis& command);
NestedComparisonInput nested_comparison_input(const Table& table, const std::vector<std::size_t>& cols);
Table create_cleaned_table_without_outliers(const Table& source, const Analysis& analysis);

}
