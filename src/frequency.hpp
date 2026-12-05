#pragma once

#include "project.hpp"

namespace graphium {

struct FrequencySeries {
    std::wstring name;
    std::vector<double> values;
    std::size_t included = 0, omitted = 0;
};

struct FrequencyDistribution {
    std::vector<double> positions;
    std::vector<FrequencySeries> series;
    double width = 0.;
    bool cumulative = false;
    FrequencyScale scale = FrequencyScale::count;
};

void validate_frequency_options(const FrequencyOptions&);
FrequencyDistribution frequency_distribution(const Table&, const std::vector<std::size_t>&, const FrequencyOptions&);
std::wstring frequency_axis(const FrequencyDistribution&);

}
