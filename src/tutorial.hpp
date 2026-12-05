#pragma once

#include "analysis.hpp"
#include "plot.hpp"

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace graphium {

enum class TutorialCategory : std::uint32_t { analysis, curve_fit, plot, transform, utility, table_kind, layout };

enum class UtilityId : std::uint32_t {
    transpose = 1, sort_rows, reverse_rows, prune_rows, remove_baseline, create_series, paste_transpose, layout_panel
};

struct TutorialEntry {
    TutorialCategory category;
    std::uint32_t id;
    std::wstring title;
    std::wstring group;
    std::wstring summary;
    std::wstring formula;
    std::vector<std::wstring> steps;
    TableKind sample_kind;
    std::function<std::uint32_t(Project&)> load_sample;
};

const std::vector<TutorialEntry>& all_tutorials();
const TutorialEntry* find_tutorial(TutorialCategory category, std::uint32_t id);

}
