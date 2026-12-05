#pragma once

#include "project.hpp"

#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

#include <cstdint>
#include <filesystem>
#include <string>
#include <string_view>
#include <vector>

namespace graphium {

inline constexpr COLORREF swiss_paper = RGB(255, 255, 255);
inline constexpr COLORREF swiss_surface = RGB(247, 247, 248);
inline constexpr COLORREF swiss_accent = RGB(0, 47, 167);
inline constexpr COLORREF swiss_active_tint = RGB(234, 239, 252);
inline constexpr COLORREF swiss_ink = RGB(25, 26, 30);
inline constexpr COLORREF swiss_muted = RGB(83, 86, 94);
inline constexpr COLORREF swiss_rule = RGB(217, 219, 225);
inline constexpr wchar_t swiss_font_face[] = L"Segoe UI";

enum class UiPresetKind : std::uint32_t { swiss_standard, swiss_compact, swiss_comfort };
enum class TablePresetKind : std::uint32_t { swiss_grid, compact_analytical, clean_paper };

struct UiPresetMetrics {
    UiPresetKind kind = UiPresetKind::swiss_standard;
    int rail_width = 224;
    int font_px = 15;
    int sidebar_row_height = 34;
    int corner_radius = 6;
    COLORREF paper = swiss_paper;
    COLORREF surface = swiss_surface;
    COLORREF accent = swiss_accent;
    COLORREF active_tint = swiss_active_tint;
    COLORREF ink = swiss_ink;
    COLORREF muted = swiss_muted;
    COLORREF rule = swiss_rule;
    std::wstring_view font_face = swiss_font_face;
};

struct GraphPresetMetrics {
    GraphPresetKind kind = GraphPresetKind::swiss_scientific;
    ColorScheme palette = ColorScheme::classic;
    bool grid = true;
    bool legend = true;
    float stroke_width = 1.4f;
    float marker_radius = 3.2f;
    int title_size = 19;
    COLORREF paper = swiss_paper;
    COLORREF surface = swiss_surface;
    COLORREF accent = swiss_accent;
    COLORREF ink = swiss_ink;
    COLORREF rule = swiss_rule;
    std::wstring_view font_face = swiss_font_face;
};

struct TablePresetMetrics {
    TablePresetKind kind = TablePresetKind::swiss_grid;
    bool zebra = true;
    bool vertical_gridlines = true;
    bool horizontal_gridlines = true;
    int grid_row_height = 28;
    int corner_radius = 6;
    COLORREF paper = swiss_paper;
    COLORREF surface = swiss_surface;
    COLORREF odd_row = swiss_surface;
    COLORREF accent = swiss_accent;
    COLORREF active_tint = swiss_active_tint;
    COLORREF ink = swiss_ink;
    COLORREF rule = swiss_rule;
    std::wstring_view font_face = swiss_font_face;
};

struct AppPresets {
    UiPresetKind ui = UiPresetKind::swiss_standard;
    GraphPresetKind default_graph = GraphPresetKind::swiss_scientific;
    TablePresetKind table = TablePresetKind::swiss_grid;
    bool animations_enabled = true;

    bool operator==(const AppPresets&) const = default;
};

UiPresetMetrics ui_preset_metrics(UiPresetKind kind);
GraphPresetMetrics graph_preset_metrics(GraphPresetKind kind);
TablePresetMetrics table_preset_metrics(TablePresetKind kind);
void apply_graph_preset(Graph& graph, GraphPresetKind kind);

std::wstring ui_preset_label(UiPresetKind kind);
std::wstring graph_preset_label(GraphPresetKind kind);
std::wstring table_preset_label(TablePresetKind kind);
std::vector<UiPresetKind> all_ui_presets();
std::vector<GraphPresetKind> all_graph_presets();
std::vector<TablePresetKind> all_table_presets();

std::filesystem::path presets_path();
bool save_presets(const AppPresets& presets);
AppPresets load_presets();

}
