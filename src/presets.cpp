#include "presets.hpp"

#include <array>
#include <charconv>
#include <fstream>
#include <sstream>
#include <system_error>

namespace graphium {
namespace {

std::string trim_sv(std::string_view text) {
    constexpr std::string_view ws = " \t\r\n";
    const auto first = text.find_first_not_of(ws);
    if (first == std::string_view::npos) return {};
    const auto last = text.find_last_not_of(ws);
    return std::string(text.substr(first, last - first + 1));
}

template<typename Enum>
Enum parse_enum(std::string_view value, Enum fallback, Enum max_value) {
    std::uint32_t parsed = 0;
    const auto [ptr, ec] = std::from_chars(value.data(), value.data() + value.size(), parsed);
    if (ec != std::errc{} || ptr != value.data() + value.size()) return fallback;
    if (parsed > static_cast<std::uint32_t>(max_value)) return fallback;
    return static_cast<Enum>(parsed);
}

bool write_file_atomic(const std::filesystem::path& path, std::string_view content) {
    std::error_code ec;
    const auto dir = std::filesystem::absolute(path, ec).parent_path();
    if (ec || dir.empty()) return false;
    std::filesystem::create_directories(dir, ec);
    if (ec) return false;

    wchar_t tmp[MAX_PATH]{};
    if (!GetTempFileNameW(dir.c_str(), L"prs", 0, tmp)) return false;

    bool ok = false;
    {
        std::ofstream out(std::filesystem::path(tmp), std::ios::binary | std::ios::trunc);
        if (out) {
            out.write(content.data(), static_cast<std::streamsize>(content.size()));
            out.flush();
            ok = static_cast<bool>(out);
        }
    }
    if (!ok || !MoveFileExW(tmp, path.c_str(), MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH)) {
        DeleteFileW(tmp);
        return false;
    }
    return true;
}

}

UiPresetMetrics ui_preset_metrics(UiPresetKind kind) {
    switch (kind) {
    case UiPresetKind::swiss_compact:
        return UiPresetMetrics{UiPresetKind::swiss_compact, 196, 14, 28, 4};
    case UiPresetKind::swiss_comfort:
        return UiPresetMetrics{UiPresetKind::swiss_comfort, 248, 16, 40, 8};
    case UiPresetKind::swiss_standard:
    default:
        return UiPresetMetrics{UiPresetKind::swiss_standard, 224, 15, 34, 6};
    }
}

GraphPresetMetrics graph_preset_metrics(GraphPresetKind kind) {
    switch (kind) {
    case GraphPresetKind::publication_minimal:
        return GraphPresetMetrics{GraphPresetKind::publication_minimal, ColorScheme::monochrome, false, true, 1.8f, 3.5f, 18};
    case GraphPresetKind::accessible_okabe:
        return GraphPresetMetrics{GraphPresetKind::accessible_okabe, ColorScheme::okabe_ito, true, true, 1.6f, 3.8f, 19};
    case GraphPresetKind::presentation_contrast:
        return GraphPresetMetrics{GraphPresetKind::presentation_contrast, ColorScheme::classic, true, true, 2.2f, 4.2f, 21};
    case GraphPresetKind::swiss_scientific:
    default:
        return GraphPresetMetrics{GraphPresetKind::swiss_scientific, ColorScheme::classic, true, true, 1.4f, 3.2f, 19};
    }
}

TablePresetMetrics table_preset_metrics(TablePresetKind kind) {
    switch (kind) {
    case TablePresetKind::compact_analytical:
        return TablePresetMetrics{TablePresetKind::compact_analytical, true, true, true, 23, 4,
                                  swiss_paper, swiss_surface, swiss_surface};
    case TablePresetKind::clean_paper:
        return TablePresetMetrics{TablePresetKind::clean_paper, false, false, true, 32, 6,
                                  swiss_paper, swiss_surface, swiss_paper};
    case TablePresetKind::swiss_grid:
    default:
        return TablePresetMetrics{TablePresetKind::swiss_grid, true, true, true, 28, 6,
                                  swiss_paper, swiss_surface, swiss_surface};
    }
}

void apply_graph_preset(Graph& graph, GraphPresetKind kind) {
    const auto m = graph_preset_metrics(kind);
    graph.preset = m.kind;
    graph.palette = m.palette;
    graph.grid = m.grid;
    graph.legend = m.legend;
    graph.stroke_width = m.stroke_width;
    graph.marker_radius = m.marker_radius;
    graph.title_size = m.title_size;
}

std::wstring ui_preset_label(UiPresetKind kind) {
    switch (kind) {
    case UiPresetKind::swiss_compact: return L"Swiss Compacto";
    case UiPresetKind::swiss_comfort: return L"Swiss Conforto";
    case UiPresetKind::swiss_standard:
    default: return L"Swiss Padrão";
    }
}

std::wstring graph_preset_label(GraphPresetKind kind) {
    switch (kind) {
    case GraphPresetKind::publication_minimal: return L"Publicação Minimalista";
    case GraphPresetKind::accessible_okabe: return L"Acessível (Okabe–Ito)";
    case GraphPresetKind::presentation_contrast: return L"Apresentação";
    case GraphPresetKind::swiss_scientific:
    default: return L"Swiss Científico";
    }
}

std::wstring table_preset_label(TablePresetKind kind) {
    switch (kind) {
    case TablePresetKind::compact_analytical: return L"Compacto Analítico";
    case TablePresetKind::clean_paper: return L"Leitura Limpa";
    case TablePresetKind::swiss_grid:
    default: return L"Grade Swiss";
    }
}

std::vector<UiPresetKind> all_ui_presets() {
    return {UiPresetKind::swiss_standard, UiPresetKind::swiss_compact, UiPresetKind::swiss_comfort};
}

std::vector<GraphPresetKind> all_graph_presets() {
    return {GraphPresetKind::swiss_scientific, GraphPresetKind::publication_minimal,
            GraphPresetKind::accessible_okabe, GraphPresetKind::presentation_contrast};
}

std::vector<TablePresetKind> all_table_presets() {
    return {TablePresetKind::swiss_grid, TablePresetKind::compact_analytical, TablePresetKind::clean_paper};
}

std::filesystem::path presets_path() {
    DWORD needed = GetEnvironmentVariableW(L"LOCALAPPDATA", nullptr, 0);
    if (needed == 0) return {};
    std::wstring dir(needed, L'\0');
    const DWORD written = GetEnvironmentVariableW(L"LOCALAPPDATA", dir.data(), needed);
    if (written == 0 || written >= needed) return {};
    dir.resize(written);
    if (dir.empty()) return {};
    return std::filesystem::path(dir) / L"Graphium" / L"presets.cfg";
}

bool save_presets(const AppPresets& presets) {
    const auto path = presets_path();
    if (path.empty()) return false;
    std::ostringstream os;
    os << "version=1\n"
       << "ui=" << static_cast<std::uint32_t>(presets.ui) << '\n'
       << "default_graph=" << static_cast<std::uint32_t>(presets.default_graph) << '\n'
       << "table=" << static_cast<std::uint32_t>(presets.table) << '\n'
       << "animations_enabled=" << (presets.animations_enabled ? 1 : 0) << '\n';
    return write_file_atomic(path, os.str());
}

AppPresets load_presets() {
    AppPresets result;
    const auto path = presets_path();
    if (path.empty()) return result;

    std::error_code ec;
    if (!std::filesystem::exists(path, ec) || ec) return result;

    std::ifstream in(path, std::ios::binary);
    if (!in) return result;

    std::string line;
    int lines_read = 0;
    while (lines_read < 64 && std::getline(in, line)) {
        ++lines_read;
        const auto eq = line.find('=');
        if (eq == std::string::npos) continue;
        const auto key = trim_sv(std::string_view(line).substr(0, eq));
        const auto val = trim_sv(std::string_view(line).substr(eq + 1));
        if (key == "ui") {
            result.ui = parse_enum(val, result.ui, UiPresetKind::swiss_comfort);
        } else if (key == "default_graph") {
            result.default_graph = parse_enum(val, result.default_graph, GraphPresetKind::presentation_contrast);
        } else if (key == "table") {
            result.table = parse_enum(val, result.table, TablePresetKind::clean_paper);
        } else if (key == "animations_enabled") {
            if (val == "0" || val == "false") result.animations_enabled = false;
            else if (val == "1" || val == "true") result.animations_enabled = true;
        }
    }
    return result;
}

}
