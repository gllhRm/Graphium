#include "project.hpp"
#include "analysis.hpp"
#include "frequency.hpp"
#include "equation.hpp"

#define NOMINMAX
#include <windows.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace graphium {
namespace {

constexpr auto max_file = 64u * 1024 * 1024;
constexpr auto max_rows = 2'000'000u;
constexpr auto max_columns = 4096u;
constexpr std::string_view legacy_magic = "GRAPHM01", linked_magic = "GRAPHM02",
                           shared_magic = "GRAPHM03", weighted_magic = "GRAPHM04",
                           simulation_magic = "GRAPHM05", boxplot_magic = "GRAPHM06",
                           equation_magic = "GRAPHM07", ode_magic = "GRAPHM08",
                           comparisons_magic = "GRAPHM09", frequency_magic = "GRAPHM10",
                           violin_magic = "GRAPHM11", fit_magic = "GRAPHM12",
                           range_magic = "GRAPHM13", intervals_magic = "GRAPHM14",
                           bands_magic = "GRAPHM15", v16_magic = "GRAPHM16", magic = "GRAPHM17";

std::string bytes(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary | std::ios::ate);
    if (!input) throw std::runtime_error("Não foi possível abrir o arquivo.");
    const auto size = input.tellg();
    if (size < 0 || size > max_file) throw std::runtime_error("O arquivo excede 64 MiB.");
    std::string buffer(static_cast<std::size_t>(size), '\0');
    input.seekg(0);
    if (!input.read(buffer.data(), static_cast<std::streamsize>(size))) {
        throw std::runtime_error("Não foi possível ler o arquivo inteiro.");
    }
    return buffer;
}

void atomic_write(const std::filesystem::path& path, std::string_view content) {
    const auto directory = std::filesystem::absolute(path).parent_path();
    wchar_t tmp[MAX_PATH]{};
    if (!GetTempFileNameW(directory.c_str(), L"gra", 0, tmp)) {
        throw std::runtime_error("Não foi possível criar o arquivo temporário.");
    }
    try {
        std::ofstream out(std::filesystem::path(tmp), std::ios::binary | std::ios::trunc);
        out.write(content.data(), static_cast<std::streamsize>(content.size()));
        out.close();
        if (!out || !MoveFileExW(tmp, path.c_str(), MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH)) {
            throw std::runtime_error("Não foi possível salvar o arquivo.");
        }
    } catch (...) {
        DeleteFileW(tmp);
        throw;
    }
}

struct Writer {
    std::string buffer;
    void integer(std::uint32_t value) {
        for (unsigned shift = 0; shift < 32; shift += 8) buffer.push_back(static_cast<char>(value >> shift));
    }
    void text(std::wstring_view value) {
        const auto encoded = utf8(value);
        integer(static_cast<std::uint32_t>(encoded.size()));
        buffer.append(encoded);
    }
};

struct Reader {
    std::string_view buffer;
    std::uint32_t integer() {
        if (buffer.size() < 4) throw std::runtime_error("Projeto truncado.");
        std::uint32_t value = 0;
        for (unsigned byte = 0; byte < 4; ++byte) {
            value |= static_cast<std::uint32_t>(static_cast<unsigned char>(buffer[byte])) << (8 * byte);
        }
        buffer.remove_prefix(4);
        return value;
    }
    std::uint32_t count(std::uint32_t max) {
        const auto value = integer();
        if (value > max) throw std::runtime_error("O projeto contém uma dimensão inválida.");
        return value;
    }
    std::wstring text() {
        const auto size = integer();
        if (size > buffer.size()) throw std::runtime_error("Texto do projeto truncado.");
        auto decoded = wide(buffer.substr(0, size));
        buffer.remove_prefix(size);
        return decoded;
    }
};

template<class Records>
auto find_record(const Records& records, std::uint32_t id) -> const typename Records::value_type* {
    const auto iter = std::find_if(records.begin(), records.end(), [id](const auto& item) { return item.id == id; });
    return iter == records.end() ? nullptr : &*iter;
}

std::unordered_set<std::uint32_t> table_family(const Project& project, std::uint32_t root) {
    std::unordered_set<std::uint32_t> result{root};
    for (const auto& table : project.tables) {
        if (table.transform && result.contains(table.transform->source)) result.insert(table.id);
    }
    return result;
}

void validate(const Project& project) {
    std::unordered_set<std::uint32_t> ids;
    const auto keep_id = [&](std::uint32_t id) {
        if (id == 0 || id >= project.next_id || !ids.insert(id).second) {
            throw std::runtime_error("O projeto contém identificadores inválidos.");
        }
    };
    for (const auto& table : project.tables) {
        if (table.transform) {
            validate_transform(*table.transform);
            if (!ids.contains(table.transform->source)) throw std::runtime_error("Uma transformação não tem origem válida.");
        }
        keep_id(table.id);
        if (table.columns.empty() || table.columns.size() > max_columns) {
            throw std::runtime_error("O projeto contém uma tabela com número inválido de colunas.");
        }
        if (table.rows.size() > max_rows ||
            (!table.rows.empty() && table.rows.size() > max_rows / table.columns.size())) {
            throw std::runtime_error("O projeto contém uma tabela com dimensões inválidas.");
        }
        for (const auto& row : table.rows) {
            if (row.size() != table.columns.size()) throw std::runtime_error("Largura de tabela inválida.");
        }
    }
    for (const auto& item : project.analyses) {
        keep_id(item.id);
        if (item.method > static_cast<std::uint32_t>(Method::linear_quadratic_survival)) {
            throw std::runtime_error("Método de análise inválido.");
        }
        if ((static_cast<Method>(item.method) == Method::custom_curve) != item.equation.has_value()) {
            throw std::runtime_error("A análise e a configuração da equação não correspondem.");
        }
        if (item.equation) {
            const auto& equation = *item.equation;
            validate_equation_settings(Equation(equation.definition, equation.type, equation.x0), equation.parameters);
        }
        if (item.comparisons) {
            const auto& options = *item.comparisons;
            if (!supports_multiple_comparisons(static_cast<Method>(item.method)) ||
                options.test > ComparisonTest::newman_keuls || options.scope > ComparisonScope::cells ||
                options.pairs > ComparisonPairs::selected || !(options.alpha > 0. && options.alpha < 1.) ||
                options.control >= max_rows || options.selected.size() > 40) {
                throw std::runtime_error("Opções de comparações múltiplas inválidas.");
            }
            for (const auto& [a, b] : options.selected) if (a >= max_rows || b >= max_rows) {
                throw std::runtime_error("Posição inválida em uma comparação.");
            }
        }
        if (item.frequency) {
            if (static_cast<Method>(item.method) != Method::frequency_distribution) {
                throw std::runtime_error("A configuração de frequência não corresponde à análise.");
            }
            validate_frequency_options(*item.frequency);
        }
        if (item.shared_parameters >= (1u << max_builtin_fit_parameters)) {
            throw std::runtime_error("Parâmetros compartilhados inválidos.");
        }
        if (static_cast<std::uint32_t>(item.weighting) > static_cast<std::uint32_t>(FitWeighting::inverse_sd_squared)) {
            throw std::runtime_error("Ponderação inválida.");
        }
        for (std::size_t i = 0; i < item.fixed_parameters.size(); ++i) {
            const auto& value = item.fixed_parameters[i];
            if (value && (!std::isfinite(*value) || (item.shared_parameters & (1u << i)))) {
                throw std::runtime_error("Parâmetros fixos inválidos.");
            }
        }
        const auto* table = project.find_table(item.table);
        if (!table || std::any_of(item.columns.begin(), item.columns.end(),
                                  [&](auto col) { return col >= table->columns.size(); })) {
            throw std::runtime_error("Uma análise referencia uma tabela ou coluna ausente.");
        }
    }
    for (const auto& graph : project.graphs) {
        keep_id(graph.id);
        if (graph.kind > PlotKind::horizontal_bars) throw std::runtime_error("Tipo de gráfico inválido.");
        if (graph.palette > ColorScheme::pastel) throw std::runtime_error("Paleta de cores inválida.");
        if (graph.band > CurveBand::prediction) throw std::runtime_error("Faixa de regressão inválida.");
        if (graph.preset > GraphPresetKind::presentation_contrast ||
            !std::isfinite(graph.stroke_width) || graph.stroke_width < 0.5f || graph.stroke_width > 6.f ||
            !std::isfinite(graph.marker_radius) || graph.marker_radius < 1.f || graph.marker_radius > 12.f ||
            graph.title_size < 10 || graph.title_size > 36) {
            throw std::runtime_error("Estilo de gráfico inválido.");
        }
        if ((graph.x_range && !valid_axis_range(*graph.x_range, graph.log_x)) ||
            (graph.y_range && !valid_axis_range(*graph.y_range, graph.log_y))) {
            throw std::runtime_error("Limites de eixo inválidos.");
        }
        if (graph.kind == PlotKind::boxplot && static_cast<std::uint32_t>(graph.whiskers) >
                                             static_cast<std::uint32_t>(Whiskers::all_points)) {
            throw std::runtime_error("Opção de bigodes inválida.");
        }
        if (graph.kind == PlotKind::violin &&
            (graph.violin.smoothing > ViolinSmoothing::heavy || graph.violin.median > ViolinLine::dotted ||
             graph.violin.quartiles > ViolinLine::dotted)) {
            throw std::runtime_error("Opções do diagrama de violino inválidas.");
        }
        const auto* fit = project.find_analysis(graph.fit);
        if (!project.find_table(graph.table) || (graph.fit && (!fit || fit->table != graph.table))) {
            throw std::runtime_error("Um gráfico referencia uma tabela ou análise ausente.");
        }
    }
    for (const auto& layout : project.layouts) {
        keep_id(layout.id);
        if (layout.columns == 0 || layout.columns > 4 ||
            std::any_of(layout.graphs.begin(), layout.graphs.end(),
                        [&](auto graph) { return !project.find_graph(graph); })) {
            throw std::runtime_error("Um painel contém uma configuração inválida.");
        }
    }
}

}

const Cell& Table::at(std::size_t row, std::size_t col) const {
    static const Cell empty;
    return row < rows.size() && col < rows[row].size() ? rows[row][col] : empty;
}

Cell& Table::edit(std::size_t row, std::size_t col) {
    if (transform) throw std::runtime_error("Edite os dados na tabela de origem.");
    if (row >= max_rows || col >= columns.size()) throw std::runtime_error("A célula está fora dos limites.");
    if (row >= rows.size()) rows.resize(row + 1, std::vector<Cell>(columns.size()));
    return rows[row][col];
}

void Table::add_column(Column column) {
    if (transform) throw std::runtime_error("Edite as colunas na tabela de origem.");
    if (columns.size() >= max_columns) throw std::runtime_error("Limite de colunas atingido.");
    columns.push_back(std::move(column));
    for (auto& row : rows) row.emplace_back();
}

std::vector<std::size_t> Table::value_columns() const {
    std::vector<std::size_t> result;
    for (std::size_t i = 0; i < columns.size(); ++i) {
        if (columns[i].role == Role::value) result.push_back(i);
    }
    return result;
}

std::optional<std::size_t> Table::role_column(Role role) const {
    for (std::size_t i = 0; i < columns.size(); ++i) {
        if (columns[i].role == role) return i;
    }
    return {};
}

std::wstring Table::row_label(std::size_t row) const {
    const auto col = role_column(Role::label);
    if (col && !at(row, *col).text.empty()) return at(row, *col).text;
    return std::to_wstring(row + 1);
}

std::uint32_t Project::id() {
    if (next_id == std::numeric_limits<std::uint32_t>::max()) throw std::runtime_error("Limite de objetos atingido.");
    return next_id++;
}
const Table* Project::find_table(std::uint32_t id) const { return find_record(tables, id); }
const Analysis* Project::find_analysis(std::uint32_t id) const { return find_record(analyses, id); }
const Graph* Project::find_graph(std::uint32_t id) const { return find_record(graphs, id); }

std::uint32_t Project::duplicate_table(std::uint32_t selected, bool linked, std::wstring_view prefix, bool clear) {
    const auto* source = find_table(selected);
    if (!source) throw std::runtime_error("Tabela ausente.");
    Project copies;
    copies.next_id = next_id;
    if (!linked) {
        auto copy = *source;
        copy.id = copies.id();
        copy.name = std::wstring(prefix) + copy.name;
        copy.transform.reset();
        copy.transform_status.clear();
        if (clear) copy.rows.clear();
        tables.push_back(std::move(copy));
        next_id = copies.next_id;
        return tables.back().id;
    }

    while (source->transform) {
        source = find_table(source->transform->source);
        if (!source) throw std::runtime_error("Uma transformação não tem origem válida.");
    }
    const auto family = table_family(*this, source->id);
    std::unordered_map<std::uint32_t, std::uint32_t> ids;
    const auto duplicate = [&](const auto& item) {
        auto copy = item;
        copy.id = copies.id();
        ids.emplace(item.id, copy.id);
        return copy;
    };
    for (const auto& item : tables) {
        if (!family.contains(item.id)) continue;
        auto copy = duplicate(item);
        copy.name = std::wstring(prefix) + copy.name;
        if (copy.transform) copy.transform->source = ids.at(copy.transform->source);
        else if (clear) copy.rows.clear();
        copies.tables.push_back(std::move(copy));
    }
    if (clear) copies.refresh_transforms();
    for (const auto& item : analyses) {
        if (!family.contains(item.table)) continue;
        auto copy = duplicate(item);
        copy.title = std::wstring(prefix) + copy.title;
        copy.table = ids.at(copy.table);
        copies.analyses.push_back(std::move(copy));
    }
    for (const auto& item : graphs) {
        if (!family.contains(item.table)) continue;
        auto copy = duplicate(item);
        copy.title = std::wstring(prefix) + copy.title;
        copy.table = ids.at(copy.table);
        if (copy.fit) copy.fit = ids.at(copy.fit);
        copies.graphs.push_back(std::move(copy));
    }
    for (const auto& item : layouts) {
        if (!std::ranges::any_of(item.graphs, [&](auto graph) { return ids.contains(graph); })) continue;
        auto copy = duplicate(item);
        copy.title = std::wstring(prefix) + copy.title;
        for (auto& graph : copy.graphs) if (ids.contains(graph)) graph = ids.at(graph);
        copies.layouts.push_back(std::move(copy));
    }
    tables.reserve(tables.size() + copies.tables.size());
    analyses.reserve(analyses.size() + copies.analyses.size());
    graphs.reserve(graphs.size() + copies.graphs.size());
    layouts.reserve(layouts.size() + copies.layouts.size());
    const auto append = [](auto& dst, auto& src) {
        for (auto& item : src) dst.push_back(std::move(item));
    };
    append(tables, copies.tables);
    append(analyses, copies.analyses);
    append(graphs, copies.graphs);
    append(layouts, copies.layouts);
    next_id = copies.next_id;
    return ids.at(selected);
}

void Project::remove_analysis(std::uint32_t id) {
    std::erase_if(analyses, [id](const auto& item) { return item.id == id; });
    for (auto& graph : graphs) if (graph.fit == id) {
        graph.fit = 0;
        graph.band = CurveBand::none;
    }
}

void Project::remove_graph(std::uint32_t id) {
    std::erase_if(graphs, [id](const auto& item) { return item.id == id; });
    for (auto& layout : layouts) std::erase(layout.graphs, id);
}

void Project::remove_table(std::uint32_t id) {
    const auto family = table_family(*this, id);
    std::vector<std::uint32_t> affected;
    for (const auto& graph : graphs) if (family.contains(graph.table)) affected.push_back(graph.id);
    for (auto graph : affected) remove_graph(graph);
    std::erase_if(analyses, [&](const auto& item) { return family.contains(item.table); });
    std::erase_if(tables, [&](const auto& item) { return family.contains(item.id); });
}

void Project::remove_column(Table& table, std::size_t column) {
    if (table.transform) throw std::runtime_error("Edite as colunas na tabela de origem.");
    if (table.columns.size() < 2 || column >= table.columns.size()) throw std::runtime_error("Mantenha ao menos uma coluna.");
    const auto family = table_family(*this, table.id);
    std::vector<std::uint32_t> affected;
    for (auto& analysis : analyses) {
        if (!family.contains(analysis.table)) continue;
        if (std::find(analysis.columns.begin(), analysis.columns.end(), column) != analysis.columns.end()) {
            affected.push_back(analysis.id);
        } else {
            for (auto& col : analysis.columns) if (col > column) --col;
        }
    }
    for (auto id : affected) remove_analysis(id);
    table.columns.erase(table.columns.begin() + column);
    for (auto& row : table.rows) row.erase(row.begin() + column);
    if (family.size() > 1) refresh_transforms();
}

void Project::refresh_transforms() {
    std::unordered_map<std::uint32_t, const Table*> ready;
    for (auto& table : tables) {
        if (table.transform) {
            const auto source = ready.find(table.transform->source);
            if (source == ready.end()) throw std::runtime_error("Uma transformação não tem origem válida.");
            calculate_transform(table, *source->second);
        }
        ready.emplace(table.id, &table);
    }
}

std::wstring table_kind_label(TableKind kind) {
    static constexpr std::array labels{L"XY", L"Colunas", L"Agrupada", L"Contingência",
                                      L"Sobrevivência", L"Partes de um todo", L"Múltiplas variáveis", L"Hierárquica"};
    return labels.at(static_cast<std::size_t>(kind));
}

std::wstring plot_kind_label(PlotKind kind) {
    static constexpr std::array labels{L"Dispersão XY", L"Linhas XY", L"Pontos por coluna", L"Médias e erro",
        L"Barras agrupadas", L"Barras empilhadas", L"Mapa de calor", L"Histograma", L"Kaplan–Meier", L"Composição",
        L"Curva ROC", L"Concordância Bland–Altman", L"Diagrama de caixa", L"Distribuição de valores de p",
        L"Diagrama de violino",
        L"Antes e depois", L"Barras com pontos", L"Gráfico de área", L"Gráfico de rosca",
        L"Gráfico de floresta", L"Gráfico de vulcão", L"Gráfico Q–Q normal",
        L"Pontos agrupados", L"Barras horizontais"};
    return labels.at(static_cast<std::size_t>(kind));
}

std::vector<PlotKind> compatible_plots(TableKind kind) {
    using P = PlotKind;
    switch (kind) {
    case TableKind::xy: return {P::scatter, P::line, P::area_plot, P::volcano, P::histogram, P::violin};
    case TableKind::survival: return {P::survival};
    case TableKind::parts: return {P::pie, P::donut, P::stacked, P::horizontal_bars};
    case TableKind::contingency: return {P::stacked, P::grouped, P::heatmap};
    case TableKind::grouped: return {P::grouped, P::grouped_dots, P::before_after, P::forest, P::heatmap, P::stacked, P::boxplot, P::histogram, P::violin};
    case TableKind::nested: return {P::dots, P::heatmap};
    default: return {P::dots, P::bars, P::bars_dots, P::before_after, P::horizontal_bars, P::forest, P::volcano, P::qq_plot, P::histogram, P::heatmap, P::roc, P::bland_altman, P::boxplot, P::p_distribution, P::violin};
    }
}

std::vector<NumericGroup> series_groups(const Table& table, const std::vector<std::size_t>& indices) {
    std::vector<NumericGroup> groups;
    for (auto index : indices) {
        const auto& column = table.columns.at(index);
        auto existing = column.group.empty() ? groups.end() : std::find_if(groups.begin(), groups.end(),
            [&](const auto& group) { return table.columns[group.second.front()].group == column.group; });
        if (existing != groups.end()) existing->second.push_back(index);
        else groups.emplace_back(column.group.empty() ? column.name : column.group, std::vector{index});
    }
    return groups;
}

Table new_table(std::wstring name, TableKind kind) {
    Table table;
    table.name = std::move(name);
    table.kind = kind;
    const Column a{L"A"}, b{L"B"};
    switch (kind) {
    case TableKind::xy: table.columns = {{L"X", Role::x}, a, b}; break;
    case TableKind::survival: table.columns = {{L"Tempo", Role::x}, a, b}; break;
    case TableKind::variables: table.columns = {{L"Resposta"}, {L"Variável 1"}, {L"Variável 2"}}; break;
    case TableKind::parts: table.columns = {{L"Categoria", Role::label}, {L"Valor"}}; break;
    case TableKind::contingency: table.columns = {{L"Categoria", Role::label}, a, b}; break;
    case TableKind::grouped:
    case TableKind::nested:
        table.columns = {{L"Rótulo", Role::label},
                         {L"A · 1", Role::value, L"A"}, {L"A · 2", Role::value, L"A"},
                         {L"B · 1", Role::value, L"B"}, {L"B · 2", Role::value, L"B"}};
        break;
    default: table.columns = {a, b}; break;
    }
    return table;
}

std::wstring wide(std::string_view text) {
    if (text.empty()) return {};
    if (text.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::runtime_error("Texto UTF-8 inválido.");
    }
    const auto size = static_cast<int>(text.size());
    const auto length = MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, text.data(), size, nullptr, 0);
    if (!length) throw std::runtime_error("Texto UTF-8 inválido.");
    std::wstring result(length, L'\0');
    MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, text.data(), size, result.data(), length);
    return result;
}

std::string utf8(std::wstring_view text) {
    if (text.empty()) return {};
    if (text.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::runtime_error("Texto Unicode inválido.");
    }
    const auto size = static_cast<int>(text.size());
    DWORD flags = WC_ERR_INVALID_CHARS;
    auto length = WideCharToMultiByte(CP_UTF8, flags, text.data(), size, nullptr, 0, nullptr, nullptr);
    if (!length) {
        flags = 0;
        length = WideCharToMultiByte(CP_UTF8, flags, text.data(), size, nullptr, 0, nullptr, nullptr);
    }
    if (!length) throw std::runtime_error("Texto Unicode inválido.");
    std::string result(length, '\0');
    WideCharToMultiByte(CP_UTF8, flags, text.data(), size, result.data(), length, nullptr, nullptr);
    return result;
}

std::wstring trim(std::wstring_view text) {
    constexpr std::wstring_view ws = L" \r\t\n";
    const auto first = text.find_first_not_of(ws);
    if (first == text.npos) return {};
    return std::wstring(text.substr(first, text.find_last_not_of(ws) - first + 1));
}

std::wstring number_text(double number, int precision) {
    if (std::isnan(number)) return L"—";
    if (!std::isfinite(number)) return number < 0 ? L"−∞" : L"∞";
    std::array<char, 64> buffer{};
    const auto conversion = std::to_chars(buffer.data(), buffer.data() + buffer.size(), number,
                                          std::chars_format::general, precision);
    return wide(std::string_view(buffer.data(), conversion.ptr));
}

std::optional<double> number(std::wstring_view text) {
    auto cleaned = trim(text);
    if (cleaned.empty()) return {};
    std::replace(cleaned.begin(), cleaned.end(), L',', L'.');
    std::replace(cleaned.begin(), cleaned.end(), L'−', L'-');
    auto value = utf8(cleaned);
    std::string_view digits(value);
    if (digits.starts_with('+')) digits.remove_prefix(1);
    double out = 0;
    const auto result = std::from_chars(digits.data(), digits.data() + digits.size(), out);
    if (result.ec != std::errc{} || result.ptr != digits.data() + digits.size() || !std::isfinite(out)) return {};
    return out;
}

std::vector<double> numeric_column(const Table& table, std::size_t index) {
    std::vector<double> result;
    result.reserve(table.rows.size());
    for (const auto& row : table.rows) {
        const auto& cell = row.at(index);
        result.push_back(cell.excluded ? NAN : number(cell.text).value_or(NAN));
    }
    return result;
}

TextRows parse_delimited(std::wstring_view source, wchar_t delimiter) {
    TextRows rows;
    std::vector<std::wstring> row;
    std::wstring cell;
    bool quoted = false;
    bool pending = false;
    for (std::size_t i = 0; i < source.size(); ++i) {
        const wchar_t c = source[i];
        pending = true;
        if (quoted) {
            if (c == L'"') {
                if (i + 1 < source.size() && source[i + 1] == L'"') {
                    cell.push_back(L'"');
                    ++i;
                } else {
                    quoted = false;
                }
            } else {
                cell.push_back(c);
            }
        } else if (c == L'"' && cell.empty()) {
            quoted = true;
        } else if (c == delimiter || c == L'\r' || c == L'\n') {
            row.push_back(std::move(cell));
            cell.clear();
            if (c != delimiter) {
                if (c == L'\r' && i + 1 < source.size() && source[i + 1] == L'\n') ++i;
                rows.push_back(std::move(row));
                row.clear();
                pending = false;
            }
        } else {
            cell.push_back(c);
        }
    }
    if (quoted) throw std::runtime_error("Campo entre aspas sem fechamento.");
    if (pending) {
        row.push_back(std::move(cell));
        rows.push_back(std::move(row));
    }
    return rows;
}

std::wstring format_delimited(const TextRows& rows, wchar_t delimiter) {
    std::wstring result;
    for (const auto& row : rows) {
        for (std::size_t i = 0; i < row.size(); ++i) {
            if (i) result += delimiter;
            const auto& cell = row[i];
            const bool quote = cell.find(delimiter) != cell.npos || cell.find_first_of(L"\"\r\n") != cell.npos;
            if (quote) result += L'"';
            for (const auto c : cell) {
                if (quote && c == L'"') result += L'"';
                result += c;
            }
            if (quote) result += L'"';
        }
        result += L"\r\n";
    }
    return result;
}

std::wstring read_text(const std::filesystem::path& path) {
    const auto raw = bytes(path);
    const std::string_view data(raw);
    if (data.starts_with("\xEF\xBB\xBF")) return wide(data.substr(3));
    if (data.starts_with("\xFF\xFE") || data.starts_with("\xFE\xFF")) {
        if (data.size() % 2) throw std::runtime_error("Texto UTF-16 truncado.");
        const bool little_endian = data.starts_with("\xFF\xFE");
        std::wstring text;
        for (std::size_t i = 2; i < data.size(); i += 2) {
            const auto a = static_cast<unsigned char>(data[i]);
            const auto b = static_cast<unsigned char>(data[i + 1]);
            text += static_cast<wchar_t>(little_endian ? (a | b << 8) : (b | a << 8));
        }
        return text;
    }
    try {
        return wide(data);
    } catch (const std::runtime_error&) {
        const auto size = static_cast<int>(data.size());
        const auto length = MultiByteToWideChar(1252, 0, data.data(), size, nullptr, 0);
        if (!length) throw;
        std::wstring out(length, L'\0');
        MultiByteToWideChar(1252, 0, data.data(), size, out.data(), length);
        return out;
    }
}

wchar_t detect_delimiter(std::wstring_view data) {
        bool quoted = false;
        std::array<std::pair<wchar_t, int>, 3> candidates{{{L'\t', 0}, {L';', 0}, {L',', 0}}};
        for (const auto c : data) {
            if (c == L'"') quoted = !quoted;
            if (!quoted && (c == L'\r' || c == L'\n')) break;
            if (!quoted) for (auto& [mark, count] : candidates) if (mark == c) ++count;
        }
        return std::max_element(candidates.begin(), candidates.end(),
            [](const auto& a, const auto& b) { return a.second < b.second; })->first;
}

Table import_delimited(const std::filesystem::path& path, std::wstring name, TableKind kind, bool header,
                       wchar_t delimiter) {
    const auto data = read_text(path);
    auto rows = parse_delimited(data, delimiter ? delimiter : detect_delimiter(data));
    if (rows.empty() || rows.size() > max_rows) throw std::runtime_error("O arquivo está vazio ou tem linhas demais.");
    std::size_t width = 0;
    for (const auto& row : rows) width = std::max(width, row.size());
    if (width > max_columns) throw std::runtime_error("O arquivo tem colunas demais.");
    Table table;
    table.name = std::move(name);
    table.kind = kind;
    for (std::size_t i = 0; i < width; ++i) {
        auto label = header && i < rows.front().size() ? trim(rows.front()[i]) : std::wstring();
        table.columns.push_back({label.empty() ? L"Coluna " + std::to_wstring(i + 1) : std::move(label)});
    }
    if (kind == TableKind::xy || kind == TableKind::survival) table.columns.front().role = Role::x;
    if (width > 1 && (kind == TableKind::grouped || kind == TableKind::contingency ||
                      kind == TableKind::nested || kind == TableKind::parts)) table.columns.front().role = Role::label;
    for (std::size_t i = header ? 1 : 0; i < rows.size(); ++i) {
        auto& row = table.rows.emplace_back(width);
        for (std::size_t j = 0; j < rows[i].size(); ++j) row[j].text = std::move(rows[i][j]);
    }
    return table;
}

void write_text(const std::filesystem::path& path, std::string_view text, bool bom) {
    if (bom) {
        std::string with_bom = "\xEF\xBB\xBF";
        with_bom.append(text);
        atomic_write(path, with_bom);
    } else {
        atomic_write(path, text);
    }
}

bool valid_axis_range(AxisRange range, bool logarithmic) {
    for (const auto bound : {range.lower, range.upper}) {
        if (bound && (!std::isfinite(*bound) || (logarithmic && *bound <= 0.))) return false;
    }
    if (range.interval && (!std::isfinite(*range.interval) || *range.interval <= 0.)) return false;
    if (!range.lower || !range.upper) return true;
    if (*range.lower >= *range.upper) return false;
    if (logarithmic) return std::log10(*range.upper) > std::log10(*range.lower);
    return std::isfinite(*range.upper - *range.lower);
}

void save_project(const std::filesystem::path& path, const Project& project) {
    validate(project);
    Writer out{std::string(magic)};
    out.text(project.name);
    out.integer(project.next_id);
    out.integer(static_cast<std::uint32_t>(project.tables.size()));
    for (const auto& table : project.tables) {
        out.integer(table.id);
        out.text(table.name);
        out.integer(static_cast<std::uint32_t>(table.kind));
        out.text(table.notes);
        out.integer(table.transform.has_value());
        if (table.transform) {
            out.integer(table.transform->source);
            out.integer(static_cast<std::uint32_t>(table.transform->operation));
            out.integer(static_cast<std::uint32_t>(table.transform->target));
            out.text(number_text(table.transform->parameter, 17));
            out.integer(table.transform->seed);
            continue;
        }
        out.integer(static_cast<std::uint32_t>(table.columns.size()));
        for (const auto& col : table.columns) {
            out.text(col.name);
            out.integer(static_cast<std::uint32_t>(col.role));
            out.text(col.group);
        }
        out.integer(static_cast<std::uint32_t>(table.rows.size()));
        for (const auto& row : table.rows) for (const auto& cell : row) {
            out.text(cell.text);
            out.integer(cell.excluded);
        }
    }
    out.integer(static_cast<std::uint32_t>(project.analyses.size()));
    for (const auto& item : project.analyses) {
        out.integer(item.id);
        out.integer(item.table);
        out.text(item.title);
        out.integer(item.method);
        out.integer(static_cast<std::uint32_t>(item.columns.size()));
        for (auto col : item.columns) out.integer(static_cast<std::uint32_t>(col));
        out.text(number_text(item.parameter, 17));
        out.integer(item.shared_parameters);
        out.integer(static_cast<std::uint32_t>(item.weighting));
        for (const auto& value : item.fixed_parameters) {
            out.integer(value.has_value());
            if (value) out.text(number_text(*value, 17));
        }
        out.integer(item.equation.has_value());
        if (item.equation) {
            out.text(item.equation->definition);
            out.integer(static_cast<std::uint32_t>(item.equation->type));
            out.text(number_text(item.equation->x0, 17));
            out.integer(static_cast<std::uint32_t>(item.equation->parameters.size()));
            for (const auto& parameter : item.equation->parameters) {
                out.text(parameter.name);
                out.text(number_text(parameter.initial, 17));
                out.integer(static_cast<std::uint32_t>(parameter.basis));
                out.integer(static_cast<std::uint32_t>(parameter.mode));
                for (const auto& bound : {parameter.lower, parameter.upper}) {
                    out.integer(bound.has_value());
                    if (bound) out.text(number_text(*bound, 17));
                }
            }
        }
        out.integer(item.comparisons.has_value());
        if (item.comparisons) {
            const auto& options = *item.comparisons;
            out.integer(static_cast<std::uint32_t>(options.test));
            out.integer(static_cast<std::uint32_t>(options.scope));
            out.integer(static_cast<std::uint32_t>(options.pairs));
            out.text(number_text(options.alpha, 17));
            out.integer(options.separate);
            out.integer(static_cast<std::uint32_t>(options.control));
            out.integer(static_cast<std::uint32_t>(options.selected.size()));
            for (const auto& [a, b] : options.selected) {
                out.integer(static_cast<std::uint32_t>(a));
                out.integer(static_cast<std::uint32_t>(b));
            }
        }
        out.integer(item.frequency.has_value());
        if (item.frequency) {
            const auto& options = *item.frequency;
            out.integer(static_cast<std::uint32_t>(options.binning));
            out.integer(static_cast<std::uint32_t>(options.scale));
            out.integer(options.cumulative);
            out.integer(options.replicate_means);
            out.text(number_text(options.width, 17));
            out.text(number_text(options.first_center, 17));
            for (const auto bound : {options.last_center, options.maximum}) {
                out.integer(bound.has_value());
                if (bound) out.text(number_text(*bound, 17));
            }
        }
    }
    out.integer(static_cast<std::uint32_t>(project.graphs.size()));
    for (const auto& graph : project.graphs) {
        out.integer(graph.id);
        out.integer(graph.table);
        out.text(graph.title);
        out.integer(static_cast<std::uint32_t>(graph.kind));
        out.text(graph.xlabel);
        out.text(graph.ylabel);
        out.integer(static_cast<std::uint32_t>(graph.error));
        out.integer(graph.legend);
        out.integer(graph.log_x);
        out.integer(graph.log_y);
        out.integer(graph.fit);
        if (graph.kind == PlotKind::boxplot) {
            out.integer(static_cast<std::uint32_t>(graph.whiskers));
            out.integer(graph.box_mean);
        }
        if (graph.kind == PlotKind::violin) {
            out.integer(static_cast<std::uint32_t>(graph.violin.smoothing));
            out.integer(static_cast<std::uint32_t>(graph.violin.median));
            out.integer(static_cast<std::uint32_t>(graph.violin.quartiles));
            out.integer(graph.violin.filled);
            out.integer(graph.violin.points);
        }
        for (const auto& range : {graph.x_range, graph.y_range}) {
            out.integer(range.has_value());
            if (range) {
                for (const auto value : {range->lower, range->upper, range->interval}) {
                    out.text(value ? number_text(*value, 17) : L"");
                }
            }
        }
        out.integer(static_cast<std::uint32_t>(graph.band));
        out.integer(static_cast<std::uint32_t>(graph.palette));
        out.integer(graph.grid);
        out.integer(static_cast<std::uint32_t>(graph.preset));
        out.text(number_text(graph.stroke_width, 9));
        out.text(number_text(graph.marker_radius, 9));
        out.integer(static_cast<std::uint32_t>(graph.title_size));
    }
    out.integer(static_cast<std::uint32_t>(project.layouts.size()));
    for (const auto& layout : project.layouts) {
        out.integer(layout.id);
        out.text(layout.title);
        out.integer(layout.columns);
        out.integer(static_cast<std::uint32_t>(layout.graphs.size()));
        for (auto graph : layout.graphs) out.integer(graph);
    }
    if (out.buffer.size() > max_file) throw std::runtime_error("O projeto excede o limite de 64 MiB.");
    atomic_write(path, out.buffer);
}

Project load_project(const std::filesystem::path& path) {
    const auto source = bytes(path);
    const bool v17 = source.starts_with(magic);
    const bool graph_style = v17 || source.starts_with(v16_magic);
    const bool curve_bands = graph_style || source.starts_with(bands_magic);
    const bool axis_intervals = curve_bands || source.starts_with(intervals_magic);
    const bool axis_ranges = axis_intervals || source.starts_with(range_magic);
    const bool extended_fit = axis_ranges || source.starts_with(fit_magic);
    const bool violins = extended_fit || source.starts_with(violin_magic);
    const bool frequency = violins || source.starts_with(frequency_magic);
    const bool comparisons = frequency || source.starts_with(comparisons_magic);
    const bool numerical_equations = comparisons || source.starts_with(ode_magic);
    const bool equations = numerical_equations || source.starts_with(equation_magic);
    const bool boxplots = equations || source.starts_with(boxplot_magic);
    const bool simulation_seed = boxplots || source.starts_with(simulation_magic);
    const bool weighting_options = simulation_seed || source.starts_with(weighted_magic);
    const bool fitting_options = weighting_options || source.starts_with(shared_magic);
    const bool linked_tables = fitting_options || source.starts_with(linked_magic);
    if (!linked_tables && !source.starts_with(legacy_magic)) throw std::runtime_error("O arquivo não é um projeto Graphium compatível.");
    Reader in{std::string_view(source).substr(magic.size())};
    Project project;
    project.name = in.text();
    project.next_id = in.integer();
    for (auto n = in.count(100'000); n; --n) {
        auto& table = project.tables.emplace_back();
        table.id = in.integer();
        table.name = in.text();
        table.kind = static_cast<TableKind>(in.count(7));
        table.notes = in.text();
        if (linked_tables && in.count(1)) {
            const auto source_id = in.integer();
            const auto latest_transform = v17 ? TransformOperation::cumulative_sum
                                              : simulation_seed ? TransformOperation::gaussian_noise
                                                                : TransformOperation::z_score;
            const auto operation = static_cast<TransformOperation>(in.count(static_cast<std::uint32_t>(latest_transform)));
            const auto target = static_cast<TransformTarget>(in.count(static_cast<std::uint32_t>(TransformTarget::both)));
            const auto parameter = number(in.text());
            if (!parameter) throw std::runtime_error("Parâmetro de transformação inválido.");
            table.transform = TableTransform{source_id, operation, target, *parameter, simulation_seed ? in.integer() : 1u};
            continue;
        }
        for (auto count = in.count(max_columns); count; --count) {
            auto name = in.text();
            const auto role = static_cast<Role>(in.count(3));
            table.columns.push_back({std::move(name), role, in.text()});
        }
        if (table.columns.empty()) throw std::runtime_error("Tabela sem colunas.");
        const auto count = in.count(max_rows);
        if (count > max_rows / table.columns.size() || count > in.buffer.size() / 8 / table.columns.size()) {
            throw std::runtime_error("Dados truncados.");
        }
        for (auto remaining = count; remaining; --remaining) {
            auto& row = table.rows.emplace_back();
            for (std::size_t i = 0; i < table.columns.size(); ++i) {
                auto value = in.text();
                row.push_back({std::move(value), in.count(1) != 0});
            }
        }
    }
    for (auto n = in.count(100'000); n; --n) {
        auto& item = project.analyses.emplace_back();
        item.id = in.integer();
        item.table = in.integer();
        item.title = in.text();
        item.method = in.integer();
        if (item.method > static_cast<std::uint32_t>(Method::linear_quadratic_survival)) {
            throw std::runtime_error("Método de análise inválido.");
        }
        for (auto count = in.count(max_columns); count; --count) item.columns.push_back(in.integer());
        const auto parameter = number(in.text());
        if (!parameter) throw std::runtime_error("Parâmetro inválido.");
        item.parameter = *parameter;
        const auto fixed_count = extended_fit ? max_builtin_fit_parameters : 4;
        if (fitting_options) item.shared_parameters = in.count((1u << fixed_count) - 1u);
        if (weighting_options) {
            item.weighting = static_cast<FitWeighting>(in.count(static_cast<std::uint32_t>(FitWeighting::inverse_sd_squared)));
            for (std::size_t i = 0; i < fixed_count; ++i) if (in.count(1)) {
                auto& value = item.fixed_parameters[i];
                value = number(in.text());
                if (!value) throw std::runtime_error("Parâmetro fixo inválido.");
            }
        }
        if (equations && in.count(1)) {
            auto& model = item.equation.emplace();
            model.definition = in.text();
            const auto value = [&] {
                const auto parsed = number(in.text());
                if (!parsed) throw std::runtime_error("Valor inválido na configuração da equação.");
                return *parsed;
            };
            if (numerical_equations) {
                model.type = static_cast<EquationType>(in.count(static_cast<std::uint32_t>(EquationType::differential)));
                model.x0 = value();
            }
            for (auto count = in.count(max_columns); count; --count) {
                auto& setting = model.parameters.emplace_back();
                setting.name = in.text();
                setting.initial = value();
                setting.basis = static_cast<StartBasis>(in.count(static_cast<std::uint32_t>(StartBasis::ymean)));
                setting.mode = static_cast<ParameterMode>(in.count(static_cast<std::uint32_t>(ParameterMode::fixed)));
                if (in.count(1)) setting.lower = value();
                if (in.count(1)) setting.upper = value();
            }
        }
        if (comparisons && in.count(1)) {
            auto& options = item.comparisons.emplace();
            const auto latest_comparison = v17 ? ComparisonTest::newman_keuls : ComparisonTest::dunnett_t3;
            options.test = static_cast<ComparisonTest>(in.count(static_cast<std::uint32_t>(latest_comparison)));
            options.scope = static_cast<ComparisonScope>(in.count(static_cast<std::uint32_t>(ComparisonScope::cells)));
            options.pairs = static_cast<ComparisonPairs>(in.count(static_cast<std::uint32_t>(ComparisonPairs::selected)));
            const auto alpha = number(in.text());
            if (!alpha) throw std::runtime_error("Nível de significância inválido.");
            options.alpha = *alpha;
            options.separate = in.count(1);
            options.control = in.count(max_rows - 1);
            for (auto count = in.count(40); count; --count) {
                options.selected.push_back({in.count(max_rows - 1), in.count(max_rows - 1)});
            }
        }
        if (frequency && in.count(1)) {
            auto& options = item.frequency.emplace();
            options.binning = static_cast<FrequencyBinning>(in.count(static_cast<std::uint32_t>(FrequencyBinning::exact)));
            options.scale = static_cast<FrequencyScale>(in.count(static_cast<std::uint32_t>(FrequencyScale::percent)));
            options.cumulative = in.count(1);
            options.replicate_means = in.count(1);
            const auto value = [&] {
                const auto parsed = number(in.text());
                if (!parsed) throw std::runtime_error("Valor inválido na configuração de frequência.");
                return *parsed;
            };
            options.width = value();
            options.first_center = value();
            if (in.count(1)) options.last_center = value();
            if (in.count(1)) options.maximum = value();
        }
    }
    for (auto n = in.count(100'000); n; --n) {
        auto& graph = project.graphs.emplace_back();
        graph.id = in.integer();
        graph.table = in.integer();
        graph.title = in.text();
        const auto latest_kind = v17 ? PlotKind::horizontal_bars : violins ? PlotKind::violin :
            comparisons ? PlotKind::p_distribution : boxplots ? PlotKind::boxplot : PlotKind::bland_altman;
        graph.kind = static_cast<PlotKind>(in.count(static_cast<std::uint32_t>(latest_kind)));
        graph.xlabel = in.text();
        graph.ylabel = in.text();
        graph.error = static_cast<ErrorBars>(in.count(2));
        graph.legend = in.count(1) != 0;
        graph.log_x = in.count(1) != 0;
        graph.log_y = in.count(1) != 0;
        graph.fit = in.integer();
        if (graph.kind == PlotKind::boxplot) {
            graph.whiskers = static_cast<Whiskers>(in.count(static_cast<std::uint32_t>(Whiskers::all_points)));
            graph.box_mean = in.count(1) != 0;
        }
        if (graph.kind == PlotKind::violin) {
            graph.violin.smoothing = static_cast<ViolinSmoothing>(in.count(static_cast<std::uint32_t>(ViolinSmoothing::heavy)));
            graph.violin.median = static_cast<ViolinLine>(in.count(static_cast<std::uint32_t>(ViolinLine::dotted)));
            graph.violin.quartiles = static_cast<ViolinLine>(in.count(static_cast<std::uint32_t>(ViolinLine::dotted)));
            graph.violin.filled = in.count(1);
            graph.violin.points = in.count(1);
        }
        if (axis_ranges) for (auto* range : {&graph.x_range, &graph.y_range}) {
            if (!in.count(1)) continue;
            const auto read_limit = [&] {
                const auto text = in.text();
                const auto parsed = number(text);
                if (!parsed && (!axis_intervals || !text.empty())) throw std::runtime_error("Limites de eixo inválidos.");
                return parsed;
            };
            *range = AxisRange{read_limit(), read_limit(), axis_intervals ? read_limit() : std::nullopt};
        }
        if (curve_bands) graph.band = static_cast<CurveBand>(in.count(static_cast<std::uint32_t>(CurveBand::prediction)));
        if (graph_style) {
            graph.palette = static_cast<ColorScheme>(in.count(static_cast<std::uint32_t>(ColorScheme::pastel)));
            graph.grid = in.count(1) != 0;
        }
        if (v17) {
            graph.preset = static_cast<GraphPresetKind>(in.count(static_cast<std::uint32_t>(GraphPresetKind::presentation_contrast)));
            const auto stroke = number(in.text());
            const auto radius = number(in.text());
            if (!stroke || !radius) throw std::runtime_error("Estilo de gráfico inválido.");
            graph.stroke_width = static_cast<float>(*stroke);
            graph.marker_radius = static_cast<float>(*radius);
            graph.title_size = static_cast<int>(in.count(36));
        }
    }
    for (auto n = in.count(100'000); n; --n) {
        auto& layout = project.layouts.emplace_back();
        layout.id = in.integer();
        layout.title = in.text();
        layout.columns = in.count(4);
        for (auto count = in.count(100'000); count; --count) layout.graphs.push_back(in.integer());
    }
    if (!in.buffer.empty()) throw std::runtime_error("O projeto contém dados extras inesperados.");
    project.refresh_transforms();
    validate(project);
    return project;
}

}
