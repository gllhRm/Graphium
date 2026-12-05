#include "script.hpp"
#include "analysis.hpp"

#include <algorithm>
#include <cmath>
#include <cwctype>
#include <map>
#include <stdexcept>

namespace graphium {
namespace {

enum class Action {
    path, output, table, section, clear_table, import, cell, each, next, next_row, end_table, close_output, project_name,
    regenerate, open_project, close_project, save_project, export_table, export_png, export_svg,
    export_jpg, export_bmp, export_tif, each_sheet, axis_limits, axis_title, graph_title, duplicate_data, duplicate_family, insert_data
};

struct Command {
    Action action;
    std::vector<std::wstring> args;
    std::size_t line;
    std::size_t other_end = 0;
    std::optional<std::wstring> embedded_data;
};

[[noreturn]] void fail(std::wstring message) { throw std::runtime_error(utf8(message)); }

std::wstring lower(std::wstring text) {
    std::transform(text.begin(), text.end(), text.begin(), [](wchar_t c) { return static_cast<wchar_t>(std::towlower(c)); });
    return text;
}

[[noreturn]] void line_error(std::size_t line, std::wstring message) {
    throw std::runtime_error(utf8(L"Linha " + std::to_wstring(line) + L": " + message));
}

std::vector<Command> parse(std::wstring_view text) {
    const std::map<std::wstring, Action> operations{
        {L"setpath", Action::path}, {L"openoutput", Action::output}, {L"table", Action::table},
        {L"goto", Action::section}, {L"cleartable", Action::clear_table}, {L"import", Action::import},
        {L"wtable", Action::cell}, {L"foreach", Action::each}, {L"next", Action::next},
        {L"endtable", Action::end_table}, {L"closeoutput", Action::close_output}, {L"setprojectname", Action::project_name},
        {L"regenerate", Action::regenerate}, {L"open", Action::open_project}, {L"close", Action::close_project},
        {L"save", Action::save_project}, {L"exporttable", Action::export_table}, {L"exportpng", Action::export_png},
        {L"exportsvg", Action::export_svg}, {L"exportjpg", Action::export_jpg},
        {L"exportbmp", Action::export_bmp}, {L"exporttif", Action::export_tif}, {L"foreachsheet", Action::each_sheet},
        {L"setaxislimits", Action::axis_limits}, {L"setaxistitle", Action::axis_title}, {L"setgraphtitle", Action::graph_title},
        {L"duplicatedatatable", Action::duplicate_data}, {L"duplicatefamily", Action::duplicate_family},
        {L"insertdata", Action::insert_data}
    };
    std::vector<Command> result;
    std::optional<std::size_t> open_loop;
    std::vector<std::wstring> words;
    std::wstring word;
    bool active = false, block = false;
    wchar_t quote = 0;
    std::size_t line = 1;
    const auto token = [&] {
        if (!active) return;
        words.push_back(std::move(word));
        word.clear();
        active = false;
    };
    const auto statement = [&] {
        token();
        if (words.empty()) return;
        const auto name = lower(words.front());
        const auto found = operations.find(name);
        if (found == operations.end()) line_error(line, L"Comando ainda não disponível: " + words.front());
        auto action = found->second;
        words.erase(words.begin());
        if (action == Action::next && words.size() == 1 && lower(words.front()) == L"row") {
            action = Action::next_row;
            words.clear();
        }
        if (action == Action::each && words.size() == 1 && lower(words.front()) == L"sheet") {
            action = Action::each_sheet;
            words.clear();
        }
        Command command{action, std::move(words), line};
        words.clear();
        if (action == Action::each || action == Action::each_sheet) {
            if (open_loop) line_error(line, L"ForEach não admite outro laço dentro dele.");
            open_loop = result.size();
        } else if (action == Action::next) {
            if (!open_loop) line_error(line, L"Next exige um ForEach anterior.");
            if (!command.args.empty()) line_error(line, L"Next não aceita argumentos.");
            result[*open_loop].other_end = result.size();
            command.other_end = *open_loop;
            open_loop.reset();
        }
        result.push_back(std::move(command));
    };
    for (std::size_t i = 0; i < text.size(); ++i) {
        if (!block && !result.empty() && result.back().action == Action::insert_data && !result.back().embedded_data) {
            auto marker_end = text.find_first_of(L"\r\n", i);
            if (marker_end == text.npos) marker_end = text.size();
            const auto marker = lower(trim(text.substr(i, marker_end - i)));
            if (!marker.empty()) {
                if (marker != L"<data>") line_error(line, L"Esperado <Data> após InsertData.");
                const auto next_line = [&](std::size_t end) {
                    if (end == text.size()) return end;
                    ++line;
                    return end + (text[end] == L'\r' && end + 1 < text.size() && text[end + 1] == L'\n' ? 2 : 1);
                };
                const auto start = next_line(marker_end);
                auto cursor = start;
                bool in_quoted_cell = false;
                while (cursor < text.size()) {
                    auto end = text.find_first_of(L"\r\n", cursor);
                    if (end == text.npos) end = text.size();
                    const auto row = text.substr(cursor, end - cursor);
                    if (!in_quoted_cell && lower(trim(row)) == L"</data>") {
                        result.back().embedded_data.emplace(text.substr(start, cursor - start));
                        i = next_line(end) - 1;
                        break;
                    }
                    for (const auto ch : row) if (ch == L'"') in_quoted_cell = !in_quoted_cell;
                    cursor = next_line(end);
                }
                if (!result.back().embedded_data) line_error(result.back().line, L"Falta </Data> para fechar InsertData.");
                continue;
            }
        }
        const wchar_t c = text[i], ahead = i + 1 < text.size() ? text[i + 1] : L'\0';
        if (c == L'\n' || c == L'\r') {
            if (quote) line_error(line, L"Argumento entre aspas sem fechamento.");
            statement();
            if (c == L'\r' && ahead == L'\n') ++i;
            ++line;
        } else if (block) {
            if (c == L'*' && ahead == L'/') { block = false; ++i; }
        } else if (quote) {
            if (c != quote) word += c;
            else if (ahead == quote) { word += c; ++i; }
            else quote = 0;
        } else if (c == L'/' && (ahead == L'*' || ahead == L'/')) {
            token();
            if (ahead == L'*') { block = true; ++i; }
            else while (i + 1 < text.size() && text[i + 1] != L'\r' && text[i + 1] != L'\n') ++i;
        } else if (!active && (c == L'"' || c == L'\'' || c == L'“' || c == L'‘')) {
            quote = c == L'“' ? L'”' : c == L'‘' ? L'’' : c;
            active = true;
        } else if (c == L' ' || c == L'\t' || c == L',') {
            token();
        } else {
            word += c;
            active = true;
        }
    }
    if (quote || block) line_error(line, L"Comentário ou argumento entre aspas sem fechamento.");
    statement();
    if (!result.empty() && result.back().action == Action::insert_data && !result.back().embedded_data) {
        line_error(result.back().line, L"Falta o bloco <Data> de InsertData.");
    }
    if (open_loop) line_error(result[*open_loop].line, L"Falta Next para fechar ForEach.");
    return result;
}

bool wildcard(std::wstring_view mask, std::wstring_view name) {
    std::size_t i = 0, j = 0, star = mask.npos, resume = 0;
    while (j < name.size()) {
        if (i < mask.size() && (mask[i] == L'?' || mask[i] == name[j])) { ++i; ++j; }
        else if (i < mask.size() && mask[i] == L'*') { star = i++; resume = j; }
        else if (star != mask.npos) { i = star + 1; j = ++resume; }
        else return false;
    }
    while (i < mask.size() && mask[i] == L'*') ++i;
    return i == mask.size();
}

bool same_path(const std::filesystem::path& a, const std::filesystem::path& b) {
    if (a.empty() || b.empty()) return false;
    std::error_code error;
    if (std::filesystem::equivalent(a, b, error)) return true;
    return lower(std::filesystem::weakly_canonical(a).wstring()) ==
           lower(std::filesystem::weakly_canonical(b).wstring());
}

std::optional<std::size_t> integer(std::wstring_view text) {
    const auto value = number(text);
    if (!value || *value < 0 || *value > 2'000'000 || std::floor(*value) != *value) return {};
    return static_cast<std::size_t>(*value);
}

std::size_t position(std::wstring_view text) {
    const auto n = integer(text);
    if (!n || !*n) fail(L"Informe uma posição inteira a partir de 1.");
    return *n - 1;
}

enum class Section { data, results, graphs, layouts };

std::wstring extension(const std::filesystem::path& path) { return lower(path.extension().wstring()); }

struct ScriptProject {
    Project project;
    std::filesystem::path file;
    std::size_t id;
    Section section = Section::data;
    std::array<std::size_t, 4> positions{};
    bool changed = false;
    bool saved = true;
    bool pending_table = false;

    std::size_t& selected() { return positions[static_cast<std::size_t>(section)]; }
    std::size_t selected() const { return positions[static_cast<std::size_t>(section)]; }

    std::size_t sheet_count() const {
        switch (section) {
        case Section::data: return project.tables.size();
        case Section::results: return project.analyses.size();
        case Section::graphs: return project.graphs.size();
        case Section::layouts: return project.layouts.size();
        }
        return 0;
    }
};

struct Iteration {
    std::size_t first = 0, current = 0, count = 0;
    std::vector<std::filesystem::path> files;
    std::optional<Section> section;
    std::size_t project_id = 0;

    std::filesystem::path file() const {
        return files.empty() ? std::filesystem::path() : files.at(current);
    }
};

struct Interpreter {
    ScriptResult result;
    std::filesystem::path script, directory;
    std::filesystem::path last_import;
    std::vector<ScriptProject> projects;
    std::size_t next_project_id = 2;
    bool output_open = false, table_open = false;
    TextRows::value_type titles, values;
    std::optional<std::size_t> output_table;
    TextRows::value_type project_titles;
    std::optional<Iteration> loop;
    std::size_t revision = 0, cached_revision = 0, cached_analysis = 0;
    std::optional<AnalysisResult> cached_result;

    const ScriptProject& current() const {
        if (projects.empty()) fail(L"Abra um projeto com Open.");
        return projects.back();
    }
    ScriptProject& current() {
        if (projects.empty()) fail(L"Abra um projeto com Open.");
        return projects.back();
    }
    std::filesystem::path relative(std::wstring_view name) const {
        return (directory / std::filesystem::path(name)).lexically_normal();
    }
    std::wstring sheet_name() const {
        const auto& active = current();
        const auto pos = active.selected();
        if (pos >= active.sheet_count()) fail(L"Não há uma folha selecionada.");
        switch (active.section) {
        case Section::data: return active.project.tables[pos].name;
        case Section::results: return active.project.analyses[pos].title;
        case Section::graphs: return active.project.graphs[pos].title;
        case Section::layouts: return active.project.layouts[pos].title;
        }
        fail(L"Não há uma folha selecionada.");
    }
    std::wstring substitute(std::wstring_view input) const {
        auto file = loop ? loop->file() : std::filesystem::path();
        if (file.empty()) file = last_import;
        auto ext = file.extension().wstring();
        if (!ext.empty() && ext.front() == L'.') ext.erase(ext.begin());
        std::wstring out;
        for (std::size_t i = 0; i < input.size(); ++i) {
            if (input[i] != L'%' || i + 1 == input.size()) { out += input[i]; continue; }
            switch (input[++i]) {
            case L'%': out += L'%'; break;
            case L'F':
                if (file.empty()) fail(L"%F exige um arquivo no ForEach ou uma importação anterior.");
                out += file.stem().wstring();
                break;
            case L'X':
                if (file.empty()) fail(L"%X exige um arquivo no ForEach ou uma importação anterior.");
                out += ext;
                break;
            case L'N':
                if (!loop) fail(L"%N exige um ForEach.");
                out += std::to_wstring(loop->current + 1);
                break;
            case L'S': out += sheet_name(); break;
            default: out += L'%'; out += input[i]; break;
            }
        }
        return out;
    }
    void commit_row() {
        if (values.empty()) return;
        if (output_table) {
            auto& active = current();
            auto& table = active.project.tables.at(*output_table);
            if (project_titles.empty()) {
                project_titles = titles;
                for (std::size_t i = 0; i < titles.size(); ++i) {
                    if (i == table.columns.size()) table.add_column({titles[i]});
                    else table.columns[i].name = titles[i];
                }
            }
            if (project_titles != titles) fail(L"As linhas do lote têm cabeçalhos diferentes.");
            const auto row = table.rows.size();
            for (std::size_t i = 0; i < values.size(); ++i) table.edit(row, i) = {std::move(values[i]), false};
            result.wrote_table = true;
            active.pending_table = true;
            dirty();
        } else {
            auto& rows = result.output->rows;
            if (rows.empty()) rows.push_back(titles);
            if (rows.front() != titles) fail(L"As linhas do lote têm cabeçalhos diferentes.");
            rows.push_back(std::move(values));
        }
        titles.clear();
        values.clear();
    }
    Table& editable_data() {
        auto& active = current();
        if (active.section != Section::data || active.selected() >= active.sheet_count()) fail(L"Selecione uma tabela de dados com GoTo D.");
        auto& table = active.project.tables[active.selected()];
        if (table.transform) fail(L"A tabela selecionada é derivada. Selecione a tabela de origem.");
        return table;
    }
    void dirty(bool rebuild = true) {
        ++revision;
        auto& active = current();
        active.changed = true;
        active.saved = false;
        if (rebuild) active.project.refresh_transforms();
    }
    void regenerate() {
        auto& active = current();
        auto& project = active.project;
        if (active.section != Section::results || active.selected() >= active.sheet_count()) fail(L"Selecione uma simulação com GoTo R.");
        const auto& analysis = project.analyses[active.selected()];
        if (output_table) {
            const auto destination = project.tables.at(*output_table).id;
            auto* source = project.find_table(analysis.table);
            while (source && source->transform) {
                source = project.find_table(source->transform->source);
                if (source && source->id == destination) fail(L"A saída do lote e a origem da simulação precisam ser tabelas distintas.");
            }
        }
        regenerate_simulation(project, analysis.id);
        ++result.simulations;
        dirty(false);
    }
    const AnalysisResult& selected_result() {
        const auto& active = current();
        if (active.section != Section::results || active.selected() >= active.sheet_count()) fail(L"Selecione um resultado com GoTo R.");
        const auto& project = active.project;
        const auto index = active.selected();
        const auto& analysis = project.analyses[index];
        const auto* table = project.find_table(analysis.table);
        if (!table) fail(L"A tabela da análise não foi encontrada.");
        if (!cached_result || cached_revision != revision || cached_analysis != index) {
            cached_result = analyze(*table, analysis);
            cached_revision = revision;
            cached_analysis = index;
        }
        return *cached_result;
    }
    std::wstring selected_cell(std::size_t row, std::size_t column) {
        const auto& active = current();
        if (active.section == Section::data && active.selected() < active.sheet_count()) {
            const auto& table = active.project.tables[active.selected()];
            if (row >= table.rows.size() || column >= table.columns.size()) fail(L"A célula está fora da tabela de dados.");
            return table.at(row, column).text;
        }
        const auto& rows = selected_result().rows;
        if (row >= rows.size() || column >= rows[row].size()) {
            fail(L"A célula está fora da tabela de resultados do Graphium.");
        }
        return rows[row][column];
    }
    std::vector<std::filesystem::path> matching_files(std::wstring_view pattern) const {
        const auto absolute = relative(pattern);
        const auto mask = lower(absolute.filename().wstring());
        std::vector<std::filesystem::path> files;
        for (const auto& entry : std::filesystem::directory_iterator(absolute.parent_path())) {
            if (!entry.is_regular_file() || !wildcard(mask, lower(entry.path().filename().wstring()))) continue;
            if (is_output(entry.path()) || same_path(entry.path(), script)) continue;
            files.push_back(entry.path());
        }
        std::sort(files.begin(), files.end(), [](const auto& a, const auto& b) {
            return lower(a.filename().wstring()) < lower(b.filename().wstring());
        });
        return files;
    }
    void import(const std::vector<std::wstring>& args) {
        auto& table = editable_data();
        const auto file = args.empty() ? loop ? loop->file() : std::filesystem::path() : relative(substitute(args[0]));
        if (file.empty()) fail(L"Import exige um arquivo explícito ou o arquivo atual do ForEach.");
        if (same_path(file, script) || is_output(file)) {
            fail(L"O arquivo de entrada conflita com o roteiro ou a saída.");
        }
        const auto imported = import_delimited(file, file.stem().wstring(), table.kind, false, 0);
        const auto start_row = args.size() > 1 ? position(args[1]) : 0;
        const auto start_col = args.size() > 2 ? position(args[2]) : 0;
        if (start_col > table.columns.size() || imported.columns.size() > table.columns.size() - start_col) {
            fail(L"Prepare colunas suficientes na tabela do projeto antes de importar.");
        }
        for (std::size_t row = 0; row < imported.rows.size(); ++row) {
            for (std::size_t col = 0; col < imported.columns.size(); ++col) {
                table.edit(start_row + row, start_col + col) = imported.at(row, col);
            }
        }
        record_input(file);
        last_import = file;
        ++result.imports;
        dirty();
    }
    auto pending(const std::filesystem::path& file) {
        return std::ranges::find_if(result.files, [&](const auto& item) { return same_path(item.path, file); });
    }
    bool is_output(const std::filesystem::path& file) const {
        if (result.output && same_path(result.output->file, file)) return true;
        return std::ranges::any_of(result.files, [&](const auto& item) { return same_path(item.path, file); });
    }
    bool is_input(const std::filesystem::path& file) const {
        return std::ranges::any_of(result.inputs, [&](const auto& input) { return same_path(input, file); });
    }
    void record_input(const std::filesystem::path& file) {
        if (!is_input(file)) result.inputs.push_back(file);
    }
    std::filesystem::path output_path(std::wstring_view name) const {
        if (name.empty()) fail(L"Informe o nome do arquivo de saída.");
        const auto file = relative(name);
        if (same_path(file, script) || (result.output && same_path(file, result.output->file))) {
            fail(L"O destino conflita com o roteiro ou com outro arquivo de saída.");
        }
        if (!std::filesystem::is_directory(file.parent_path()) || std::filesystem::is_directory(file)) {
            fail(L"O diretório de saída não existe ou o destino é um diretório.");
        }
        return file;
    }
    void add_file(ScriptFile item) {
        if (is_input(item.path) || is_output(item.path)) fail(L"O destino conflita com uma entrada ou outra saída do lote.");
        result.files.push_back(std::move(item));
    }
    void before_project_switch() {
        commit_row();
        if (output_table) {
            output_table.reset();
            table_open = false;
        }
        ++revision;
    }
    void open(const std::filesystem::path& file);
    void close();
    void save(std::wstring_view name);
    void go_to(const std::vector<std::wstring>& args);
    bool begin_sheets(std::size_t ip);
    void iterate_sheets();
    void export_table(std::wstring_view name);
    void export_figure(const std::vector<std::wstring>& args, std::wstring_view expected);
    void edit_graph(Action action, const std::vector<std::wstring>& args);
    void duplicate_sheet(bool family, const std::vector<std::wstring>& args);
    void insert_data(const Command& command);
    void finish();
    void run(const std::vector<Command>& commands);
};

void Interpreter::open(const std::filesystem::path& file) {
    if (same_path(file, script) || (result.output && same_path(file, result.output->file))) {
        fail(L"O projeto conflita com o roteiro ou com a tabela de saída.");
    }
    before_project_switch();
    const auto existing = std::ranges::find_if(projects, [&](const auto& item) { return same_path(item.file, file); });
    if (existing != projects.end()) {
        std::rotate(existing, existing + 1, projects.end());
        return;
    }
    Project project;
    bool native = false;
    if (const auto item = pending(file); item != result.files.end()) {
        const auto* saved = std::get_if<Project>(&item->content);
        if (!saved) fail(L"O destino do lote não é um projeto.");
        project = *saved;
        native = true;
    } else {
        const auto kind = extension(file);
        if (kind == L".graphium") {
            project = load_project(file);
            native = true;
        } else if (kind == L".pzfx" || kind == L".pzf" || kind == L".pzt" || kind == L".xml") {
            project.name = file.stem().wstring();
            project.tables = import_prism(file);
            for (auto& table : project.tables) table.id = project.id();
        } else {
            fail(L"Use Open com um projeto Graphium ou arquivo de tabelas do Prism.");
        }
        record_input(file);
    }
    projects.push_back({std::move(project), file, next_project_id++});
    projects.back().saved = native;
}

void validate_graph_axes(const Graph& graph) {
    if ((graph.x_range && !valid_axis_range(*graph.x_range, graph.log_x)) ||
        (graph.y_range && !valid_axis_range(*graph.y_range, graph.log_y))) {
        fail(L"Os limites de eixo do gráfico " + graph.title + L" precisam estar em ordem crescente.");
    }
}

void Interpreter::save(std::wstring_view name) {
    auto& active = current();
    commit_row();
    for (const auto& graph : active.project.graphs) validate_graph_axes(graph);
    if (name.empty()) {
        if (active.file.empty()) fail(L"Informe um nome de arquivo .graphium para salvar o projeto.");
        name = active.file.native();
    }
    const auto path = output_path(name);
    if (extension(path) != L".graphium") fail(L"Salve o projeto em um arquivo .graphium.");
    const bool same = same_path(active.file, path);
    if ((!same && is_input(path)) || std::ranges::any_of(projects, [&](const auto& item) {
        return item.id != active.id && same_path(item.file, path);
    })) fail(L"O destino de Save conflita com outro projeto ou entrada.");

    const auto previous = pending(path);
    if (previous != result.files.end()) {
        if (!same || !std::holds_alternative<Project>(previous->content)) fail(L"O destino de Save já é outra saída do lote.");
        previous->content = active.project;
    } else {
        result.files.push_back({path, active.project});
    }
    active.file = path;
    active.saved = true;
    active.pending_table = false;
}

void Interpreter::go_to(const std::vector<std::wstring>& args) {
    auto& active = current();
    const auto first = lower(substitute(args[0]));
    const std::wstring_view sections = L"drgl";
    const auto section = first.size() == 1 ? sections.find(first.front()) : sections.npos;
    if (section != sections.npos) active.section = static_cast<Section>(section);
    const auto move = [&](std::wstring_view where) {
        auto& selected = active.selected();
        if (where == L"+") ++selected;
        else if (where == L"-") {
            if (!selected) fail(L"Já está na primeira folha da seção.");
            --selected;
        } else if (where != L"v1") selected = position(where);
    };
    if (section == sections.npos) {
        if (args.size() != 1) fail(L"Informe a seção antes da posição da folha.");
        move(first);
    } else if (args.size() > 1) {
        move(lower(substitute(args[1])));
    }
    if (args.size() == 3 && lower(substitute(args[2])) != L"v1") {
        fail(L"O Graphium aceita V1 para a tabela principal de resultados.");
    }
    if (active.selected() >= active.sheet_count()) fail(L"A folha indicada não existe na seção.");
}

bool Interpreter::begin_sheets(std::size_t ip) {
    auto& active = current();
    Iteration next;
    next.first = ip;
    next.section = active.section;
    next.project_id = active.id;
    next.count = active.sheet_count();
    if (!next.count) return false;
    loop = std::move(next);
    iterate_sheets();
    return true;
}

void Interpreter::iterate_sheets() {
    if (!loop->section) return;
    auto& active = current();
    if (active.id != loop->project_id) fail(L"Volte ao projeto do ForEachSheet antes de Next.");
    if (loop->count != active.sheet_count()) fail(L"O número de folhas mudou durante o ForEachSheet.");
    active.section = *loop->section;
    active.selected() = loop->current;
}

void Interpreter::close() {
    auto& active = current();
    commit_row();
    if (active.pending_table && !active.saved) {
        fail(L"A tabela gravada pelo lote seria descartada. Use Save antes de Close.");
    }
    if (loop && loop->section && loop->project_id == active.id) fail(L"Close não pode fechar o projeto do ForEachSheet.");
    before_project_switch();
    if (active.id == 1) {
        result.project = std::move(active.project);
        result.project_changed = active.changed;
    }
    projects.pop_back();
}

void Interpreter::finish() {
    commit_row();
    for (const auto& item : projects) {
        for (const auto& graph : item.project.graphs) validate_graph_axes(graph);
    }
    if (result.output && result.output->rows.empty()) result.output.reset();
    for (auto& item : projects) {
        if (item.id != 1) continue;
        result.project = item.project;
        result.project_changed = item.changed;
        result.project_open = true;
        result.unsaved_table = item.pending_table && !item.saved;
    }
    if (!projects.empty() && projects.back().id != 1) {
        const auto& active = projects.back();
        result.active_project = active.project;
        result.active_file = active.file;
        result.active_saved = active.saved || !active.changed;
    }
}

void Interpreter::export_table(std::wstring_view name) {
    auto path = output_path(name);
    if (!path.has_extension()) path += L".txt";
    const auto kind = extension(path);
    if (kind != L".csv" && kind != L".txt" && kind != L".tsv") fail(L"ExportTable aceita arquivos .csv, .txt e .tsv.");
    const auto& active = current();
    TextRows rows;
    if (active.section == Section::data && active.selected() < active.sheet_count()) {
        const auto& table = active.project.tables[active.selected()];
        rows.emplace_back();
        for (const auto& column : table.columns) rows.front().push_back(column.name);
        for (const auto& source : table.rows) {
            auto& row = rows.emplace_back();
            for (const auto& cell : source) row.push_back(cell.excluded && !cell.text.empty() ? cell.text + L"*" : cell.text);
        }
    } else {
        const auto& analysis = selected_result();
        rows.push_back(analysis.headings);
        rows.insert(rows.end(), analysis.rows.begin(), analysis.rows.end());
    }
    add_file({std::move(path), std::move(rows)});
}

void Interpreter::export_figure(const std::vector<std::wstring>& args, std::wstring_view expected) {
    auto path = output_path(substitute(args.front()));
    if (!path.has_extension()) path += expected;
    const auto suffix = extension(path);
    if (suffix != expected && !(expected == L".jpg" && suffix == L".jpeg") &&
            !(expected == L".tif" && suffix == L".tiff")) {
        fail(L"A extensão do arquivo deve corresponder ao comando de exportação.");
    }
    ScriptFigure export_data;
    std::size_t option = 1;
    if ((expected == L".jpg" || expected == L".bmp") && option < args.size() && lower(args[option]) == L"rgb") ++option;
    if (expected != L".svg" && option < args.size() && integer(substitute(args[option]))) {
        const auto dpi = integer(substitute(args[option++]));
        if (dpi != 100 && dpi != 300 && dpi != 600 && dpi != 1200) fail(L"Use 100, 300, 600 ou 1200 dpi.");
        export_data.dpi = static_cast<int>(*dpi);
    }
    if (expected == L".tif" && option < args.size() && lower(args[option]) == L"rgbhi") ++option;
    if (option < args.size()) {
        const bool supports_clear = expected == L".svg" || expected == L".png" || expected == L".tif";
        if (!supports_clear || option + 1 != args.size() || lower(args[option]) != L"clear") {
            fail(L"Opção de exportação incompatível com este formato.");
        }
        export_data.transparent = true;
    }
    const auto& active = current();
    if (active.selected() >= active.sheet_count()) fail(L"Selecione uma folha existente.");
    if (active.section == Section::graphs) {
        const auto& graph = active.project.graphs[active.selected()];
        validate_graph_axes(graph);
        export_data.figure = draw_graph(active.project, graph, 1200, 760);
    } else if (active.section == Section::layouts) {
        const auto& layout = active.project.layouts[active.selected()];
        for (auto id : layout.graphs) if (const auto* graph = active.project.find_graph(id)) validate_graph_axes(*graph);
        export_data.figure = draw_layout(active.project, layout, 1200, 760);
    } else {
        fail(L"Selecione um gráfico ou painel com GoTo G ou GoTo L.");
    }
    add_file({std::move(path), std::move(export_data)});
}

void Interpreter::edit_graph(Action action, const std::vector<std::wstring>& args) {
    auto& active = current();
    if (active.section != Section::graphs || active.selected() >= active.sheet_count()) fail(L"Selecione um gráfico com GoTo G.");
    auto& graph = active.project.graphs[active.selected()];
    if (action == Action::graph_title) {
        graph.title = substitute(args[0]);
    } else {
        const auto axis = lower(args[0]);
        if (axis != L"x" && axis != L"y") fail(L"Escolha o eixo X ou Y.");
        const bool x = axis == L"x";
        if (action == Action::axis_title) {
            (x ? graph.xlabel : graph.ylabel) = substitute(args[1]);
        } else {
            if (graph.kind == PlotKind::pie || graph.kind == PlotKind::heatmap) fail(L"Este gráfico não tem eixos numéricos.");
            const auto field = args.size() == 5 ? 3u : 1u;
            if (field == 3 && (lower(args[1]) != L"segment" || substitute(args[2]) != L"0")) {
                fail(L"O gráfico tem um único segmento de eixo, de índice 0.");
            }
            constexpr std::array<std::wstring_view, 3> names{L"bottom", L"top", L"interval"};
            const auto name = lower(args[field]);
            const auto index = std::ranges::find(names, name);
            if (index == names.end()) fail(L"Use Bottom, Top ou Interval.");
            const auto input = lower(substitute(args[field + 1]));
            const auto value = number(input);
            if (!value && input != L"auto") fail(L"Informe um número ou Auto.");
            constexpr std::array members{&AxisRange::lower, &AxisRange::upper, &AxisRange::interval};
            const auto member = members[index - names.begin()];
            AxisRange update{};
            update.*member = value;
            if (!valid_axis_range(update, x ? graph.log_x : graph.log_y)) fail(L"Valor inválido para a escala do eixo.");
            auto& target = x ? graph.x_range : graph.y_range;
            auto range = target.value_or(AxisRange{});
            range.*member = value;
            target = (range.lower || range.upper || range.interval) ? std::optional(range) : std::nullopt;
        }
    }
    dirty(false);
}

void Interpreter::duplicate_sheet(bool family, const std::vector<std::wstring>& args) {
    auto& active = current();
    auto& project = active.project;
    if (active.selected() >= active.sheet_count()) fail(L"Selecione uma folha existente.");
    const auto selected = active.selected();
    std::uint32_t source = 0;
    if (active.section == Section::data) source = project.tables[selected].id;
    else if (family && active.section == Section::graphs) source = project.graphs[selected].table;
    else if (family && active.section == Section::results) source = project.analyses[selected].table;
    else fail(L"Selecione uma tabela de dados com GoTo D.");
    const bool clear = !args.empty() && lower(args.back()) == L"clear";
    if (args.size() > (clear ? 1u : 0u) + (family ? 1u : 0u)) fail(L"Use CLEAR para copiar sem os dados.");
    const auto prefix = args.size() > (clear ? 1u : 0u) ? substitute(args.front()) : std::wstring(L"Cópia de ");
    if (family) {
        while (const auto* table = project.find_table(source)) {
            if (!table->transform) break;
            source = table->transform->source;
        }
    }
    const auto id = project.duplicate_table(source, family, prefix, clear);
    active.section = Section::data;
    active.selected() = static_cast<std::size_t>(project.find_table(id) - project.tables.data());
    dirty(false);
}

void Interpreter::insert_data(const Command& command) {
    auto& table = editable_data();
    const auto& args = command.args;
    const auto row_index = args.empty() ? std::optional<std::size_t>(1) : integer(substitute(args[0]));
    if (!row_index) fail(L"Informe uma linha inteira a partir de 0.");
    std::size_t start = 0;
    if (args.size() > 1) {
        const auto designation = substitute(args[1]);
        const auto sub = args.size() == 3 ? position(substitute(args[2])) : 0;
        if (designation == L"0" || designation == L"-1") {
            const auto found = table.role_column(designation == L"0" ? Role::x : Role::label);
            if (!found || sub) fail(L"A tabela não tem a coluna X ou de rótulos solicitada.");
            start = *found;
        } else {
            auto desired = position(designation);
            bool found = false;
            for (std::size_t first = 0; first < table.columns.size();) {
                auto end = first + 1;
                const auto& column = table.columns[first];
                if (!column.group.empty()) {
                    while (end < table.columns.size() && table.columns[end].group == column.group) ++end;
                }
                if (column.role == Role::value && desired-- == 0) {
                    if (sub >= end - first) fail(L"A subcoluna de InsertData não existe.");
                    start = first + sub;
                    found = true;
                    break;
                }
                first = end;
            }
            if (!found) fail(L"A coluna Y de InsertData não existe.");
        }
    }
    const auto& data = *command.embedded_data;
    auto rows = parse_delimited(data, detect_delimiter(data));
    if (rows.empty()) fail(L"O bloco <Data> está vazio.");
    for (const auto& row : rows) {
        if (row.size() > table.columns.size() - start) fail(L"Prepare colunas suficientes antes de inserir os dados.");
    }
    if (*row_index == 0) {
        for (std::size_t col = 0; col < rows.front().size(); ++col) {
            auto& column = table.columns[start + col];
            if (!trim(rows.front()[col]).empty()) column.name = trim(rows.front()[col]);
        }
    }
    const auto first = *row_index == 0 ? 1u : 0u;
    for (std::size_t r = first; r < rows.size(); ++r) {
        for (std::size_t c = 0; c < rows[r].size(); ++c) {
            table.edit(*row_index + r - 1, start + c) = {trim(rows[r][c]), false};
        }
    }
    dirty();
}

void Interpreter::run(const std::vector<Command>& commands) {
    for (std::size_t ip = 0; ip < commands.size(); ++ip) {
        const auto& command = commands[ip];
        const auto& args = command.args;
        const auto arity = [&](std::size_t min, std::size_t max) {
            if (args.size() < min || args.size() > max) fail(L"Número incorreto de argumentos.");
        };
        try {
            switch (command.action) {
            case Action::path:
                arity(1, 1);
                directory = relative(substitute(args[0])).lexically_normal();
                if (!std::filesystem::is_directory(directory)) fail(L"O diretório indicado por SetPath não existe.");
                break;
            case Action::output: {
                arity(1, 2);
                if (result.output) fail(L"Este fluxo aceita um arquivo OpenOutput por roteiro.");
                ScriptOutput output;
                output.file = relative(substitute(args[0])).lexically_normal();
                if (same_path(output.file, script) || is_input(output.file) || is_output(output.file) ||
                    std::ranges::any_of(projects, [&](const auto& item) { return same_path(item.file, output.file); })) {
                    fail(L"O destino conflita com o roteiro, uma entrada ou um projeto aberto.");
                }
                if (args.size() == 2) {
                    if (lower(args[1]) != L"clear") fail(L"A opção de OpenOutput deve ser Clear.");
                    output.clear = true;
                }
                result.output = std::move(output);
                output_open = true;
                break;
            }
            case Action::table: {
                arity(1, 3);
                const auto mode = lower(args[0]);
                if (mode == L"prism") {
                    arity(2, 3);
                    if (table_open) fail(L"Feche a tabela de saída atual antes de usar Table Prism.");
                    const auto index = position(args[1]);
                    auto& tables = current().project.tables;
                    if (index >= tables.size()) fail(L"A tabela de destino não existe.");
                    auto& table = tables[index];
                    if (table.kind != TableKind::column || table.transform ||
                        std::any_of(table.columns.begin(), table.columns.end(), [](const auto& column) {
                            return column.role != Role::value || !column.group.empty();
                        })) {
                        fail(L"Table Prism exige uma tabela Colunas editável, sem subcolunas.");
                    }
                    if (args.size() == 3) {
                        if (lower(args[2]) != L"clear") fail(L"A opção de Table Prism deve ser Clear.");
                        table.rows.clear();
                        result.wrote_table = true;
                        current().pending_table = true;
                        dirty();
                    }
                    output_table = index;
                    project_titles.clear();
                    table_open = true;
                    break;
                }
                arity(1, 2);
                if (!output_open || table_open || !result.output->rows.empty()) {
                    fail(L"Use OpenOutput antes de iniciar uma tabela de saída.");
                }
                if (mode != L"text" && mode != L"csv") fail(L"Use Table Text, Table CSV ou Table Prism.");
                result.output->delimiter = mode == L"csv" ? L',' : L'\t';
                if (args.size() > 1) {
                    if (args[1].size() != 1 || args[1][0] == L'"') fail(L"Informe um separador de um caractere.");
                    result.output->delimiter = args[1][0];
                }
                table_open = true;
                break;
            }
            case Action::section:
                arity(1, 3);
                go_to(args);
                break;
            case Action::clear_table:
                arity(0, 0);
                editable_data().rows.clear();
                dirty();
                break;
            case Action::import:
                arity(0, 3);
                import(args);
                break;
            case Action::insert_data:
                arity(0, 3);
                insert_data(command);
                break;
            case Action::cell:
                arity(2, 3);
                if (!table_open) fail(L"Inicie uma tabela de saída antes de WTable.");
                titles.push_back(substitute(args[0]));
                values.push_back(args.size() == 2 ? substitute(args[1]) : selected_cell(position(args[1]), position(args[2])));
                break;
            case Action::each: {
                arity(1, 1);
                commit_row();
                Iteration next;
                next.first = ip;
                const auto argument = substitute(args[0]);
                if (const auto count = integer(argument)) next.count = *count;
                else {
                    next.files = matching_files(argument);
                    next.count = next.files.size();
                }
                if (next.count) loop = std::move(next);
                else ip = command.other_end;
                break;
            }
            case Action::each_sheet:
                arity(0, 0);
                commit_row();
                if (!begin_sheets(ip)) ip = command.other_end;
                break;
            case Action::next:
                commit_row();
                if (++loop->current < loop->count) {
                    ip = loop->first;
                    iterate_sheets();
                } else {
                    loop.reset();
                }
                break;
            case Action::next_row:
                commit_row();
                break;
            case Action::end_table:
                arity(0, 0);
                commit_row();
                table_open = false;
                output_table.reset();
                break;
            case Action::close_output:
                arity(0, 0);
                commit_row();
                output_open = table_open = false;
                output_table.reset();
                break;
            case Action::project_name:
                arity(1, 1);
                if (args[0].empty()) fail(L"Informe um nome de projeto.");
                current().project.name = substitute(args[0]);
                dirty(false);
                break;
            case Action::regenerate:
                arity(0, 0);
                regenerate();
                break;
            case Action::open_project:
                arity(1, 1);
                open(relative(substitute(args[0])));
                break;
            case Action::close_project:
                arity(0, 0);
                close();
                break;
            case Action::save_project:
                arity(0, 1);
                save(args.empty() ? std::wstring() : substitute(args[0]));
                break;
            case Action::export_table:
                arity(1, 1);
                export_table(substitute(args[0]));
                ++result.exports;
                break;
            case Action::export_png:
            case Action::export_svg:
            case Action::export_jpg:
            case Action::export_bmp:
            case Action::export_tif:
                arity(1, command.action == Action::export_tif ? 4 : 3);
                export_figure(args, command.action == Action::export_png ? L".png" :
                                    command.action == Action::export_svg ? L".svg" :
                                    command.action == Action::export_jpg ? L".jpg" :
                                    command.action == Action::export_bmp ? L".bmp" : L".tif");
                ++result.exports;
                break;
            case Action::axis_limits:
                arity(3, 5);
                if (args.size() == 4) fail(L"Informe o número após Segment.");
                edit_graph(command.action, args);
                break;
            case Action::axis_title:
            case Action::graph_title:
                arity(command.action == Action::axis_title ? 2 : 1, command.action == Action::axis_title ? 2 : 1);
                edit_graph(command.action, args);
                break;
            case Action::duplicate_data:
            case Action::duplicate_family:
                arity(0, command.action == Action::duplicate_family ? 2 : 1);
                duplicate_sheet(command.action == Action::duplicate_family, args);
                break;
            }
        } catch (const std::exception& error) {
            auto message = wide(error.what());
            if (loop && !loop->file().empty()) message += L" Arquivo: " + loop->file().filename().wstring();
            line_error(command.line, std::move(message));
        }
    }
    finish();
}

}

ScriptResult run_script(std::optional<Project> project, const std::filesystem::path& script,
                        const std::filesystem::path& project_file) {
    const auto absolute = std::filesystem::absolute(script);
    const auto commands = parse(read_text(absolute));
    Interpreter state;
    state.script = absolute;
    state.directory = absolute.parent_path();
    if (project) {
        state.result.project = *project;
        auto file = project_file.empty() ? project_file : std::filesystem::absolute(project_file);
        state.projects.push_back({std::move(*project), std::move(file), 1});
        if (!project_file.empty()) state.record_input(state.projects.back().file);
    }
    state.run(commands);
    return std::move(state.result);
}

void write_script_output(const ScriptOutput& output) {
    TextRows combined;
    if (!output.clear && std::filesystem::exists(output.file)) {
        combined = parse_delimited(read_text(output.file), output.delimiter);
    }
    if (combined.empty()) combined = output.rows;
    else if (!output.rows.empty()) {
        if (combined.front() != output.rows.front()) fail(L"A saída existente tem um cabeçalho diferente. Use OpenOutput com Clear.");
        combined.insert(combined.end(), output.rows.begin() + 1, output.rows.end());
    }
    write_text(output.file, utf8(format_delimited(combined, output.delimiter)), true);
}

void write_script_files(const ScriptResult& result) {
    for (const auto& item : result.files) {
        if (const auto* project = std::get_if<Project>(&item.content)) {
            save_project(item.path, *project);
        } else if (const auto* rows = std::get_if<TextRows>(&item.content)) {
            write_text(item.path, utf8(format_delimited(*rows, extension(item.path) == L".csv" ? L',' : L'\t')), true);
        } else {
            const auto& figure = std::get<ScriptFigure>(item.content);
            const auto suffix = extension(item.path);
            if (suffix == L".svg") {
                export_svg(item.path, figure.figure, figure.transparent);
            } else {
                // A figura tem 1200 unidades de largura, impressas em 6,25 polegadas na resolução pedida.
                const auto format = suffix == L".bmp" ? RasterFormat::bmp :
                    suffix == L".jpg" || suffix == L".jpeg" ? RasterFormat::jpeg :
                    suffix == L".tif" || suffix == L".tiff" ? RasterFormat::tiff : RasterFormat::png;
                export_raster(item.path, figure.figure, format, figure.dpi, figure.dpi / 192., figure.transparent);
            }
        }
    }
}

void write_script_project(const ScriptResult& result, const std::filesystem::path& script,
                          const std::filesystem::path& source, const std::filesystem::path& destination) {
    if (same_path(destination, script) || same_path(destination, source) ||
        (result.output && same_path(destination, result.output->file)) ||
        std::ranges::any_of(result.files, [&](const auto& item) { return same_path(item.path, destination); }) ||
        std::ranges::any_of(result.inputs, [&](const auto& item) { return same_path(item, destination); })) {
        fail(L"O caminho do projeto de saída conflita com um arquivo do lote.");
    }
    save_project(destination, result.project);
}

}
