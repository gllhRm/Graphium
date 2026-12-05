#pragma once

#include "plot.hpp"

#include <variant>

namespace graphium {

struct ScriptOutput {
    std::filesystem::path file;
    TextRows rows;
    wchar_t delimiter = L'\t';
    bool clear = false;
};

struct ScriptFigure {
    Figure figure;
    int dpi = 300;
    bool transparent = false;
};

struct ScriptFile {
    std::filesystem::path path;
    std::variant<Project, TextRows, ScriptFigure> content;
};

struct ScriptResult {
    // Estado final do projeto recebido pelo roteiro, mesmo quando Close o fechou.
    Project project;
    bool project_changed = false;
    bool project_open = false;
    // Tabela gravada por Table Prism no projeto recebido e ainda não salva por Save.
    bool unsaved_table = false;
    // Projeto ativo ao final quando é outro projeto aberto por Open.
    std::optional<Project> active_project;
    std::filesystem::path active_file;
    bool active_saved = true;
    std::optional<ScriptOutput> output;
    std::vector<ScriptFile> files;
    std::vector<std::filesystem::path> inputs;
    std::size_t imports = 0;
    std::size_t simulations = 0;
    std::size_t exports = 0;
    bool wrote_table = false;
};

ScriptResult run_script(std::optional<Project> project, const std::filesystem::path& script,
                        const std::filesystem::path& project_file = {});
void write_script_output(const ScriptOutput&);
// Grava projetos, tabelas e figuras produzidos por Save, ExportTable, ExportPNG e ExportSVG.
// O PNG exige GDI+ inicializado pelo chamador.
void write_script_files(const ScriptResult&);
void write_script_project(const ScriptResult&, const std::filesystem::path& script,
                          const std::filesystem::path& source, const std::filesystem::path& destination);

}
