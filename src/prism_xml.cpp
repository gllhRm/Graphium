#include "project.hpp"

#define NOMINMAX
#include <windows.h>
#include <shlwapi.h>
#include <xmllite.h>

#include <array>
#include <fstream>
#include <memory>
#include <stdexcept>

namespace graphium {
std::vector<Table> import_prism_binary(const std::filesystem::path&);

namespace {

template<class Interface> struct Release {
    void operator()(Interface* object) const { if (object) object->Release(); }
};
template<class Interface> using Com = std::unique_ptr<Interface, Release<Interface>>;

constexpr std::wstring_view prism_ns = L"http://graphpad.com/prism/Prism.htm";

struct Node {
    std::wstring name;
    std::wstring text;
    std::vector<std::pair<std::wstring, std::wstring>> attributes;
    std::vector<Node> children;
    bool capture_text = false;

    const Node* child(std::wstring_view name) const {
        for (const auto& item : children) if (item.name == name) return &item;
        return nullptr;
    }
    std::wstring_view attribute(std::wstring_view name) const {
        for (const auto& [key, value] : attributes) if (key == name) return value;
        return {};
    }
    std::wstring title() const {
        const auto* node = child(L"Title");
        return node ? trim(node->text) : std::wstring();
    }
};

std::wstring local_name(IXmlReader& reader) {
    const wchar_t* value = nullptr;
    unsigned length = 0;
    if (FAILED(reader.GetLocalName(&value, &length))) return {};
    return {value, length};
}

std::wstring node_value(IXmlReader& reader) {
    const wchar_t* value = nullptr;
    unsigned length = 0;
    if (FAILED(reader.GetValue(&value, &length))) return {};
    return {value, length};
}

void append_node(std::vector<Node>& stack, Node node) {
    if (stack.back().capture_text) stack.back().text += node.text;
    else stack.back().children.push_back(std::move(node));
}

Node read_document(const std::filesystem::path& path) {
    if (std::filesystem::file_size(path) > 64u * 1024 * 1024) throw std::runtime_error("O XML excede 64 MiB.");
    IStream* stream = nullptr;
    if (FAILED(SHCreateStreamOnFileEx(path.c_str(), STGM_READ | STGM_SHARE_DENY_WRITE, 0, FALSE, nullptr, &stream))) {
        throw std::runtime_error("Não foi possível abrir o XML.");
    }
    Com<IStream> input(stream);
    IXmlReader* raw = nullptr;
    if (FAILED(CreateXmlReader(__uuidof(IXmlReader), reinterpret_cast<void**>(&raw), nullptr))) {
        throw std::runtime_error("Não foi possível iniciar o leitor XML do Windows.");
    }
    Com<IXmlReader> reader(raw);
    if (FAILED(reader->SetProperty(XmlReaderProperty_DtdProcessing, DtdProcessing_Prohibit)) ||
        FAILED(reader->SetProperty(XmlReaderProperty_MaxElementDepth, 80)) || FAILED(reader->SetInput(input.get()))) {
        throw std::runtime_error("Não foi possível processar o XML.");
    }
    std::vector<Node> stack(1);
    XmlNodeType type{};
    HRESULT status;
    bool inside_document = false;
    std::size_t elements = 0;
    while ((status = reader->Read(&type)) == S_OK) {
        if (type == XmlNodeType_Element) {
            auto name = local_name(*reader);
            if (!inside_document) {
                if (name != L"GraphPadPrismFile") continue;
                const wchar_t* ns = nullptr;
                unsigned size = 0;
                if (FAILED(reader->GetNamespaceUri(&ns, &size)) ||
                    std::wstring_view(ns, size) != prism_ns) continue;
                inside_document = true;
            }
            if (++elements > 2'000'000) throw std::runtime_error("O XML contém elementos demais.");
            Node node;
            node.name = std::move(name);
            node.capture_text = stack.back().capture_text || node.name == L"Title" || node.name == L"d";
            const bool empty = reader->IsEmptyElement();
            if (!node.capture_text || node.name == L"d") {
                for (auto attribute = reader->MoveToFirstAttribute(); attribute == S_OK;
                     attribute = reader->MoveToNextAttribute()) {
                    node.attributes.emplace_back(local_name(*reader), node_value(*reader));
                }
                reader->MoveToElement();
            }
            if (empty) {
                append_node(stack, std::move(node));
                if (stack.size() == 1) inside_document = false;
            } else {
                stack.push_back(std::move(node));
            }
        } else if (inside_document && type == XmlNodeType_EndElement && stack.size() > 1) {
            auto node = std::move(stack.back());
            stack.pop_back();
            append_node(stack, std::move(node));
            if (stack.size() == 1) inside_document = false;
        } else if (inside_document && stack.back().capture_text &&
                   (type == XmlNodeType_Text || type == XmlNodeType_CDATA || type == XmlNodeType_Whitespace)) {
            stack.back().text += node_value(*reader);
        }
    }
    if (FAILED(status) || stack.size() != 1) throw std::runtime_error("XML inválido ou com DTD.");
    if (stack.front().children.empty()) throw std::runtime_error("Nenhum documento Prism XML identificado.");
    return std::move(stack.front().children.front());
}

std::optional<TableKind> table_kind(const Node& node) {
    const auto extended = node.attribute(L"ExtTableType");
    if (extended == L"MultipleVariables") return TableKind::variables;
    if (extended == L"Nested") return TableKind::nested;
    const auto type = node.attribute(L"TableType");
    if (type == L"XY") return TableKind::xy;
    if (type == L"OneWay") return TableKind::column;
    if (type == L"TwoWay") return TableKind::grouped;
    if (type == L"Contingency") return TableKind::contingency;
    if (type == L"Survival") return TableKind::survival;
    if (type == L"PartsOfWhole") return TableKind::parts;
    return {};
}

std::vector<std::wstring> summary_fields(std::wstring_view format) {
    if (format == L"SD") return {L"DP"};
    if (format == L"SE") return {L"EPM"};
    if (format == L"CV") return {L"CV"};
    if (format == L"SDN") return {L"DP", L"n"};
    if (format == L"SEN") return {L"EPM", L"n"};
    if (format == L"CVN") return {L"CV", L"n"};
    if (format == L"low-high") return {L"Inferior", L"Superior"};
    if (format == L"upper-lower-limits") return {L"Superior", L"Inferior"};
    return {};
}

void read_column(Table& table, const Node& source, const std::wstring& label, Role role,
                 const std::vector<std::wstring>& summary, bool first_only) {
    std::vector<const Node*> subcolumns;
    for (const auto& sub : source.children) if (sub.name == L"Subcolumn") subcolumns.push_back(&sub);
    for (std::size_t i = 0; i < subcolumns.size(); ++i) {
        auto title = label;
        if (subcolumns.size() > 1 && (summary.empty() || i > 0)) {
            title += L" · " + (i && i <= summary.size() ? summary[i - 1] : std::to_wstring(i + 1));
        }
        const auto index = table.columns.size();
        table.add_column({std::move(title), i && (first_only || !summary.empty()) ? Role::auxiliary : role,
                          subcolumns.size() > 1 ? label : std::wstring()});
        std::size_t row = 0;
        for (const auto& cell : subcolumns[i]->children) {
            if (cell.name != L"d") continue;
            const auto exclusion = cell.attribute(L"Excluded");
            table.edit(row++, index) = {trim(cell.text), exclusion == L"1" || exclusion == L"true"};
        }
    }
}

Table read_table(const Node& node, TableKind kind, std::size_t index) {
    Table table;
    table.name = node.title();
    if (table.name.empty()) table.name = L"Tabela " + std::to_wstring(index);
    table.kind = kind;
    const auto summary = summary_fields(node.attribute(L"YFormat"));
    if (!summary.empty()) table.notes = L"Os erros pré-calculados do Prism estão nas colunas auxiliares.";
    const bool advanced_x = node.child(L"XAdvancedColumn") != nullptr;
    bool found_x = false;
    std::size_t y = 0;
    for (const auto& col : node.children) {
        if (col.name == L"RowTitlesColumn") {
            read_column(table, col, L"Rótulo", Role::label, {}, true);
        } else if (col.name == L"XAdvancedColumn" || (col.name == L"XColumn" && !advanced_x)) {
            auto title = col.title();
            if (title.empty()) title = kind == TableKind::survival ? L"Tempo" : L"X";
            read_column(table, col, title, found_x ? Role::auxiliary : Role::x, {}, true);
            found_x = true;
        } else if (col.name == L"YColumn") {
            ++y;
            auto title = col.title();
            if (title.empty()) title = L"Série " + std::to_wstring(y);
            const auto first = table.columns.size();
            read_column(table, col, title, Role::value, summary, false);
            const auto* titles = kind == TableKind::nested ? node.child(L"SubColumnTitles") : nullptr;
            if (titles) {
                std::size_t sub = first;
                for (const auto& subcolumn : titles->children) {
                    if (subcolumn.name != L"Subcolumn" || sub >= table.columns.size()) continue;
                    if (y <= subcolumn.children.size()) {
                        const auto name = trim(subcolumn.children[y - 1].text);
                        if (!name.empty()) table.columns[sub].name = title + L" · " + name;
                    }
                    ++sub;
                }
            }
        }
    }
    return table;
}

}

std::vector<Table> import_prism(const std::filesystem::path& path) {
    std::array<char, 8> header{};
    std::ifstream stream(path, std::ios::binary);
    if (stream.read(header.data(), header.size()) && std::string_view(header.data(), header.size()) == "PCFFGRA4") {
        stream.close();
        return import_prism_binary(path);
    }
    stream.close();
    const auto document = read_document(path);
    std::vector<Table> tables;
    for (const auto& node : document.children) {
        if (node.name != L"Table" && node.name != L"HugeTable") continue;
        const auto kind = table_kind(node);
        if (!kind) continue;
        auto table = read_table(node, *kind, tables.size() + 1);
        if (!table.columns.empty()) tables.push_back(std::move(table));
    }
    if (tables.empty()) {
        if (document.child(L"Template")) throw std::runtime_error("Este modelo contém formatação do Prism sem tabelas importáveis.");
        throw std::runtime_error("O documento não contém tabelas Prism compatíveis.");
    }
    return tables;
}

namespace {

std::string xml_escape(std::wstring_view value) {
    std::string out;
    for (const char c : utf8(value)) {
        if (c == '&') out += "&amp;";
        else if (c == '<') out += "&lt;";
        else if (c == '>') out += "&gt;";
        else if (c == '"') out += "&quot;";
        else if (static_cast<unsigned char>(c) >= 32 || c == '\n' || c == '\t') out += c;
    }
    return out;
}

}

void export_prism_xml(const std::filesystem::path& path, const Project& project) {
    std::string out =
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
        "<GraphPadPrismFile xmlns=\"http://graphpad.com/prism/Prism.htm\" PrismXMLVersion=\"5.00\">\n"
        "  <Created>\n"
        "    <OriginalVersion CreatedByProgram=\"Graphium\" CreatedByVersion=\"1.0\"/>\n"
        "  </Created>\n";
    for (std::size_t ti = 0; ti < project.tables.size(); ++ti) {
        const auto& t = project.tables[ti];
        const char* type = "OneWay";
        const char* ext = nullptr;
        switch (t.kind) {
        case TableKind::xy: type = "XY"; break;
        case TableKind::column: type = "OneWay"; break;
        case TableKind::grouped: type = "TwoWay"; break;
        case TableKind::contingency: type = "Contingency"; break;
        case TableKind::survival: type = "Survival"; break;
        case TableKind::parts: type = "PartsOfWhole"; break;
        case TableKind::variables: type = "OneWay"; ext = "MultipleVariables"; break;
        case TableKind::nested: type = "OneWay"; ext = "Nested"; break;
        }
        out += "  <Table ID=\"Table" + std::to_string(ti) + "\" TableType=\"" + type + "\"";
        if (ext) out += std::string(" ExtTableType=\"") + ext + "\"";
        out += " YFormat=\"replicates\">\n";
        out += "    <Title>" + xml_escape(t.name) + "</Title>\n";

        auto write_subcolumn = [&](std::size_t col_idx, const char* indent) {
            out += std::string(indent) + "<Subcolumn>\n";
            for (std::size_t r = 0; r < t.rows.size(); ++r) {
                const auto& cell = t.at(r, col_idx);
                if (cell.excluded) out += std::string(indent) + "  <d Excluded=\"1\">" + xml_escape(cell.text) + "</d>\n";
                else out += std::string(indent) + "  <d>" + xml_escape(cell.text) + "</d>\n";
            }
            out += std::string(indent) + "</Subcolumn>\n";
        };

        std::vector<bool> emitted(t.columns.size(), false);
        for (std::size_t c = 0; c < t.columns.size(); ++c) {
            if (emitted[c] || t.columns[c].role != Role::label) continue;
            emitted[c] = true;
            out += "    <RowTitlesColumn>\n";
            write_subcolumn(c, "      ");
            out += "    </RowTitlesColumn>\n";
            break;
        }
        for (std::size_t c = 0; c < t.columns.size(); ++c) {
            if (emitted[c] || t.columns[c].role != Role::x) continue;
            emitted[c] = true;
            out += "    <XColumn>\n      <Title>" + xml_escape(t.columns[c].name) + "</Title>\n";
            write_subcolumn(c, "      ");
            out += "    </XColumn>\n";
            break;
        }
        for (std::size_t c = 0; c < t.columns.size(); ++c) {
            if (emitted[c]) continue;
            const auto& grp = t.columns[c].group;
            const auto title = grp.empty() ? t.columns[c].name : grp;
            out += "    <YColumn>\n      <Title>" + xml_escape(title) + "</Title>\n";
            if (grp.empty()) {
                emitted[c] = true;
                write_subcolumn(c, "      ");
            } else {
                for (std::size_t j = c; j < t.columns.size(); ++j) {
                    if (!emitted[j] && t.columns[j].group == grp) {
                        emitted[j] = true;
                        write_subcolumn(j, "      ");
                    }
                }
            }
            out += "    </YColumn>\n";
        }
        out += "  </Table>\n";
    }
    out += "</GraphPadPrismFile>\n";
    write_text(path, out, false);
}

}
