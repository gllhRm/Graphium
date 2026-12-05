#include "project.hpp"

#define NOMINMAX
#include <windows.h>

#include <bit>
#include <charconv>
#include <cmath>
#include <fstream>
#include <map>
#include <stdexcept>

namespace graphium {
namespace {

using Bytes = std::string_view;

constexpr std::uint16_t open_container = 0x8000;
constexpr std::uint16_t close_container = 0x4000;
constexpr std::uint16_t project_record = 0x8001;
constexpr std::uint16_t project_footer = 0x8003;
constexpr std::uint16_t sheet_record = 0x8008;
constexpr std::uint16_t title_record = 0x0009;
constexpr std::uint16_t sheet_formats = 0x000b;
constexpr std::uint16_t series_reference = 0x000d;
constexpr std::uint16_t column_record = 0x800f;
constexpr std::uint16_t cell_records = 0x0010;
constexpr std::uint16_t text_pool = 0x0011;
constexpr std::uint16_t sheet_roles = 0x008e;
constexpr std::uint16_t text_offsets_16 = 0x0092;
constexpr std::uint16_t text_offsets_32 = 0x00b6;

[[noreturn]] void invalid_binary() {
    throw std::runtime_error("Arquivo binário do Prism truncado ou incompatível. Exporte as tabelas como PZFX no Prism.");
}

template<class UInt>
UInt integer(Bytes data, std::size_t offset) {
    if (offset > data.size() || data.size() - offset < sizeof(UInt)) invalid_binary();
    UInt result = 0;
    for (std::size_t i = 0; i < sizeof(UInt); ++i) {
        result |= static_cast<UInt>(static_cast<unsigned char>(data[offset + i])) << (8 * i);
    }
    return result;
}

std::uint32_t field(Bytes data, std::size_t index) {
    return integer<std::uint32_t>(data, index * 4);
}

std::wstring legacy_text(Bytes text) {
    const auto end = text.find('\0');
    text = text.substr(0, end);
    if (text.empty()) return {};
    const int size = static_cast<int>(text.size());
    const int count = MultiByteToWideChar(1252, 0, text.data(), size, nullptr, 0);
    if (count <= 0) invalid_binary();
    std::wstring result(count, L'\0');
    if (!MultiByteToWideChar(1252, 0, text.data(), size, result.data(), count)) invalid_binary();
    return trim(result);
}

struct Record {
    std::uint16_t tag;
    Bytes payload;
};

struct RecordReader {
    Bytes unread;

    Record next() {
        const auto tag = integer<std::uint16_t>(unread, 0);
        unread.remove_prefix(2);
        if (tag & close_container) return {tag, {}};
        const auto size = integer<std::uint32_t>(unread, 0);
        unread.remove_prefix(4);
        if (size > unread.size()) invalid_binary();
        const auto payload = unread.substr(0, size);
        unread.remove_prefix(size);
        return {tag, payload};
    }

    void skip(Record record, unsigned depth = 0) {
        if (record.tag & close_container) invalid_binary();
        // Some legacy graph records carry a closing tag without the opening bit.
        if (record.tag == 0x009d && unread.size() >= 2 &&
                integer<std::uint16_t>(unread, 0) == (close_container | 0x009d)) {
            unread.remove_prefix(2);
        }
        if (!(record.tag & open_container) || record.tag == project_footer) return;
        if (depth == 32) invalid_binary();
        const auto closing_tag = (record.tag & ~open_container) | close_container;
        for (auto child = next(); child.tag != closing_tag; child = next()) skip(child, depth + 1);
    }
};

struct PackedColumn {
    std::uint32_t origin;
    std::uint32_t category;
    std::size_t width;
    std::size_t rows;
    std::wstring name;
    Bytes cells, pool, offsets16, offsets32;
};

PackedColumn read_column(RecordReader& reader, Bytes metadata) {
    if (metadata.size() != 60) invalid_binary();
    PackedColumn column{field(metadata, 5), field(metadata, 8), field(metadata, 10), field(metadata, 13)};
    for (auto record = reader.next(); record.tag != (close_container | 0x0f); record = reader.next()) {
        switch (record.tag) {
            case title_record: column.name = legacy_text(record.payload); break;
            case cell_records: column.cells = record.payload; break;
            case text_pool: column.pool = record.payload; break;
            case text_offsets_16: column.offsets16 = record.payload; break;
            case text_offsets_32: column.offsets32 = record.payload; break;
            default: reader.skip(record); break;
        }
    }
    return column;
}

std::wstring text_cell(const PackedColumn& column, std::size_t index) {
    std::size_t offset = 0, count = 0;
    if (!column.offsets32.empty() && index < field(column.offsets32, 0) &&
            column.offsets32.size() >= 4 + (index + 1) * 12) {
        const auto start = 4 + index * 12;
        if (integer<std::uint32_t>(column.offsets32, start) != index) invalid_binary();
        offset = integer<std::uint32_t>(column.offsets32, start + 4);
        count = integer<std::uint32_t>(column.offsets32, start + 8);
    } else if (!column.offsets16.empty() && index < field(column.offsets16, 0)) {
        offset = integer<std::uint16_t>(column.offsets16, 4 + index * 4);
        count = integer<std::uint16_t>(column.offsets16, 6 + index * 4);
    } else {
        invalid_binary();
    }
    if (count == 0) return {};
    if (column.pool.size() < 4) invalid_binary();
    const auto pool = column.pool.substr(4);
    if (offset > pool.size() || count > pool.size() - offset) invalid_binary();
    return legacy_text(pool.substr(offset, count));
}

std::vector<Cell> unpack_cells(const PackedColumn& column) {
    if (column.width == 0 || column.rows > 2'000'000 || column.width > 4096) invalid_binary();
    if (column.cells.size() < 6) invalid_binary();
    const auto precision = integer<std::uint16_t>(column.cells, 0);
    if (precision > 1) invalid_binary();
    const auto stride = precision == 1 ? 16 : 12;
    const auto count = integer<std::uint32_t>(column.cells, 2);
    if (count != column.rows * column.width || column.cells.size() != 6 + count * std::size_t(stride)) invalid_binary();
    const bool text_column = column.category == 256 || column.category == 2056;
    std::vector<Cell> cells(count);
    for (std::size_t i = 0; i < count; ++i) {
        const auto entry = column.cells.substr(6 + i * stride, stride);
        const auto flags = field(entry, 0);
        if (!(flags & 1)) continue;
        cells[i].excluded = (flags & 2) != 0;
        if (text_column) {
            cells[i].text = text_cell(column, i);
            continue;
        }
        std::array<char, 40> buffer;
        const auto format_value = [&](auto value) {
            if (!std::isfinite(value)) invalid_binary();
            return std::to_chars(buffer.data(), buffer.data() + buffer.size(), value);
        };
        const auto result = precision == 1 ? format_value(std::bit_cast<double>(integer<std::uint64_t>(entry, 8)))
                                           : format_value(std::bit_cast<float>(field(entry, 2)));
        if (result.ec != std::errc{}) invalid_binary();
        cells[i].text = wide(Bytes(buffer.data(), result.ptr - buffer.data()));
    }
    return cells;
}

std::vector<std::wstring> supplemental_labels(std::uint32_t format) {
    switch (format) {
        case 10:
        case 61: return {};
        case 21: return {L"DP"};
        case 32: return {L"DP", L"n"};
        case 33: return {L"EPM", L"n"};
        default: invalid_binary();
    }
}

void append_columns(Table& table, const PackedColumn& column, std::wstring name, Role role,
                    const std::vector<std::wstring>& summary, const std::vector<Cell>* nested_labels = nullptr,
                    std::size_t series_index = 0) {
    auto cells = unpack_cells(column);
    if (table.columns.size() + column.width > 4096 ||
            std::max(table.rows.size(), column.rows) > 2'000'000 / (table.columns.size() + column.width)) {
        invalid_binary();
    }
    for (std::size_t sub = 0; sub < column.width; ++sub) {
        std::wstring sub_name;
        if (nested_labels) {
            const auto index = series_index * column.width + sub;
            if (index < nested_labels->size()) sub_name = (*nested_labels)[index].text;
        }
        if (sub_name.empty() && sub && sub <= summary.size()) sub_name = summary[sub - 1];
        if (sub_name.empty() && column.width > 1 && summary.empty()) sub_name = std::to_wstring(sub + 1);
        const auto column_index = table.columns.size();
        table.add_column({sub_name.empty() ? name : name + L" · " + sub_name,
                          sub && (role != Role::value || !summary.empty()) ? Role::auxiliary : role,
                          column.width > 1 ? name : std::wstring()});
        for (std::size_t row = 0; row < column.rows; ++row) {
            table.edit(row, column_index) = std::move(cells[row * column.width + sub]);
        }
    }
}

std::optional<Table> read_sheet(RecordReader& reader) {
    constexpr std::array kinds{TableKind::xy, TableKind::column, TableKind::grouped, TableKind::contingency,
                               TableKind::survival, TableKind::parts, TableKind::variables, TableKind::nested};
    constexpr std::uint32_t absent = 0xffffffff;
    std::map<std::uint32_t, PackedColumn> columns;
    std::vector<std::pair<std::uint32_t, std::uint32_t>> series;
    std::wstring name;
    Bytes roles, formats;
    for (auto record = reader.next(); record.tag != (close_container | 8); record = reader.next()) {
        switch (record.tag) {
            case title_record: name = legacy_text(record.payload); break;
            case sheet_formats: formats = record.payload; break;
            case sheet_roles: roles = record.payload; break;
            case series_reference:
                series.emplace_back(field(record.payload, 0), field(record.payload, 1));
                break;
            case column_record: {
                const auto id = field(record.payload, 0);
                if (!columns.try_emplace(id, read_column(reader, record.payload)).second) invalid_binary();
                break;
            }
            default: reader.skip(record); break;
        }
    }
    if (roles.empty()) return {};
    const auto kind = field(roles, roles.size() >= 84 ? 20 : 7);
    // The same container also holds informational sheets (0) and analyses (-1).
    if (!kind || kind == absent) return {};
    if (kind > kinds.size()) invalid_binary();
    if (!columns.empty() && columns.begin()->second.origin != 101) return {};
    Table table;
    table.kind = kinds[kind - 1];
    table.name = std::move(name);
    std::vector<Cell> nested_labels;
    const auto row_labels = field(roles, 0);
    if (row_labels != absent) {
        const auto column = columns.find(row_labels);
        if (column == columns.end()) invalid_binary();
        append_columns(table, column->second, L"Rótulo", Role::label, {});
    } else if (table.kind == TableKind::nested) {
        for (const auto& [id, column] : columns) {
            if (column.category == 2056) nested_labels = unpack_cells(column);
        }
    }
    bool found_x = false;
    for (const auto& [id, column] : columns) {
        if (column.category != 4) continue;
        const auto default_name = table.kind == TableKind::survival ? L"Tempo" : L"X";
        append_columns(table, column, column.name.empty() ? default_name : column.name,
                       found_x ? Role::auxiliary : Role::x, {});
        found_x = true;
    }
    if (!found_x && table.kind == TableKind::xy && field(formats, 2) == 10) {
        table.add_column({L"X", Role::x});
    }
    const auto summary = supplemental_labels(field(formats, 3));
    if (!summary.empty()) table.notes = L"Os erros pré-calculados do Prism estão nas colunas auxiliares.";
    // Legacy sheets can reserve unused slots after the last populated series.
    while (!series.empty()) {
        const auto id = series.back().second;
        if (id != absent) {
            const auto column = columns.find(id);
            if (column == columns.end()) invalid_binary();
            if (column->second.rows || !column->second.name.empty()) break;
        }
        series.pop_back();
    }
    for (const auto& [index, id] : series) {
        if (id == absent) continue;
        const auto column = columns.find(id);
        if (column == columns.end()) invalid_binary();
        const auto& data = column->second;
        const auto label = data.name.empty() ? L"Série " + std::to_wstring(index + 1ull) : data.name;
        append_columns(table, data, label, Role::value, summary,
                       nested_labels.empty() ? nullptr : &nested_labels, index);
    }
    if (table.columns.empty()) return {};
    return table;
}

}

std::vector<Table> import_prism_binary(const std::filesystem::path& path) {
    const auto size = std::filesystem::file_size(path);
    if (size < 28 || size > 64u * 1024 * 1024) invalid_binary();
    std::ifstream stream(path, std::ios::binary);
    std::string bytes(static_cast<std::size_t>(size), '\0');
    if (!stream.read(bytes.data(), bytes.size()) || !bytes.starts_with("PCFFGRA4")) invalid_binary();
    RecordReader reader{Bytes(bytes).substr(8)};
    const auto header = reader.next();
    if (header.tag != project_record || header.payload.size() != 12) invalid_binary();
    std::vector<Table> tables;
    for (auto record = reader.next(); record.tag != (close_container | 1); record = reader.next()) {
        if (record.tag == sheet_record) {
            if (record.payload.size() != 2) invalid_binary();
            if (auto table = read_sheet(reader)) {
                if (table->name.empty()) table->name = L"Tabela " + std::to_wstring(tables.size() + 1);
                tables.push_back(std::move(*table));
            }
        } else {
            reader.skip(record);
        }
    }
    if (!reader.unread.empty()) invalid_binary();
    if (tables.empty()) throw std::runtime_error("O arquivo binário do Prism não contém tabelas de dados compatíveis.");
    return tables;
}

}
