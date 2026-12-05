#include "project.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <random>
#include <stdexcept>
#include <unordered_set>

namespace graphium {
namespace {

using Operation = TransformOperation;
constexpr auto nan = std::numeric_limits<double>::quiet_NaN();
constexpr std::size_t max_rows = 2'000'000u, max_columns = 4096u;
constexpr std::array labels{
    L"Somar constante", L"Multiplicar por constante", L"Dividir por constante", L"Elevar a uma potência",
    L"Logaritmo de base 10", L"Logaritmo natural", L"10 elevado ao valor", L"Raiz quadrada", L"Recíproco (1/x)",
    L"Normalizar entre 0 e 100%", L"Percentual da referência constante",
    L"Percentual da média das primeiras linhas", L"Percentual da média das últimas linhas",
    L"Subtrair a média das primeiras linhas", L"Subtrair a média das últimas linhas", L"Escore z por série",
    L"Simular com ruído gaussiano",
    L"Logito ln(x / (1 − x))", L"Postos (1 a n por série)", L"Valor absoluto |x|", L"Arco-seno da raiz (arcsin √x)",
    L"Dividir pela média das primeiras linhas", L"Dividir pela média das últimas linhas",
    L"Diferença percentual da média inicial (%)", L"Soma acumulada"
};

bool uses_baseline(Operation operation) {
    return operation == Operation::percent_first || operation == Operation::percent_last ||
           operation == Operation::subtract_first || operation == Operation::subtract_last ||
           operation == Operation::divide_first_mean || operation == Operation::divide_last_mean ||
           operation == Operation::percent_diff_baseline;
}

struct Reference {
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = -std::numeric_limits<double>::infinity();
    double mean = 0;
    double sum_squared = 0;
    std::size_t n = 0;

    void add(double value) {
        minimum = std::min(minimum, value);
        maximum = std::max(maximum, value);
        ++n;
        const auto delta = value - mean;
        mean += delta / n;
        sum_squared += delta * (value - mean);
    }
};

Reference calculate_reference(const Table& source, const std::vector<std::size_t>& columns, const TableTransform& transform) {
    Reference reference;
    if (transform.operation != Operation::normalize_range && transform.operation != Operation::z_score &&
        !uses_baseline(transform.operation)) return reference;
    std::size_t start = 0, end = source.rows.size();
    if (uses_baseline(transform.operation)) {
        const auto window = std::min(end, static_cast<std::size_t>(transform.parameter));
        if (transform.operation == Operation::percent_first ||
            transform.operation == Operation::subtract_first ||
            transform.operation == Operation::divide_first_mean ||
            transform.operation == Operation::percent_diff_baseline) end = window;
        else start = end - window;
    }
    for (std::size_t r = start; r < end; ++r) for (auto column : columns) {
        const auto& cell = source.rows[r][column];
        if (!cell.excluded) {
            if (const auto value = number(cell.text)) reference.add(*value);
        }
    }
    return reference;
}

double change_value(double value, const TableTransform& specification, const Reference& reference) {
    const auto parameter = specification.parameter;
    switch (specification.operation) {
    case Operation::offset: return value + parameter;
    case Operation::scale: return value * parameter;
    case Operation::divide: return value / parameter;
    case Operation::power: return std::pow(value, parameter);
    case Operation::log10: return value > 0 ? std::log10(value) : nan;
    case Operation::natural_log: return value > 0 ? std::log(value) : nan;
    case Operation::exp10: return std::pow(10., value);
    case Operation::square_root: return value >= 0 ? std::sqrt(value) : nan;
    case Operation::reciprocal: return value != 0 ? 1 / value : nan;
    case Operation::normalize_range:
        return reference.n && reference.maximum > reference.minimum ?
               (value - reference.minimum) / (reference.maximum - reference.minimum) * 100 : nan;
    case Operation::percent_constant: return value / parameter * 100;
    case Operation::percent_first:
    case Operation::percent_last: return reference.n && reference.mean != 0 ? value / reference.mean * 100 : nan;
    case Operation::subtract_first:
    case Operation::subtract_last: return reference.n ? value - reference.mean : nan;
    case Operation::z_score:
        return reference.n > 1 && reference.sum_squared > 0 ?
               (value - reference.mean) / std::sqrt(reference.sum_squared / (reference.n - 1)) : nan;
    case Operation::gaussian_noise:
        return value;
    case Operation::logit:
        return value > 0. && value < 1. ? std::log(value / (1. - value)) : nan;
    case Operation::absolute_value:
        return std::abs(value);
    case Operation::arcsine_sqrt:
        return value >= 0. && value <= 1. ? std::asin(std::min(1., std::sqrt(value))) : nan;
    case Operation::divide_first_mean:
    case Operation::divide_last_mean:
        return reference.n && reference.mean != 0. ? value / reference.mean : nan;
    case Operation::percent_diff_baseline:
        return reference.n && reference.mean != 0. ? 100. * (value - reference.mean) / reference.mean : nan;
    case Operation::rank_values:
    case Operation::cumulative_sum:
        return value;
    }
    return nan;
}

}

std::wstring transform_label(TransformOperation operation) { return labels.at(static_cast<std::size_t>(operation)); }

std::wstring transform_parameter_label(TransformOperation operation) {
    if (uses_baseline(operation)) return L"Número de linhas";
    if (operation == Operation::offset || operation == Operation::scale || operation == Operation::divide ||
        operation == Operation::percent_constant) return L"Constante";
    if (operation == Operation::power) return L"Expoente";
    if (operation == Operation::gaussian_noise) return L"Desvio padrão";
    return {};
}

void validate_transform(const TableTransform& transform) {
    if (!transform.source || !std::isfinite(transform.parameter) ||
        static_cast<std::size_t>(transform.operation) >= labels.size() ||
        static_cast<unsigned>(transform.target) > static_cast<unsigned>(TransformTarget::both)) {
        throw std::runtime_error("Transformação inválida.");
    }
    if ((transform.operation == Operation::divide || transform.operation == Operation::percent_constant) &&
        transform.parameter == 0) throw std::runtime_error("Informe uma referência diferente de zero.");
    if (uses_baseline(transform.operation) &&
        (transform.parameter < 1 || transform.parameter > 2'000'000 || std::floor(transform.parameter) != transform.parameter)) {
        throw std::runtime_error("Informe um número inteiro positivo de linhas de referência.");
    }
    if (transform.operation == Operation::gaussian_noise &&
        (transform.target != TransformTarget::values || transform.parameter < 0)) {
        throw std::runtime_error("A simulação de Y exige um desvio padrão não negativo.");
    }
}

void calculate_transform(Table& destination, const Table& source) {
    const auto& transform = destination.transform.value();
    validate_transform(transform);
    destination.columns = source.columns;
    destination.kind = source.kind;
    destination.rows = source.rows;
    std::vector<NumericGroup> groups;
    if (transform.target != TransformTarget::x) groups = series_groups(source, source.value_columns());
    if (transform.target != TransformTarget::values) {
        for (std::size_t i = 0; i < source.columns.size(); ++i) {
            if (source.columns[i].role == Role::x) groups.emplace_back(source.columns[i].name, std::vector{i});
        }
    }
    std::size_t invalid = 0, omitted = 0;
    std::unordered_set<std::wstring> auxiliary_groups;
    const bool simulation = transform.operation == Operation::gaussian_noise;
    std::mt19937_64 random(transform.seed);
    const auto uniform = [&] { return ((random() >> 11) + .5) * 0x1p-53; };
    const auto gaussian = [&] {
        const auto radius = std::sqrt(-2 * std::log(uniform()));
        return radius * std::cos(2 * std::numbers::pi * uniform());
    };
    for (const auto& [name, columns] : groups) {
        if (transform.operation == Operation::rank_values) {
            struct RankedEntry { double value; std::size_t row, col; };
            std::vector<RankedEntry> entries;
            for (auto column : columns) {
                if (!source.columns[column].group.empty()) auxiliary_groups.insert(source.columns[column].group);
                for (std::size_t r = 0; r < destination.rows.size(); ++r) {
                    auto& cell = destination.rows[r][column];
                    if (cell.text.empty()) continue;
                    if (cell.excluded) { cell.text.clear(); continue; }
                    if (const auto value = number(cell.text)) entries.push_back({*value, r, column});
                    else {
                        cell.text.clear();
                        ++invalid;
                    }
                }
            }
            std::sort(entries.begin(), entries.end(), [](const auto& a, const auto& b) { return a.value < b.value; });
            for (std::size_t i = 0; i < entries.size();) {
                std::size_t j = i + 1;
                while (j < entries.size() && entries[j].value == entries[i].value) ++j;
                const double rank = 0.5 * static_cast<double>((i + 1) + j);
                const auto formatted = number_text(rank, 17);
                for (std::size_t k = i; k < j; ++k) {
                    destination.rows[entries[k].row][entries[k].col].text = formatted;
                }
                i = j;
            }
            continue;
        }
        if (transform.operation == Operation::cumulative_sum) {
            for (auto column : columns) {
                if (!source.columns[column].group.empty()) auxiliary_groups.insert(source.columns[column].group);
                double running = 0.;
                for (auto& row : destination.rows) {
                    auto& cell = row[column];
                    if (cell.text.empty()) continue;
                    if (cell.excluded) { cell.text.clear(); continue; }
                    const auto value = number(cell.text);
                    if (!value) {
                        cell.text.clear();
                        ++invalid;
                        continue;
                    }
                    running += *value;
                    if (std::isfinite(running)) cell.text = number_text(running, 17);
                    else {
                        cell.text.clear();
                        ++invalid;
                    }
                }
            }
            continue;
        }
        const auto reference = calculate_reference(source, columns, transform);
        for (auto column : columns) {
            const auto& metadata = source.columns[column];
            if (!metadata.group.empty()) auxiliary_groups.insert(metadata.group);
            for (auto& row : destination.rows) {
                auto& cell = row[column];
                if (cell.text.empty()) continue;
                const auto value = number(cell.text);
                const auto changed = value ? simulation ? *value + transform.parameter * gaussian() :
                                             change_value(*value, transform, reference) : nan;
                if (std::isfinite(changed)) cell.text = number_text(changed, 17);
                else {
                    cell.text.clear();
                    if (!cell.excluded) ++invalid;
                }
            }
        }
    }
    for (std::size_t i = 0; i < destination.columns.size(); ++i) {
        const auto& column = destination.columns[i];
        if (column.role != Role::auxiliary || !auxiliary_groups.contains(column.group)) continue;
        for (auto& row : destination.rows) {
            auto& cell = row[i];
            if (cell.text.empty()) continue;
            const auto field = std::wstring_view(column.name).substr(std::min(column.group.size(), column.name.size()));
            if (field == L" · n") continue;
            const auto value = number(cell.text);
            if (value && (field == L" · DP" || field == L" · EPM") &&
                (transform.operation == Operation::offset || transform.operation == Operation::scale || transform.operation == Operation::divide)) {
                const auto scale = transform.operation == Operation::scale ? transform.parameter :
                                   transform.operation == Operation::divide ? 1 / transform.parameter : 1.;
                const auto adjusted = std::abs(scale) * *value;
                if (std::isfinite(adjusted)) {
                    cell.text = number_text(adjusted, 17);
                    continue;
                }
            }
            cell.text.clear();
            ++omitted;
        }
    }
    destination.transform_status = transform_label(transform.operation) + L" · Origem: " + source.name;
    if (simulation) destination.transform_status += L" · Semente " + std::to_wstring(transform.seed);
    if (groups.empty()) destination.transform_status += L" · Sem colunas no destino da operação.";
    if (invalid) destination.transform_status += L" · " + std::to_wstring(invalid) +
                                                 (invalid == 1 ? L" valor sem resultado." : L" valores sem resultado.");
    if (omitted) destination.transform_status += L" · " + std::to_wstring(omitted) +
                                                 (omitted == 1 ? L" dado auxiliar sem conversão." : L" dados auxiliares sem conversão.");
}

Table transpose_table(const Table& source, std::wstring name) {
    if (name.empty()) throw std::runtime_error("Informe um nome para a tabela transposta.");
    if (source.columns.empty()) throw std::runtime_error("A tabela de origem não possui colunas.");
    if (source.rows.size() >= max_columns) {
        throw std::runtime_error("A tabela tem linhas demais para transpor em colunas.");
    }
    Table out;
    out.name = std::move(name);
    out.kind = TableKind::column;
    out.notes = L"Transposta de " + source.name;
    const auto label_col = source.role_column(Role::label);
    out.columns.push_back({label_col ? source.columns[*label_col].name : L"Série", Role::label});
    for (std::size_t r = 0; r < source.rows.size(); ++r) {
        auto col_name = source.row_label(r);
        if (col_name.empty()) col_name = L"Coluna " + std::to_wstring(r + 1);
        out.columns.push_back({std::move(col_name), Role::value});
    }
    std::vector<std::size_t> src_cols;
    for (std::size_t c = 0; c < source.columns.size(); ++c) {
        if (source.columns[c].role != Role::label) src_cols.push_back(c);
    }
    if (src_cols.empty()) {
        for (std::size_t c = 0; c < source.columns.size(); ++c) src_cols.push_back(c);
    }
    out.rows.reserve(src_cols.size());
    for (auto c : src_cols) {
        std::vector<Cell> row(out.columns.size());
        row[0].text = source.columns[c].name;
        for (std::size_t r = 0; r < source.rows.size(); ++r) {
            row[r + 1] = source.at(r, c);
        }
        out.rows.push_back(std::move(row));
    }
    return out;
}

void sort_table_rows(Table& table, std::size_t col_index, bool ascending) {
    if (table.transform) throw std::runtime_error("Edite os dados na tabela de origem.");
    if (col_index >= table.columns.size()) throw std::runtime_error("Coluna fora dos limites.");
    struct SortKey {
        int category = 2; // 0 = finite number, 1 = non-empty text, 2 = empty/excluded
        double numeric = 0.;
        std::wstring text;
    };
    const auto make_key = [&](const std::vector<Cell>& row) -> SortKey {
        const auto& cell = col_index < row.size() ? row[col_index] : Cell{};
        const auto cleaned = trim(cell.text);
        if (cell.excluded || cleaned.empty()) return {};
        if (const auto val = number(cleaned)) return {0, *val, {}};
        return {1, 0., cleaned};
    };
    std::stable_sort(table.rows.begin(), table.rows.end(), [&](const auto& a, const auto& b) {
        const auto ka = make_key(a);
        const auto kb = make_key(b);
        if (ka.category != kb.category) return ka.category < kb.category;
        if (ka.category == 0) return ascending ? (ka.numeric < kb.numeric) : (kb.numeric < ka.numeric);
        if (ka.category == 1) return ascending ? (ka.text < kb.text) : (kb.text < ka.text);
        return false;
    });
}

void reverse_table_rows(Table& table) {
    if (table.transform) throw std::runtime_error("Edite os dados na tabela de origem.");
    std::reverse(table.rows.begin(), table.rows.end());
}

Table prune_table_rows(const Table& source, std::size_t step, bool average_blocks, std::wstring name) {
    if (name.empty()) throw std::runtime_error("Informe um nome para a tabela reduzida.");
    if (step < 2) throw std::runtime_error("O passo de redução deve ser pelo menos 2.");
    if (source.columns.empty()) throw std::runtime_error("A tabela de origem não possui colunas.");
    Table out;
    out.name = std::move(name);
    out.kind = source.kind;
    out.columns = source.columns;
    out.notes = L"Redução (passo " + std::to_wstring(step) +
                (average_blocks ? L", média por blocos)" : L", amostragem)") + L" de " + source.name;
    if (!average_blocks) {
        for (std::size_t r = 0; r < source.rows.size(); r += step) {
            out.rows.push_back(source.rows[r]);
        }
        return out;
    }
    for (std::size_t start = 0; start < source.rows.size(); start += step) {
        const auto end = std::min(source.rows.size(), start + step);
        std::vector<Cell> row(source.columns.size());
        for (std::size_t c = 0; c < source.columns.size(); ++c) {
            if (source.columns[c].role == Role::label) {
                for (std::size_t r = start; r < end; ++r) {
                    const auto& cell = source.at(r, c);
                    if (!cell.text.empty()) { row[c].text = cell.text; break; }
                }
                continue;
            }
            double mean = 0.;
            std::size_t count = 0;
            for (std::size_t r = start; r < end; ++r) {
                const auto& cell = source.at(r, c);
                if (cell.excluded) continue;
                if (const auto val = number(cell.text)) {
                    mean += (*val - mean) / ++count;
                }
            }
            if (count > 0 && std::isfinite(mean)) row[c].text = number_text(mean, 17);
        }
        out.rows.push_back(std::move(row));
    }
    return out;
}

Table remove_baseline_table(const Table& source, std::size_t baseline_col, int mode, std::wstring name) {
    if (name.empty()) throw std::runtime_error("Informe um nome para a tabela resultante.");
    if (baseline_col >= source.columns.size()) throw std::runtime_error("Coluna de referência fora dos limites.");
    if (mode < 0 || mode > 2) throw std::runtime_error("Modo de remoção de linha de base inválido.");
    double mean = 0.;
    std::size_t count = 0;
    for (std::size_t r = 0; r < source.rows.size(); ++r) {
        const auto& cell = source.at(r, baseline_col);
        if (cell.excluded) continue;
        if (const auto val = number(cell.text)) mean += (*val - mean) / ++count;
    }
    if (!count) throw std::runtime_error("A coluna de referência não contém valores numéricos válidos.");
    Table out;
    out.name = std::move(name);
    out.kind = source.kind;
    out.columns = source.columns;
    out.rows = source.rows;
    out.notes = L"Linha de base removida usando " + source.columns[baseline_col].name + L".";
    for (std::size_t r = 0; r < out.rows.size(); ++r) {
        const auto& base_cell = source.at(r, baseline_col);
        const auto row_base = base_cell.excluded ? std::nullopt : number(base_cell.text);
        const double baseline = row_base.value_or(mean);
        for (std::size_t c = 0; c < out.columns.size(); ++c) {
            if (out.columns[c].role != Role::value) continue;
            auto& cell = out.rows[r][c];
            if (cell.text.empty()) continue;
            const auto value = number(cell.text);
            double updated = nan;
            if (value) {
                if (mode == 0) updated = *value - baseline;
                else if (mode == 1) updated = baseline != 0. ? *value / baseline : nan;
                else updated = baseline != 0. ? 100. * (*value - baseline) / baseline : nan;
            }
            if (std::isfinite(updated)) cell.text = number_text(updated, 17);
            else cell.text.clear();
        }
    }
    return out;
}

Table create_series_table(std::wstring name, double start, double end, std::size_t count, bool logarithmic) {
    if (name.empty()) throw std::runtime_error("Informe um nome para a tabela.");
    if (count < 2 || count > max_rows) throw std::runtime_error("Informe entre 2 e 2.000.000 pontos.");
    if (!std::isfinite(start) || !std::isfinite(end) || !(start < end)) {
        throw std::runtime_error("Informe limites finitos com início menor que fim.");
    }
    if (logarithmic && !(start > 0. && end > 0.)) {
        throw std::runtime_error("A série logarítmica exige início e fim positivos.");
    }
    Table out;
    out.name = std::move(name);
    out.kind = TableKind::xy;
    out.columns = {{L"X", Role::x}, {L"Y", Role::value}};
    out.rows.resize(count, std::vector<Cell>(2));
    const double log_start = logarithmic ? std::log10(start) : 0.;
    const double log_end = logarithmic ? std::log10(end) : 0.;
    for (std::size_t i = 0; i < count; ++i) {
        double x = 0.;
        if (i == 0) x = start;
        else if (i + 1 == count) x = end;
        else {
            const double t = static_cast<double>(i) / static_cast<double>(count - 1);
            x = logarithmic ? std::pow(10., std::lerp(log_start, log_end, t)) : std::lerp(start, end, t);
        }
        out.rows[i][0].text = number_text(x, 17);
    }
    return out;
}

}
