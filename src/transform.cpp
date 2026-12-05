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
constexpr std::array labels{
    L"Somar constante", L"Multiplicar por constante", L"Dividir por constante", L"Elevar a uma potência",
    L"Logaritmo de base 10", L"Logaritmo natural", L"10 elevado ao valor", L"Raiz quadrada", L"Recíproco (1/x)",
    L"Normalizar entre 0 e 100%", L"Percentual da referência constante",
    L"Percentual da média das primeiras linhas", L"Percentual da média das últimas linhas",
    L"Subtrair a média das primeiras linhas", L"Subtrair a média das últimas linhas", L"Escore z por série",
    L"Simular com ruído gaussiano"
};

bool uses_baseline(Operation operation) {
    return operation == Operation::percent_first || operation == Operation::percent_last ||
           operation == Operation::subtract_first || operation == Operation::subtract_last;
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
        if (transform.operation == Operation::percent_first || transform.operation == Operation::subtract_first) end = window;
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

}
