#include "frequency.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>

namespace graphium {
namespace {

constexpr std::size_t max_frequency_cells = 2'000'000;

struct MeasuredSeries {
    FrequencySeries output;
    std::vector<double> observations;
};

std::vector<MeasuredSeries> collect(const Table& table, const std::vector<std::size_t>& columns, const FrequencyOptions& options) {
    std::vector<MeasuredSeries> series;
    for (const auto& [name, group] : series_groups(table, columns)) {
        auto& data = series.emplace_back(MeasuredSeries{FrequencySeries{name}, {}});
        const auto include = [&](double value) {
            if (options.maximum && value > *options.maximum) ++data.output.omitted;
            else data.observations.push_back(value);
        };
        for (std::size_t r = 0; r < table.rows.size(); ++r) {
            double mean = 0.;
            std::size_t count = 0;
            for (auto col : group) {
                const auto& cell = table.at(r, col);
                if (cell.excluded) continue;
                if (const auto value = number(cell.text)) {
                    if (options.replicate_means) mean = std::lerp(mean, *value, 1. / ++count);
                    else include(*value);
                }
            }
            if (count) include(mean);
        }
    }
    return series;
}

double automatic_width(const std::vector<MeasuredSeries>& series, double minimum, double maximum) {
    double width = 0.;
    std::size_t datasets = 0;
    bool integers = true;
    for (const auto& data : series) {
        if (data.observations.empty()) continue;
        const auto [a, b] = std::minmax_element(data.observations.begin(), data.observations.end());
        const auto intervals = 1. + std::log2(data.observations.size());
        width = std::lerp(width, *b / intervals - *a / intervals, 1. / ++datasets);
        integers = integers && std::all_of(data.observations.begin(), data.observations.end(),
                                           [](double value) { return std::trunc(value) == value; });
    }
    if (!std::isfinite(width) || width == 0.) {
        const auto amplitude = std::max(std::abs(minimum), std::abs(maximum));
        const auto half_span = maximum / 2. - minimum / 2.;
        width = minimum != maximum ? (std::isfinite(half_span) ? half_span : maximum / 4. - minimum / 4.) :
                                     std::max(1., amplitude * std::numeric_limits<double>::epsilon());
        if (width == 0.) width = maximum - minimum;
        if (!std::isfinite(width) || !(width > 0.)) width = 1.;
    }
    const auto decade = std::pow(10., std::floor(std::log10(width)));
    if (std::isfinite(decade) && decade > 0.) {
        const auto mantissa = width / decade;
        width = (mantissa >= 5. ? 5. : mantissa >= 2. ? 2. : 1.) * decade;
    }
    return integers ? std::max(1., std::floor(width)) : width;
}

void ensure_capacity(std::size_t groups, long double rows) {
    if (!(rows <= max_frequency_cells / groups)) {
        throw std::runtime_error("A distribuição tem células demais. Use classes mais largas ou selecione menos séries.");
    }
}

double frequency_value(std::size_t count, std::size_t n, FrequencyScale scale) {
    if (scale == FrequencyScale::count) return static_cast<double>(count);
    if (!n) return std::numeric_limits<double>::quiet_NaN();
    return (scale == FrequencyScale::percent ? 100. : 1.) * count / n;
}

void exact_distribution(FrequencyDistribution& result, std::vector<MeasuredSeries>& series) {
    for (auto& data : series) {
        auto& values = data.observations;
        std::sort(values.begin(), values.end());
        std::unique_copy(values.begin(), values.end(), std::back_inserter(result.positions));
    }
    auto& positions = result.positions;
    std::sort(positions.begin(), positions.end());
    positions.erase(std::unique(positions.begin(), positions.end()), positions.end());
    ensure_capacity(series.size(), positions.size());
    for (auto& data : series) {
        auto& output = data.output;
        const auto& values = data.observations;
        output.included = values.size();
        auto next = values.begin();
        for (auto position : positions) {
            while (next != values.end() && *next <= position) ++next;
            output.values.push_back(frequency_value(next - values.begin(), output.included, result.scale));
        }
    }
}

void binned_distribution(FrequencyDistribution& result, std::vector<MeasuredSeries>& series, double minimum,
                         double maximum, const FrequencyOptions& options) {
    const bool automatic = options.binning == FrequencyBinning::automatic;
    result.width = automatic ? automatic_width(series, minimum, maximum) : options.width;
    if (!std::isfinite(result.width) || !(result.width > 0.)) {
        throw std::runtime_error("Largura de classe inválida para a distribuição de frequências.");
    }
    const auto width = static_cast<long double>(result.width);
    auto first = static_cast<long double>(options.first_center);
    if (automatic) {
        first = std::floor(static_cast<long double>(minimum) / width + .5L) * width;
        if (!std::isfinite(first) || std::abs(first) > std::numeric_limits<double>::max()) first = minimum;
    }
    const auto bin = [&](double value) {
        return std::floor((static_cast<long double>(value) - first) / width + .5L);
    };
    const auto last = bin(options.last_center.value_or(maximum));
    if (!std::isfinite(last) || last < 0.) throw std::runtime_error("Nenhum valor está dentro das classes solicitadas.");
    ensure_capacity(series.size(), last + 1.);
    const auto count = static_cast<std::size_t>(last) + 1;
    for (std::size_t b = 0; b < count; ++b) {
        const auto center = static_cast<double>(first + b * width);
        if (!std::isfinite(center) || (b && center <= result.positions.back())) {
            throw std::runtime_error("As classes excedem a precisão dos valores. Ajuste a largura ou o centro inicial.");
        }
        result.positions.push_back(center);
    }
    for (auto& data : series) {
        auto& output = data.output;
        std::vector<std::size_t> counts(count);
        for (auto value : data.observations) {
            const auto position = bin(value);
            if (!std::isfinite(position) || position < 0. || position >= count) ++output.omitted;
            else {
                ++counts[static_cast<std::size_t>(position)];
                ++output.included;
            }
        }
        std::size_t total = 0;
        for (auto n : counts) {
            total += n;
            output.values.push_back(frequency_value(result.cumulative ? total : n, output.included, result.scale));
        }
    }
}

}

void validate_frequency_options(const FrequencyOptions& options) {
    if (options.binning > FrequencyBinning::exact || options.scale > FrequencyScale::percent ||
        !std::isfinite(options.width) || !std::isfinite(options.first_center) ||
        (options.maximum && !std::isfinite(*options.maximum)) ||
        (options.last_center && (!std::isfinite(*options.last_center) || options.binning != FrequencyBinning::fixed)) ||
        (options.binning == FrequencyBinning::fixed &&
            (!(options.width > 0.) ||
             (options.last_center && *options.last_center < options.first_center))) ||
        (options.binning == FrequencyBinning::exact && !options.cumulative)) {
        throw std::runtime_error("Configuração de frequência inválida. Confira os centros, a largura das classes e a escala.");
    }
}

FrequencyDistribution frequency_distribution(const Table& table, const std::vector<std::size_t>& columns,
                                               const FrequencyOptions& options) {
    validate_frequency_options(options);
    auto selected = columns;
    std::sort(selected.begin(), selected.end());
    if (selected.empty() || std::adjacent_find(selected.begin(), selected.end()) != selected.end() ||
        std::any_of(selected.begin(), selected.end(), [&](auto index) {
            return index >= table.columns.size() || table.columns[index].role != Role::value;
        })) {
        throw std::runtime_error("Selecione colunas de valores distintas.");
    }
    auto samples = collect(table, columns, options);
    double minimum = std::numeric_limits<double>::infinity(), maximum = -minimum;
    for (const auto& data : samples) if (!data.observations.empty()) {
        const auto [low, high] = std::minmax_element(data.observations.begin(), data.observations.end());
        minimum = std::min(minimum, *low);
        maximum = std::max(maximum, *high);
    }
    if (maximum < minimum) throw std::runtime_error("Nenhuma observação numérica atende ao intervalo escolhido.");
    FrequencyDistribution result{{}, {}, 0., options.cumulative, options.scale};
    if (options.binning == FrequencyBinning::exact) exact_distribution(result, samples);
    else binned_distribution(result, samples, minimum, maximum, options);
    for (auto& data : samples) result.series.push_back(std::move(data.output));
    if (std::none_of(result.series.begin(), result.series.end(), [](const auto& data) { return data.included > 0; })) {
        throw std::runtime_error("Nenhuma observação numérica atende ao intervalo escolhido.");
    }
    return result;
}

std::wstring frequency_axis(const FrequencyDistribution& result) {
    auto label = result.cumulative ? std::wstring(L"Frequência acumulada") : std::wstring(L"Frequência");
    if (result.scale == FrequencyScale::fraction) label += L" (fração)";
    if (result.scale == FrequencyScale::percent) label += L" (%)";
    return label;
}

}
