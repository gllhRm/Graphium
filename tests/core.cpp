#include "plot.hpp"
#include "script.hpp"
#include "equation.hpp"
#include "frequency.hpp"
#include "analysis_extra.hpp"
#include "tutorial.hpp"
#include "presets.hpp"
#include "animation.hpp"
#include <gdiplus.h>

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <numbers>
#include <set>
#include <stdexcept>
#include <tuple>
#include <unordered_set>

using namespace graphium;

namespace {

void check(bool condition, const char* reason) {
    if (!condition) throw std::runtime_error(reason);
}

struct WorkingFiles {
    std::filesystem::path path;
    WorkingFiles() {
        wchar_t folder[MAX_PATH]{}, temporary[MAX_PATH]{};
        check(GetTempPathW(MAX_PATH, folder) != 0 && GetTempFileNameW(folder, L"grt", 0, temporary) != 0,
              "temporary directory creation failed");
        DeleteFileW(temporary);
        path = temporary;
        std::filesystem::create_directory(path);
    }
    ~WorkingFiles() {
        std::error_code ignored;
        std::filesystem::remove_all(path, ignored);
    }
};

void require_close(const std::wstring& result, double expected, double tolerance) {
    const auto value = number(result);
    if (!value || std::abs(*value - expected) >= tolerance) {
        throw std::runtime_error("Expected " + utf8(number_text(expected, 14)) + " within " +
                                 utf8(number_text(tolerance)) + ", got " + utf8(result));
    }
}

AnalysisResult calculate(const Table& table, Method method, std::vector<std::size_t> cols) {
    return analyze(table, {0, table.id, L"Test", static_cast<unsigned>(method), std::move(cols)});
}

void test_numerics() {
    auto table = new_table(L"Amostra", TableKind::column);
    table.rows = {{{L"1"}, {L"7"}}, {{L"3"}, {L"4"}}, {{L"5"}, {L"8"}},
                  {{L"8"}, {L"10"}}, {{L"13"}, {L"12"}}, {{L"21"}, {L"15"}}};
    const auto welch = calculate(table, Method::welch, {0, 1});
    require_close(welch.rows.at(0).at(4), -0.24368508941428987, 1e-6);
    require_close(welch.rows.at(0).at(6), 0.8139696800351477, 1e-6);
    const auto anova = calculate(table, Method::anova, {0, 1});
    require_close(anova.rows.at(0).at(4), 0.05938242280285035, 1e-6);

    auto counts = new_table(L"Contagem", TableKind::contingency);
    counts.rows = {{{L"Grupo A"}, {L"1"}, {L"9"}}, {{L"Grupo B"}, {L"11"}, {L"3"}}};
    require_close(calculate(counts, Method::fisher, {1, 2}).rows.at(0).at(1), 0.00275945618522, 1e-8);
    require_close(calculate(counts, Method::contingency, {1, 2}).rows.at(0).at(0), 10.9714285714, 1e-6);
    require_close(calculate(counts, Method::contingency, {1, 2}).rows.at(0).at(2), 0.00092527403712, 1e-8);

    auto survival = new_table(L"Sobrevivência", TableKind::survival);
    survival.rows = {{{L"1"}, {L"1"}, {}}, {{L"1"}, {L"0"}, {}},
                     {{L"2"}, {L"1"}, {}}, {{L"3"}, {L"0"}, {}}};
    const auto result = calculate(survival, Method::kaplan_meier, {1});
    require_close(result.rows.at(0).at(2), .75, 1e-7);
    require_close(result.rows.at(1).at(2), .375, 1e-7);

    auto calibration = new_table(L"Regressão", TableKind::xy);
    calibration.rows = {{{L"0"}, {L"2"}, {}}, {{L"1"}, {L"5"}, {}},
                        {{L"2"}, {L"8"}, {}}, {{L"3"}, {L"11"}, {}}};
    const auto fit = calculate(calibration, Method::linear, {1});
    require_close(fit.rows.at(0).at(2), 2., 1e-7);
    require_close(fit.rows.at(1).at(2), 3., 1e-7);
    check(fit.curves.size() == 1, "fitted curve missing");

    auto kinetic = new_table(L"Cinética", TableKind::xy);
    for (int i = 0; i < 11; ++i) {
        const double dose = i == 0 ? 0. : std::pow(10., (i - 6.) / 2);
        const auto response = 2 + 95 * dose / (2.5 + dose);
        kinetic.rows.push_back({{number_text(dose, 15)}, {number_text(response, 15)}, {}});
    }
    const auto dose_response = calculate(kinetic, Method::dose_response, {1});
    require_close(dose_response.rows.at(4).at(2), 2.5, 1e-5);
    check(dose_response.curves.front().points.front().x == 0, "zero-dose point omitted");
    const auto enzyme = calculate(kinetic, Method::michaelis_menten, {1});
    check(enzyme.rows.size() == 2 && enzyme.curves.size() == 1, "enzyme model is missing");
}

void test_linear_models() {
    auto grouped = new_table(L"Fatorial", TableKind::grouped);
    grouped.rows = {{{L"1"}, {L"1"}, {L"3"}, {L"5"}, {L"7"}},
                    {{L"2"}, {L"3"}, {L"5"}, {L"11"}, {L"13"}}};
    const auto balanced = calculate(grouped, Method::two_way, {1, 2, 3, 4});
    const std::array expected{32., 72., 8., 8.};
    for (std::size_t i = 0; i < expected.size(); ++i) require_close(balanced.rows[i][1], expected[i], 1e-7);
    const auto rowwise = calculate(grouped, Method::rowwise_welch, {1, 2, 3, 4});
    require_close(rowwise.rows[0][6], 0.10557280900008414, 1e-8);
    require_close(rowwise.rows[1][7], 0.05971499970933621, 1e-8);
    grouped.rows[1][4].excluded = true;
    const auto incomplete_replicates = calculate(grouped, Method::two_way, {1, 2, 3, 4});
    require_close(incomplete_replicates.rows[0][1], 19.6, 1e-7);
    require_close(incomplete_replicates.rows[1][1], 48.4, 1e-7);
    require_close(incomplete_replicates.rows[2][1], 3.6, 1e-7);
    require_close(incomplete_replicates.rows[3][1], 6., 1e-7);

    auto repeated = new_table(L"Pareamento", TableKind::column);
    repeated.rows = {{{L"10"}, {L"12"}}, {{L"15"}, {L"19"}}, {{L"18"}, {L"19"}},
                     {{L"25"}, {L"28"}}, {{L"27"}, {L"30"}}, {{L"42"}, {L""}}};
    const auto paired = calculate(repeated, Method::paired, {0, 1});
    const auto same_subject = calculate(repeated, Method::repeated_anova, {0, 1});
    const auto t = number(paired.rows[0][4]).value();
    require_close(same_subject.rows[0][4], t * t, 1e-5);
    require_close(same_subject.rows[0][5], number(paired.rows[0][6]).value(), 1e-8);

    auto multivariable = new_table(L"Regressão múltipla", TableKind::variables);
    multivariable.rows = {{{L"7"}, {L"0"}, {L"2"}}, {{L"4"}, {L"1"}, {L"1"}}, {{L"10"}, {L"2"}, {L"3"}},
                          {{L"10"}, {L"3"}, {L"2"}}, {{L"9"}, {L"3"}, {L"4"}}, {{L"15"}, {L"5"}, {L"3"}},
                          {{L"6"}, {L"2"}, {L"1"}}, {{L"11"}, {L"4"}, {L"2"}}, {{L"90"}, {L"25", true}, {L"40"}}};
    const auto fit = calculate(multivariable, Method::multiple_linear, {0, 1, 2});
    require_close(fit.rows[0][1], 3., 1e-7);
    require_close(fit.rows[1][1], 1.5, 1e-7);
    require_close(fit.rows[2][1], 1., 1e-7);
    require_close(fit.rows[0][2], 1.71808562, 1e-7);
    require_close(fit.rows[1][2], 0.48147501, 1e-7);
    require_close(fit.rows[2][2], 0.74589787, 1e-7);
    require_close(fit.rows[1][4], 0.02638831, 1e-7);
}

void test_mixed_models() {
    const std::array<std::array<const wchar_t*, 3>, 5> control{{
        {L"10", L"12", L"13"}, {L"13", L"", L"16"}, {L"18", L"20", L"25"},
        {L"", L"23", L""}, {L"22", L"25", L"26"}}};
    const std::array<std::array<const wchar_t*, 3>, 5> treatment{{
        {L"14", L"14", L"17"}, {L"10", L"16", L"19"}, {L"20", L"22", L""},
        {L"22", L"", L"29"}, {L"25", L"27", L"28"}}};
    auto single = new_table(L"REML", TableKind::column);
    single.add_column({L"C"});
    for (const auto& row : control) single.rows.push_back({{row[0]}, {row[1]}, {row[2]}});
    single.rows[1][1] = {L"999", true};
    single.rows.push_back({{L""}, {L""}, {L""}});
    const auto one = calculate(single, Method::mixed_one_way, single.value_columns());
    require_close(one.rows[0][3], 11.74594539, 1e-5);
    require_close(one.rows[0][5], 5., 1e-8);
    require_close(one.rows[0][6], .0129009542, 1e-8);
    require_close(one.rows[1][1], 29.883241, 1e-5);
    require_close(one.rows[2][1], 1.53867162, 1e-6);
    require_close(one.rows[3][1], 16.71475236, 1e-6);
    require_close(one.rows[4][2], 2.53097937, 1e-6);
    require_close(one.rows.back()[1], 13.1336382, 1e-6);
    require_close(one.rows.back()[6], .000290041, 1e-9);
    check(one.note.find(L"12 valores de 5 sujeitos") != std::wstring::npos, "partial subjects were dropped");

    single.rows.erase(single.rows.begin() + 5);
    single.rows.erase(single.rows.begin() + 3);
    single.rows[1][1] = {L"15"};
    const auto complete = calculate(single, Method::repeated_anova, single.value_columns());
    const auto balanced = calculate(single, Method::mixed_one_way, single.value_columns());
    require_close(balanced.rows[0][3], number(complete.rows[0][4]).value(), 1e-5);
    require_close(balanced.rows[0][6], number(complete.rows[0][5]).value(), 1e-8);

    auto zero = new_table(L"Limite", TableKind::column);
    zero.rows = {{{L"0"}, {L"12"}}, {{L"1"}, {L"11"}}, {{L"2"}, {L"10"}}};
    const auto boundary = calculate(zero, Method::mixed_one_way, zero.value_columns());
    require_close(boundary.rows[1][1], 0., 1e-8);
    require_close(boundary.rows[2][1], 1., 1e-8);
    require_close(boundary.rows.back()[6], 1., 1e-8);

    auto stacked = new_table(L"Colunas", TableKind::grouped);
    auto spread = new_table(L"Linhas", TableKind::grouped);
    stacked.columns.resize(1);
    spread.columns.resize(1);
    for (const auto* name : {L"Controle", L"Tratamento"}) {
        for (std::size_t s = 0; s < control.size(); ++s) stacked.add_column({L"S", Role::value, name});
        spread.rows.push_back({{name}});
    }
    for (std::size_t c = 0; c < control[0].size(); ++c) {
        auto& row = stacked.rows.emplace_back();
        const auto condition = std::to_wstring(c + 1);
        row.push_back({condition});
        for (std::size_t s = 0; s < control.size(); ++s) {
            row.push_back({control[s][c]});
            spread.add_column({L"S", Role::value, condition});
            spread.rows[0].back() = {control[s][c]};
            spread.rows[1].back() = {treatment[s][c]};
        }
        for (const auto& subject : treatment) row.push_back({subject[c]});
    }
    const auto columns = calculate(stacked, Method::mixed_columns, stacked.value_columns());
    const auto rows = calculate(spread, Method::mixed_rows, spread.value_columns());
    check(columns.rows == rows.rows, "mixed effects differed with orientation");
    require_close(rows.rows[0][6], .5825155815, 1e-7);
    require_close(rows.rows[1][3], 21.4727208293, 1e-5);
    require_close(rows.rows[1][6], .000159187377, 1e-9);
    require_close(rows.rows[2][6], .7393859484, 1e-7);
    require_close(rows.rows[3][1], 30.1996468, 1e-5);
    require_close(rows.rows[4][1], 2.23389756, 1e-6);
    require_close(rows.rows[10][1], 23.6045817, 1e-6);
}

void test_crossed_repeated_measures() {
    const std::array<std::array<int, 18>, 3> observations{{
        {46, 38, 47, 41, 45, 51, 44, 44, 49, 44, 40, 52, 46, 49, 49, 40, 43, 55},
        {52, 46, 47, 43, 46, 49, 51, 49, 47, 47, 47, 50, 53, 55, 46, 47, 44, 57},
        {52, 40, 50, 48, 50, 56, 49, 46, 50, 54, 49, 55, 55, 54, 52, 56, 52, 65}}};
    auto table = new_table(L"Pareamento cruzado", TableKind::grouped);
    table.columns.resize(1);
    for (const auto* group : {L"A", L"B", L"C"}) {
        for (int i = 1; i <= 6; ++i) table.add_column({std::to_wstring(i), Role::value, group});
    }
    for (std::size_t i = 0; i < observations.size(); ++i) {
        auto& row = table.rows.emplace_back();
        row.push_back({L"T" + std::to_wstring(i + 1)});
        for (auto value : observations[i]) row.push_back({std::to_wstring(value)});
    }
    const auto cols = table.value_columns();
    const auto anova = calculate(table, Method::repeated_both, cols);
    const auto corrected = calculate(table, Method::repeated_both_gg, cols);
    const std::array f{8.6880382775, 3.84784689, 4.7454175153};
    const std::array p{.006503452411, .05763177935, .007418020506};
    const std::array corrected_p{.008269307528, .07753138244, .02313676103};
    const std::array epsilon{.92316029693, .75863944105, .63404992846};
    const std::array ranks{2., 2., 4.};
    for (std::size_t i = 0; i < f.size(); ++i) {
        require_close(anova.rows[i][4], f[i], 1e-6);
        require_close(anova.rows[i][5], p[i], 1e-9);
        require_close(corrected.rows[i][4], f[i], 1e-6);
        require_close(corrected.rows[i][5], corrected_p[i], 1e-9);
        require_close(corrected.rows[i][2], ranks[i], 1e-8);
        require_close(corrected.rows[i][6], epsilon[i] * ranks[i], 1e-7);
        require_close(corrected.rows[i][7], 5 * epsilon[i] * ranks[i], 1e-6);
        require_close(corrected.rows[i][8], epsilon[i], 1e-8);
    }
    double partitioned = 0.;
    for (const auto& row : corrected.rows) partitioned += number(row.back()).value();
    check(std::abs(partitioned - 100.) < 1e-4, "ANOVA contributions did not partition total variation");
    require_close(anova.rows[3][1], 433.259259259, 1e-5);
    require_close(anova.rows[4][1], 193.518518518, 1e-5);
    require_close(anova.rows[6][1], 36.370370370, 1e-5);
    const auto balanced = calculate(table, Method::mixed_both, cols);
    const auto balanced_corrected = calculate(table, Method::mixed_both_gg, cols);
    for (std::size_t i = 0; i < f.size(); ++i) {
        require_close(balanced.rows[i][3], f[i], 2e-6);
        require_close(balanced.rows[i][6], p[i], 1e-8);
        require_close(balanced_corrected.rows[i][6], corrected_p[i], 1e-8);
        require_close(balanced_corrected.rows[i][7], epsilon[i], 1e-8);
    }
    const std::array variance{5.52962963, 5.84444444, 5.84444444, 1.818518519};
    for (std::size_t i = 0; i < variance.size(); ++i) require_close(balanced.rows[3 + i][1], variance[i], 3e-6);

    table.rows[0][16].excluded = true;
    table.rows[1][8].text.clear();
    table.rows[2][11].text.clear();
    const auto complete = calculate(table, Method::repeated_both, cols);
    check(complete.note.find(L"3 sujeitos completos") != std::wstring::npos,
          "factorial ANOVA included partially observed subjects");
    const auto missing = calculate(table, Method::mixed_both, cols);
    check(missing.note.find(L"51 medidas de 6 sujeitos") != std::wstring::npos,
          "crossed mixed model dropped partially observed subjects");
    const std::array incomplete_F{7.70934819, 4.45777653, 4.54906088};
    for (std::size_t i = 0; i < incomplete_F.size(); ++i) {
        require_close(missing.rows[i][3], incomplete_F[i], 3e-6);
    }
    require_close(missing.rows[0][6], .00942396429, 1e-8);
    require_close(missing.rows[2][5], 17., 1e-8);
    require_close(missing.rows[2][6], .01110565537, 1e-8);
    require_close(missing.rows[3][1], 5.05619189, 6e-6);
    require_close(missing.rows[4][1], 5.96251113, 6e-6);
    require_close(missing.rows[5][1], 5.83658242, 6e-6);
    require_close(missing.rows[6][1], 1.49311599, 2e-6);
    require_close(missing.rows[9][1], 47.82956504, 1e-6);
    require_close(missing.rows.back()[1], 37.74624438, 2e-6);
    const auto missing_corrected = calculate(table, Method::mixed_both_gg, cols);
    const std::array adjusted{.01691205946, .07405295651, .09377346680};
    const std::array paired_epsilon{.791486425528, .615037526495, .257094873164};
    for (std::size_t i = 0; i < adjusted.size(); ++i) {
        require_close(missing_corrected.rows[i][3], incomplete_F[i], 3e-6);
        require_close(missing_corrected.rows[i][6], adjusted[i], 1e-7);
        require_close(missing_corrected.rows[i][7], paired_epsilon[i], 1e-8);
    }

    bool rejected = false;
    try {
        calculate(table, Method::repeated_both, {1, 2, 7, 9});
    } catch (const std::runtime_error& error) {
        rejected = std::string_view(error.what()).find("posições") != std::string_view::npos;
    }
    check(rejected, "different subject positions were allowed to pair");

    auto boundary = new_table(L"Variâncias nulas", TableKind::grouped);
    boundary.columns.resize(1);
    for (const auto* group : {L"A", L"B"}) {
        for (int i = 1; i <= 4; ++i) boundary.add_column({std::to_wstring(i), Role::value, group});
    }
    for (int r = 0; r < 2; ++r) {
        auto& row = boundary.rows.emplace_back();
        row.push_back({std::to_wstring(r + 1)});
        for (int c = 0; c < 2; ++c) {
            for (int q : {-3, -1, 1, 3}) row.push_back({std::to_wstring(20 + r + c + (r == c ? q : -q))});
        }
    }
    const auto zero = calculate(boundary, Method::mixed_both, boundary.value_columns());
    for (std::size_t i = 3; i < 6; ++i) require_close(zero.rows[i][1], 0., 1e-8);
    require_close(zero.rows[6][1], 20. / 3, 1e-7);
}

void test_repeated_factorial() {
    const std::array<std::array<int, 16>, 3> observations{{
        {26, 33, 29, 22, 37, 32, 27, 38, 35, 32, 40, 36, 27, 37, 39, 35},
        {40, 42, 30, 30, 38, 39, 33, 36, 30, 44, 42, 45, 34, 37, 34, 33},
        {44, 34, 35, 38, 38, 42, 39, 31, 44, 37, 32, 48, 45, 35, 37, 34}}};
    auto table = new_table(L"Pareamento de três vias", TableKind::grouped);
    table.columns.resize(1);
    for (const auto* group : {L"B1 | C1", L"B1 | C2", L"B2 | C1", L"B2 | C2"}) {
        for (int i = 1; i <= 4; ++i) table.add_column({std::to_wstring(i), Role::value, group});
    }
    for (std::size_t i = 0; i < observations.size(); ++i) {
        auto& row = table.rows.emplace_back();
        row.push_back({std::to_wstring(i + 1)});
        for (auto value : observations[i]) row.push_back({std::to_wstring(value)});
    }
    const double expected_f[][7]{
        {4.59211183,3.60974767,.125475285,.506240639,.901647529,4.38126512,.272591113},
        {5.63430322,2.60749064,.111179173,.506367041,1.10627871,3.16479401,.272659176},
        {4.23480663,2.23188716,.327913279,.552889858,.831491713,2.70891216,.297709924},
        {4.92266524,2.79448756,.102745542,.542681295,1.0223606,3.5876026,.309085763},
        {4.95048439,2.76342948,.180866966,.545748116,.840782123,6.31539611,.254189944},
        {5.49955157,2.52918382,.113971743,.491160087,1.13406593,3.26591085,.281370781},
        {4.44347826,1.79958642,.790849673,.616038882,.794195251,3.56540084,.270029674}};
    const std::array epsilon_a{.810265917, 1., .715499979, 1., .691176368, 1., .751619748};
    const std::array epsilon_abc{1., 1., .877683008, 1., .765243871, 1., .687455358};
    const std::array p_a{.029402788, .0125844472, .0617867193, .0197097518, .0475071176, .0275133803, .0899464034};
    const double denominator_df[][7]{
        {24,12,12,24,24,12,24}, {18,18,18,18,18,18,18}, {12,6,6,12,12,6,12},
        {18,18,18,18,18,18,18}, {12,6,6,12,12,6,12}, {9,9,9,9,9,9,9}, {6,3,3,6,6,3,6}};
    Analysis command{0, table.id, L"Três fatores", static_cast<unsigned>(Method::repeated_three_way), table.value_columns()};
    for (unsigned mask = 1; mask <= 7; ++mask) {
        command.parameter = mask;
        const auto plain = analyze(table, command);
        command.parameter = mask | 8u;
        const auto corrected = analyze(table, command);
        for (std::size_t effect = 0; effect < 7; ++effect) {
            require_close(plain.rows[effect][4], expected_f[mask - 1][effect], 1e-7);
            require_close(corrected.rows[effect][4], expected_f[mask - 1][effect], 1e-7);
            require_close(plain.rows[effect][7], denominator_df[mask - 1][effect], 1e-8);
        }
        require_close(corrected.rows[0][5], p_a[mask - 1], 1e-8);
        require_close(corrected.rows[0][8], epsilon_a[mask - 1], 1e-8);
        require_close(corrected.rows[6][8], epsilon_abc[mask - 1], 1e-8);
    }
    command.parameter = 1.;
    table.rows[1][3].excluded = true;
    const auto unequal = analyze(table, command);
    check(unequal.note.find(L"15 sujeitos completos") != std::wstring::npos, "incomplete subject was not removed");
    require_close(unequal.rows[0][7], 22., 1e-8);
    require_close(unequal.rows[1][7], 11., 1e-8);

    table.rows[1][3].excluded = false;
    table.rows[0][1].excluded = table.rows[1][15].excluded = table.rows[2][6].excluded = true;
    const std::array mixed_f_without_random{3.77634585, 2.92842600, .242824721, .323980356, .869192094, 2.29266673, .404895172};
    const std::array mixed_f_with_random{3.39621699, 2.70916049, .289061365, .276596113, .938656416, 2.42065938, .451509399};
    const double mixed_denominator_df[][7]{
        {33,33,33,33,33,33,33}, {33,33,33,33,33,33,33}, {33,33,33,33,33,33,33},
        {18,18,15,18,15,15,15}, {12,6,6,12,9,6,9}, {9,9,9,9,9,6,6}, {6,3,3,6,6,3,3}};
    command.method = static_cast<unsigned>(Method::mixed_three_way);
    for (unsigned mask = 1; mask <= 7; ++mask) {
        command.parameter = mask;
        const auto result = analyze(table, command);
        check(result.note.find(L"45 medidas") != std::wstring::npos, "mixed model omitted a partial subject");
        for (std::size_t effect = 0; effect < 7; ++effect) {
            require_close(result.rows[effect][3], (mask < 4 ? mixed_f_without_random : mixed_f_with_random)[effect], 3e-6);
            require_close(result.rows[effect][5], mixed_denominator_df[mask - 1][effect], 1e-8);
        }
        const auto random_count = (1u << std::popcount(mask)) - 1;
        require_close(result.rows[7 + random_count][1], mask < 4 ? 26.6186868 : 23.9798136, 1e-5);
        require_close(result.rows.back()[4], mask < 4 ? 0. : 1., 1e-8);
        if (mask >= 4) {
            require_close(result.rows.back()[1], .161820364, 1e-7);
            require_close(result.rows[mask == 4 ? 7 : mask == 7 ? 10 : 8][1], 2.626865, 1e-5);
        }
    }
    const auto force_mixed = analyze(table, command);
    command.method = static_cast<unsigned>(Method::repeated_three_way);
    command.parameter = 23.;
    check(analyze(table, command).rows == force_mixed.rows, "automatic three-way model did not use REML");
    table.rows[0][1].excluded = table.rows[1][15].excluded = table.rows[2][6].excluded = false;
    command.parameter = 7.;
    const auto complete = analyze(table, command);
    command.parameter = 23.;
    check(analyze(table, command).rows == complete.rows, "automatic three-way model did not use ANOVA");
    table.rows[0][1].excluded = table.rows[1][15].excluded = table.rows[2][6].excluded = true;
    command.method = static_cast<unsigned>(Method::mixed_three_way);
    command.parameter = 15.;
    const auto corrected = analyze(table, command);
    check(number(corrected.rows.front()[7]).value() < 1., "mixed Geisser–Greenhouse should reduce the degrees of freedom");
    require_close(corrected.rows.front()[3], mixed_f_with_random.front(), 3e-6);
}

void test_multiple_comparisons() {
    Project project;
    auto table = new_table(L"Comparações de grupos", TableKind::grouped);
    table.id = project.id();
    table.columns.resize(1);
    for (const auto* name : {L"Grupo A", L"Grupo B", L"Grupo C"}) {
        for (int i = 1; i <= 3; ++i) table.add_column({std::to_wstring(i), Role::value, name});
    }
    table.rows = {{{L"Antes"}, {L"1"}, {L"2"}, {L"3"}, {L"4"}, {L"5"}, {L"6"}, {L"7"}, {L"8"}, {L"9"}},
                  {{L"Depois"}, {L"3"}, {L"5"}, {L"7"}, {L"4"}, {L"6"}, {L"8"}, {L"5"}, {L"7"}, {L"9"}}};
    Analysis command{project.id(), table.id, L"ANOVA com comparações", static_cast<unsigned>(Method::two_way), table.value_columns()};
    auto& options = command.comparisons.emplace();
    options.scope = ComparisonScope::groups_in_rows;
    options.test = ComparisonTest::bonferroni;
    const auto separate = analyze(table, command).comparisons.value();
    check(separate.rows.size() == 6 && separate.rows[0][0] == L"Antes" && separate.rows[3][0] == L"Depois",
          "simple effects not grouped by row");
    require_close(separate.rows[0][3], -3., 1e-8);
    require_close(separate.rows[0][4], std::sqrt(5. / 3.), 1e-7);
    require_close(separate.rows[0][6], 12., 1e-8);
    const auto raw = number(separate.rows[0][7]).value();
    require_close(separate.rows[0][8], raw * 3, 1e-7);
    options.separate = false;
    const auto combined = analyze(table, command).comparisons.value();
    require_close(combined.rows[0][8], raw * 6, 1e-7);
    check(combined.rows[0][1] == L"Antes · Grupo A", "combined family lost its row label");
    options.test = ComparisonTest::holm_sidak;
    options.pairs = ComparisonPairs::selected;
    options.selected = {{0, 2}, {0, 1}};
    const auto selected = analyze(table, command).comparisons.value();
    check(selected.rows.size() == 4 && selected.headings.size() == 12, "selected Holm–Šídák comparisons missing");
    const auto smallest = number(selected.rows[0][7]).value();
    require_close(selected.rows[0][8], 1. - std::pow(1. - smallest, 4), 1e-8);
    options.test = ComparisonTest::benjamini_hochberg;
    const auto fdr = analyze(table, command).comparisons.value();
    require_close(fdr.rows[0][8], smallest * 4, 1e-8);
    check(fdr.headings[8] == L"q", "FDR comparison did not report q");
    project.tables.push_back(table);
    project.analyses.push_back(command);
    WorkingFiles files;
    const auto path = files.path / L"first.graphium";
    save_project(path, project);
    const auto reopened = load_project(path);
    const auto restored = analyze(reopened.tables.front(), reopened.analyses.front());
    check(restored.comparisons->rows == fdr.rows, "comparison settings changed after saving");

    auto cols_table = new_table(L"Medidas repetidas e Welch", TableKind::column);
    cols_table.id = project.id();
    cols_table.columns = {{L"A"}, {L"B"}, {L"C"}};
    cols_table.rows = {{{L"10"}, {L"12"}, {L"18"}}, {{L"11"}, {L"14"}, {L"21"}},
                       {{L"9"}, {L"13"}, {L"19"}}, {{L"12"}, {L"15"}, {L"22"}}};
    Analysis welch{project.id(), cols_table.id, L"Welch Dunnett T3", static_cast<unsigned>(Method::welch_anova), {0, 1, 2}};
    welch.comparisons = ComparisonOptions{ComparisonTest::dunnett_t3};
    const auto dt3 = analyze(cols_table, welch).comparisons.value();
    check(dt3.rows.size() == 3 && dt3.note.find(L"Dunnett T3") != std::wstring::npos, "Dunnett T3 comparisons missing");
    check(number(dt3.rows[1][8]).value() < .05, "Dunnett T3 did not detect A vs C difference");

    Analysis rm{project.id(), cols_table.id, L"RM Tukey", static_cast<unsigned>(Method::repeated_anova), {0, 1, 2}};
    rm.comparisons = ComparisonOptions{ComparisonTest::tukey};
    const auto rm_tukey = analyze(cols_table, rm).comparisons.value();
    check(rm_tukey.rows.size() == 3 && number(rm_tukey.rows[1][8]).value() < .001, "RM ANOVA Tukey comparisons failed");

    cols_table.rows.push_back({{L"10"}, {L""}, {L"20"}});
    Analysis mixed{project.id(), cols_table.id, L"Mixed Holm-Sidak", static_cast<unsigned>(Method::mixed_one_way), {0, 1, 2}};
    mixed.comparisons = ComparisonOptions{ComparisonTest::holm_sidak};
    const auto mixed_cmp = analyze(cols_table, mixed).comparisons.value();
    check(mixed_cmp.rows.size() == 3 && mixed_cmp.rows[0][6] == L"3" && mixed_cmp.rows[1][6] == L"4",
          "Mixed 1-way comparisons did not use pair-specific df");
}

void test_rank_tests_and_roc() {
    auto table = new_table(L"Postos", TableKind::column);
    table.rows = {{{L"3"}, {L"1"}}, {{L"5"}, {L"2"}}, {{L"7"}, {L"4"}},
                  {{L"9"}, {L"6"}}, {{L""}, {L"8"}}};
    const auto mann = calculate(table, Method::mann_whitney, {0, 1});
    require_close(mann.rows[0][2], 14, 1e-7);
    require_close(mann.rows[0][4], .4126984126984, 1e-8);
    const auto welch = calculate(table, Method::welch, {0, 1});
    const auto welch_anova = calculate(table, Method::welch_anova, {0, 1});
    require_close(welch_anova.rows[0][4], number(welch.rows[0][6]).value(), 1e-8);

    table.add_column({L"C"});
    table.rows = {{{L"2"}, {L"1"}, {L"3"}}, {{L"4"}, {L"6"}, {L"9"}},
                  {{L"5"}, {L"2"}, {L"6"}}, {{L"8"}, {L"4"}, {L"10"}}, {{L"12"}, {L"7"}, {L"9"}}};
    const auto wilcoxon = calculate(table, Method::wilcoxon_paired, {0, 1});
    require_close(wilcoxon.rows[0][3], 2, 1e-7);
    require_close(wilcoxon.rows[0][4], .1875, 1e-8);
    const auto kruskal = calculate(table, Method::kruskal_wallis, {0, 1, 2});
    require_close(kruskal.rows[0][2], 2.9158273381, 1e-7);
    require_close(kruskal.rows[0][4], .23272130224, 1e-8);
    const auto friedman = calculate(table, Method::friedman, {0, 1, 2});
    require_close(friedman.rows[0][2], 6.4, 1e-7);
    require_close(friedman.rows[0][4], .040762203978, 1e-8);
    Analysis compare{0, table.id, L"Dunn", static_cast<unsigned>(Method::kruskal_wallis), {0, 1, 2}};
    auto& dunn = compare.comparisons.emplace(ComparisonOptions{ComparisonTest::dunn});
    const auto independent = analyze(table, compare).comparisons.value();
    require_close(independent.rows[0][2], 8.2, 1e-8);
    require_close(independent.rows[2][4], -4.8, 1e-8);
    require_close(independent.rows[2][5], 1.70314985379, 1e-7);
    require_close(independent.rows[2][7], .265620084828, 1e-8);
    compare.method = static_cast<unsigned>(Method::friedman);
    dunn.pairs = ComparisonPairs::control;
    dunn.control = 1;
    table.rows[0][2].text = L"2";
    auto partial = table.rows[0];
    partial[2].excluded = true;
    table.rows.push_back(partial);
    const auto matched = analyze(table, compare).comparisons.value();
    check(matched.rows.size() == 2 && matched.rows[0][0] == L"B", "Dunn control group not applied");
    require_close(matched.rows[1][5], 2.37170824513, 1e-7);
    require_close(matched.rows[1][7], .0354121316147, 1e-8);
    dunn.pairs = ComparisonPairs::selected;
    dunn.selected = {{1, 2}};
    dunn.test = ComparisonTest::dunn_unadjusted;
    const auto unadjusted = analyze(table, compare).comparisons.value();
    check(unadjusted.rows.size() == 1 && unadjusted.headings.size() == 8, "Dunn selected pair or raw p heading mismatch");
    require_close(unadjusted.rows[0][6], .0177060658074, 1e-8);

    table.rows = {{{L"8"}, {L"8"}, {L"10"}}, {{L"10"}, {L"9"}, {L"14"}},
                  {{L"16"}, {L"15"}, {L"17"}}, {{L"19"}, {L"18"}, {L"32"}},
                  {{L"21"}, {L"26"}, {L"25"}}, {{L"23"}, {L"20"}, {L"30"}}};
    const auto corrected = calculate(table, Method::repeated_gg, {0, 1, 2});
    require_close(corrected.rows[0][2], 1.30537528325, 1e-7);
    require_close(corrected.rows[0][4], 5.6872852234, 1e-7);
    require_close(corrected.rows[0][5], .045603005015, 1e-8);

    auto diagnostic = new_table(L"Diagnóstico", TableKind::column);
    diagnostic.rows = {{{L".1"}, {L".4"}}, {{L".4"}, {L".5"}}, {{L".4"}, {L".9"}}, {{L".7"}, {L""}}};
    const auto roc = calculate(diagnostic, Method::roc, {0, 1});
    check(roc.note.find(L"AUC = 0.75") != roc.note.npos &&
          roc.note.find(L"0.20412415") != roc.note.npos, "ROC summary mismatch");
    check(roc.curves.front().points.size() == 6, "ROC tied thresholds were split");
    const auto tested = std::find_if(roc.rows.begin(), roc.rows.end(), [](const auto& row) { return row[0] == L"0.4"; });
    check(tested != roc.rows.end(), "ROC threshold missing");
    require_close(tested->at(1), 1., 1e-7);
    require_close(tested->at(2), .25, 1e-7);
}

void test_adjusted_p_values() {
    Project project;
    auto table = new_table(L"Uma família", TableKind::column);
    table.id = project.id();
    table.columns = {{L"Hipótese", Role::label}, {L"Valor de p"}};
    table.rows = {{{L"Centro"}, {L"0,02"}}, {{L"Ausente"}, {L""}}, {{L"Extremo"}, {L".002"}},
                  {{L"Omitido"}, {L".001", true}}, {{L"Empate"}, {L".02"}}, {{L"Limite"}, {L"1"}}};
    Analysis command{project.id(), table.id, L"Decisões", static_cast<unsigned>(Method::p_values), {1}};
    auto& options = command.comparisons.emplace(ComparisonOptions{ComparisonTest::benjamini_krieger_yekutieli});
    const auto initial = analyze(table, command);
    check(initial.rows.size() == 4 && initial.rows[0][0] == L"Centro" && initial.rows[2][0] == L"Empate",
          "p-value stack lost its input order, labels, or exclusions");
    check(initial.rows[0][1] == L"2" && initial.rows[1][1] == L"1" && initial.rows[2][1] == L"3",
          "p-value rank order mismatch");
    require_close(initial.rows[0][3], .0204081632653, 1e-8);
    require_close(initial.rows[2][3], .0204081632653, 1e-8);
    check(initial.rows[0][4] == L"Sim" && initial.rows[2][4] == L"Sim" && initial.rows.back()[4] == L"Não",
          "two-stage decisions do not match q values");
    check(initial.comparisons->rows.size() == 3 && initial.comparisons->rows[0][0] == L"Extremo" &&
          initial.comparisons->action_label == L"Descobertas", "filtered p-value report was missing or unordered");
    options.alpha = .015;
    const auto stricter = analyze(table, command);
    check(stricter.rows[0][3] == initial.rows[0][3] && stricter.rows[0][4] == L"Não",
          "changing the decision threshold should not change adjusted q");
    project.tables.push_back(table);
    project.analyses.push_back(command);
    project.graphs.push_back({project.id(), table.id, L"Distribuição", PlotKind::p_distribution,
                              L"", L"", ErrorBars::none, true, false, false, command.id});
    WorkingFiles files;
    const auto path = files.path / L"first.graphium";
    save_project(path, project);
    const auto reopened = load_project(path);
    const auto result = analyze(reopened.tables.front(), reopened.analyses.front());
    check(result.rows == stricter.rows, "adjusted p-value options did not survive reopening");
    const auto& points = result.curves.front().points;
    check(points.size() == 4 && points.front().x == 1 && points.front().y == .002 && points.back().y == 1.,
          "p-value plot was not ordered");
    const auto figure = draw_graph(reopened, reopened.graphs.front(), 800, 540);
    check(std::any_of(figure.shapes.begin(), figure.shapes.end(), [](const auto& shape) {
        return shape.text == L"Posição ordenada";
    }), "p-value graph did not render its ordered axis");
    export_svg(files.path / L"figure.svg", figure);
    check(std::filesystem::file_size(files.path / L"figure.svg") > 250, "p-value graph SVG missing");
    table.rows.back()[1].text = L"<0,0001";
    try {
        analyze(table, command);
        check(false, "a censored p-value was treated as a number");
    } catch (const std::runtime_error& error) {
        check(std::string_view(error.what()).find("linha 6") != std::string_view::npos, "invalid p-value row missing from diagnosis");
    }
}

void test_frequency_distribution() {
    Project project;
    auto table = new_table(L"Frequências", TableKind::grouped);
    table.id = project.id();
    table.rows = {{{L"1"}, {L"-0.5"}, {L"0.5"}, {L"2"}, {L"4"}},
                  {{L"2"}, {L"1.5"}, {L"2.5"}, {L"3"}, {L"1", true}},
                  {{L"3"}, {L"-0.51"}, {L"0.49"}, {L"1"}, {L"1"}},
                  {{L"4"}, {L"3"}, {L"3"}, {L"2"}, {L"1"}}};
    Analysis item{project.id(), table.id, L"Frequências", static_cast<unsigned>(Method::frequency_distribution), table.value_columns()};
    auto& options = item.frequency.emplace();
    options.binning = FrequencyBinning::fixed;
    options.width = 1.;
    options.first_center = 0.;
    options.last_center = 2.;
    options.maximum = 2.5;
    const auto distribution = frequency_distribution(table, item.columns, options);
    check(distribution.positions == std::vector<double>{0, 1, 2} &&
          distribution.series[0].values == std::vector<double>{2, 1, 1} &&
          distribution.series[1].values == std::vector<double>{0, 3, 2},
          "fixed frequency bins or half-open boundary incorrect");
    check(distribution.series[0].included == 4 && distribution.series[0].omitted == 4 &&
          distribution.series[1].included == 5 && distribution.series[1].omitted == 2,
          "frequency interval filtering was incorrect");
    options.replicate_means = true;
    options.cumulative = true;
    options.scale = FrequencyScale::fraction;
    const auto averages = frequency_distribution(table, item.columns, options);
    check(averages.series[0].values == std::vector<double>{2. / 3., 2. / 3., 1.} &&
          averages.series[1].values == std::vector<double>{0., .5, 1.},
          "replicate means or cumulative denominators were incorrect");
    options.binning = FrequencyBinning::exact;
    options.last_center.reset();
    options.replicate_means = false;
    options.scale = FrequencyScale::percent;
    const auto exact = frequency_distribution(table, item.columns, options);
    check(exact.positions == std::vector<double>{-.51, -.5, .49, .5, 1., 1.5, 2., 2.5} &&
          exact.series[0].included == 6 && exact.series[1].included == 5 &&
          exact.series[1].values[4] == 60. && exact.series[0].values.back() == 100. && exact.series[1].values.back() == 100.,
          "exact cumulative distribution was not shared across series");
    const auto result = analyze(table, item);
    check(result.rows.size() == exact.positions.size() && result.comparisons->rows[0][1] == L"6",
          "frequency report counts did not match the data");
    project.tables.push_back(table);
    project.analyses.push_back(item);
    project.graphs.push_back({project.id(), table.id, L"Curva acumulada", PlotKind::histogram,
                              L"", L"", ErrorBars::none, true, false, false, item.id});
    WorkingFiles files;
    const auto file = files.path / L"first.graphium";
    save_project(file, project);
    auto saved = load_project(file);
    check(analyze(saved.tables.front(), saved.analyses.front()).rows == result.rows, "frequency settings did not survive reopening");
    const auto curve = draw_graph(saved, saved.graphs.front(), 800, 560);
    check(std::any_of(curve.shapes.begin(), curve.shapes.end(), [](const auto& shape) {
        return shape.text == L"Frequência acumulada (%)";
    }), "linked histogram did not use the configured frequency scale");
    export_png(files.path / L"figure.png", curve);
    auto& settings = *saved.analyses.front().frequency;
    settings.binning = FrequencyBinning::fixed;
    settings.cumulative = false;
    settings.scale = FrequencyScale::count;
    const auto bars = draw_graph(saved, saved.graphs.front(), 800, 560);
    check(std::any_of(bars.shapes.begin(), bars.shapes.end(), [](const auto& shape) {
        return shape.text == L"Centro da classe";
    }) && std::count_if(bars.shapes.begin(), bars.shapes.end(), [](const auto& shape) {
        return shape.kind == Shape::Kind::box;
    }) >= 6, "editing the frequency analysis did not update the linked histogram");
    export_svg(files.path / L"figure.svg", bars);
    check(std::filesystem::file_size(files.path / L"figure.svg") > 512 &&
          std::filesystem::file_size(files.path / L"figure.png") > 512, "frequency graph export failed");
}

const std::vector<std::wstring>& fitted_term(const AnalysisResult& fit, std::wstring_view name) {
    const auto row = std::find_if(fit.rows.begin(), fit.rows.end(), [&](const auto& values) { return values.at(1) == name; });
    check(row != fit.rows.end(), "missing nonlinear fit term");
    return *row;
}

void test_polynomial_fits() {
    auto table = new_table(L"Polinômio", TableKind::xy);
    for (int i = -3; i <= 3; ++i) {
        const auto x = 2'000'000 + i;
        const auto y = 4. + 2. * i + .125 * std::pow(i, 6);
        table.rows.push_back({{std::to_wstring(x)}, {number_text(y, 17)}, {}});
    }
    table.rows.push_back({{L"99"}, {L"0", true}, {}});
    const auto result = analyze(table, {0, 0, L"", static_cast<unsigned>(Method::sextic), {1}, 1.});
    require_close(fitted_term(result, L"Intercepto")[2], 4., 1e-9);
    require_close(fitted_term(result, L"Linear")[2], 2., 1e-9);
    require_close(fitted_term(result, L"Sêxtico")[2], .125, 1e-10);
    check(!number(fitted_term(result, L"Sêxtico")[6]) && !number(fitted_term(result, L"Sêxtico")[7]) &&
          !number(fitted_term(result, L"Sêxtico")[8]) && fitted_term(result, L"Sêxtico")[9] == L"0",
          "polynomial interpolation reported uncertainty without residual degrees of freedom");
    require_close(fitted_term(result, L"Média de X")[2], 2'000'000., .1);
    check(result.curves.size() == 1 && result.curves.front().points.size() == 101, "polynomial curve is missing");
    check(result.curves.front().intervals.empty(), "interpolating curve reported bands without residual degrees of freedom");

    WorkingFiles work;
    Project project;
    table.id = project.id();
    table.rows.clear();
    const std::array values{1, 4, 4, 8, 8};
    for (std::size_t i = 0; i < values.size(); ++i) {
        table.rows.push_back({{std::to_wstring(i)}, {std::to_wstring(values[i])}, {}});
    }
    project.tables.push_back(table);
    project.analyses.push_back({project.id(), table.id, L"Linear", static_cast<unsigned>(Method::linear), {1}});
    const auto fit = analyze(table, project.analyses.front());
    const auto midpoint = fit.curves.front().intervals.at(50);
    require_close(number_text(midpoint.confidence_half, 17), 1.55907391635, 1e-7);
    require_close(number_text(midpoint.prediction_half, 17), 3.81893556634, 1e-7);

    Graph graph{project.id(), table.id, L"Calibração"};
    graph.fit = project.analyses.front().id;
    graph.band = CurveBand::prediction;
    graph.x_range = AxisRange{1., 3.};
    project.graphs.push_back(graph);
    project.layouts.push_back({project.id(), L"Painel", 1, {graph.id}});
    save_project(work.path / L"first.graphium", project);
    const auto reopened = load_project(work.path / L"first.graphium");
    check(reopened.graphs.front().band == CurveBand::prediction, "prediction band option was not saved");
    const auto panel = draw_layout(reopened, reopened.layouts.front(), 800, 600);
    check(std::ranges::any_of(panel.shapes, [](const Shape& shape) {
        return shape.kind == Shape::Kind::polygon && shape.fill && shape.clip && shape.path.size() == 202;
    }), "prediction band was not rendered and clipped in the panel");
    export_svg(work.path / L"figure.svg", panel);
    check(read_text(work.path / L"figure.svg").find(L"<polygon") != std::wstring::npos,
          "prediction band did not survive vector export");
}

void test_distribution_fits() {
    using M = Method;
    const auto gaussian = [](double x, double amplitude, double center, double width) {
        const auto z = (x - center) / width;
        return amplitude * std::exp(-.5 * z * z);
    };
    const auto lorentzian = [](double x, double amplitude, double center, double width) {
        const auto z = (x - center) / width;
        return amplitude / (1. + z * z);
    };
    const auto profile = [](int points, double first, double step, const auto& f) {
        Table table{1, L"Frequência", TableKind::xy, {{L"Valor", Role::x}, {L"Frequência"}}};
        for (int i = 0; i < points; ++i) {
            const auto x = first + i * step;
            table.rows.push_back({{number_text(x, 17)}, {number_text(f(x), 17)}});
        }
        return table;
    };
    const auto fit = [](const Table& table, M method) {
        return analyze(table, {2, table.id, method_label(method), static_cast<unsigned>(method), {1}});
    };
    const auto check_value = [](const AnalysisResult& result, std::wstring_view name, double expected) {
        require_close(fitted_term(result, name).at(2), expected, 2e-5);
        check(result.curves.size() == 1 && result.curves.front().points.size() >= 150, "missing distribution fitted curve");
    };

    const auto g = profile(41, -2, .2, [&](double x) { return gaussian(x, 7., 2.4, .7); });
    const auto gfit = fit(g, M::gaussian);
    check_value(gfit, L"Amplitude", 7.);
    check_value(gfit, L"Média", 2.4);
    check_value(gfit, L"DP", .7);
    const auto lorentz = profile(75, -8, .25, [&](double x) { return lorentzian(x, 4., -1.25, 1.4); });
    const auto lfit = fit(lorentz, M::lorentzian);
    check_value(lfit, L"Centro", -1.25);
    check_value(lfit, L"Largura", 1.4);
    const auto ln = profile(101, 0, .2, [&](double x) {
        return x > 0 ? gaussian(std::log(x), 4.1, std::log(6.2), std::log(1.7)) / x : 0.;
    });
    const auto lnfit = fit(ln, M::lognormal);
    check_value(lnfit, L"A", 4.1);
    check_value(lnfit, L"Média geométrica", 6.2);
    check_value(lnfit, L"DP geométrico", 1.7);
    check(lnfit.curves.front().points.front().x == 0. && lnfit.curves.front().points.front().y == 0.,
          "lognormal support endpoint was not plotted");

    const auto two_g = profile(73, -4, .2, [&](double x) {
        return gaussian(x, 1.2, 0.4, .68) + gaussian(x, 2.15, 4.7, .85);
    });
    const auto g_pair = fit(two_g, M::two_gaussians);
    check_value(g_pair, L"Média 1", .4);
    check_value(g_pair, L"Média 2", 4.7);
    check_value(g_pair, L"DP 2", .85);
    const auto two_l = profile(73, -4, .2, [&](double x) {
        return lorentzian(x, .98, 1., 1.) + lorentzian(x, 1.2, 4., 1.);
    });
    const auto l_pair = fit(two_l, M::two_lorentzians);
    check_value(l_pair, L"Centro 1", 1.);
    check_value(l_pair, L"Centro 2", 4.);
    check_value(l_pair, L"Largura 2", 1.);

    for (const auto& [method, total] : {std::pair{M::cumulative_gaussian_fraction, 1.},
                                        {M::cumulative_gaussian_percent, 100.},
                                        {M::cumulative_gaussian_count, 145.}}) {
        const auto cumulative = profile(42, -3.5, .2, [&](double x) {
            return total * .5 * std::erfc(-(x - .45) / (1.18 * std::numbers::sqrt2));
        });
        const auto result = fit(cumulative, method);
        check_value(result, L"Média", .45);
        check_value(result, L"DP", 1.18);
        if (method == M::cumulative_gaussian_count) check_value(result, L"N", 145.);
    }

    auto weighted = profile(25, 1., .35, [&](double x) {
        return gaussian(x, 6., 4.4, 1.) + .036 * std::sin((x - 1.) / .35 * .9);
    });
    weighted.add_column({L"Série B"});
    for (auto& row : weighted.rows) {
        const auto x = number(row[0].text).value();
        row[2].text = number_text(gaussian(x, 9., 4.4, 1.4) + .041 * std::cos((x - 1.) / .35 * .7), 17);
    }
    Analysis weighted_command{2, weighted.id, L"Ajuste ponderado", static_cast<unsigned>(M::gaussian), {1, 2}};
    weighted_command.weighting = FitWeighting::inverse_x_squared;
    weighted_command.shared_parameters = 1u << 1;
    const auto weighted_result = analyze(weighted, weighted_command);
    require_close(fitted_term(weighted_result, L"Média")[2], 4.40037602, 2e-6);
    require_close(fitted_term(weighted_result, L"Média")[3], .00306437, 1e-7);
    require_close(fitted_term(weighted_result, L"SQ residual global ponderada")[2], .00468651624, 1e-9);

    WorkingFiles work;
    Project project;
    auto sample = two_g;
    sample.id = project.id();
    sample.add_column({L"Série B"});
    for (auto& row : sample.rows) {
        const auto x = number(row[0].text).value();
        row[2].text = number_text(gaussian(x, 1.06, .4, .88) + gaussian(x, 1.55, 4.7, .85), 17);
    }
    project.tables.push_back(sample);
    Analysis analysis{project.id(), sample.id, L"Dois picos", static_cast<unsigned>(M::two_gaussians), {1, 2}};
    analysis.shared_parameters = (1u << 1) | (1u << 4);
    analysis.fixed_parameters[5] = .85;
    project.analyses.push_back(analysis);
    project.graphs.push_back({project.id(), sample.id, L"Ajuste", PlotKind::scatter});
    project.graphs.front().fit = analysis.id;
    const auto path = work.path / L"first.graphium";
    save_project(path, project);
    const auto restored = load_project(path);
    const auto& command = restored.analyses.front();
    check(command.shared_parameters == analysis.shared_parameters && command.fixed_parameters[5] == .85,
          "six-parameter curve settings did not survive reopening");
    const auto global = analyze(restored.tables.front(), command);
    require_close(fitted_term(global, L"Média 1")[2], .4, 1e-5);
    require_close(fitted_term(global, L"Média 2")[2], 4.7, 1e-5);
    require_close(fitted_term(global, L"DP 2")[2], .85, 1e-8);
    require_close(fitted_term(global, L"Parâmetros livres")[2], 8., 1e-8);
    check(global.curves.size() == 2 && draw_graph(restored, restored.graphs.front(), 800, 500).shapes.size() > 40,
          "linked graph did not render the shared double peak fit");
}

void test_extended_curves() {
    auto make_xy = [](const std::wstring& name, auto fn, double x0, double dx, int n) {
        auto t = new_table(name, TableKind::xy);
        t.id = 1;
        for (int i = 0; i < n; ++i) {
            const double x = x0 + dx * i;
            t.rows.push_back({{number_text(x, 12)}, {number_text(fn(x), 12)}, {}});
        }
        return t;
    };

    const auto assoc = make_xy(L"Assoc", [](double x) { return 10. + 90. * (1. - std::exp(-.5 * x)); }, 0., 1., 10);
    const auto r_assoc = calculate(assoc, Method::exponential_association, {1});
    require_close(r_assoc.rows[0][2], 10., 1e-4);
    require_close(r_assoc.rows[1][2], 100., 1e-4);
    require_close(r_assoc.rows[2][2], .5, 1e-4);

    const auto growth = make_xy(L"Growth", [](double x) { return 5. * std::exp(.3 * x); }, 0., 1., 8);
    const auto r_growth = calculate(growth, Method::exponential_growth, {1});
    require_close(r_growth.rows[0][2], 5., 1e-4);
    require_close(r_growth.rows[1][2], .3, 1e-4);

    const auto logistic = make_xy(L"Logistic", [](double x) { return 200. * 10. / ((200. - 10.) * std::exp(-.6 * x) + 10.); }, 0., 1., 12);
    const auto r_logistic = calculate(logistic, Method::logistic_growth, {1});
    require_close(r_logistic.rows[0][2], 200., 1e-3);
    require_close(r_logistic.rows[1][2], 10., 1e-3);
    require_close(r_logistic.rows[2][2], .6, 1e-3);

    const auto binding = make_xy(L"Binding", [](double x) { return 150. * x / (4. + x); }, 0., 2., 10);
    const auto r_binding = calculate(binding, Method::one_site_binding, {1});
    require_close(r_binding.rows[0][2], 150., 1e-4);
    require_close(r_binding.rows[1][2], 4., 1e-4);

    const auto sine = make_xy(L"Sine", [](double x) { return 12. * std::sin(2. * std::numbers::pi * x / 8. + .4); }, 0., 1., 17);
    const auto r_sine = calculate(sine, Method::sine_wave, {1});
    require_close(r_sine.rows[0][2], 12., 1e-3);
    require_close(r_sine.rows[1][2], 8., 1e-3);
    require_close(r_sine.rows[2][2], .4, 1e-3);

    auto std_curve = make_xy(L"Standard", [](double x) { return 2. + 3. * x; }, 0., 1., 5);
    std_curve.rows.push_back({{L""}, {number_text(11., 12)}, {}});
    const auto r_interp = calculate(std_curve, Method::linear, {1});
    check(r_interp.rows.back()[1].find(L"Interpolado X") != std::wstring::npos, "linear interpolation row missing");
    require_close(r_interp.rows.back()[2], 3., 1e-6);

    auto sig = make_xy(L"Sigmoidal", [](double x) { return 10. + 90. / (1. + std::pow(10., (2. - x) * 1.)); }, 0., .5, 9);
    sig.rows.push_back({{L""}, {number_text(55., 12)}, {}});
    const auto r_sig_interp = calculate(sig, Method::log_dose_response, {1});
    check(r_sig_interp.rows.back()[1].find(L"Interpolado X") != std::wstring::npos, "nonlinear interpolation row missing");
    require_close(r_sig_interp.rows.back()[2], 2., 1e-4);
}

void test_global_fit() {
    auto table = new_table(L"Doses", TableKind::xy);
    const std::array<double, 13> noise{.4, -.2, 0, .3, -.1, -.4, .2, 0, -.1, .3, .1, -.3, 0};
    for (std::size_t i = 0; i < noise.size(); ++i) {
        const auto x = -3. + i * .5;
        const auto response = [x](double midpoint) { return 5 + 90 / (1 + std::pow(10., 1.2 * (midpoint - x))); };
        table.rows.push_back({{number_text(x, 17)}, {number_text(response(-.6) + noise[i], 17)},
                              {number_text(response(.8) - noise[i], 17)}});
    }
    Analysis command{0, table.id, L"Ajuste", static_cast<unsigned>(Method::log_dose_response), {1, 2}, 0, 11};
    const auto result = analyze(table, command);
    require_close(fitted_term(result, L"Platô à esquerda").at(2), 5., .35);
    require_close(fitted_term(result, L"Platô à direita").at(2), 95., .35);
    require_close(fitted_term(result, L"Hill").at(2), 1.2, .03);
    const auto& ratio = fitted_term(result, L"Razão EC50");
    require_close(ratio.at(2), std::pow(10., 1.4), 1.);
    const auto lower = number(ratio.at(4)).value(), point = number(ratio.at(2)).value(), upper = number(ratio.at(5)).value();
    check(lower > 0 && lower < point && point < upper, "invalid potency-ratio interval");
    require_close(fitted_term(result, L"Parâmetros livres").at(2), 5, 1e-7);
    require_close(fitted_term(result, L"gl numerador do teste F").at(2), 3, 1e-7);
    require_close(fitted_term(result, L"gl denominador do teste F").at(2), 18, 1e-7);
    check(result.curves.size() == 2, "global fit did not generate each series curve");

    command.shared_parameters = 15;
    const auto pooled = analyze(table, command);
    require_close(fitted_term(pooled, L"Parâmetros livres").at(2), 4, 1e-7);
    check(number(fitted_term(pooled, L"SQ residual global").at(2)).value() >
          number(fitted_term(result, L"SQ residual global").at(2)).value(), "fully shared model did not constrain both curves");
    check(number(fitted_term(pooled, L"p para compartilhar").at(2)).value() < .001, "large simulated shift was not detected");
}

void test_weighted_and_fixed_fit() {
    auto table = new_table(L"Cinética", TableKind::xy);
    table.columns = {{L"Concentração", Role::x}, {L"Resposta", Role::value, L"Ensaio"},
                     {L"Ensaio · DP", Role::auxiliary, L"Ensaio"}};
    table.rows = {{{L"1"}, {L"4"}, {L".5"}}, {{L"2"}, {L"6"}, {L"1"}}, {{L"3"}, {L"6.2"}, {L".4"}},
                  {{L"4"}, {L"8"}, {L".7"}}, {{L"6"}, {L"7.9"}, {L"1.5"}}};
    struct Reference { FitWeighting scheme; double v; double sse; };
    const std::array cases{
        Reference{FitWeighting::uniform, 11.1753737341, 1.03490757113},
        Reference{FitWeighting::inverse_x, 11.3983659322, .331948502104},
        Reference{FitWeighting::inverse_x_squared, 11.6514455553, .113497553214},
        Reference{FitWeighting::fitted_y, 11.2631578947, .153831775701},
        Reference{FitWeighting::fitted_y_squared, 11.3733333333, .0229244003304},
        Reference{FitWeighting::inverse_sd_squared, 10.9962957844, 2.65586209015}
    };
    Analysis command{0, table.id, L"Km fixo", static_cast<unsigned>(Method::michaelis_menten), {1}};
    command.fixed_parameters[1] = 2.;
    for (const auto& expected : cases) {
        command.weighting = expected.scheme;
        const auto fit = analyze(table, command);
        require_close(fitted_term(fit, L"Vmax").at(2), expected.v, 2e-5);
        require_close(fitted_term(fit, L"Km (fixo)").at(2), 2., 1e-8);
        require_close(fit.rows[0][5], expected.sse, 1e-5);
    }
    table.columns[2].name = L"Ensaio · EPM";
    table.add_column({L"Ensaio · n", Role::auxiliary, L"Ensaio"});
    for (auto& row : table.rows) {
        row[2].text = number_text(number(row[2].text).value() / 2.);
        row[3].text = L"4";
    }
    require_close(fitted_term(analyze(table, command), L"Vmax").at(2), cases.back().v, 2e-5);
    command.fixed_parameters[0] = 9.;
    require_close(fitted_term(analyze(table, command), L"Vmax (fixo)").at(2), 9., 1e-8);
}

void test_batch_script(const std::filesystem::path* installed_sample = nullptr) {
    WorkingFiles work;
    const auto a = work.path / L"a.csv", b = work.path / L"b.csv";
    const auto script = work.path / L"lote.pzc", output = work.path / L"Results.txt";
    write_text(a, "0,1\r\n1,3\r\n2,5\r\n3,7\r\n");
    write_text(b, "0,4\r\n1,7\r\n2,10\r\n3,13\r\n");
    Project project;
    auto t = new_table(L"Curva linear", TableKind::xy);
    t.id = project.id();
    t.rows = {{{L"0"}, {L"25"}, {}}};
    const auto original_id = t.id;
    project.tables.push_back(t);
    project.analyses.push_back({project.id(), t.id, L"Linear", static_cast<unsigned>(Method::linear), {1}});
    std::wstring program =
        L"/* import, analyze\n and record */\nSetPath \".\"\nOpenOutput Results.txt, Clear\nTable Text\n"
        L"ForEach *.csv\nGoTo D 1\nClearTable\nImport\nWTable \"File Name\", %F\n"
        L"GoTo R 1 // recalculate from the imported observations\nWTable \"Intercept\", 1, 3\n"
        L"WTable \"Slope\", 2, 3\nNext\n";
    if (installed_sample) {
        program = read_text(*installed_sample);
        const auto substitute = [&](std::wstring_view original, std::wstring_view replacement, std::size_t from = 0) {
            const auto position = program.find(original, from);
            check(position != program.npos, "installed sample placeholder missing");
            program.replace(position, original.size(), replacement);
            return position + replacement.size();
        };
        auto from = program.find(L"SetPath");
        from = substitute(L"[\"Path name in quotes\"]", L"\".\"", from);
        from = substitute(L"*.txt", L"*.csv", from);
        from = substitute(L"[\"Parameter Name\"], [Row], 1", L"\"Intercept\", 1, 3", from);
        substitute(L"[\"Parameter Name\"], [Row], 1", L"\"Slope\", 2, 3", from);
    }
    write_text(script, utf8(program));
    const auto execution = run_script(project, script);
    check(execution.project_changed && execution.imports == 2 && execution.output.has_value(), "batch did not process both inputs");
    check(execution.project.tables.front().id == original_id &&
          execution.project.tables.front().at(3, 1).text == L"13" &&
          project.tables.front().at(0, 1).text == L"25", "batch did not preserve table bindings or caller state");
    const auto& rows = execution.output->rows;
    check(rows.size() == 3 && rows[0] == std::vector<std::wstring>{L"File Name", L"Intercept", L"Slope"},
          "batch headers do not match WTable declarations");
    check(rows[1][0] == L"a" && rows[2][0] == L"b", "batch file order or name variable mismatch");
    require_close(rows[1][1], 1., 1e-7);
    require_close(rows[1][2], 2., 1e-7);
    require_close(rows[2][1], 4., 1e-7);
    require_close(rows[2][2], 3., 1e-7);
    check(!std::filesystem::exists(output), "running a script prematurely wrote output");
    write_script_output(*execution.output);
    check(parse_delimited(read_text(output), L'\t') == rows, "batch file does not match the result");
    auto append = *execution.output;
    append.clear = false;
    write_script_output(append);
    check(parse_delimited(read_text(output), L'\t').size() == 5, "output append duplicated the header or dropped rows");

    write_text(b, "0,4,8,9\r\n");
    try {
        run_script(project, script);
        check(false, "oversized import was accepted");
    } catch (const std::runtime_error& error) {
        const std::string_view message(error.what());
        check(message.find("b.csv") != message.npos && message.find("Linha ") != message.npos,
              "missing file or command diagnostics after a batch error");
    }
    check(parse_delimited(read_text(output), L'\t').size() == 5 && project.tables.front().at(0, 1).text == L"25",
          "failed execution altered earlier output or caller state");

    write_text(script, "OpenOutput Numbers.csv\nTable CSV\nForEach 2\nWTable Number, %N\nWTable Sheet, %S\nNext\n");
    const auto numbered = run_script(project, script);
    check(!numbered.project_changed && numbered.output->rows[2] == std::vector<std::wstring>{L"2", t.name},
          "numeric loop variables do not match");
}

void test_monte_carlo(const std::filesystem::path* installed_sample = nullptr) {
    Project baseline;
    auto output = new_table(L"Monte Carlo", TableKind::column);
    output.id = baseline.id();
    baseline.tables.push_back(std::move(output));
    auto curve = new_table(L"Resposta esperada", TableKind::xy);
    curve.id = baseline.id();
    for (int i = 0; i <= 16; ++i) {
        const auto x = -3. + .375 * i;
        const auto y = 5. + 100 / (1 + std::pow(10., 1.15 * (.25 - x)));
        curve.rows.push_back({{number_text(x, 17)}, {number_text(y, 17)}, {}});
    }
    baseline.tables.push_back(curve);
    const auto simulation = add_simulation(baseline, curve.id, L"Amostra simulada", .2, 128u);
    const auto simulation_table = baseline.find_analysis(simulation)->table;
    baseline.analyses.push_back({baseline.id(), simulation_table, L"Ajuste log-dose",
                                 static_cast<unsigned>(Method::log_dose_response), {1}});
    const auto data = baseline.find_table(simulation_table);
    check(data->rows[0][0].text == curve.rows[0][0].text &&
          data->rows[0][1].text != curve.rows[0][1].text, "simulation did not preserve X or vary Y");
    const auto summary = analyze(*data, *baseline.find_analysis(simulation));
    check(summary.rows.size() == curve.rows.size() && summary.note.find(L"Semente 128") != summary.note.npos,
          "simulation result is not selectable as an analysis");
    constexpr std::size_t iterations = 500;
    std::wstring program = L"Table Prism 1 Clear\nForEach 500\nGoTo R 1\nRegenerate\nGoTo R 2\n"
                           L"WTable \"logEC50\", 3, 3\nWTable \"Hill\", 4, 3\nNext\n";
    if (installed_sample) {
        program = read_text(*installed_sample);
        const auto replace = [&](std::wstring_view from, std::wstring_view to, std::size_t start) {
            const auto pos = program.find(from, start);
            check(pos != program.npos, "installed Monte Carlo placeholder missing");
            program.replace(pos, from.size(), to);
            return pos + to.size();
        };
        auto pos = replace(L"[Number of simulations, say 500]", L"500", program.find(L"ForEach"));
        pos = replace(L"[\"Parameter Name\"], [Row], 1", L"\"logEC50\", 3, 3", pos);
        replace(L"[\"Parameter Name\"], [Row], 1", L"\"Hill\", 4, 3", pos);
    }
    WorkingFiles files;
    const auto source = files.path / L"first.graphium";
    const auto destination = files.path / L"Monte Carlo.graphium";
    const auto script = files.path / L"lote.pzc";
    save_project(source, baseline);
    write_text(script, utf8(program));
    const auto run = run_script(load_project(source), script, source);
    const auto& results = run.project.tables.front();
    check(run.simulations == iterations && run.wrote_table && !run.output && results.rows.size() == iterations &&
          results.columns[0].name == L"logEC50" && results.columns[1].name == L"Hill",
          "Monte Carlo script did not write one fit per simulation");
    check(results.at(0, 0).text != results.at(1, 0).text &&
          run.project.find_table(simulation_table)->transform->seed == 128u + iterations,
          "script did not regenerate random data before each fit");
    require_close(number_text(summarize(numeric_column(results, 0)).mean), .25, .004);
    require_close(number_text(summarize(numeric_column(results, 1)).mean), 1.15, .006);
    write_script_project(run, script, source, destination);
    const auto reopened = load_project(destination);
    check(reopened.tables.front().rows.size() == iterations &&
          reopened.find_table(simulation_table)->at(0, 1).text == run.project.find_table(simulation_table)->at(0, 1).text &&
          load_project(source).tables.front().rows.empty(), "saved Monte Carlo output changed the template or regenerated unpredictably");
}

void test_script_projects() {
    WorkingFiles work;
    const auto expect_failure = [&](const std::filesystem::path& script, std::optional<Project> project, const char* fragment,
                                    const char* reason) {
        try {
            run_script(std::move(project), script);
        } catch (const std::runtime_error& error) {
            check(std::string_view(error.what()).find(fragment) != std::string_view::npos, reason);
            return;
        }
        check(false, reason);
    };
    Project source;
    source.name = L"Origem";
    auto t = new_table(L"Curva", TableKind::xy);
    t.id = source.id();
    t.rows = {{{L"0"}, {L"1"}, {}}, {{L"1"}, {L"3"}, {}}, {{L"2"}, {L"5", true}, {}}, {{L"3"}, {L"7"}, {}}};
    source.tables.push_back(t);
    source.analyses.push_back({source.id(), t.id, L"Linear", static_cast<unsigned>(Method::linear), {1}});
    Graph first{source.id(), t.id, L"Dispersão"};
    Graph second{source.id(), t.id, L"Linha", PlotKind::line};
    source.graphs = {first, second};
    source.layouts.push_back({source.id(), L"Painel", 2, {first.id, second.id}});
    auto results = new_table(L"Resumo", TableKind::column);
    results.id = source.id();
    source.tables.push_back(results);
    save_project(work.path / L"origem.graphium", source);

    const auto script = work.path / L"exportar.pzc";
    write_text(script,
        "SetPath \".\"\nOpen \"origem.graphium\"\nGoTo G\nForEachSheet\n  ExportSVG \"%S.svg\"\n  ExportPNG \"%S\", 100, Clear\nNext\n"
        "GoTo L 1\nExportPNG painel.png 300\nExportJPG painel.jpeg RGB 100\nExportBMP painel.bmp 100\n"
        "ExportTIF painel.tiff 100 RGBhi\nGoTo D 1\nExportTable dados.csv\nGoTo R 1\nExportTable resultado\n"
        "Table Prism 2 Clear\nWTable Intercepto, 1, 3\nWTable Inclinação, 2, 3\nEndTable\n"
        "SetProjectName \"Lote %S\"\nGoTo G 1\nSetGraphTitle \"Curva recortada\"\nSetAxisTitle Y \"Resposta\"\n"
        "SetAxisLimits X top 2.5\nSetAxisLimits X segment 0 bottom 0.5\nSetAxisLimits X interval 0.5\n"
        "SetAxisLimits Y top 9\nSave \"copia.graphium\"\nClose\n");
    auto exported = run_script(std::nullopt, script);
    check(!exported.project_open && !exported.active_project && exported.exports == 10 && exported.files.size() == 11,
          "script did not record each figure, table and project");
    check(!std::filesystem::exists(work.path / L"copia.graphium") && !std::filesystem::exists(work.path / L"Linha.svg"),
          "running a script wrote files before publication");
    write_script_files(exported);
    const std::array raster_files{
        std::pair{L"painel.jpeg", &Gdiplus::ImageFormatJPEG},
        std::pair{L"painel.bmp", &Gdiplus::ImageFormatBMP},
        std::pair{L"painel.tiff", &Gdiplus::ImageFormatTIFF}};
    for (const auto& [name, format] : raster_files) {
        Gdiplus::Bitmap image((work.path / name).c_str());
        GUID actual{};
        check(image.GetRawFormat(&actual) == Gdiplus::Ok && IsEqualGUID(actual, *format) &&
              image.GetWidth() == 625 && image.GetHeight() == 396 &&
              std::abs(image.GetHorizontalResolution() - 100) < 1.,
              "script raster export has the wrong format, dimensions or resolution");
    }
    for (auto name : {L"Dispersão.svg", L"Linha.svg"}) {
        check(read_text(work.path / name).find(L"<svg") != std::wstring::npos, "ForEachSheet did not export each graph as SVG");
    }
    check(std::filesystem::file_size(work.path / L"Dispersão.png") > 64 && std::filesystem::file_size(work.path / L"painel.png") >
          std::filesystem::file_size(work.path / L"Linha.png"), "PNG exports are missing or ignore the resolution");
    const auto data = parse_delimited(read_text(work.path / L"dados.csv"), L',');
    check(data.size() == 5 && data[3][1] == L"5*", "ExportTable did not mark excluded values in the data table");
    const auto fit = parse_delimited(read_text(work.path / L"resultado.txt"), L'\t');
    check(fit.size() >= 3, "ExportTable did not write the analysis result");
    require_close(fit[1][2], 1., 1e-7);
    require_close(fit[2][2], 2., 1e-7);
    const auto copy = load_project(work.path / L"copia.graphium");
    check(copy.name == L"Lote Linear" && copy.tables[1].rows.size() == 1 && copy.tables[1].columns[1].name == L"Inclinação",
          "Save did not keep the project name or the table written by the script");
    const auto& edited_graph = copy.graphs.front();
    check(edited_graph.title == L"Curva recortada" && edited_graph.ylabel == L"Resposta" &&
          edited_graph.x_range && edited_graph.x_range->lower == .5 && edited_graph.x_range->upper == 2.5 &&
          edited_graph.x_range->interval == .5 && edited_graph.y_range && !edited_graph.y_range->lower &&
          edited_graph.y_range->upper == 9., "script axis settings did not survive reopening");
    const auto clipped = draw_graph(copy, edited_graph, 800, 500);
    check(std::ranges::any_of(clipped.shapes, [](const auto& shape) {
        return shape.kind == Shape::Kind::text && shape.text == L"2.5";
    }), "manual axis interval did not produce the expected tick");
    write_text(script, "Open origem.graphium\nGoTo D 1\nDuplicateFamily \"Lote B \" Clear\n"
                       "DuplicateDataTable Clear\nSave copia.graphium\nClose\n");
    const auto duplicates = run_script(std::nullopt, script);
    write_script_files(duplicates);
    const auto repeated = load_project(work.path / L"copia.graphium");
    check(repeated.tables.size() == 4 && repeated.tables[2].name == L"Lote B Curva" &&
          repeated.tables[2].rows.empty() && repeated.tables[3].rows.empty() &&
          repeated.analyses.size() == 2 && repeated.analyses.back().table == repeated.tables[2].id &&
          repeated.graphs.size() == 4 && repeated.graphs.back().table == repeated.tables[2].id &&
          repeated.layouts.back().graphs.back() == repeated.graphs.back().id,
          "script did not copy the graph and analysis family or isolate the table-only copy");
    save_project(work.path / L"copia.graphium", copy);
    check(load_project(work.path / L"origem.graphium").tables[1].rows.empty(), "Save with a new name changed the source project");

    write_text(script, "Open copia.graphium\nTable Prism 2 Clear\nWTable N, 1\nEndTable\nClose\n");
    expect_failure(script, std::nullopt, "Save", "Close discarded a table written by the script");

    write_text(script, "GoTo D 2\nTable Prism 2\nWTable Valor, 42\nNext Row\nEndTable\nSave\nOpen copia.graphium\nGoTo G 2\n");
    auto model = load_project(work.path / L"origem.graphium");
    auto chained = run_script(model, script, work.path / L"origem.graphium");
    check(chained.project_open && !chained.unsaved_table && chained.wrote_table && chained.active_project &&
          chained.active_project->name == L"Lote Linear" && chained.active_saved,
          "script did not track the received project and the project opened later");
    write_script_files(chained);
    check(load_project(work.path / L"origem.graphium").tables[1].at(0, 0).text == L"42", "Save without a name did not use the received project file");

    write_text(script, "GoTo G\nForEachSheet\nClose\nNext\n");
    expect_failure(script, model, "ForEachSheet", "Close was allowed inside ForEachSheet");
    write_text(script, "Open origem.graphium\nSave outro.pzc\n");
    expect_failure(script, std::nullopt, "graphium", "Save accepted a destination that is not a Graphium project");
    write_text(script, "Open origem.graphium\nSave exportar.pzc\n");
    expect_failure(script, std::nullopt, "conflita", "Save accepted the script itself as destination");
    write_text(script, "Open origem.graphium\nGoTo L 1\nExportPNG a.png 150\n");
    expect_failure(script, std::nullopt, "dpi", "ExportPNG accepted an unsupported resolution");
    write_text(script, "GoTo D 1\nExportPNG d.png\n");
    expect_failure(script, std::nullopt, "Open", "a script without a project accepted a sheet command");

    auto grouped = new_table(L"Réplicas", TableKind::grouped);
    grouped.id = model.id();
    model.tables.push_back(std::move(grouped));
    write_text(script, "GoTo D 1\r\nClearTable\r\nInsertData 0,0\r\n <DATA>\r\n"
                       "Tempo\t\"A, tratado\"\tControle\r\n1\t2,75\t3\r\n2\t\t5\r\n </data>\r\n"
                       "InsertData 2,1\n<Data>\n4\n</Data>\n"
                       "GoTo D 3\nInsertData 1,-1\n<Data>\nAntes\nDepois\n</Data>\n"
                       "InsertData 1,2,2\n<Data>\n7\n8\n</Data>\n");
    const auto inline_data = run_script(model, script);
    const auto& xy = inline_data.project.tables.front();
    const auto& replicates = inline_data.project.tables.back();
    check(xy.columns[1].name == L"A, tratado" && xy.at(0, 0).text == L"1" &&
          xy.at(0, 1).text == L"2,75" && xy.at(1, 1).text == L"4" && xy.at(1, 2).text == L"5" &&
          replicates.at(1, 0).text == L"Depois" && replicates.at(1, 4).text == L"8",
          "InsertData lost tabular values, headings, row labels or subcolumn positions");
    write_text(script, "InsertData\n<Data>\n1,2\n");
    expect_failure(script, model, "Falta </Data>", "unterminated data block was accepted");
}

void test_pzfx_export() {
    Project project;
    auto xy = new_table(L"Curva XY", TableKind::xy);
    xy.id = project.id();
    xy.rows = {{{L"1"}, {L"10"}, {}}, {{L"2"}, {L"20", true}, {}}};
    project.tables.push_back(xy);

    auto grouped = new_table(L"Grupos", TableKind::grouped);
    grouped.id = project.id();
    grouped.columns.resize(1);
    grouped.add_column({L"Trat · 1", Role::value, L"Trat"});
    grouped.add_column({L"Trat · 2", Role::value, L"Trat"});
    grouped.rows = {{{L"Linha 1"}, {L"5"}, {L"7"}}};
    project.tables.push_back(grouped);

    auto surv = new_table(L"Sobrevivência", TableKind::survival);
    surv.id = project.id();
    surv.rows = {{{L"10"}, {L"1"}, {}}, {{L"20"}, {L"0"}, {}}};
    project.tables.push_back(surv);

    WorkingFiles work;
    const auto file = work.path / L"export.pzfx";
    export_prism_xml(file, project);
    const auto imported = import_prism(file);
    check(imported.size() == 3, "PZFX export did not preserve all tables");
    check(imported[0].kind == TableKind::xy && imported[0].at(1, 1).excluded && imported[0].at(1, 1).text == L"20",
          "PZFX export lost XY table or excluded flag");
    check(imported[1].kind == TableKind::grouped && imported[1].columns.size() == 3 &&
          imported[1].at(0, 0).text == L"Linha 1" && imported[1].at(0, 2).text == L"7",
          "PZFX export lost grouped subcolumns or row labels");
    check(imported[2].kind == TableKind::survival && imported[2].at(1, 1).text == L"0",
          "PZFX export lost survival table");
}

void test_graph_styles() {
    Project project;
    auto t = new_table(L"Estilos", TableKind::xy);
    t.id = project.id();
    t.rows = {{{L"1"}, {L"2"}, {L"4"}}, {{L"2"}, {L"4"}, {L"8"}}, {{L"3"}, {L"6"}, {L"12"}}};
    project.tables.push_back(t);
    Graph g{project.id(), t.id, L"Okabe-Ito sem grade", PlotKind::line};
    g.palette = ColorScheme::okabe_ito;
    g.grid = false;
    project.graphs.push_back(g);

    WorkingFiles work;
    const auto path = work.path / L"styled.graphium";
    save_project(path, project);
    const auto reopened = load_project(path);
    check(reopened.graphs.front().palette == ColorScheme::okabe_ito && !reopened.graphs.front().grid,
          "graph palette or grid setting did not persist");
    const auto fig = draw_graph(reopened, reopened.graphs.front(), 800, 500);
    check(std::ranges::any_of(fig.shapes, [](const auto& s) { return s.color == RGB(0, 114, 178); }),
          "Okabe-Ito palette color was not rendered");
    export_svg(work.path / L"styled.svg", fig);
    check(read_text(work.path / L"styled.svg").find(L"rgb(0,114,178)") != std::wstring::npos,
          "SVG export did not emit Okabe-Ito color");
}

void test_linked_transformations() {
    Project project;
    auto source = new_table(L"Doses", TableKind::xy);
    source.id = project.id();
    source.columns = {{L"Dose", Role::x}, {L"A · 1", Role::value, L"A"}, {L"A · 2", Role::value, L"A"},
                      {L"A · DP", Role::auxiliary, L"A"}, {L"A · n", Role::auxiliary, L"A"}};
    source.rows = {{{L"0"}, {L"2"}, {L"1000", true}, {L"3"}, {L"4"}},
                   {{L"10"}, {L"4"}, {L"8"}, {L"2"}, {L"5"}},
                   {{L"100"}, {L"6"}, {L"10"}, {L"4"}, {L"6"}}};
    const auto source_id = source.id;
    project.tables.push_back(std::move(source));
    Table logged;
    logged.id = project.id();
    logged.name = L"Log da dose";
    logged.transform = TableTransform{source_id, TransformOperation::log10, TransformTarget::x, 1};
    const auto logged_id = logged.id;
    project.tables.push_back(std::move(logged));
    Table normalized;
    normalized.id = project.id();
    normalized.name = L"Percentual inicial";
    normalized.transform = TableTransform{logged_id, TransformOperation::percent_first, TransformTarget::values, 1};
    const auto derived_id = normalized.id;
    project.tables.push_back(std::move(normalized));
    project.refresh_transforms();

    const auto& log = project.tables[1];
    check(log.at(0, 0).text.empty() && log.transform_status.find(L"1 valor sem resultado") != log.transform_status.npos,
          "logarithm did not mark zero as undefined");
    require_close(log.at(1, 0).text, 1., 1e-8);
    require_close(log.at(2, 0).text, 2., 1e-8);
    check(log.at(0, 3).text == L"3" && project.tables.front().at(0, 0).text == L"0",
          "transform changed unrelated summaries or source values");
    const auto& derived = project.tables.back();
    require_close(derived.at(1, 2).text, 400., 1e-8);
    check(derived.at(0, 2).excluded && derived.at(0, 3).text.empty() && derived.at(0, 4).text == L"4",
          "normalization did not preserve exclusions or identify non-convertible auxiliaries");
    const auto stats = calculate(derived, Method::describe, {2});
    require_close(stats.rows[0][2], 450., 1e-8);

    project.tables.front().edit(0, 1).text = L"4";
    project.refresh_transforms();
    require_close(project.tables.back().at(1, 2).text, 200., 1e-8);
    project.tables[1].transform = TableTransform{source_id, TransformOperation::scale, TransformTarget::values, -2};
    project.refresh_transforms();
    require_close(project.tables[1].at(1, 3).text, 4., 1e-8);
    require_close(project.tables.back().at(1, 2).text, 200., 1e-8);

    const auto analysis_id = project.id(), graph_id = project.id();
    project.analyses.push_back({analysis_id, derived_id, L"Resumo", static_cast<unsigned>(Method::describe), {2}});
    project.graphs.push_back({graph_id, derived_id, L"Transformação", PlotKind::scatter});
    project.layouts.push_back({project.id(), L"Figura", 1, {graph_id}});
    {
        auto doubled = project;
        const auto copy = doubled.duplicate_table(source_id, true, L"Lote 2 ");
        check(doubled.tables[4].transform->source == copy &&
              doubled.tables.back().transform->source == doubled.tables[4].id &&
              doubled.graphs.back().table == doubled.tables.back().id,
              "copied transform chain still refers to the original tables");
        doubled.tables[3].edit(0, 2).text = L"9";
        doubled.refresh_transforms();
        check(doubled.tables.front().at(0, 2).text == L"1000", "editing the copy changed the original data");
    }
    WorkingFiles files;
    const auto artifact = files.path / L"first.graphium";
    save_project(artifact, project);
    auto opened = load_project(artifact);
    check(opened.tables.back().transform->source == logged_id, "transform link did not survive reopening");
    require_close(opened.tables.back().at(1, 2).text, 200., 1e-8);
    opened.remove_column(opened.tables.front(), 1);
    check(opened.analyses.front().columns.front() == 1 && opened.tables.back().columns.size() == 4,
          "removing a source column did not remap dependent analyses");
    opened.remove_column(opened.tables.front(), 1);
    check(opened.analyses.empty(), "analysis referencing a removed derived column survived");
    opened.remove_table(source_id);
    check(opened.tables.empty() && opened.graphs.empty() && opened.layouts.front().graphs.empty(),
          "removing the source did not remove dependent objects");
}

void test_legacy_project() {
    WorkingFiles work;
    const auto path = work.path / L"legacy.graphium";
    for (const auto version : {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11}) {
        const bool equation = version == 7 || version == 8;
        std::string old = (version < 10 ? "GRAPHM0" : "GRAPHM") + std::to_string(version);
        const auto integer = [&](unsigned n) {
            for (int shift = 0; shift < 32; shift += 8) old.push_back(static_cast<char>(n >> shift));
        };
        const auto text = [&](std::string_view value) { integer(static_cast<unsigned>(value.size())); old += value; };
        text("Legacy"); integer(4); integer(1);
        integer(1); text("Table"); integer(equation ? 0 : 1); text("");
        if (version >= 2) integer(0);
        integer(equation ? 2 : 1);
        if (equation) { text("X"); integer(1); text(""); }
        text("Values"); integer(0); text("");
        if (equation) {
            integer(2); text("1"); integer(0); text("7"); integer(0);
            text("2"); integer(0); text("14"); integer(0);
        } else {
            integer(1); text("7"); integer(0);
        }
        integer(1); integer(2); integer(1); text("Analysis");
        const auto method = equation ? Method::custom_curve : version == 9 ? Method::p_values :
                            version >= 10 ? Method::frequency_distribution : Method::describe;
        integer(static_cast<unsigned>(method));
        integer(1); integer(equation ? 1 : 0); text("0");
        if (version >= 3) integer(0);
        if (version >= 4) {
            integer(0);
            for (int i = 0; i < 4; ++i) integer(0);
        }
        if (version >= 7) {
            integer(equation);
            if (equation) {
                text("Y=K*X");
                if (version >= 8) { integer(0); text("0"); }
                integer(1);
                text("K"); text("1"); integer(0); integer(0); integer(0); integer(0);
            }
        }
        if (version == 9) {
            integer(1); integer(static_cast<unsigned>(ComparisonTest::sidak)); integer(0); integer(0);
            text("0.025"); integer(1); integer(0); integer(0);
        }
        if (version >= 10) {
            integer(0);
            integer(1); integer(1); integer(1); integer(1); integer(0);
            text("2"); text("6"); integer(1); text("8"); integer(0);
        }
        const auto kind = equation ? PlotKind::scatter : version == 6 ? PlotKind::boxplot :
                          version == 11 ? PlotKind::violin : PlotKind::dots;
        integer(1); integer(3); integer(1); text("Graph"); integer(static_cast<unsigned>(kind));
        text(""); text(""); integer(0); integer(1); integer(0); integer(0); integer(0);
        if (version == 6) { integer(static_cast<unsigned>(Whiskers::tukey)); integer(1); }
        if (version == 11) {
            integer(static_cast<unsigned>(ViolinSmoothing::heavy));
            integer(static_cast<unsigned>(ViolinLine::dashed));
            integer(static_cast<unsigned>(ViolinLine::dotted));
            integer(1); integer(1);
        }
        integer(0);
        write_text(path, old);
        const auto loaded = load_project(path);
        check(loaded.tables.size() == 1 && !loaded.tables.front().transform &&
              loaded.tables.front().at(0, equation ? 1 : 0).text == L"7" &&
              loaded.analyses.front().shared_parameters == 0 &&
              loaded.analyses.front().weighting == FitWeighting::uniform &&
              loaded.graphs.front().kind == kind &&
              loaded.graphs.front().whiskers == (version == 6 ? Whiskers::tukey : Whiskers::min_max) &&
              loaded.graphs.front().box_mean == (version == 6) &&
              loaded.analyses.front().frequency.has_value() == (version >= 10),
              "legacy project could not be read");
        if (equation) {
            check(loaded.analyses.front().equation->type == EquationType::explicit_value,
                  "older equations did not default to explicit");
            require_close(fitted_term(analyze(loaded.tables.front(), loaded.analyses.front()), L"K")[2], 7., 1e-6);
        }
        if (version == 9) {
            check(loaded.analyses.front().comparisons->test == ComparisonTest::sidak &&
                  loaded.analyses.front().comparisons->alpha == .025,
                  "version 9 comparison options changed");
        }
        if (version >= 10) {
            const auto result = analyze(loaded.tables.front(), loaded.analyses.front());
            check(result.rows == TextRows{{L"6", L"0"}, {L"8", L"1"}}, "version 10 frequency settings changed");
        }
        if (version == 11) {
            const auto& violin = loaded.graphs.front().violin;
            check(violin.smoothing == ViolinSmoothing::heavy && violin.median == ViolinLine::dashed &&
                  violin.quartiles == ViolinLine::dotted && violin.filled && violin.points,
                  "version 11 violin settings changed");
        }
    }
}

void test_numerically_solved_equations() {
    const std::array coordinates{-1., 0., 0., 2., 5.};
    const Equation forced(L"Rate = K*X\nY' = Rate + 0*Y[0]", EquationType::differential, 2.);
    const std::array initial{.3, 1.5};
    check(forced.parameters() == std::vector<std::wstring>{L"K", L"Y[0]"},
          "differential equation did not identify its initial ordinate");
    const auto integrated = forced.values(coordinates, initial);
    for (std::size_t i = 0; i < coordinates.size(); ++i) {
        const auto expected = initial[1] + initial[0] / 2 * (coordinates[i] * coordinates[i] - 4);
        check(std::abs(integrated[i] - expected) < 1e-9, "differential integration mismatch");
    }
    const Equation unsolvable(L"Y = Y + K", EquationType::implicit_value);
    check(std::isnan(unsolvable.value(1, std::span(initial).first(1))), "implicit solver reported a nonexistent root");
    const Equation branches(L"Y=Y+SQR(Y)-A-X", EquationType::implicit_value);
    const std::array domain{0., 0., 1., 3.}, seeds{-2., 2., 2., 2.};
    const auto branch = branches.values(domain, std::span(initial).first(1), seeds);
    for (std::size_t i = 0; i < domain.size(); ++i) {
        check(std::abs(branch[i] + std::sqrt(initial[0] + domain[i])) < 1e-9,
              "implicit solver did not follow the same branch at increasing or repeated X");
    }

    Project project;
    auto implicit = new_table(L"Ligação implícita", TableKind::xy);
    implicit.id = project.id();
    constexpr double kd = 1.3;
    const auto bound = [](double x, double b) {
        const auto sum = kd + x + b;
        return 2 * b * x / (sum + std::sqrt(sum * sum - 4 * b * x));
    };
    for (const auto x : {0., .25, .5, 1., 1.5, 2.2, 3.5, 5., 8., 13., 21.}) {
        implicit.rows.push_back({{number_text(x, 17)}, {number_text(bound(x, 2.2), 17)},
                                 {number_text(bound(x, 4.1), 17)}});
    }
    Analysis binding{project.id(), implicit.id, L"Ligação", static_cast<unsigned>(Method::custom_curve), {1, 2}};
    binding.equation = UserEquation{L"Free=X-Y\nY=B*Free/(Kd+Free)",
        {{L"B", 1., StartBasis::ymax}, {L"Kd", 2., StartBasis::constant, ParameterMode::shared, 0.1, 6.}},
        EquationType::implicit_value};
    const auto bound_fit = analyze(implicit, binding);
    require_close(fitted_term(bound_fit, L"Kd")[2], kd, 1e-6);
    require_close(fitted_term(bound_fit, L"B")[2], 2.2, 1e-6);
    check(bound_fit.curves.size() == 2, "implicit fit did not generate both curves");
    for (const auto& point : bound_fit.curves[1].points) {
        check(std::abs(point.y - bound(point.x, 4.1)) < 1e-6, "implicit fitted curve used a different root");
    }

    auto ode = new_table(L"Crescimento logístico", TableKind::xy);
    ode.id = project.id();
    constexpr double x0 = 2., rate = .51, capacity = 12.;
    const auto logistic = [](double x, double y0) {
        return capacity / (1 + (capacity / y0 - 1) * std::exp(-rate * (x - x0)));
    };
    for (const auto x : {9., 8., 5.5, 3., 2., 2., 0., -2., -3.}) {
        ode.rows.push_back({{number_text(x, 17)}, {number_text(logistic(x, 2.5), 17)},
                            {number_text(logistic(x, 5.), 17)}});
    }
    Analysis growth{project.id(), ode.id, L"Crescimento", static_cast<unsigned>(Method::custom_curve), {1, 2}};
    growth.weighting = FitWeighting::fitted_y_squared;
    growth.equation = UserEquation{L"Y'=k*Y*(1-Y/L)",
        {{L"k", .3, StartBasis::constant, ParameterMode::shared, .1, 2.},
         {L"L", capacity, StartBasis::constant, ParameterMode::fixed}, {L"Y[0]", 4.}},
        EquationType::differential, x0};
    const auto growth_fit = analyze(ode, growth);
    require_close(fitted_term(growth_fit, L"k")[2], rate, 1e-6);
    require_close(fitted_term(growth_fit, L"Y[0]")[2], 2.5, 1e-6);
    for (const auto& point : growth_fit.curves[1].points) {
        check(std::abs(point.y - logistic(point.x, 5.)) < 1e-6, "differential fitted curve mismatch");
    }
    auto fixed_ordinate = growth;
    fixed_ordinate.columns = {2};
    fixed_ordinate.equation->parameters[0].mode = ParameterMode::independent;
    fixed_ordinate.equation->parameters[2] = {L"Y[0]", 5., StartBasis::constant, ParameterMode::fixed};
    const auto fixed_fit = analyze(ode, fixed_ordinate);
    require_close(fitted_term(fixed_fit, L"k")[2], rate, 1e-6);
    require_close(fitted_term(fixed_fit, L"Y[0] (fixo)")[2], 5., 1e-7);
    project.tables = {implicit, ode};
    project.analyses = {binding, growth};
    WorkingFiles work;
    const auto path = work.path / L"numerical-models.graphium";
    save_project(path, project);
    const auto reopened = load_project(path);
    check(reopened.analyses[0].equation->type == EquationType::implicit_value &&
          reopened.analyses[1].equation->type == EquationType::differential &&
          reopened.analyses[1].equation->x0 == x0 &&
          analyze(reopened.tables[1], reopened.analyses[1]).rows == growth_fit.rows,
          "custom equation type or integration origin was lost after reopening");
}

void test_custom_equations() {
    const Equation syntax(L"; teste\r\nT = A*X + \\\r\n  a\r\nY = IF(X>0 AND NOT(X>2), T + LOG(10), -X^2); ramo");
    const std::array arguments{2.};
    check(syntax.parameters() == std::vector<std::wstring>{L"A"} &&
          syntax.value(2., arguments) == 7. && syntax.value(-3., arguments) == -9., "equation syntax mismatch");
    const Equation lazy(L"Y=IF(X>0, K*LN(X), K)");
    check(lazy.value(-1., arguments) == 2. && lazy.value(1., arguments) == 0., "IF evaluated an inactive branch");
    const Equation cumulative(L"Y=ZDIST(X)");
    check(cumulative.value(0., {}) == .5 &&
          std::abs(cumulative.value(-1., {}) - .158655253931457) < 1e-14, "ZDIST did not evaluate the standard normal CDF");
    for (const auto* invalid : {L"Y=UNRECOGNIZED(X)", L"A=B\nB=X\nY=A", L"Y=X\nT=X", L"Y=IF(X,1)"}) {
        bool rejected = false;
        try { Equation bad(invalid); }
        catch (const std::runtime_error&) { rejected = true; }
        check(rejected, "invalid equation was accepted");
    }

    Project project;
    auto table = new_table(L"Cinética sintética", TableKind::xy);
    table.id = project.id();
    const std::array noise1{.04, -.03, .02, -.01, 0., .03, -.02, .01, .02, -.03, .01, -.02};
    const std::array noise2{-.02, .01, -.02, .02, -.01, .04, -.03, .01, 0., -.03, .02, .01};
    for (std::size_t i = 0; i < noise1.size(); ++i) {
        const auto decay = std::exp(-.37 * i);
        table.rows.push_back({{std::to_wstring(i)}, {number_text(.8 + 4 * decay + noise1[i], 17)},
                              {number_text(2.2 + 8.5 * decay + noise2[i], 17)}});
    }
    Analysis analysis{project.id(), table.id, L"Equação", static_cast<unsigned>(Method::custom_curve), {1, 2}};
    analysis.equation = UserEquation{L"eX = EXP(-k*X)\r\nY = C + A*eX",
        {{L"k", .18, StartBasis::constant, ParameterMode::shared, .05, 1.5},
         {L"C", .8, StartBasis::ymin}, {L"A", 1., StartBasis::ymax}}};
    const auto global = analyze(table, analysis);
    require_close(fitted_term(global, L"k")[2], .36932647, 1e-6);
    require_close(fitted_term(global, L"SQ residual global")[2], .01079525717, 1e-8);
    require_close(fitted_term(global, L"gl numerador do teste F")[2], 1., 1e-7);
    check(global.curves.size() == 2 && global.curves.front().points.size() == 151, "custom curves were not generated");

    auto limited = analysis;
    limited.equation->parameters[0].upper = .25;
    const auto boundary = analyze(table, limited);
    require_close(fitted_term(boundary, L"k (limite)")[2], .25, 1e-8);
    require_close(fitted_term(boundary, L"SQ residual global")[2], 1.761192125, 1e-6);
    check(fitted_term(boundary, L"Comparação F")[2] == L"Ajuste no limite",
          "likelihood boundary was not identified");

    auto individual = analysis;
    individual.columns = {1};
    individual.equation->parameters[0].mode = ParameterMode::independent;
    individual.equation->parameters[1] = {L"C", .8, StartBasis::constant, ParameterMode::fixed};
    const auto fixed = analyze(table, individual);
    require_close(fitted_term(fixed, L"C (fixo)")[2], .8, 1e-7);
    require_close(fitted_term(fixed, L"k")[2], .37186435, 1e-6);
    require_close(fitted_term(fixed, L"A")[2], 4.021814, 1e-6);
    check(number(fitted_term(fixed, L"k")[6]).has_value(), "custom regression did not report an error estimate");

    auto polynomial = table;
    for (int i = 0; i < static_cast<int>(polynomial.rows.size()); ++i) {
        const auto x = (i - 5) / 5.;
        const auto y = .42 - .30 * x + .2 * x * x + .11 * std::pow(x, 3) - .03 * std::pow(x, 4);
        polynomial.rows[i][0] = {number_text(x, 17)};
        polynomial.rows[i][1] = {number_text(y, 17)};
    }
    individual.equation = UserEquation{L"Y=P0+P1*X+P2*SQR(X)+P3*X^3+P4*X^4",
                                      {{L"P0", 0.}, {L"P1", 0.}, {L"P2", 0.}, {L"P3", 0.}, {L"P4", 0.}}};
    const auto five = analyze(polynomial, individual);
    require_close(fitted_term(five, L"P4")[2], -.03, 1e-6);

    project.tables.push_back(table);
    project.analyses.push_back(analysis);
    project.graphs.push_back({project.id(), table.id, L"Curvas", PlotKind::scatter,
                              L"X", L"Y", ErrorBars::none, true, false, false, analysis.id});
    WorkingFiles work;
    const auto path = work.path / L"custom-equation.graphium";
    save_project(path, project);
    const auto opened = load_project(path);
    check(opened.analyses[0].equation && opened.analyses[0].equation->definition == analysis.equation->definition &&
          opened.analyses[0].equation->parameters[0].upper == 1.5 &&
          analyze(opened.tables[0], opened.analyses[0]).rows == global.rows, "custom model settings were lost");
    const auto figure = draw_graph(opened, opened.graphs[0], 800, 500);
    check(figure.shapes.size() > 300, "custom curve was not linked to the saved graph");
}

void test_boxplots() {
    Project project;
    auto table = new_table(L"Amostra", TableKind::column);
    table.id = project.id();
    table.columns.resize(1);
    for (int i = 1; i <= 9; ++i) table.rows.push_back({{std::to_wstring(i)}});
    table.rows.push_back({{L"100"}});
    table.rows.push_back({{L"-999", true}});
    table.rows.push_back({{L""}});
    project.tables.push_back(table);
    Graph graph{project.id(), table.id, L"Quartis", PlotKind::boxplot};
    graph.legend = false;
    graph.whiskers = Whiskers::tukey;
    graph.box_mean = true;
    const auto count_shape = [](const Figure& f, Shape::Kind kind) {
        return std::count_if(f.shapes.begin(), f.shapes.end(), [kind](const auto& shape) { return shape.kind == kind; });
    };
    const auto tukey = draw_graph(project, graph, 800, 500);
    check(count_shape(tukey, Shape::Kind::box) == 1 && count_shape(tukey, Shape::Kind::dot) == 1,
          "Tukey box plot did not isolate its outlier");
    const auto rect = std::find_if(tukey.shapes.begin(), tukey.shapes.end(),
                                   [](const auto& shape) { return shape.kind == Shape::Kind::box; });
    const auto ordinate = [](double y) { return 440. - (y + 4.94) * 385. / 110.88; };
    check(std::abs(rect->y - ordinate(8.25)) < 1e-6 && std::abs(rect->b - ordinate(2.75)) < 1e-6,
          "box plot used incorrect quartiles");
    check(std::any_of(tukey.shapes.begin(), tukey.shapes.end(), [&](const auto& shape) {
        return shape.kind == Shape::Kind::line && std::abs(shape.y - ordinate(9.)) < 1e-6 && shape.y == shape.b;
    }), "Tukey upper whisker did not reach the last inlier");
    graph.whiskers = Whiskers::p10;
    const auto percentiles = draw_graph(project, graph, 800, 500);
    check(count_shape(percentiles, Shape::Kind::dot) == 2 &&
          std::any_of(percentiles.shapes.begin(), percentiles.shapes.end(), [&](const auto& shape) {
              return shape.kind == Shape::Kind::line && std::abs(shape.y - ordinate(90.9)) < 1e-6 && shape.y == shape.b;
          }), "percentile whiskers or outside points were incorrect");
    graph.whiskers = Whiskers::all_points;
    const auto all = draw_graph(project, graph, 800, 500);
    check(count_shape(all, Shape::Kind::dot) == 10, "all-points box plot included missing or excluded data");

    auto grouped = new_table(L"Grupos", TableKind::grouped);
    grouped.id = project.id();
    grouped.rows = {{{L"T1"}, {L"1"}, {L"2"}, {L"3"}, {L"4"}},
                    {{L"T2"}, {L"5"}, {L"6"}, {L""}, {L""}}};
    project.tables.push_back(grouped);
    graph.table = grouped.id;
    graph.log_y = true;
    project.graphs.push_back(graph);
    project.layouts.push_back({project.id(), L"Painel", 1, {graph.id}});
    WorkingFiles work;
    const auto path = work.path / L"boxplot.graphium";
    save_project(path, project);
    const auto restored = load_project(path);
    check(restored.graphs.front().kind == PlotKind::boxplot &&
          restored.graphs.front().whiskers == Whiskers::all_points &&
          restored.graphs.front().box_mean, "box plot settings were not persisted");
    const auto layout = draw_layout(restored, restored.layouts.front(), 900, 580);
    check(count_shape(layout, Shape::Kind::dot) == 6 && count_shape(layout, Shape::Kind::box) >= 3,
          "grouped box plots did not render in the layout");
    export_svg(work.path / L"boxplot.svg", layout);
    export_png(work.path / L"boxplot.png", layout);
    check(read_text(work.path / L"boxplot.svg").find(L"<circle ") != std::wstring::npos &&
          std::filesystem::file_size(work.path / L"boxplot.png") > 64, "box plot export failed");
}

void test_violin_plots() {
    using K = Shape::Kind;
    Project project;
    auto column = new_table(L"Modos", TableKind::column);
    column.id = project.id();
    column.columns.resize(1);
    for (auto value : {-3., -2.8, -2.7, 2.7, 2.8, 3.}) column.rows.push_back({{number_text(value)}});
    column.rows.push_back({{L"50", true}});
    project.tables.push_back(column);
    Graph graph{project.id(), column.id, L"Duas concentrações", PlotKind::violin};
    graph.legend = false;
    const std::array expected{.0318455, .690746, 1.};
    for (std::size_t i = 0; i < expected.size(); ++i) {
        graph.violin.smoothing = static_cast<ViolinSmoothing>(i);
        const auto figure = draw_graph(project, graph, 800, 560);
        const auto polygon = std::find_if(figure.shapes.begin(), figure.shapes.end(), [](const auto& shape) {
            return shape.kind == K::polygon;
        });
        check(polygon != figure.shapes.end() && polygon->fill.has_value(), "filled violin was not rendered");
        const auto& path = polygon->path;
        const auto center = (path.front().x + path.back().x) / 2.;
        const auto mid_y = (path.front().y + path[path.size() / 2 - 1].y) / 2.;
        auto max_half_width = 0., middle = 0.;
        for (std::size_t j = 0; j < path.size() / 2; ++j) {
            const auto& opposite = path[path.size() - j - 1];
            check(std::abs(path[j].x + opposite.x - 2. * center) < 1e-7 && path[j].y == opposite.y,
                  "violin density is not mirrored");
            max_half_width = std::max(max_half_width, center - path[j].x);
            if (std::abs(path[j].y - mid_y) < 1e-7) middle = center - path[j].x;
        }
        check(std::abs(middle / max_half_width - expected[i]) < 1e-4, "kernel density did not match the numerical reference");
    }
    graph.violin.points = true;
    graph.violin.filled = false;
    graph.violin.quartiles = ViolinLine::hidden;
    graph.violin.median = ViolinLine::dotted;
    project.graphs.push_back(graph);
    project.layouts.push_back({project.id(), L"Comparação", 2, {graph.id, graph.id}});

    WorkingFiles files;
    const auto path = files.path / L"first.graphium";
    save_project(path, project);
    const auto reopened = load_project(path);
    const auto& state = reopened.graphs.front().violin;
    check(state.smoothing == ViolinSmoothing::heavy && !state.filled && state.points &&
          state.quartiles == ViolinLine::hidden && state.median == ViolinLine::dotted, "violin format did not survive reopening");
    const auto combined = draw_layout(reopened, reopened.layouts.front(), 1200, 700);
    std::vector<double> locations;
    std::size_t dots = 0;
    for (const auto& shape : combined.shapes) {
        if (shape.kind == K::polygon) {
            check(!shape.fill.has_value(), "unfilled violin should have only a border");
            locations.push_back(shape.path.front().x);
        }
        if (shape.kind == K::dot) ++dots;
    }
    check(locations.size() == 2 && std::abs(locations[1] - locations[0] - 600.) < 1e-8 && dots == 12,
          "violin panel coordinates, remaining observations, or point overlay mismatch");
    export_svg(files.path / L"figure.svg", combined);
    export_png(files.path / L"figure.png", combined);
    check(read_text(files.path / L"figure.svg").find(L"<polygon ") != std::wstring::npos &&
          std::filesystem::file_size(files.path / L"figure.png") > 512, "violin plot export did not render its polygon");

    auto grouped = new_table(L"Grupos", TableKind::grouped);
    grouped.id = project.id();
    grouped.rows = {{{L"Antes"}, {L"2"}, {L"3"}, {L"4"}, {L"5"}},
                    {{L"Depois"}, {L"3"}, {L"6"}, {L"8"}, {L"8"}}};
    auto xy = new_table(L"Concentração", TableKind::xy);
    xy.id = project.id();
    xy.columns = {{L"Concentração", Role::x}, {L"1", Role::value, L"Série"}, {L"2", Role::value, L"Série"}};
    xy.rows = {{{L"1"}, {L"1"}, {L"2"}}, {{L"1"}, {L"3"}, {L"-2"}}, {{L"10"}, {L"4"}, {L"5"}}};
    project.tables.push_back(grouped);
    project.tables.push_back(xy);
    graph.table = grouped.id;
    auto grouped_plot = draw_graph(project, graph, 800, 560);
    check(std::count_if(grouped_plot.shapes.begin(), grouped_plot.shapes.end(), [](const auto& shape) {
        return shape.kind == K::polygon;
    }) == 3, "grouped violins did not use raw replicates or handle a constant sample");
    graph.table = xy.id;
    graph.log_x = graph.log_y = true;
    const auto logarithmic = draw_graph(project, graph, 800, 560);
    check(std::count_if(logarithmic.shapes.begin(), logarithmic.shapes.end(), [](const auto& shape) {
        return shape.kind == K::polygon;
    }) == 2 && std::count_if(logarithmic.shapes.begin(), logarithmic.shapes.end(), [](const auto& shape) {
        return shape.kind == K::dot;
    }) == 5, "XY violins did not combine replicates at the same X or use visible values on the log axis");
}

void test_project() {
    WorkingFiles work;
    const auto input = parse_delimited(L"\"A; nota\";B\r\n\"1,5\";4\r\n", L';');
    check(input.size() == 2 && input[0][0] == L"A; nota" && input[1][0] == L"1,5", "delimited import mismatch");
    check(parse_delimited(format_delimited(input, L';'), L';') == input, "delimited round trip mismatch");
    auto project = example_project();
    project.graphs.front().x_range = AxisRange{1., 3.};
    project.graphs.front().y_range = AxisRange{2., 7.};
    project.tables.front().rows[0][1].excluded = true;
    const auto column_table = project.tables.back().id;
    project.analyses.push_back({project.id(), project.tables.front().id, L"Global",
                                static_cast<unsigned>(Method::log_dose_response), {1, 2}, 0, 11});
    project.analyses.back().weighting = FitWeighting::fitted_y_squared;
    project.analyses.back().fixed_parameters[2] = -.5;
    const auto diagnostic = project.id();
    project.analyses.push_back({diagnostic, column_table, L"ROC", static_cast<unsigned>(Method::roc), {0, 1}});
    Graph roc{project.id(), column_table, L"ROC", PlotKind::roc};
    roc.fit = diagnostic;
    project.graphs.push_back(roc);
    const auto artifact = work.path / L"first.graphium";
    save_project(artifact, project);
    auto restored = load_project(artifact);
    check(restored.graphs.front().x_range && restored.graphs.front().x_range->lower == 1. &&
          restored.graphs.front().y_range && restored.graphs.front().y_range->upper == 7.,
          "manual graph limits were not saved");
    const auto zoom = draw_graph(restored, restored.graphs.front(), 800, 500);
    check(std::ranges::any_of(zoom.shapes, [](const auto& s) {
        return s.clip && s.clip->left == 72. && s.clip->right == 774.;
    }), "manual graph limits did not clip the data marks");
    check(!valid_axis_range({0., 10.}, true) && valid_axis_range({.1, 10.}, true),
          "invalid logarithmic axis limits were accepted");
    check(restored.name == project.name && restored.tables.front().rows[0][1].excluded &&
          restored.graphs.front().fit == restored.analyses.front().id, "project round trip mismatch");
    check(restored.analyses[2].shared_parameters == 11 && restored.analyses[2].weighting == FitWeighting::fitted_y_squared &&
          restored.analyses[2].fixed_parameters[2] == -.5, "global fit settings were not persisted");
    const auto diagnostic_plot = draw_graph(restored, restored.graphs.back(), 800, 500);
    check(diagnostic_plot.shapes.size() > 20, "ROC curve was not rendered");
    const auto figure = draw_layout(restored, restored.layouts.front(), 1200, 760);
    check(figure.shapes.size() > 100, "layout did not populate the figure");
    export_svg(work.path / L"figure.svg", figure);
    check(read_text(work.path / L"figure.svg").find(L"<clipPath") != std::wstring::npos,
          "panel SVG lost the axis clipping region");
    export_png(work.path / L"figure.png", figure);
    std::ifstream png(work.path / L"figure.png", std::ios::binary);
    check(png.get() == 137 && png.get() == 'P' && png.get() == 'N' && png.get() == 'G', "invalid PNG header");
    check(read_text(work.path / L"figure.svg").starts_with(L"<svg "), "invalid SVG header");
    restored.remove_table(restored.tables.front().id);
    check(restored.layouts.front().graphs.size() == 1 && restored.analyses.size() == 2, "orphaned graph or analysis");

    const auto xml = work.path / L"fixture.pzfx";
    write_text(xml, R"(<xsl:stylesheet xmlns:xsl="http://www.w3.org/1999/XSL/Transform">
<GraphPadPrismFile xmlns="http://graphpad.com/prism/Prism.htm">
<Table TableType="XY" YFormat="SDN"><Title>Calibration</Title>
<XColumn><Subcolumn><d>0</d><d>1</d></Subcolumn></XColumn>
<YColumn><Title>Measure <b>A</b> test</Title><Subcolumn><d>1.5</d><d Excluded="1">3</d></Subcolumn>
<Subcolumn><d>0.7</d><d>0.8</d></Subcolumn><Subcolumn><d>3</d><d>4</d></Subcolumn></YColumn>
</Table></GraphPadPrismFile></xsl:stylesheet>)");
    const auto tables = import_prism(xml);
    check(tables.size() == 1 && tables[0].columns.size() == 4 &&
          tables[0].columns[1].name == L"Measure A test" && tables[0].columns[2].role == Role::auxiliary &&
          tables[0].at(0, 0).text == L"0" && tables[0].at(1, 1).excluded, "Prism XML mapping mismatch");
}

void test_binary_prism() {
    WorkingFiles work;
    const auto little_endian = [](std::uint64_t value, std::size_t width) {
        std::string encoded;
        for (std::size_t i = 0; i < width; ++i) encoded += static_cast<char>((value >> (8 * i)) & 0xff);
        return encoded;
    };
    const auto record = [&](std::uint16_t tag, std::string_view payload) {
        return little_endian(tag, 2) + little_endian(payload.size(), 4) + std::string(payload);
    };
    const auto fields = [&](std::initializer_list<std::uint32_t> values) {
        std::string encoded;
        for (auto value : values) encoded += little_endian(value, 4);
        return encoded;
    };
    auto fixture = "PCFFGRA4" + record(0x8001, std::string(12, '\0'));
    fixture += record(0x8008, little_endian(0, 2));
    fixture += record(0x0009, "Confidence");
    fixture += record(0x000b, fields({0, 10, 12, 10}));
    fixture += record(0x008e, fields({0xffffffff, 0, 0, 0, 10, 0, 2, 2}));
    fixture += record(0x000d, fields({0, 0, 1}));
    fixture += record(0x800f, fields({0, 0, 0, 0xffffffff, 0, 101, 0, 1, 8, 10, 1, 0, 0, 3, 3}));
    auto cells = little_endian(1, 2) + little_endian(3, 4);
    cells += fields({3, 0}) + little_endian(std::bit_cast<std::uint64_t>(123.123456789), 8);
    cells += fields({5, 0}) + little_endian(std::bit_cast<std::uint64_t>(1e-70), 8);
    cells += std::string(16, '\0');
    fixture += record(0x0010, cells);
    fixture += little_endian(0x400f, 2) + little_endian(0x4008, 2) + little_endian(0x4001, 2);

    const auto binary_template = work.path / L"fixture.pzt";
    write_text(binary_template, fixture);
    const auto tables = import_prism(binary_template);
    check(tables.size() == 1 && tables.front().kind == TableKind::column &&
          tables.front().at(0, 0).excluded && !tables.front().at(1, 0).excluded &&
          tables.front().at(2, 0).text.empty(), "binary import lost the distinction between excluded, scientific and blank");
    require_close(tables.front().at(0, 0).text, 123.123456789, 1e-12);
    require_close(tables.front().at(1, 0).text, 1e-70, 1e-76);
    fixture.pop_back();
    write_text(binary_template, fixture);
    try {
        import_prism(binary_template);
        check(false, "truncated binary template was accepted");
    } catch (const std::runtime_error& error) {
        check(std::string_view(error.what()).find("PZFX") != std::string_view::npos, "missing binary template diagnosis");
    }
}

void test_installation(const std::filesystem::path& root) {
    int files = 0, count = 0;
    std::array<int, 8> families{};
    for (const auto& entry : std::filesystem::recursive_directory_iterator(root)) {
        if (!entry.is_regular_file() || entry.path().extension() != L".xml" || entry.path().filename() == L"order.xml") continue;
        const auto imported = import_prism(entry.path());
        ++files;
        for (const auto& table : imported) {
            ++families.at(static_cast<std::size_t>(table.kind));
            ++count;
        }
    }
    check(files == 59 && count == 59, "unexpected Prism 8.0.2 sample import count");
    for (auto n : families) check(n > 0, "missing table family");
    std::cout << "Imported 59 Prism sample files across all eight table families.\n";
    for (const auto& entry : std::filesystem::recursive_directory_iterator(root)) {
        if (!entry.is_regular_file() || entry.path().extension() != L".xml" || entry.path().filename() == L"order.xml") continue;
        const auto imported = import_prism(entry.path());
        for (const auto& sample : imported) {
            check(!sample.columns.empty() && !sample.rows.empty(), "imported sample table was empty");
            Project p;
            auto t = sample;
            t.id = p.id();
            p.tables.push_back(t);
            const auto vcols = t.value_columns();
            for (const auto method : compatible_methods(t.kind)) {
                Analysis cmd{p.id(), t.id, L"Exhaustive", static_cast<unsigned>(method), vcols};
                const auto def_n = default_column_count(method, vcols.size());
                if (cmd.columns.size() > def_n) cmd.columns.resize(def_n);
                if (method == Method::competitive_inhibition) cmd.fixed_parameters[3] = 1.0;
                if (method == Method::repeated_three_way || method == Method::mixed_three_way) cmd.parameter = 1.0;
                try {
                    const auto res = analyze(t, cmd);
                    check(!res.headings.empty(), "analysis returned empty headings");
                } catch (const std::runtime_error&) {
                    // Expected domain precondition rejections on incompatible sample data semantics.
                }
            }
            bool any_plot_ok = false;
            for (const auto plot : compatible_plots(t.kind)) {
                Graph g{p.id(), t.id, L"Sample Plot", plot};
                if (linked_plot_method(plot)) {
                    const auto m = *linked_plot_method(plot);
                    auto cols = vcols;
                    const auto def_n = default_column_count(m, cols.size());
                    if (cols.size() > def_n) cols.resize(def_n);
                    Analysis linked{p.id(), t.id, L"Linked", static_cast<unsigned>(m), std::move(cols)};
                    p.analyses.push_back(linked);
                    g.fit = linked.id;
                }
                const auto fig = draw_graph(p, g, 800, 520);
                if (fig.shapes.size() > 1) any_plot_ok = true;
            }
            check(any_plot_ok, "no compatible plot rendered shapes for sample table");
        }
    }
    const auto one_way = import_prism(root / L"Column" / L"One-way ANOVA -  Ordinary.xml").front();
    Analysis posthoc{0, one_way.id, L"Comparações", static_cast<unsigned>(Method::anova), one_way.value_columns()};
    auto posthoc_ranks = posthoc;
    posthoc_ranks.method = static_cast<unsigned>(Method::kruskal_wallis);
    posthoc_ranks.comparisons = ComparisonOptions{ComparisonTest::dunn};
    const auto dunn_ordinary = analyze(one_way, posthoc_ranks).comparisons.value();
    require_close(dunn_ordinary.rows[0][7], .00946022536977, 1e-8);
    require_close(dunn_ordinary.rows[2][7], .0260457067422, 1e-8);
    const auto repeated_one = import_prism(root / L"Column" / L"One-way ANOVA - Repeated measures.xml").front();
    posthoc_ranks.method = static_cast<unsigned>(Method::friedman);
    posthoc_ranks.columns = repeated_one.value_columns();
    const auto dunn_repeated = analyze(repeated_one, posthoc_ranks).comparisons.value();
    require_close(dunn_repeated.rows[1][7], .0197316858231, 1e-8);
    require_close(dunn_repeated.rows[2][7], .0423043746625, 1e-8);
    auto& comparisons = posthoc.comparisons.emplace();
    const auto tukey = analyze(one_way, posthoc).comparisons.value();
    const std::array tukey_p{.0000685197443, .827441899755, .000180818023};
    const std::array tukey_low{-54.60715924, -19.01648419, 18.55950742};
    for (std::size_t i = 0; i < tukey_p.size(); ++i) {
        require_close(tukey.rows[i][8], tukey_p[i], 3e-8);
        require_close(tukey.rows[i][10], tukey_low[i], 1e-6);
    }
    comparisons.test = ComparisonTest::dunnett;
    comparisons.pairs = ComparisonPairs::control;
    const auto dunnett = analyze(one_way, posthoc).comparisons.value();
    require_close(dunnett.rows[0][8], .0000475724082, 3e-8);
    require_close(dunnett.rows[1][8], .785054718792, 3e-8);
    require_close(dunnett.rows[0][10], -53.63264749, 1e-6);
    require_close(dunnett.rows[1][11], 11.08732369, 1e-6);
    posthoc.method = static_cast<unsigned>(Method::welch_anova);
    comparisons.test = ComparisonTest::games_howell;
    comparisons.pairs = ComparisonPairs::all;
    const auto unequal = analyze(one_way, posthoc);
    require_close(unequal.rows[1][1], 21.37, .01);
    require_close(unequal.rows[1][3], 9.870, .001);
    const std::array games_p{.002125665469, .783582577540, .005183078548};
    const std::array games_low{-59.52986493, -18.61145815, 14.84930426};
    for (std::size_t i = 0; i < games_p.size(); ++i) {
        require_close(unequal.comparisons->rows[i][8], games_p[i], 3e-8);
        require_close(unequal.comparisons->rows[i][10], games_low[i], 1e-6);
    }
    comparisons.test = ComparisonTest::tamhane_t2;
    const auto tamhane = analyze(one_way, posthoc).comparisons.value();
    require_close(tamhane.rows[1][8], .889102683531, 3e-8);
    const auto stack = import_prism(root / L"Column" / L"Analyze a stack of P values.xml").front();
    Analysis adjust{0, stack.id, L"Ajuste", static_cast<unsigned>(Method::p_values), stack.value_columns()};
    const auto adaptive = analyze(stack, adjust);
    check(adaptive.rows.size() == 20 && adaptive.note.find(L"Nulas estimadas: 15") != std::wstring::npos,
          "installed sample did not produce the two-stage estimate");
    require_close(adaptive.rows[5][3], .04904275, 1e-8);
    require_close(adaptive.rows[6][3], .05065666, 1e-8);
    const std::array corrections{ComparisonTest::benjamini_krieger_yekutieli, ComparisonTest::benjamini_hochberg,
        ComparisonTest::benjamini_yekutieli, ComparisonTest::holm_sidak, ComparisonTest::bonferroni, ComparisonTest::sidak};
    const std::array discoveries{6, 5, 3, 3, 3, 3};
    for (std::size_t i = 0; i < corrections.size(); ++i) {
        adjust.comparisons = ComparisonOptions{corrections[i]};
        const auto result = analyze(stack, adjust);
        check(std::count_if(result.rows.begin(), result.rows.end(), [](const auto& row) { return row.back() == L"Sim"; })
              == discoveries[i], "p-value sample decisions do not match the reference adjustment");
    }
    const auto histogram = import_prism(root / L"Column" / L"Frequency distribution data and histogram.xml").front();
    Analysis frequency{0, histogram.id, L"Frequências", static_cast<unsigned>(Method::frequency_distribution), histogram.value_columns()};
    const auto bins = analyze(histogram, frequency);
    const std::array counts{2, 3, 15, 3, 3, 4, 9, 7, 4};
    check(bins.rows.size() == counts.size(), "Prism sample produced the wrong number of automatic bins");
    for (std::size_t i = 0; i < counts.size(); ++i) {
        require_close(bins.rows[i][0], i * 10., 1e-8);
        require_close(bins.rows[i][1], counts[i], 1e-8);
    }
    auto& distribution = frequency.frequency.emplace();
    distribution.binning = FrequencyBinning::exact;
    distribution.cumulative = true;
    distribution.scale = FrequencyScale::fraction;
    const auto ecdf = analyze(histogram, frequency);
    check(ecdf.rows.size() == 40, "Prism sample should have 40 distinct values");
    require_close(ecdf.rows.front()[1], .02, 1e-8);
    require_close(ecdf.rows.back()[1], 1., 1e-8);
    const std::array probes{
        std::pair{L"Two-way ANOVA - Ordinary - two data sets.xml", Method::two_way},
        std::pair{L"Three-way ANOVA 2 x 2 x K.xml", Method::three_way},
        std::pair{L"RM two-way ANOVA - matched values in same row.xml", Method::repeated_rows},
        std::pair{L"RM two-way ANOVA - matched values stacked.xml", Method::repeated_columns}};
    for (const auto& [sample, method] : probes) {
        const auto table = import_prism(root / L"Grouped" / sample).front();
        const auto result = calculate(table, method, table.value_columns());
        check(!result.rows.empty() && number(result.rows.front()[5]).has_value(), "factorial sample did not return a p-value");
    }
    const auto factorial_sample = import_prism(root / L"Grouped" / probes[1].first).front();
    const double repeated_f[][7]{
        {10.43935233, 17.36083639, 44.09720260, .735725784, 2.56509800, .2712630687, 3.05368810},
        {9.179086, 33.85124, 29.65229, .852815, 2.255433, .528926, 3.539677},
        {7.731959, 12.168746, 76.914736, .544919, 3.947253, .473139, 4.699111},
        {6.378732, 22.521994, 49.448669, .69165, 4.020481, 1.064302, 4.615054}};
    const std::array repeated_masks{1u, 3u, 5u, 7u};
    const std::array row_adjusted_p{.000457582229, .000476478460, .000001822017, .485528910, .089506677, .608204559, .058316527};
    for (std::size_t i = 0; i < repeated_masks.size(); ++i) {
        const Analysis repeated{0, factorial_sample.id, L"Medidas repetidas",
            static_cast<unsigned>(Method::repeated_three_way), factorial_sample.value_columns(), double(repeated_masks[i] | 8u)};
        const auto result = analyze(factorial_sample, repeated);
        for (std::size_t effect = 0; effect < 7; ++effect) {
            require_close(result.rows[effect][4], repeated_f[i][effect], 2e-5);
            if (i == 0) require_close(result.rows[effect][5], row_adjusted_p[effect], 1e-8);
        }
        if (i == 0) require_close(result.rows[0][8], .877529067, 1e-8);
    }
    auto partial_factorial = factorial_sample;
    const auto factorial_columns = partial_factorial.value_columns();
    partial_factorial.edit(0, factorial_columns[0]).excluded = true;
    partial_factorial.edit(1, factorial_columns[20]).excluded = true;
    partial_factorial.edit(2, factorial_columns[7]).excluded = true;
    Analysis mixed_factorial{0, partial_factorial.id, L"Medidas parciais",
        static_cast<unsigned>(Method::mixed_three_way), factorial_columns, 1.};
    const std::array mixed_row_f{10.3546643, 12.45235806, 33.06963677, 1.128797433, 3.118783323, .1897935994, 2.761971356};
    const std::array mixed_row_p{.000145864101, .000833152686, .000000367048, .330543639, .051837209, .664733852, .071632849};
    const auto mixed_row = analyze(partial_factorial, mixed_factorial);
    for (std::size_t i = 0; i < mixed_row_f.size(); ++i) {
        require_close(mixed_row.rows[i][3], mixed_row_f[i], 1e-6);
        require_close(mixed_row.rows[i][5], 57., 1e-8);
        require_close(mixed_row.rows[i][6], mixed_row_p[i], 1e-8);
    }
    require_close(mixed_row.rows[7][1], 0., 1e-8);
    require_close(mixed_row.rows[8][1], 160.575439, 1e-5);
    mixed_factorial.parameter = 7.;
    const auto mixed_full = analyze(partial_factorial, mixed_factorial);
    const std::array mixed_full_f{6.610799085, 13.17492767, 40.57483113, 1.07253216, 4.436074317, .431446249, 5.470069919};
    const std::array mixed_full_df{10., 5., 5., 10., 10., 5., 7.};
    for (std::size_t i = 0; i < mixed_full_f.size(); ++i) {
        require_close(mixed_full.rows[i][3], mixed_full_f[i], .002);
        require_close(mixed_full.rows[i][5], mixed_full_df[i], 1e-8);
    }
    const std::array mixed_full_variances{0., 21.15401986, 0., 35.96393544, 1.454593171, 14.53172869, 0., 87.1556074};
    for (std::size_t i = 0; i < mixed_full_variances.size(); ++i) {
        require_close(mixed_full.rows[7 + i][1], mixed_full_variances[i], .012);
    }
    require_close(mixed_full.rows.back()[1], 5.151366986, 1e-5);
    require_close(mixed_full.rows.back()[4], 4., 1e-8);
    const std::array mixed_probes{
        std::pair{probes[2].first, Method::mixed_rows},
        std::pair{probes[3].first, Method::mixed_columns}};
    for (const auto& [sample, method] : mixed_probes) {
        auto table = import_prism(root / L"Grouped" / sample).front();
        const auto columns = table.value_columns();
        table.edit(0, columns.front()).excluded = true;
        const auto result = calculate(table, method, columns);
        check(result.rows.size() > 5 && number(result.rows[1][6]).has_value(), "mixed model did not handle a missing value");
    }
    const auto grouped = import_prism(root / L"Grouped" / L"Multiple t tests.xml").front();
    const auto tests = calculate(grouped, Method::rowwise_welch, grouped.value_columns());
    check(tests.rows.size() > 1 && tests.headings.back() == L"p de Holm", "rowwise tests did not calculate");
    const auto table = import_prism(root / L"MultipleVariables" / L"Multiple regression.xml").front();
    const auto regression = calculate(table, Method::multiple_linear, table.value_columns());
    check(regression.rows.size() == table.value_columns().size(), "multiple regression sample did not calculate");
    const auto diagnostic = import_prism(root / L"Column" / L"ROC curve.xml").front();
    const auto roc_columns = diagnostic.value_columns();
    check(roc_columns.size() >= 2 && !calculate(diagnostic, Method::roc, {roc_columns[0], roc_columns[1]}).rows.empty(),
          "ROC sample did not calculate");
    const auto pharmacology = import_prism(root / L"XY" / L"Dose-response - EC50 shift by global fitting.xml").front();
    const Analysis command{0, pharmacology.id, L"EC50", static_cast<unsigned>(Method::log_dose_response),
                           pharmacology.value_columns(), 0, 11};
    const auto fit = analyze(pharmacology, command);
    require_close(fitted_term(fit, L"Razão EC50").at(2), 7.49819932, .002);
    require_close(fitted_term(fit, L"Razão EC50").at(4), 3.87426239, .004);
    require_close(fitted_term(fit, L"Razão EC50").at(5), 14.51192186, .005);
    require_close(fitted_term(fit, L"SQ residual global").at(2), 364946.57084, 1.);
    const auto portfolio = root.parent_path() / L"Portfolio";
    if (std::filesystem::is_directory(portfolio)) {
        std::size_t xml_files = 0, template_tables = 0;
        for (const auto& entry : std::filesystem::recursive_directory_iterator(portfolio)) {
            if (!entry.is_regular_file() || entry.path().extension() != L".pzt") continue;
            std::ifstream probe(entry.path(), std::ios::binary);
            if (probe.peek() != '<') continue;
            ++xml_files;
            if (entry.path().filename() == L"Grid lines.pzt") {
                try {
                    import_prism(entry.path());
                    check(false, "format-only template returned tables");
                } catch (const std::runtime_error& error) {
                    check(std::string_view(error.what()).find("sem tabelas") != std::string_view::npos,
                          "missing format-only template diagnosis");
                }
            } else {
                template_tables += import_prism(entry.path()).size();
            }
        }
        check(xml_files == 31 && template_tables == 35, "unexpected number of XML template tables");
        std::cout << "Imported " << template_tables << " tables from 30 Prism XML templates. One template has formatting only.\n";

        const auto explore = portfolio / L"Graphs to explore";
        const auto tutorials = portfolio / L"Graphs with tutorials";
        const auto pie = import_prism(explore / L"Pie chart.pzt");
        check(pie.size() == 1 && pie.front().kind == TableKind::parts &&
              pie.front().columns.size() == 2 && pie.front().rows.size() == 4,
              "binary pie template did not retain the source data table");
        check(pie.front().columns.front().role == Role::label && pie.front().at(0, 0).text == L"Democratic" &&
              pie.front().at(0, 1).text == L"841" && pie.front().at(3, 0).text == L"Not sure" &&
              pie.front().at(3, 1).text == L"167", "binary pie template lost cells");
        const auto bland = import_prism(explore / L"Bland-Altman plot.pzt");
        check(bland.size() == 1 && bland.front().kind == TableKind::column &&
              bland.front().columns[1].name == L"SV" && bland.front().at(0, 1).text == L"43",
              "binary template included derived results or lost source data");
        const auto bars = import_prism(explore / L"Bars extending left and right.pzt");
        check(bars.size() == 1 && bars.front().kind == TableKind::grouped &&
              bars.front().columns[2].name.ends_with(L"DP") && bars.front().columns[2].role == Role::auxiliary &&
              bars.front().at(1, 0).text == L"Kidney", "binary summary columns did not preserve their roles");
        require_close(bars.front().at(1, 2).text, .3, 1e-7);
        const auto confidence = import_prism(tutorials / L"Confidence bands.pzt");
        check(confidence.size() == 1 && confidence.front().kind == TableKind::xy &&
              confidence.front().columns.size() == 7 && confidence.front().columns[0].role == Role::x &&
              confidence.front().columns[2].group == L"Control" && confidence.front().at(1, 2).text.empty() &&
              confidence.front().at(1, 3).text == L"8850", "binary XY template shifted replicates or blank cells");
        const auto dose = import_prism(tutorials / L"Dose-response curves.pzt");
        check(dose.size() == 1 && dose.front().columns.front().role == Role::x &&
              !dose.front().at(0, 0).excluded, "a scientific-notation cell was marked as excluded");
        require_close(dose.front().at(0, 0).text, 1e-10, 1e-17);
        const auto rainbow = import_prism(explore / L"Rainbow scatter.pzt");
        check(rainbow.size() == 1 && rainbow.front().columns.size() == 6,
              "unused binary column slots became visible series");

        const auto equations = root.parent_path() / L"Equations";
        if (std::filesystem::is_directory(equations)) {
            const auto polynomial = import_prism(equations / L"Polynomial.pzt").front();
            const auto check_polynomial = [&](Method method, bool centered, std::wstring_view term, double expected,
                                              double tolerance, double residual) {
                const auto result = analyze(polynomial, {0, 0, L"", static_cast<unsigned>(method),
                                                         polynomial.value_columns(), centered ? 1. : 0.});
                require_close(fitted_term(result, term)[2], expected, tolerance);
                require_close(fitted_term(result, term)[5], residual, .001);
            };
            check_polynomial(Method::cubic, false, L"Cúbico", -.3662, .00005, 1752.88961);
            check_polynomial(Method::quartic, false, L"Quártico", .4347, .00005, 1410.875);
            check_polynomial(Method::quintic, true, L"Quíntico", .2401, .00005, 1154.00641);
            check_polynomial(Method::sextic, true, L"Sêxtico", -.1771, .00005, 907.69959);
            const auto cubic = analyze(polynomial, {0, 0, L"", static_cast<unsigned>(Method::cubic), polynomial.value_columns()});
            const auto& cubic_term = fitted_term(cubic, L"Cúbico");
            require_close(cubic_term[6], .8589, .00006);
            require_close(cubic_term[7], -2.751, .001);
            require_close(cubic_term[8], 2.018, .001);
            check(cubic_term[9] == L"4", "polynomial residual degrees of freedom are incorrect");
            const auto centered = analyze(polynomial, {0, 0, L"", static_cast<unsigned>(Method::sextic),
                                                       polynomial.value_columns(), 1.});
            const auto& centered_term = fitted_term(centered, L"Sêxtico");
            require_close(centered_term[6], .3399, .00006);
            require_close(centered_term[7], -4.497, .002);
            require_close(centered_term[8], 4.142, .002);
            const auto gaussian = import_prism(equations / L"Gaussian.pzt");
            for (const auto& [name, method, mean, sd, se, sse, precision] : {
                    std::tuple{L"*cumulative fit percents", Method::cumulative_gaussian_percent, 5.377, 1.799, .07638, 73.19, .006},
                    std::tuple{L"*cumulative fit fractions", Method::cumulative_gaussian_fraction, 5.325, 1.673, .07665, .007925, .000001}}) {
                const auto table = std::ranges::find(gaussian, name, &Table::name);
                check(table != gaussian.end(), "missing cumulative Gaussian template table");
                const auto result = analyze(*table, {0, 0, L"", static_cast<unsigned>(method), table->value_columns()});
                require_close(fitted_term(result, L"Média")[2], mean, .0006);
                require_close(fitted_term(result, L"DP")[2], sd, .0006);
                require_close(fitted_term(result, L"Média")[6], se, .00001);
                require_close(fitted_term(result, L"DP")[5], sse, precision);
            }
            std::size_t binary_models = 0, imported_models = 0;
            for (const auto& directory : {portfolio, equations}) {
                for (const auto& entry : std::filesystem::recursive_directory_iterator(directory)) {
                    if (!entry.is_regular_file() || entry.path().extension() != L".pzt") continue;
                    std::ifstream probe(entry.path(), std::ios::binary);
                    std::array<char, 8> signature{};
                    if (!probe.read(signature.data(), signature.size()) ||
                            std::string_view(signature.data(), signature.size()) != "PCFFGRA4") continue;
                    ++binary_models;
                    if (entry.path().filename() == L"Theoretical curves.pzt") {
                        bool rejected = false;
                        try {
                            import_prism(entry.path());
                        } catch (const std::runtime_error& error) {
                            rejected = std::string_view(error.what()).find("não contém tabelas") != std::string_view::npos;
                        }
                        check(rejected, "a binary model with only derived results was imported as source data");
                    } else if (!import_prism(entry.path()).empty()) {
                        ++imported_models;
                    }
                }
            }
            check(binary_models == 34 && imported_models == 33, "unexpected number of imported binary templates");
            std::cout << "Imported binary tables from 33 Prism templates. One template has no source data.\n";
        }
    }
    const auto script = root.parent_path() / L"SampleScripts" / L"Repeatedly Import Data.pzc";
    if (std::filesystem::is_regular_file(script)) test_batch_script(&script);
    const auto simulation_script = root.parent_path() / L"SampleScripts" / L"Monte Carlo simulations.pzc";
    if (std::filesystem::is_regular_file(simulation_script)) test_monte_carlo(&simulation_script);
}

void test_robustness() {
    // 1. initial_curve(dose_response) with all X = 0
    {
        auto t = new_table(L"ZeroDose", TableKind::xy);
        t.rows = {{{L"0"}, {L"10"}, {}}, {{L"0"}, {L"20"}, {}}, {{L"0"}, {L"30"}, {}}, {{L"0"}, {L"40"}, {}}};
        bool threw = false;
        try {
            calculate(t, Method::dose_response, {1});
        } catch (const std::runtime_error&) {
            threw = true;
        }
        check(threw, "dose_response with all X=0 must throw std::runtime_error");
    }

    // 2. peak_initial zero-span peaks (identical X or zero amplitude span)
    {
        auto t = new_table(L"ZeroSpanPeak", TableKind::xy);
        t.rows = {{{L"1"}, {L"5"}, {}}, {{L"2"}, {L"5"}, {}}, {{L"3"}, {L"5"}, {}}, {{L"4"}, {L"5"}, {}}, {{L"5"}, {L"5"}, {}}};
        try {
            const auto g = calculate(t, Method::gaussian, {1});
            check(!g.rows.empty(), "gaussian on flat line returned empty");
        } catch (const std::runtime_error&) {
        }
        auto single_peak = new_table(L"NarrowPeak", TableKind::xy);
        single_peak.rows = {{{L"1"}, {L"0"}, {}}, {{L"2"}, {L"10"}, {}}, {{L"3"}, {L"0"}, {}},
                            {{L"4"}, {L"0"}, {}}, {{L"5"}, {L"0"}, {}}};
        const auto narrow = calculate(single_peak, Method::gaussian, {1});
        for (const auto& r : narrow.rows) {
            check(r[2].find(L"∞") == std::wstring::npos && r[2] != L"—", "zero-span peak produced Inf or NaN");
        }
    }

    // 3. mixed_profile zero variance
    {
        auto t = new_table(L"ZeroVarMixed", TableKind::column);
        t.add_column({L"C"});
        t.rows = {{{L"10"}, {L"10"}, {L"10"}}, {{L"10"}, {L"10"}, {L"10"}}, {{L"10"}, {L"10"}, {L"10"}}};
        const auto res = calculate(t, Method::mixed_one_way, {0, 1, 2});
        check(!res.rows.empty(), "mixed_one_way zero variance failed");
        for (const auto& r : res.rows) {
            check(r[1].find(L"∞") == std::wstring::npos, "mixed_one_way zero variance produced Inf");
        }
    }

    // 4. equilibrate / weighted_step singular/NaN inputs
    {
        auto t = new_table(L"SingularFit", TableKind::xy);
        t.rows = {{{L"1"}, {L"1"}, {}}, {{L"1"}, {L"1"}, {}}, {{L"1"}, {L"1"}, {}}, {{L"1"}, {L"1"}, {}}};
        try {
            calculate(t, Method::exponential_decay, {1});
        } catch (const std::runtime_error&) {
        }
        auto extreme = new_table(L"ExtremeFit", TableKind::xy);
        extreme.rows = {{{L"0"}, {L"1e150"}, {}}, {{L"1"}, {L"1e150"}, {}}, {{L"2"}, {L"1e150"}, {}}, {{L"3"}, {L"1e150"}, {}}};
        try {
            calculate(extreme, Method::exponential_decay, {1});
        } catch (const std::runtime_error&) {
        }
    }

    // 5. plot.cpp edge cases: axis_ticks, summarize_violin outlier, export_raster scales, paint_figure 0x0 and offscreen DC
    {
        Project p;
        auto col = new_table(L"Constant", TableKind::column);
        col.id = p.id();
        col.columns.resize(1);
        for (int i = 0; i < 100; ++i) col.rows.push_back({{L"5.0"}});
        col.rows.push_back({{L"5.000000000001"}}); // + 1e-12 outlier
        p.tables.push_back(col);
        Graph g{p.id(), col.id, L"Violin", PlotKind::violin};
        const auto vf = draw_graph(p, g, 800, 500);
        check(vf.shapes.size() > 5, "violin with 100 identical points + 1e-12 outlier failed");
        for (const auto& s : vf.shapes) {
            check(std::isfinite(s.x) && std::isfinite(s.y) && std::isfinite(s.a) && std::isfinite(s.b),
                  "violin produced non-finite coordinates");
        }

        // Equal / inverted / extreme bounds
        check(!valid_axis_range({5., 5.}, false), "equal axis range accepted");
        check(!valid_axis_range({10., 2.}, false), "inverted axis range accepted");
        check(!valid_axis_range({-1e308, 1e308}, false), "overflowing axis range accepted");
        check(!valid_axis_range({std::numeric_limits<double>::quiet_NaN(), 1.}, false), "NaN axis range accepted");

        auto eq_t = new_table(L"EqXY", TableKind::xy);
        eq_t.id = p.id();
        eq_t.rows = {{{L"3"}, {L"7"}, {}}, {{L"3"}, {L"7"}, {}}};
        p.tables.push_back(eq_t);
        Graph sg{p.id(), eq_t.id, L"EqualPoints", PlotKind::scatter};
        const auto sf = draw_graph(p, sg, 600, 400);
        check(sf.shapes.size() > 4, "scatter with identical X/Y failed");

        WorkingFiles work;
        for (double bad_scale : {1e9, -1., 0., std::numeric_limits<double>::quiet_NaN(), 101.}) {
            bool threw = false;
            try {
                export_raster(work.path / L"bad.png", sf, RasterFormat::png, 96, bad_scale);
            } catch (const std::runtime_error&) {
                threw = true;
            }
            check(threw, "export_raster accepted invalid scale");
        }

        // paint_figure on 0x0 and valid offscreen DC
        HDC mem = CreateCompatibleDC(nullptr);
        check(mem != nullptr, "CreateCompatibleDC failed");
        Figure empty{0, 0};
        paint_figure(mem, empty);
        HBITMAP bmp = CreateCompatibleBitmap(mem, 400, 300);
        HGDIOBJ old = SelectObject(mem, bmp);
        paint_figure(mem, sf);
        SelectObject(mem, old);
        DeleteObject(bmp);
        DeleteDC(mem);
    }

    // 6. equation.cpp & frequency.cpp
    {
        Equation ode(L"Y' = -1000 * Y + 0 * Y[0]", EquationType::differential, 0.);
        const std::array<double, 2> coords{0., 1e-16};
        const std::array<double, 1> params{1.};
        const auto vals = ode.values(coords, params);
        check(vals.size() == 2 && std::isfinite(vals[0]) && std::isfinite(vals[1]),
              "integrate_to tiny step failed");

        Equation impl(L"Y = SQRT(-1) + 0 * Y", EquationType::implicit_value);
        const std::array<double, 1> x1{1.};
        const auto ivals = impl.values(x1, {});
        check(ivals.size() == 1 && std::isnan(ivals[0]), "solve_implicit NaN residual did not return NaN cleanly");

        auto ft = new_table(L"Freq", TableKind::column);
        ft.columns.resize(1);
        ft.rows = {{{L"1"}}, {{L"2"}}, {{L"3"}}};
        for (double bad_w : {0., -1., std::numeric_limits<double>::quiet_NaN()}) {
            bool threw = false;
            try {
                FrequencyOptions opts;
                opts.binning = FrequencyBinning::fixed;
                opts.width = bad_w;
                frequency_distribution(ft, {0}, opts);
            } catch (const std::runtime_error&) {
                threw = true;
            }
            check(threw, "frequency_distribution accepted non-positive width");
        }
        bool huge_threw = false;
        try {
            FrequencyOptions opts;
            opts.binning = FrequencyBinning::fixed;
            opts.width = 1.;
            opts.first_center = 0.;
            opts.last_center = 1e12;
            frequency_distribution(ft, {0}, opts);
        } catch (const std::runtime_error&) {
            huge_threw = true;
        }
        check(huge_threw, "frequency_distribution accepted huge last_center");
    }

    // 7. project.cpp: corrupted method ID, oversized dimensions, GRAPHM16 compatibility, GRAPHM17 roundtrip
    {
        WorkingFiles work;
        Project p;
        auto t = new_table(L"Dados", TableKind::column);
        t.id = p.id();
        t.rows = {{{L"1"}, {L"2"}}, {{L"3"}, {L"4"}}, {{L"5"}, {L"6"}}};
        p.tables.push_back(t);
        const auto t_id = t.id;

        Table tr;
        tr.id = p.id();
        tr.name = L"CumSum";
        tr.transform = TableTransform{t_id, TransformOperation::cumulative_sum, TransformTarget::values, 1.};
        calculate_transform(tr, t);
        p.tables.push_back(tr);

        Analysis a{p.id(), t_id, L"ANOVA SNK", static_cast<unsigned>(Method::anova), {0, 1}};
        a.comparisons = ComparisonOptions{ComparisonTest::newman_keuls};
        p.analyses.push_back(a);

        Graph g{p.id(), t_id, L"Horiz", PlotKind::horizontal_bars};
        g.preset = GraphPresetKind::presentation_contrast;
        g.stroke_width = 2.2f;
        g.marker_radius = 4.2f;
        g.title_size = 21;
        p.graphs.push_back(g);

        const auto v17_path = work.path / L"v17.graphium";
        save_project(v17_path, p);
        const auto loaded = load_project(v17_path);
        check(loaded.tables[1].transform && loaded.tables[1].transform->operation == TransformOperation::cumulative_sum,
              "GRAPHM17 transform roundtrip failed");
        check(loaded.analyses[0].comparisons && loaded.analyses[0].comparisons->test == ComparisonTest::newman_keuls,
              "GRAPHM17 Newman-Keuls roundtrip failed");
        check(loaded.graphs[0].kind == PlotKind::horizontal_bars &&
              loaded.graphs[0].preset == GraphPresetKind::presentation_contrast &&
              std::abs(loaded.graphs[0].stroke_width - 2.2f) < 1e-5f &&
              std::abs(loaded.graphs[0].marker_radius - 4.2f) < 1e-5f &&
              loaded.graphs[0].title_size == 21,
              "GRAPHM17 Graph preset fields roundtrip failed");

        // Corrupted method ID
        {
            std::ifstream in(v17_path, std::ios::binary);
            std::string raw((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
            // Find the method ordinal (Method::anova == 5) or build a minimal corrupted GRAPHM17 file
            std::string corrupt = "GRAPHM17";
            auto put_u32 = [&](std::uint32_t v) {
                for (int s = 0; s < 32; s += 8) corrupt.push_back(static_cast<char>(v >> s));
            };
            auto put_str = [&](std::string_view s) { put_u32(static_cast<std::uint32_t>(s.size())); corrupt += s; };
            put_str("P"); put_u32(10);
            put_u32(1); // 1 table
            put_u32(1); put_str("T"); put_u32(1); put_str(""); put_u32(0);
            put_u32(1); put_str("A"); put_u32(0); put_str("");
            put_u32(1); put_str("1"); put_u32(0);
            put_u32(1); // 1 analysis
            put_u32(2); put_u32(1); put_str("Bad"); put_u32(999999u);
            put_u32(1); put_u32(0); put_str("0");
            const auto bad_path = work.path / L"corrupt.graphium";
            write_text(bad_path, corrupt);
            bool threw = false;
            try {
                load_project(bad_path);
            } catch (const std::runtime_error&) {
                threw = true;
            }
            check(threw, "corrupted method ID must throw std::runtime_error");
        }

        // Oversized table dimensions fail validate()
        {
            Project big;
            Table bt;
            bt.id = big.id();
            bt.name = L"Oversized";
            bt.columns.resize(5000, {L"C"});
            big.tables.push_back(std::move(bt));
            bool threw = false;
            try {
                save_project(work.path / L"big.graphium", big);
            } catch (const std::runtime_error&) {
                threw = true;
            }
            check(threw, "oversized table dimensions must fail validate()");
        }

        // GRAPHM16 backward compatibility
        {
            std::string v16 = "GRAPHM16";
            auto put_u32 = [&](std::uint32_t v) {
                for (int s = 0; s < 32; s += 8) v16.push_back(static_cast<char>(v >> s));
            };
            auto put_str = [&](std::string_view s) { put_u32(static_cast<std::uint32_t>(s.size())); v16 += s; };
            put_str("Legacy16"); put_u32(5);
            put_u32(1); // 1 table
            put_u32(1); put_str("T"); put_u32(1); put_str(""); put_u32(0);
            put_u32(1); put_str("A"); put_u32(0); put_str("");
            put_u32(1); put_str("4"); put_u32(0);
            put_u32(0); // 0 analyses
            put_u32(1); // 1 graph
            put_u32(2); put_u32(1); put_str("G16"); put_u32(static_cast<std::uint32_t>(PlotKind::dots));
            put_str(""); put_str(""); put_u32(2); put_u32(1); put_u32(0); put_u32(0); put_u32(0);
            put_u32(0); put_u32(0); // x_range, y_range absent
            put_u32(0); // band
            put_u32(static_cast<std::uint32_t>(ColorScheme::okabe_ito));
            put_u32(0); // grid = false
            put_u32(0); // 0 layouts
            const auto v16_path = work.path / L"v16.graphium";
            write_text(v16_path, v16);
            const auto p16 = load_project(v16_path);
            check(p16.graphs.size() == 1 && p16.graphs[0].palette == ColorScheme::okabe_ito &&
                  !p16.graphs[0].grid && p16.graphs[0].preset == GraphPresetKind::swiss_scientific &&
                  std::abs(p16.graphs[0].stroke_width - 1.4f) < 1e-5f,
                  "GRAPHM16 backward compatibility load mismatch");
        }
    }
}

void test_r2_analyses() {
    auto expect_throw = [](auto&& fn, const char* msg) {
        bool threw = false;
        try {
            fn();
        } catch (const std::runtime_error&) {
            threw = true;
        }
        check(threw, msg);
    };

    // 0. Method::describe columns 10..14 (Q1, Q3, IQR, CV%, GeomMean)
    {
        auto t = new_table(L"DescribeExt", TableKind::column);
        t.rows = {{{L"1"}, {L"-1"}}, {{L"2"}, {L"2"}}, {{L"4"}, {L"4"}}, {{L"8"}, {L"8"}}, {{L"16"}, {L"16"}}};
        const auto desc = calculate(t, Method::describe, {0, 1});
        check(desc.headings.size() == 15 && desc.headings[10] == L"Q1" && desc.headings[14] == L"Média geométrica",
              "describe headings 10..14 mismatch");
        require_close(desc.rows[0][10], 1.5, 1e-8); // Q1 (Weibull percentile at 0.25*(5+1)-1 = 0.5 -> lerp(1,2,0.5)=1.5)
        require_close(desc.rows[0][11], 12., 1e-8); // Q3 (0.75*(5+1)-1 = 3.5 -> lerp(8,16,0.5)=12)
        require_close(desc.rows[0][12], 10.5, 1e-8); // IQR
        require_close(desc.rows[0][14], 4., 1e-8);   // GeomMean of 1,2,4,8,16 = 4
        check(desc.rows[1][14] == L"—", "geometric mean must be '—' when <= 0 present");
    }

    // ComparisonTest::newman_keuls
    {
        auto t = new_table(L"SNK", TableKind::column);
        t.add_column({L"C"});
        t.rows = {{{L"10"}, {L"11"}, {L"25"}}, {{L"12"}, {L"13"}, {L"27"}},
                  {{L"11"}, {L"12"}, {L"26"}}, {{L"13"}, {L"14"}, {L"28"}}};
        Analysis cmd{0, t.id, L"SNK", static_cast<unsigned>(Method::anova), {0, 1, 2}};
        cmd.comparisons = ComparisonOptions{ComparisonTest::newman_keuls};
        const auto res = analyze(t, cmd);
        check(res.comparisons && res.comparisons->rows.size() == 3 &&
              res.comparisons->note.find(L"Newman") != std::wstring::npos &&
              res.comparisons->headings.size() == 12, // no IC inferior/superior
              "Newman-Keuls 1-way ANOVA failed");
        check(number(res.comparisons->rows[1][8]).value() < 0.001, "SNK did not detect A vs C");
        check(number(res.comparisons->rows[0][8]).value() > 0.05, "SNK falsely flagged A vs B");
    }

    // 1. normality_tests
    {
        auto t = new_table(L"Norm", TableKind::column);
        t.add_column({L"Const"});
        t.add_column({L"Small"});
        const std::array normal_vals{8.2, 9.1, 9.5, 9.8, 10.0, 10.2, 10.5, 10.9, 11.4, 12.1};
        for (std::size_t i = 0; i < normal_vals.size(); ++i) {
            t.rows.push_back({{number_text(normal_vals[i])}, {L"5"}, {i < 2 ? L"1" : L""}});
        }
        const auto res = calculate(t, Method::normality_tests, {0, 1, 2});
        check(res.rows.size() == 12 && res.curves.size() == 1, "normality_tests row/curve count mismatch");
        check(res.rows[0][4] == L"Sim" && res.rows[4][2] == L"N/D" && res.rows[8][2] == L"N/D",
              "normality_tests normal pass or constant/n<3 handling mismatch");
        Analysis logn{0, t.id, L"Lognorm", static_cast<unsigned>(Method::normality_tests), {0}, 1.0};
        const auto lr = analyze(t, logn);
        check(!lr.curves.empty() && lr.rows[0][4] == L"Sim", "lognormality test failed");
        t.rows[0][0].text = L"0";
        const auto nonpos = analyze(t, logn);
        check(nonpos.rows[0][2] == L"N/D" && nonpos.note.find(L"Y > 0") != std::wstring::npos,
              "lognormality non-positive handling mismatch");
    }

    // 2. identify_outliers + create_cleaned_table_without_outliers
    {
        auto t = new_table(L"Outliers", TableKind::column);
        t.columns.resize(1);
        for (double v : {10.1, 10.2, 9.9, 10.0, 9.8, 10.3, 10.1, 100.0, 200.0}) {
            t.rows.push_back({{number_text(v)}});
        }
        Analysis cmd{0, t.id, L"Out", static_cast<unsigned>(Method::identify_outliers), {0}, 1.0}; // ROUT Q=1%
        const auto rout = analyze(t, cmd);
        check(rout.rows.size() >= 3, "ROUT did not detect both outliers");
        const auto cleaned = create_cleaned_table_without_outliers(t, cmd);
        check(cleaned.at(7, 0).excluded && cleaned.at(8, 0).excluded && !cleaned.at(0, 0).excluded,
              "cleaned table did not exclude detected outliers");

        cmd.parameter = -1.0; // Grubbs
        const auto grubbs = analyze(t, cmd);
        check(grubbs.rows.size() == 2, "single Grubbs should flag 1 outlier");
        cmd.parameter = -2.0; // Iterative Grubbs
        const auto igrubbs = analyze(t, cmd);
        check(igrubbs.rows.size() == 3, "iterative Grubbs should flag 2 outliers");

        cmd.parameter = 150.0;
        expect_throw([&] { analyze(t, cmd); }, "ROUT Q=150 must throw");
        t.rows.resize(2);
        cmd.parameter = 1.0;
        expect_throw([&] { analyze(t, cmd); }, "identify_outliers n<3 must throw");
    }

    // 3. kolmogorov_smirnov_2sample
    {
        auto t = new_table(L"KS", TableKind::column);
        t.add_column({L"Same"});
        t.rows = {{{L"1"}, {L"10"}, {L"1"}}, {{L"2"}, {L"11"}, {L"2"}},
                  {{L"3"}, {L"12"}, {L"3"}}, {{L"4"}, {L"13"}, {L"4"}}};
        const auto diff = calculate(t, Method::kolmogorov_smirnov_2sample, {0, 1});
        require_close(diff.rows[0][4], 1.0, 1e-8);
        check(number(diff.rows[0][5]).value() < 0.05, "KS separated samples p >= 0.05");
        const auto same = calculate(t, Method::kolmogorov_smirnov_2sample, {0, 2});
        require_close(same.rows[0][4], 0.0, 1e-8);
        require_close(same.rows[0][5], 1.0, 1e-8);
        expect_throw([&] { calculate(t, Method::kolmogorov_smirnov_2sample, {0}); }, "KS with 1 column must throw");
    }

    // 4. ratio_paired_t
    {
        auto t = new_table(L"Ratio", TableKind::column);
        t.rows = {{{L"10"}, {L"20"}}, {{L"15"}, {L"31"}}, {{L"20"}, {L"39"}}, {{L"25"}, {L"50"}}};
        const auto r = calculate(t, Method::ratio_paired_t, {0, 1});
        require_close(r.rows[0][2], 2.0, 0.05);
        check(number(r.rows[0][7]).value() < 0.001, "ratio_paired_t p-value mismatch");
        t.rows[0][0].text = L"0";
        expect_throw([&] { calculate(t, Method::ratio_paired_t, {0, 1}); }, "ratio_paired_t must reject <= 0");
    }

    // 5. brown_forsythe_anova
    {
        auto t = new_table(L"BF", TableKind::column);
        t.add_column({L"C"});
        t.rows = {{{L"1"}, {L"5"}, {L"12"}}, {{L"2"}, {L"7"}, {L"18"}},
                  {{L"3"}, {L"9"}, {L"22"}}, {{L"4"}, {L"11"}, {L"28"}}};
        Analysis cmd{0, t.id, L"BF", static_cast<unsigned>(Method::brown_forsythe_anova), {0, 1, 2}};
        cmd.comparisons = ComparisonOptions{ComparisonTest::games_howell};
        const auto bf = analyze(t, cmd);
        check(bf.rows.size() == 2 && bf.comparisons && bf.comparisons->rows.size() == 3,
              "Brown-Forsythe ANOVA or Games-Howell failed");
        check(number(bf.rows[0][5]).value() < 0.01, "Brown-Forsythe ANOVA failed to detect difference");
        t.rows = {{{L"1"}, {L"2"}, {L"3"}}, {{L"1"}, {L"4"}, {L"5"}}};
        expect_throw([&] { calculate(t, Method::brown_forsythe_anova, {0, 1, 2}); }, "BF zero variance must throw");
    }

    // 6. nested_one_way_anova
    {
        auto t = new_table(L"Nested", TableKind::nested);
        t.columns = {{L"Rep", Role::label},
                     {L"Ctrl · 1", Role::value, L"Ctrl"}, {L"Ctrl · 2", Role::value, L"Ctrl"},
                     {L"Trat · 1", Role::value, L"Trat"}, {L"Trat · 2", Role::value, L"Trat"}};
        t.rows = {{{L"1"}, {L"10"}, {L"11"}, {L"20"}, {L"21"}},
                  {{L"2"}, {L"11"}, {L"12"}, {L"21"}, {L"22"}},
                  {{L"3"}, {L"10.5"}, {L"11.5"}, {L"20.5"}, {L"21.5"}}};
        Analysis cmd{0, t.id, L"Nested", static_cast<unsigned>(Method::nested_one_way_anova), t.value_columns()};
        cmd.comparisons = ComparisonOptions{ComparisonTest::tukey};
        const auto res = analyze(t, cmd);
        check(res.rows.size() == 6 && res.comparisons && res.comparisons->rows.size() == 1,
              "nested_one_way_anova output mismatch");
        check(number(res.rows[0][5]).value() < 0.01, "nested_one_way_anova did not detect group difference");
        expect_throw([&] { calculate(t, Method::nested_one_way_anova, {1, 3}); }, "nested with 1 subcol per group must throw");
    }

    // 7. chi_square_trend & 8. diagnostic_test
    {
        auto t = new_table(L"Trend", TableKind::contingency);
        t.rows = {{{L"Baixo"}, {L"10"}, {L"90"}}, {{L"Médio"}, {L"25"}, {L"75"}}, {{L"Alto"}, {L"50"}, {L"50"}}};
        const auto tr = calculate(t, Method::chi_square_trend, {1, 2});
        check(tr.rows.size() == 3 && tr.rows[0][2] == L"1" && number(tr.rows[0][3]).value() < 1e-6,
              "chi_square_trend failed");
        auto bad = t;
        bad.rows[0][1].text = L"1.5";
        expect_throw([&] { calculate(bad, Method::chi_square_trend, {1, 2}); }, "non-integer contingency must throw");

        auto diag = new_table(L"Diag", TableKind::contingency);
        diag.rows = {{{L"Pos"}, {L"80"}, {L"10"}}, {{L"Neg"}, {L"20"}, {L"90"}}};
        const auto dr = calculate(diag, Method::diagnostic_test, {1, 2});
        require_close(dr.rows[0][1], 0.8, 1e-8); // Sensitivity
        require_close(dr.rows[1][1], 0.9, 1e-8); // Specificity
        require_close(dr.rows[6][1], 8.0, 1e-8); // LR+
        expect_throw([&] { calculate(t, Method::diagnostic_test, {1, 2}); }, "diagnostic_test 3x2 must throw");
    }

    // 9. parts_goodness_of_fit & 10. binomial_test
    {
        auto t = new_table(L"Parts", TableKind::parts);
        t.add_column({L"Esperado"});
        t.rows = {{{L"A"}, {L"40"}, {L"0.5"}}, {{L"B"}, {L"20"}, {L"0.5"}}};
        const auto gof = calculate(t, Method::parts_goodness_of_fit, {1});
        require_close(gof.rows[0][4], 20. / 3., 1e-6); // (40-30)^2/30 + (20-30)^2/30 = 200/30
        const auto gof2 = calculate(t, Method::parts_goodness_of_fit, {1, 2});
        require_close(gof2.rows[0][4], 20. / 3., 1e-6);

        const auto bin = calculate(t, Method::binomial_test, {1});
        check(number(bin.rows[0][6]).value() < 0.02, "binomial_test failed");
        Analysis bin_p{0, t.id, L"BinP", static_cast<unsigned>(Method::binomial_test), {1}, 2. / 3.};
        require_close(analyze(t, bin_p).rows[0][6], 1.0, 1e-6);
        t.rows.push_back({{L"C"}, {L"10"}, {L"0.1"}});
        expect_throw([&] { calculate(t, Method::binomial_test, {1}); }, "binomial_test >2 parts rows must throw");
    }

    // 11. gehan_breslow_wilcoxon & 12. log_rank_trend
    {
        auto s = new_table(L"Surv", TableKind::survival);
        s.add_column({L"C"});
        s.rows = {
            {{L"1"}, {L"1"}, {}, {}}, {{L"2"}, {L"1"}, {}, {}}, {{L"3"}, {L"1"}, {}, {}}, {{L"4"}, {L"1"}, {}, {}},
            {{L"5"}, {L"1"}, {}, {}}, {{L"6"}, {L"1"}, {}, {}},
            {{L"7"}, {}, {L"1"}, {}}, {{L"8"}, {}, {L"1"}, {}}, {{L"9"}, {}, {L"1"}, {}}, {{L"10"}, {}, {L"1"}, {}},
            {{L"11"}, {}, {L"0"}, {}}, {{L"12"}, {}, {L"0"}, {}},
            {{L"13"}, {}, {}, {L"1"}}, {{L"14"}, {}, {}, {L"0"}}, {{L"15"}, {}, {}, {L"0"}},
            {{L"16"}, {}, {}, {L"0"}}, {{L"17"}, {}, {}, {L"0"}}, {{L"18"}, {}, {}, {L"0"}}
        };
        const auto gbw = calculate(s, Method::gehan_breslow_wilcoxon, {1, 2, 3});
        check(gbw.rows.size() == 1 && number(gbw.rows[0][3]).value() < 0.01, "gehan_breslow_wilcoxon failed");
        const auto lrt = calculate(s, Method::log_rank_trend, {1, 2, 3});
        check(lrt.rows.size() == 2 && number(lrt.rows[0][4]).value() < 0.01, "log_rank_trend failed");
        expect_throw([&] { calculate(s, Method::log_rank_trend, {1, 2}); }, "log_rank_trend <3 groups must throw");
    }

    // 13. correlation_matrix
    {
        auto t = new_table(L"Corr", TableKind::variables);
        t.rows = {{{L"1"}, {L"2"}, {L"10"}}, {{L"2"}, {L"4"}, {L"8"}},
                  {{L"3"}, {L"6"}, {L"6"}}, {{L"4"}, {L"8"}, {L"4"}}, {{L"5"}, {L"10"}, {L"2"}}};
        const auto pearson = calculate(t, Method::correlation_matrix, {0, 1, 2});
        check(pearson.rows.size() == 3, "correlation_matrix pair count mismatch");
        require_close(pearson.rows[0][3], 1.0, 1e-8);
        require_close(pearson.rows[1][3], -1.0, 1e-8);
        Analysis spear{0, t.id, L"Spearman", static_cast<unsigned>(Method::correlation_matrix), {0, 1, 2}, 1.0};
        require_close(analyze(t, spear).rows[0][3], 1.0, 1e-8);
        expect_throw([&] { calculate(t, Method::correlation_matrix, {0}); }, "correlation_matrix 1 col must throw");
    }

    // 14. compare_linear_slopes & 15. deming_regression
    {
        auto t = new_table(L"Slopes", TableKind::xy);
        t.rows = {{{L"0"}, {L"1"}, {L"2"}}, {{L"1"}, {L"3"}, {L"7"}},
                  {{L"2"}, {L"5"}, {L"12"}}, {{L"3"}, {L"7.1"}, {L"17.1"}}};
        const auto cmp = calculate(t, Method::compare_linear_slopes, {1, 2});
        check(cmp.rows.size() == 4 && cmp.curves.size() == 2, "compare_linear_slopes structure mismatch");
        check(number(cmp.rows[0][4]).value() < 1e-4, "compare_linear_slopes failed to detect slope difference");

        auto d = new_table(L"Deming", TableKind::xy);
        d.rows = {{{L"1"}, {L"2.1"}, {}}, {{L"2"}, {L"3.9"}, {}}, {{L"3"}, {L"6.2"}, {}},
                  {{L"4"}, {L"7.9"}, {}}, {{L"5"}, {L"10.1"}, {}}};
        const auto dem = calculate(d, Method::deming_regression, {1});
        require_close(dem.rows[0][2], 2.0, 0.1);
        check(dem.curves.size() == 1 && number(dem.rows[0][3]).has_value(), "deming_regression curve/SE missing");
        d.rows.resize(2);
        expect_throw([&] { calculate(d, Method::deming_regression, {1}); }, "deming_regression <3 pairs must throw");
    }

    // 16. logistic_regression & 17. poisson_regression
    {
        auto lr = new_table(L"Logistic", TableKind::xy);
        lr.rows = {{{L"1"}, {L"0"}, {}}, {{L"2"}, {L"0"}, {}}, {{L"3"}, {L"1"}, {}},
                   {{L"4"}, {L"0"}, {}}, {{L"5"}, {L"1"}, {}}, {{L"6"}, {L"1"}, {}},
                   {{L"7"}, {L"1"}, {}}, {{L"8"}, {L"1"}, {}}};
        const auto lres = calculate(lr, Method::logistic_regression, {1});
        check(lres.rows.size() == 9 && lres.curves.size() == 1 && number(lres.rows[2][2]).value() > 1.0,
              "logistic_regression mismatch");
        lr.rows[0][1].text = L"2";
        expect_throw([&] { calculate(lr, Method::logistic_regression, {1}); }, "logistic non-binary must throw");

        auto pr = new_table(L"Poisson", TableKind::xy);
        pr.rows = {{{L"0"}, {L"2"}, {}}, {{L"1"}, {L"4"}, {}}, {{L"2"}, {L"8"}, {}},
                   {{L"3"}, {L"15"}, {}}, {{L"4"}, {L"30"}, {}}};
        const auto pres = calculate(pr, Method::poisson_regression, {1});
        check(pres.rows.size() == 7 && pres.curves.size() == 1, "poisson_regression mismatch");
        require_close(pres.rows[2][2], 2.0, 0.25); // IRR ~ 2
        pr.rows[0][1].text = L"-1";
        expect_throw([&] { calculate(pr, Method::poisson_regression, {1}); }, "poisson negative count must throw");
    }

    // 18. fit_spline_lowess & 19. smooth_differentiate_integrate
    {
        auto t = new_table(L"Curve", TableKind::xy);
        for (int i = 0; i <= 6; ++i) {
            const double x = static_cast<double>(i);
            t.rows.push_back({{number_text(x)}, {number_text(x * x)}, {}});
        }
        for (double mode : {0., 1., 2.}) {
            Analysis cmd{0, t.id, L"Spline", static_cast<unsigned>(Method::fit_spline_lowess), {1}, mode};
            const auto sr = analyze(t, cmd);
            check(sr.rows.size() == 7 && sr.curves.size() == 1 && sr.curves[0].points.size() == 151,
                  "fit_spline_lowess output mismatch");
        }
        for (double mode : {0., 1., 2., 3.}) {
            Analysis cmd{0, t.id, L"Calc", static_cast<unsigned>(Method::smooth_differentiate_integrate), {1}, mode};
            const auto cr = analyze(t, cmd);
            check(cr.rows.size() == 7 && cr.curves.size() == 1, "smooth_differentiate_integrate mismatch");
            if (mode == 1.) require_close(cr.rows[3][3], 6.0, 1e-6); // d/dx(x^2) at x=3 is 6
            if (mode == 2.) require_close(cr.rows[3][3], 2.0, 1e-6); // d2/dx2(x^2) is 2
            if (mode == 3.) require_close(cr.rows.back()[3], 73., 1e-6); // trapezoidal integral of x^2 on 0..6
        }
        t.rows.resize(3);
        expect_throw([&] { analyze(t, {0, t.id, L"Spline3", static_cast<unsigned>(Method::fit_spline_lowess), {1}, 0.}); },
                     "spline <4 pts must throw");
        expect_throw([&] { analyze(t, {0, t.id, L"SG3", static_cast<unsigned>(Method::smooth_differentiate_integrate), {1}, 0.}); },
                     "Savitzky-Golay <5 pts must throw");
    }

    // 20. row_statistics
    {
        auto g = new_table(L"RowStats", TableKind::grouped);
        g.rows = {{{L"R1"}, {L"2"}, {L"4"}, {L"10"}, {L"14"}},
                  {{L"R2"}, {L"6"}, {L"8"}, {L"20"}, {L"24"}}};
        const auto rs = calculate(g, Method::row_statistics, g.value_columns());
        check(rs.rows.size() == 4, "row_statistics row count mismatch");
        require_close(rs.rows[0][3], 3.0, 1e-8);
        require_close(rs.rows[1][3], 12.0, 1e-8);
        g.rows.clear();
        expect_throw([&] { calculate(g, Method::row_statistics, g.value_columns()); }, "empty row_statistics must throw");
    }
}

void test_r2_curves() {
    auto make_xy = [](const std::wstring& name, auto fn, double x0, double dx, int n) {
        auto t = new_table(name, TableKind::xy);
        t.id = 1;
        for (int i = 0; i < n; ++i) {
            const double x = x0 + dx * i;
            t.rows.push_back({{number_text(x, 12)}, {number_text(fn(x), 12)}, {}});
        }
        return t;
    };
    auto fit_ok = [](const Table& t, Method m, std::optional<double> fixed3 = std::nullopt) {
        Analysis a{0, t.id, method_label(m), static_cast<unsigned>(m), {1}};
        if (fixed3) a.fixed_parameters[3] = *fixed3;
        const auto r = analyze(t, a);
        check(!r.rows.empty() && r.curves.size() == 1 && r.curves[0].points.size() >= 50,
              "R2 curve fit did not produce rows and curve");
        check(is_fit(m) && !nonlinear_parameter_labels(m).empty(), "curve model metadata missing");
        return r;
    };

    // 1..22 curve models
    fit_ok(make_xy(L"2PD", [](double x) { return 5. + 40. * std::exp(-1.5 * x) + 20. * std::exp(-.2 * x); }, 0., .5, 21),
           Method::two_phase_decay);
    fit_ok(make_xy(L"2PA", [](double x) { return 2. + 30. * (1. - std::exp(-1.2 * x)) + 20. * (1. - std::exp(-.15 * x)); }, 0., .5, 21),
           Method::two_phase_association);
    fit_ok(make_xy(L"PTD", [](double x) { return x <= 3. ? 50. : 10. + 40. * std::exp(-.6 * (x - 3.)); }, 0., 1., 12),
           Method::plateau_then_decay);

    const auto ldr3 = fit_ok(make_xy(L"LDR3", [](double x) { return 5. + 90. / (1. + std::pow(10., -1. - x)); }, -3., .5, 13),
                             Method::log_dose_response_3p);
    require_close(fitted_term(ldr3, L"EC50")[2], 0.1, 1e-4);

    const auto dr5 = fit_ok(make_xy(L"DR5P", [](double x) {
        const double w = std::log(std::pow(2., 1. / 1.5) - 1.) + (-1. - x) * 1.2 * std::numbers::ln10;
        return 10. + 80. / std::pow(1. + std::exp(w), 1.5);
    }, -4., .5, 15), Method::dose_response_5p);
    require_close(fitted_term(dr5, L"EC50")[2], 0.1, 0.02);

    const auto bell = fit_ok(make_xy(L"Bell", [](double x) {
        const double f1 = 1. / (1. + std::pow(10., x - (-2.)));
        const double f2 = 1. / (1. + std::pow(10., 1. - x));
        return 100. + (10. - 100.) * f1 + (90. - 100.) * f2;
    }, -4., .5, 17), Method::bell_shaped_dose_response);
    check(fitted_term(bell, L"EC50_1").size() >= 3 && fitted_term(bell, L"EC50_2").size() >= 3,
          "bell_shaped_dose_response multi-EC50 missing");

    const auto biph = fit_ok(make_xy(L"Biph", [](double x) {
        const double f1 = 1. / (1. + std::pow(10., -2.5 - x));
        const double f2 = 1. / (1. + std::pow(10., 0.5 - x));
        return 5. + 95. * (0.4 * f1 + 0.6 * f2);
    }, -4., .5, 17), Method::biphasic_dose_response);
    check(fitted_term(biph, L"EC50_1").size() >= 3 && fitted_term(biph, L"EC50_2").size() >= 3,
          "biphasic_dose_response multi-EC50 missing");

    fit_ok(make_xy(L"TotNS", [](double x) { return 80. * x / (5. + x) + 2. * x + 3.; }, 0., 2., 12),
           Method::one_site_total_ns);
    fit_ok(make_xy(L"TwoSite", [](double x) { return 50. * x / (0.5 + x) + 90. * x / (15. + x); }, 0., 2., 15),
           Method::two_site_specific);
    fit_ok(make_xy(L"HillBind", [](double x) { return 100. * std::pow(x, 1.8) / (std::pow(4., 1.8) + std::pow(x, 1.8)); }, 0., 1., 12),
           Method::one_site_hill);

    const auto osc = fit_ok(make_xy(L"1SC", [](double x) { return 10. + 90. / (1. + std::pow(10., x - (-1.))); }, -3., .5, 13),
                            Method::one_site_competition);
    require_close(fitted_term(osc, L"IC50")[2], 0.1, 1e-4);

    const auto tsc = fit_ok(make_xy(L"2SC", [](double x) {
        return 5. + 95. * (0.4 / (1. + std::pow(10., x - (-2.5))) + 0.6 / (1. + std::pow(10., x - 0.5)));
    }, -4., .5, 17), Method::two_site_competition);
    check(fitted_term(tsc, L"IC50Hi").size() >= 3 && fitted_term(tsc, L"IC50Lo").size() >= 3,
          "two_site_competition multi-IC50 missing");

    fit_ok(make_xy(L"Allo", [](double x) { return 120. * std::pow(x, 2.) / (std::pow(5., 2.) + std::pow(x, 2.)); }, 0., 1., 12),
           Method::allosteric_sigmoidal);
    fit_ok(make_xy(L"SubInh", [](double x) { return 100. * x / (2. + x * (1. + x / 12.)); }, 0., 2., 14),
           Method::substrate_inhibition);

    // competitive_inhibition: fixed [I] enforcement + recovery
    const auto comp_t = make_xy(L"CompInh", [](double x) { return 100. * x / (4. * (1. + 2. / 2.) + x); }, 0., 2., 10);
    {
        bool rejected = false;
        try {
            calculate(comp_t, Method::competitive_inhibition, {1});
        } catch (const std::runtime_error&) {
            rejected = true;
        }
        check(rejected, "competitive_inhibition without fixed [I] must throw");
    }
    const auto comp_r = fit_ok(comp_t, Method::competitive_inhibition, 2.0);
    require_close(fitted_term(comp_r, L"Vmax")[2], 100., 1e-3);

    const auto lto = fit_ok(make_xy(L"Origin", [](double x) { return 3.5 * x; }, -2., 1., 7),
                            Method::line_through_origin);
    require_close(fitted_term(lto, L"Inclinação")[2], 3.5, 1e-6);

    fit_ok(make_xy(L"Seg", [](double x) { return x <= 4. ? 2. + 3. * x : 14. + 0.5 * (x - 4.); }, 0., 1., 10),
           Method::segmental_linear);

    const auto semi = fit_ok(make_xy(L"Semi", [](double x) { return 10. + 25. * std::log10(x); }, 1., 10., 10),
                             Method::semilog_line);
    require_close(fitted_term(semi, L"Inclinação")[2], 25., 1e-5);

    fit_ok(make_xy(L"BetaG", [](double x) {
        const double ym = 50., te = 12., tm = 7.;
        return ym * (1. + (te - x) / (te - tm)) * std::pow(x / te, te / (te - tm));
    }, 1., 1., 11), Method::beta_growth);

    fit_ok(make_xy(L"DampedSine", [](double x) { return 10. * std::exp(-0.15 * x) * std::sin(2. * std::numbers::pi * x / 4. + 0.3); }, -1., .5, 25),
           Method::damped_sine_wave);
    fit_ok(make_xy(L"ExpPlat", [](double x) { return 80. - (80. - 5.) * std::exp(-0.4 * x); }, -2., 1., 12),
           Method::exponential_plateau);
    fit_ok(make_xy(L"LQSurv", [](double x) { return 1.0 * std::exp(-(0.12 * x + 0.02 * x * x)); }, -1., 1., 10),
           Method::linear_quadratic_survival);

    // Domain guards: negative X rejected on domain-restricted models, allowed on unrestricted models
    const auto neg_xy = make_xy(L"NegX", [](double x) { return x + 10.; }, -2., 1., 6);
    for (Method m : {Method::one_site_total_ns, Method::two_site_specific, Method::one_site_hill,
                     Method::allosteric_sigmoidal, Method::substrate_inhibition, Method::beta_growth,
                     Method::semilog_line}) {
        bool threw = false;
        try {
            calculate(neg_xy, m, {1});
        } catch (const std::runtime_error&) {
            threw = true;
        }
        check(threw, "domain-restricted model accepted negative/non-positive X");
    }
    const auto zero_x = make_xy(L"ZeroX", [](double x) { return x + 1.; }, 0., 1., 5);
    {
        bool threw = false;
        try {
            calculate(zero_x, Method::semilog_line, {1});
        } catch (const std::runtime_error&) {
            threw = true;
        }
        check(threw, "semilog_line accepted X = 0");
    }
}

void test_r2_plots() {
    WorkingFiles work;
    Project p;

    auto col = new_table(L"ColPlots", TableKind::column);
    col.id = p.id();
    col.columns = {{L"Antes"}, {L"Depois"}, {L"Extra"}};
    col.rows = {{{L"10"}, {L"14"}, {L"12"}}, {{L"12"}, {L"18"}, {L"15"}},
                {{L"11"}, {L"16"}, {L"14"}}, {{L"13"}, {L"19"}, {L"17"}}};
    p.tables.push_back(col);

    auto xy = new_table(L"XYPlots", TableKind::xy);
    xy.id = p.id();
    xy.rows = {{{L"-2.5"}, {L"0.001"}, {L"10"}}, {{L"0.0"}, {L"0.5"}, {L"20"}},
               {{L"2.0"}, {L"0.01"}, {L"35"}}, {{L"3.0"}, {L"0.002"}, {L"25"}}};
    p.tables.push_back(xy);

    auto parts = new_table(L"Parts", TableKind::parts);
    parts.id = p.id();
    parts.rows = {{{L"Alfa"}, {L"30"}}, {{L"Beta"}, {L"50"}}, {{L"Gama"}, {L"20"}}};
    p.tables.push_back(parts);

    auto forest_t = new_table(L"ForestBracket", TableKind::column);
    forest_t.id = p.id();
    forest_t.columns = {{L"Estudo", Role::label}, {L"OR", Role::value}, {L"IC_inf", Role::value}, {L"IC_sup", Role::value}};
    forest_t.rows = {{{L"Estudo 1"}, {L"1.5"}, {L"0.9"}, {L"2.1"}}, {{L"Estudo 2"}, {L"2.3"}, {L"1.4"}, {L"3.2"}}};
    p.tables.push_back(forest_t);

    auto volcano_col = new_table(L"VolcanoCol", TableKind::column);
    volcano_col.id = p.id();
    volcano_col.columns = {{L"Gene", Role::label}, {L"log2FC", Role::value}, {L"p", Role::value}};
    volcano_col.rows = {{{L"TP53"}, {L"-2.1"}, {L"0.001"}}, {{L"GAPDH"}, {L"0.2"}, {L"0.6"}}, {{L"MYC"}, {L"2.5"}, {L"0.0005"}}};
    p.tables.push_back(volcano_col);

    auto grp = new_table(L"Grouped", TableKind::grouped);
    grp.id = p.id();
    grp.rows = {{{L"T1"}, {L"5"}, {L"7"}, {L"12"}, {L"14"}}, {{L"T2"}, {L"8"}, {L"10"}, {L"18"}, {L"20"}}};
    p.tables.push_back(grp);

    Analysis norm_an{p.id(), col.id, L"Norm", static_cast<unsigned>(Method::normality_tests), {0, 1}};
    p.analyses.push_back(norm_an);

    const auto check_plot = [&](std::uint32_t tid, PlotKind kind, std::uint32_t fit = 0, const std::wstring& tag = L"") {
        Graph g{p.id(), tid, L"Plot", kind};
        g.fit = fit;
        const auto fig = draw_graph(p, g, 800, 520);
        check(fig.shapes.size() > 8, "new PlotKind rendered too few shapes");
        const auto svg_path = work.path / (L"plot_" + std::to_wstring(static_cast<unsigned>(kind)) + tag + L".svg");
        export_svg(svg_path, fig);
        const auto svg = read_text(svg_path);
        if (kind != PlotKind::donut && kind != PlotKind::pie) {
            check(svg.find(L"stroke-width=\"") != std::wstring::npos, "SVG export missing stroke-width");
        }
        return std::pair{fig, svg};
    };

    check_plot(col.id, PlotKind::before_after);
    check_plot(col.id, PlotKind::bars_dots);
    const auto [area_fig, area_svg] = check_plot(xy.id, PlotKind::area_plot);
    check(area_svg.find(L"fill-opacity=\"") != std::wstring::npos, "area_plot SVG missing fill-opacity");
    const auto [donut_fig, donut_svg] = check_plot(parts.id, PlotKind::donut);
    check(std::ranges::any_of(donut_fig.shapes, [](const auto& s) { return s.kind == Shape::Kind::dot; }),
          "donut cutout missing");
    check_plot(forest_t.id, PlotKind::forest, 0, L"_bracket");
    check_plot(col.id, PlotKind::forest, 0, L"_colci");
    check_plot(xy.id, PlotKind::volcano, 0, L"_xy");
    check_plot(volcano_col.id, PlotKind::volcano, 0, L"_col");
    check_plot(col.id, PlotKind::qq_plot, 0, L"_unlinked");
    check_plot(col.id, PlotKind::qq_plot, norm_an.id, L"_linked");
    check_plot(grp.id, PlotKind::grouped_dots);
    check_plot(col.id, PlotKind::horizontal_bars, 0, L"_col");
    check_plot(parts.id, PlotKind::horizontal_bars, 0, L"_parts");
}

void test_r2_transforms_and_utilities() {
    auto expect_throw = [](auto&& fn, const char* msg) {
        bool threw = false;
        try {
            fn();
        } catch (const std::runtime_error&) {
            threw = true;
        }
        check(threw, msg);
    };

    auto src = new_table(L"Src", TableKind::column);
    src.id = 1;
    src.columns = {{L"Rótulo", Role::label}, {L"A"}, {L"B"}};
    src.rows = {{{L"L1"}, {L"0.2"}, {L"10"}},
                {{L"L2"}, {L"0.5"}, {L"20"}},
                {{L"L3"}, {L"0.8"}, {L"30"}},
                {{L"L4"}, {L"-0.2"}, {L"40"}}};

    auto run_tr = [&](TransformOperation op, double param = 1.0) {
        Table dst;
        dst.id = 2;
        dst.name = L"Dst";
        dst.transform = TableTransform{src.id, op, TransformTarget::values, param};
        calculate_transform(dst, src);
        return dst;
    };

    // 17..24 TransformOperations
    {
        const auto logit_t = run_tr(TransformOperation::logit);
        require_close(logit_t.at(0, 1).text, std::log(0.2 / 0.8), 1e-8);
        check(logit_t.at(3, 1).text.empty(), "logit negative must clear cell");

        const auto rank_t = run_tr(TransformOperation::rank_values);
        require_close(rank_t.at(0, 1).text, 2.0, 1e-8);
        require_close(rank_t.at(3, 1).text, 1.0, 1e-8);

        const auto abs_t = run_tr(TransformOperation::absolute_value);
        require_close(abs_t.at(3, 1).text, 0.2, 1e-8);

        const auto asin_t = run_tr(TransformOperation::arcsine_sqrt);
        require_close(asin_t.at(1, 1).text, std::asin(std::sqrt(0.5)), 1e-8);
        check(asin_t.at(3, 1).text.empty(), "arcsine_sqrt negative must clear cell");

        const auto dfm = run_tr(TransformOperation::divide_first_mean, 2.0);
        require_close(dfm.at(0, 2).text, 10. / 15., 1e-8); // first 2 of col B: mean(10,20)=15

        const auto dlm = run_tr(TransformOperation::divide_last_mean, 2.0);
        require_close(dlm.at(3, 2).text, 40. / 35., 1e-8); // last 2 of col B: mean(30,40)=35

        const auto pdb = run_tr(TransformOperation::percent_diff_baseline, 2.0);
        require_close(pdb.at(2, 2).text, 100. * (30. - 15.) / 15., 1e-8);

        const auto csum = run_tr(TransformOperation::cumulative_sum);
        require_close(csum.at(0, 2).text, 10., 1e-8);
        require_close(csum.at(3, 2).text, 100., 1e-8);

        expect_throw([&] { validate_transform({1, TransformOperation::divide_first_mean, TransformTarget::values, 0.}); },
                     "baseline k=0 must throw");
    }

    // 6 Table Manipulation Utilities
    {
        const auto tr = transpose_table(src, L"Transposta");
        check(tr.columns.size() == 5 && tr.rows.size() == 2 && tr.at(0, 0).text == L"A" && tr.at(1, 4).text == L"40",
              "transpose_table mismatch");
        expect_throw([&] { transpose_table(src, L""); }, "empty transpose name must throw");

        auto sortable = src;
        sort_table_rows(sortable, 1, true);
        require_close(sortable.at(0, 1).text, -0.2, 1e-8);
        sort_table_rows(sortable, 1, false);
        require_close(sortable.at(0, 1).text, 0.8, 1e-8);
        expect_throw([&] { sort_table_rows(sortable, 99, true); }, "sort out-of-range col must throw");

        auto rev = src;
        reverse_table_rows(rev);
        check(rev.at(0, 0).text == L"L4" && rev.at(3, 0).text == L"L1", "reverse_table_rows mismatch");

        auto linked = run_tr(TransformOperation::absolute_value);
        expect_throw([&] { sort_table_rows(linked, 1, true); }, "sorting transform table must throw");
        expect_throw([&] { reverse_table_rows(linked); }, "reversing transform table must throw");

        const auto sampled = prune_table_rows(src, 2, false, L"Sampled");
        check(sampled.rows.size() == 2 && sampled.at(1, 0).text == L"L3", "prune_table_rows sampling mismatch");
        const auto averaged = prune_table_rows(src, 2, true, L"Averaged");
        check(averaged.rows.size() == 2, "prune_table_rows averaged row count mismatch");
        require_close(averaged.at(0, 2).text, 15.0, 1e-8);
        expect_throw([&] { prune_table_rows(src, 1, false, L"Bad"); }, "prune step < 2 must throw");

        const auto sub_base = remove_baseline_table(src, 2, 0, L"SubBase");
        require_close(sub_base.at(0, 2).text, 0., 1e-8);
        const auto div_base = remove_baseline_table(src, 2, 1, L"DivBase");
        require_close(div_base.at(1, 2).text, 1., 1e-8);
        const auto pct_base = remove_baseline_table(src, 2, 2, L"PctBase");
        require_close(pct_base.at(2, 2).text, 0., 1e-8);
        expect_throw([&] { remove_baseline_table(src, 2, 9, L"BadMode"); }, "invalid baseline mode must throw");

        const auto lin_series = create_series_table(L"LinSeries", 0., 10., 6, false);
        check(lin_series.rows.size() == 6, "create_series_table linear count mismatch");
        require_close(lin_series.at(3, 0).text, 6., 1e-8);
        const auto log_series = create_series_table(L"LogSeries", 1., 1000., 4, true);
        require_close(log_series.at(1, 0).text, 10., 1e-8);
        require_close(log_series.at(2, 0).text, 100., 1e-8);
        expect_throw([&] { create_series_table(L"BadLog", 0., 10., 5, true); }, "log series starting at 0 must throw");
        expect_throw([&] { create_series_table(L"BadOrder", 10., 1., 5, false); }, "series start >= end must throw");
    }
}

void test_tutorials() {
    const auto& tutorials = all_tutorials();
    check(!tutorials.empty(), "all_tutorials() is empty");

    // 1. Coverage invariants
    for (int k = 0; k <= static_cast<int>(TableKind::nested); ++k) {
        const auto kind = static_cast<TableKind>(k);
        check(find_tutorial(TutorialCategory::table_kind, static_cast<std::uint32_t>(kind)) != nullptr,
              "missing tutorial for TableKind");
        for (const auto m : compatible_methods(kind)) {
            const auto* entry = find_tutorial(is_fit(m) ? TutorialCategory::curve_fit : TutorialCategory::analysis,
                                              static_cast<std::uint32_t>(m));
            check(entry != nullptr, "missing tutorial for compatible Method");
        }
        for (const auto p : compatible_plots(kind)) {
            check(find_tutorial(TutorialCategory::plot, static_cast<std::uint32_t>(p)) != nullptr,
                  "missing tutorial for compatible PlotKind");
        }
    }
    check(find_tutorial(TutorialCategory::analysis, static_cast<std::uint32_t>(Method::simulation)) != nullptr,
          "missing tutorial for Method::simulation");
    for (std::uint32_t p = 0; p <= static_cast<std::uint32_t>(PlotKind::horizontal_bars); ++p) {
        check(find_tutorial(TutorialCategory::plot, p) != nullptr, "missing tutorial for PlotKind ordinal");
    }
    for (std::uint32_t op = 0; op <= static_cast<std::uint32_t>(TransformOperation::cumulative_sum); ++op) {
        check(find_tutorial(TutorialCategory::transform, op) != nullptr, "missing tutorial for TransformOperation");
    }
    for (std::uint32_t u = static_cast<std::uint32_t>(UtilityId::transpose);
         u <= static_cast<std::uint32_t>(UtilityId::paste_transpose); ++u) {
        check(find_tutorial(TutorialCategory::utility, u) != nullptr, "missing tutorial for UtilityId");
    }
    check(find_tutorial(TutorialCategory::layout, 0u) != nullptr, "missing tutorial for Layout");

    // 2. Execute every tutorial sample, validate save/load, check text hygiene, and run feature
    WorkingFiles work;
    const auto contains_forbidden = [](const std::wstring& s) {
        std::wstring low = s;
        for (auto& ch : low) ch = static_cast<wchar_t>(std::towlower(ch));
        return low.find(L"graphpad") != std::wstring::npos || low.find(L"prism") != std::wstring::npos;
    };

    for (std::size_t idx = 0; idx < tutorials.size(); ++idx) {
        const auto& entry = tutorials[idx];
        check(!entry.title.empty() && !entry.summary.empty() && !entry.formula.empty() && !entry.steps.empty(),
              "tutorial entry has empty documentation fields");
        check(!contains_forbidden(entry.title) && !contains_forbidden(entry.summary) &&
              !contains_forbidden(entry.formula), "tutorial text contains forbidden brand name");
        for (const auto& step : entry.steps) {
            check(!step.empty() && !contains_forbidden(step), "tutorial step empty or contains forbidden brand name");
        }

        Project p;
        const auto id = entry.load_sample(p);
        check(id != 0, "tutorial load_sample returned 0");
        const auto path = work.path / (L"tut_" + std::to_wstring(idx) + L".graphium");
        save_project(path, p);
        const auto reloaded = load_project(path);

        if (entry.category == TutorialCategory::analysis || entry.category == TutorialCategory::curve_fit) {
            const auto* a = reloaded.find_analysis(id);
            check(a != nullptr, "tutorial analysis record missing after load_sample");
            const auto* t = reloaded.find_table(a->table);
            check(t != nullptr, "tutorial analysis table missing");
            const auto res = analyze(*t, *a);
            check(!res.headings.empty() && !res.rows.empty(), "tutorial analysis returned empty output");
        } else if (entry.category == TutorialCategory::plot) {
            const auto* g = reloaded.find_graph(id);
            check(g != nullptr, "tutorial graph record missing after load_sample");
            const auto fig = draw_graph(reloaded, *g, 800, 500);
            check(fig.shapes.size() > 5, "tutorial graph rendered too few shapes");
        } else if (entry.category == TutorialCategory::layout) {
            check(!reloaded.layouts.empty() && reloaded.layouts.back().id == id, "tutorial layout missing");
            const auto fig = draw_layout(reloaded, reloaded.layouts.back(), 900, 600);
            check(fig.shapes.size() > 10, "tutorial layout rendered too few shapes");
        } else if (entry.category == TutorialCategory::transform) {
            const auto* dst = reloaded.find_table(id);
            check(dst != nullptr && dst->transform.has_value(), "tutorial transform table missing");
            const auto* src = reloaded.find_table(dst->transform->source);
            check(src != nullptr, "tutorial transform source missing");
            Table check_dst = *dst;
            calculate_transform(check_dst, *src);
            check(!check_dst.rows.empty(), "tutorial transform produced empty table");
        } else {
            check(reloaded.find_table(id) != nullptr, "tutorial table/utility missing table");
        }
    }
}

void test_presets() {
    for (const auto kind : all_ui_presets()) {
        const auto m = ui_preset_metrics(kind);
        check(m.paper == RGB(255, 255, 255) && m.surface == RGB(247, 247, 248) &&
              m.accent == RGB(0, 47, 167) && m.active_tint == RGB(234, 239, 252) &&
              m.font_face == L"Segoe UI" && m.corner_radius >= 4 && m.corner_radius <= 8,
              "UI preset broke Swiss visual guardrails");
    }
    check(ui_preset_metrics(UiPresetKind::swiss_compact).rail_width < ui_preset_metrics(UiPresetKind::swiss_standard).rail_width &&
          ui_preset_metrics(UiPresetKind::swiss_standard).rail_width < ui_preset_metrics(UiPresetKind::swiss_comfort).rail_width,
          "UI presets do not vary layout metrics");

    for (const auto kind : all_graph_presets()) {
        const auto m = graph_preset_metrics(kind);
        check(m.paper == RGB(255, 255, 255) && m.surface == RGB(247, 247, 248) &&
              m.accent == RGB(0, 47, 167) && m.font_face == L"Segoe UI",
              "Graph preset broke Swiss visual guardrails");
        Graph g;
        apply_graph_preset(g, kind);
        check(g.preset == kind && g.stroke_width == m.stroke_width && g.marker_radius == m.marker_radius,
              "apply_graph_preset mismatch");
    }

    for (const auto kind : all_table_presets()) {
        const auto m = table_preset_metrics(kind);
        check(m.paper == RGB(255, 255, 255) && m.surface == RGB(247, 247, 248) &&
              m.accent == RGB(0, 47, 167) && m.font_face == L"Segoe UI" &&
              m.corner_radius >= 4 && m.corner_radius <= 8,
              "Table preset broke Swiss visual guardrails");
    }
    check(table_preset_metrics(TablePresetKind::compact_analytical).grid_row_height <
          table_preset_metrics(TablePresetKind::swiss_grid).grid_row_height &&
          table_preset_metrics(TablePresetKind::swiss_grid).grid_row_height <
          table_preset_metrics(TablePresetKind::clean_paper).grid_row_height,
          "Table presets do not vary row height");

    // Persistence via temporary LOCALAPPDATA (with RAII restoration)
    WorkingFiles work;
    struct EnvRestore {
        bool had = false;
        std::wstring prev;
        EnvRestore() {
            const DWORD needed = GetEnvironmentVariableW(L"LOCALAPPDATA", nullptr, 0);
            if (needed > 0) {
                prev.resize(needed);
                const DWORD written = GetEnvironmentVariableW(L"LOCALAPPDATA", prev.data(), needed);
                if (written > 0 && written < needed) {
                    prev.resize(written);
                    had = true;
                }
            }
        }
        ~EnvRestore() {
            SetEnvironmentVariableW(L"LOCALAPPDATA", had ? prev.c_str() : nullptr);
        }
    } restore;
    check(SetEnvironmentVariableW(L"LOCALAPPDATA", work.path.c_str()) != 0, "SetEnvironmentVariableW failed");
    AppPresets custom{UiPresetKind::swiss_comfort, GraphPresetKind::accessible_okabe, TablePresetKind::clean_paper, false};
    check(save_presets(custom), "save_presets failed");
    const auto loaded = load_presets();
    check(loaded == custom, "load_presets did not roundtrip custom presets");
}

void test_animations() {
    check(max_transition_ms <= 250 && nav_transition_ms <= 250 && hover_transition_ms <= 250 &&
          chart_transition_ms <= 250 && table_highlight_ms <= 250,
          "animation duration exceeds 250 ms upper bound");

    Tween tw;
    tw.start(1000, 0.0, 100.0, 999u, true); // >250ms must clamp
    check(tw.duration_ms == max_transition_ms, "Tween did not clamp duration to <= 250 ms");
    double prev = -1.0;
    for (std::uint64_t t = 0; t <= max_transition_ms; t += 25) {
        const double e = ease_out_cubic(static_cast<double>(t) / max_transition_ms);
        check(e >= prev && e >= 0.0 && e <= 1.0, "ease_out_cubic not monotonic in [0,1]");
        prev = e;
    }
    check(tw.finished(1000 + max_transition_ms) && tw.value_at(1000 + max_transition_ms) == 100.0,
          "Tween did not finish at <= 250 ms");

    // Instant completion when disabled
    Tween disabled;
    disabled.start(500, 10.0, 90.0, 200u, false);
    check(disabled.duration_ms == 0 && disabled.finished(500) && disabled.value_at(500) == 90.0,
          "disabled Tween did not complete instantaneously");

    AnimationManager mgr;
    mgr.start_nav(100, 0.0, 200.0, true);
    mgr.start_hover(100, 0.0, 1.0, 3, true);
    mgr.start_chart(100, true);
    mgr.start_table_highlight(100, 0, 5, true);
    check(mgr.any_active(200), "AnimationManager should be active mid-transition");
    check(!mgr.tick(100 + max_transition_ms), "AnimationManager did not complete by 250 ms");

    // animate_figure preserves axis/title shapes (data_mark == false) while animating data marks
    Project p;
    auto col = new_table(L"Anim", TableKind::column);
    col.id = p.id();
    col.rows = {{{L"10"}, {L"20"}}, {{L"12"}, {L"22"}}};
    p.tables.push_back(col);
    Graph g{p.id(), col.id, L"Título Fixo", PlotKind::bars};
    const auto target = draw_graph(p, g, 800, 500);
    const auto mid = animate_figure(target, 0.4);
    check(target.shapes.size() == mid.shapes.size(), "animate_figure changed shape count");
    bool saw_static = false, saw_animated = false;
    for (std::size_t i = 0; i < target.shapes.size(); ++i) {
        const auto& a = target.shapes[i];
        const auto& b = mid.shapes[i];
        if (!a.data_mark) {
            saw_static = true;
            check(a.x == b.x && a.y == b.y && a.a == b.a && a.b == b.b && a.alpha == b.alpha,
                  "animate_figure modified non-data axis/title shape");
        } else if (a.kind == Shape::Kind::box && a.y != b.y) {
            saw_animated = true;
        }
    }
    check(saw_static && saw_animated, "animate_figure did not animate bars while preserving static axes");

    // Fast non-blocking tick timing (1000 ticks < 50 ms)
    const auto t0 = std::chrono::steady_clock::now();
    mgr.start_chart(0, true);
    for (std::uint64_t i = 1; i <= 1000; ++i) mgr.tick(i);
    const auto elapsed_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    check(elapsed_ms < 50.0, "1000 AnimationManager ticks took >= 50 ms");
}

void test_pe_subsystem(const wchar_t* argv0) {
    if (!argv0 || !*argv0) return;
    const auto exe = std::filesystem::path(argv0).parent_path() / L"Graphium.exe";
    if (!std::filesystem::is_regular_file(exe)) return;
    std::ifstream in(exe, std::ios::binary);
    std::vector<std::uint8_t> bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    check(bytes.size() >= 0x100 && bytes[0] == 0x4D && bytes[1] == 0x5A, "invalid PE MZ header in Graphium.exe");
    const auto u16 = [&](std::size_t off) -> std::uint16_t {
        return static_cast<std::uint16_t>(bytes[off]) | (static_cast<std::uint16_t>(bytes[off + 1]) << 8);
    };
    const auto u32 = [&](std::size_t off) -> std::uint32_t {
        return static_cast<std::uint32_t>(bytes[off]) | (static_cast<std::uint32_t>(bytes[off + 1]) << 8) |
               (static_cast<std::uint32_t>(bytes[off + 2]) << 16) | (static_cast<std::uint32_t>(bytes[off + 3]) << 24);
    };
    const std::size_t lfanew = u32(0x3C);
    check(lfanew + 0x18 + 0x46 <= bytes.size() && u32(lfanew) == 0x00004550, "invalid PE signature in Graphium.exe");
    const std::size_t opt = lfanew + 0x18;
    check(u16(opt) == 0x20B, "Graphium.exe is not PE32+");
    check(u16(opt + 0x44) == 2, "Graphium.exe PE Subsystem is not WINDOWS_GUI (2)");
}

void test_gate2_adversarial() {
    auto expect_throw = [](auto&& fn, const char* reason) {
        bool threw = false;
        try {
            fn();
        } catch (const std::runtime_error&) {
            threw = true;
        }
        check(threw, reason);
    };

    // 1. Volcano plot with p = 0.0 underflow must keep -log10(p) scale
    {
        Project p;
        auto t = new_table(L"VolcanoUnderflow", TableKind::xy);
        t.id = p.id();
        t.columns = {{L"Log2FC", Role::x}, {L"p", Role::value}, {L"Gene", Role::label}};
        t.rows = {
            {{L"2.5"}, {L"0"}, {L"GENE1"}},
            {{L"-2.1"}, {L"0.001"}, {L"GENE2"}},
            {{L"0.1"}, {L"0.5"}, {L"GENE3"}}
        };
        p.tables.push_back(t);
        Graph g{p.id(), t.id, L"Vulcão", PlotKind::volcano};
        const auto fig = draw_graph(p, g, 800, 520);
        std::size_t dots = 0, labels = 0;
        for (const auto& s : fig.shapes) {
            if (s.data_mark && s.kind == Shape::Kind::dot) ++dots;
            if (s.data_mark && s.kind == Shape::Kind::text && (s.text == L"GENE1" || s.text == L"GENE2")) ++labels;
        }
        check(dots == 3 && labels == 2, "volcano plot with p = 0.0 did not preserve -log10(p) significance");
    }

    // 2. Diagnostic test on boundary 2x2 tables (zero FN / zero FP / zero TN)
    {
        auto t = new_table(L"DiagBoundary", TableKind::contingency);
        t.id = 1;
        t.rows = {{{L"Pos"}, {L"10"}, {L"2"}}, {{L"Neg"}, {L"0"}, {L"8"}}};
        const auto r = calculate(t, Method::diagnostic_test, {1, 2});
        check(r.rows.size() >= 8 && !r.rows[0][1].empty() && r.rows[0][1] != L"NaN",
              "diagnostic test failed on boundary fn=0 table");
    }

    // 3. Render every PlotKind (0..23) on empty and 1-row tables without crashing
    for (int k = 0; k <= static_cast<int>(PlotKind::horizontal_bars); ++k) {
        const auto kind = static_cast<PlotKind>(k);
        for (const int rows : {0, 1}) {
            Project p;
            TableKind tk = TableKind::column;
            if (kind == PlotKind::area_plot || kind == PlotKind::scatter || kind == PlotKind::line || kind == PlotKind::volcano) {
                tk = TableKind::xy;
            } else if (kind == PlotKind::survival) {
                tk = TableKind::survival;
            } else if (kind == PlotKind::pie || kind == PlotKind::donut) {
                tk = TableKind::parts;
            } else if (kind == PlotKind::grouped || kind == PlotKind::stacked || kind == PlotKind::grouped_dots) {
                tk = TableKind::grouped;
            }
            auto t = new_table(L"Edge", tk);
            t.id = p.id();
            if (rows == 1) {
                std::vector<Cell> r(t.columns.size(), Cell{L"1"});
                if (t.columns[0].role == Role::label) r[0].text = L"R1";
                t.rows.push_back(std::move(r));
            }
            p.tables.push_back(t);
            Graph g{p.id(), t.id, L"EdgeGraph", kind};
            const auto fig = draw_graph(p, g, 640, 400);
            check(fig.width == 640 && fig.height == 400 && !fig.shapes.empty(), "draw_graph crashed or returned empty figure on edge table");
        }
    }

    // 4. animate_figure with out-of-range and NaN progress
    {
        Project p;
        auto col = new_table(L"AnimEdge", TableKind::column);
        col.id = p.id();
        col.rows = {{{L"5"}, {L"9"}}};
        p.tables.push_back(col);
        Graph g{p.id(), col.id, L"Anim", PlotKind::bars};
        const auto target = draw_graph(p, g, 800, 500);
        for (const double prog : {-0.5, 0.0, 0.5, 1.0, 1.5, std::numeric_limits<double>::quiet_NaN()}) {
            const auto anim = animate_figure(target, prog);
            check(anim.shapes.size() == target.shapes.size(), "animate_figure shape count mismatch on edge progress");
            for (const auto& s : anim.shapes) {
                check(std::isfinite(s.x) && std::isfinite(s.y) && std::isfinite(s.a) && std::isfinite(s.b),
                      "animate_figure produced non-finite coordinates");
            }
        }
    }

    // 5. Adversarial invalid statistical inputs must throw cleanly
    {
        auto xy = new_table(L"BadStats", TableKind::xy);
        xy.id = 1;
        xy.rows = {{{L"1"}, {L"2"}, {L"0"}}, {{L"2"}, {L"1"}, {L"-1"}}, {{L"3"}, {L"0"}, {L"2"}}};
        expect_throw([&] { calculate(xy, Method::logistic_regression, {1}); }, "logistic_regression accepted non-binary Y=2");
        expect_throw([&] { calculate(xy, Method::poisson_regression, {2}); }, "poisson_regression accepted negative Y");

        auto col = new_table(L"BadCol", TableKind::column);
        col.id = 1;
        col.rows = {{{L"0"}, {L"5"}}, {{L"2"}, {L"4"}}, {{L"3"}, {L"6"}}};
        expect_throw([&] { calculate(col, Method::ratio_paired_t, {0, 1}); }, "ratio_paired_t accepted zero value");
        Analysis ln_norm{1, col.id, L"LnNorm", static_cast<unsigned>(Method::normality_tests), {0}, 1.0};
        const auto ln_res = analyze(col, ln_norm);
        check(!ln_res.rows.empty() && ln_res.rows[0][2] == L"N/D" &&
              ln_res.note.find(L"lognormalidade exige Y > 0") != std::wstring::npos,
              "lognormality test did not mark non-positive sample as N/D");
    }
}

}

int wmain(int argc, wchar_t** argv) {
    CoInitializeEx(nullptr, COINIT_APARTMENTTHREADED);
    Gdiplus::GdiplusStartupInput config;
    ULONG_PTR token{};
    if (Gdiplus::GdiplusStartup(&token, &config, nullptr) != Gdiplus::Ok) return 1;
    int status = 0;
    try {
        test_numerics();
        test_linear_models();
        test_mixed_models();
        test_crossed_repeated_measures();
        test_repeated_factorial();
        test_multiple_comparisons();
        test_rank_tests_and_roc();
        test_adjusted_p_values();
        test_frequency_distribution();
        test_distribution_fits();
        test_extended_curves();
        test_polynomial_fits();
        test_global_fit();
        test_weighted_and_fixed_fit();
        test_linked_transformations();
        test_legacy_project();
        test_custom_equations();
        test_numerically_solved_equations();
        test_boxplots();
        test_violin_plots();
        test_batch_script();
        test_monte_carlo();
        test_script_projects();
        test_pzfx_export();
        test_graph_styles();
        test_project();
        test_binary_prism();
        test_robustness();
        test_r2_analyses();
        test_r2_curves();
        test_r2_plots();
        test_r2_transforms_and_utilities();
        test_tutorials();
        test_presets();
        test_animations();
        test_gate2_adversarial();
        test_pe_subsystem(argc > 0 ? argv[0] : nullptr);
        if (argc > 1) test_installation(argv[1]);
        std::cout << "Native core checks passed.\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        status = 1;
    }
    Gdiplus::GdiplusShutdown(token);
    CoUninitialize();
    return status;
}
