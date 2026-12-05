#include "tutorial.hpp"
#include "presets.hpp"

#include <cmath>
#include <numbers>
#include <utility>

namespace graphium {
namespace {

using TC = TutorialCategory;
using TK = TableKind;
using M = Method;
using P = PlotKind;
using T = TransformOperation;
using U = UtilityId;

Table make_xy(Project& p, std::wstring name, std::wstring x_name,
              std::vector<std::pair<std::wstring, std::vector<double>>> series,
              const std::vector<double>& xs) {
    Table t = new_table(std::move(name), TK::xy);
    t.id = p.id();
    t.columns = {{std::move(x_name), Role::x, {}}};
    for (const auto& [sname, _] : series) t.columns.push_back({sname, Role::value, {}});
    t.rows.resize(xs.size(), std::vector<Cell>(t.columns.size()));
    for (std::size_t r = 0; r < xs.size(); ++r) {
        t.rows[r][0].text = number_text(xs[r], 12);
        for (std::size_t s = 0; s < series.size(); ++s) {
            if (r < series[s].second.size() && std::isfinite(series[s].second[r])) {
                t.rows[r][s + 1].text = number_text(series[s].second[r], 12);
            }
        }
    }
    return t;
}

template<class Fn>
Table make_xy_fn(Project& p, std::wstring name, std::wstring x_name, std::wstring y_name,
                 const std::vector<double>& xs, Fn&& fn) {
    std::vector<double> ys;
    ys.reserve(xs.size());
    for (double x : xs) ys.push_back(fn(x));
    return make_xy(p, std::move(name), std::move(x_name), {{std::move(y_name), std::move(ys)}}, xs);
}

Table make_columns(Project& p, std::wstring name, TK kind,
                   std::vector<std::pair<std::wstring, std::vector<double>>> cols,
                   std::vector<std::wstring> row_labels = {}) {
    Table t = new_table(std::move(name), kind);
    t.id = p.id();
    t.columns.clear();
    const bool has_labels = !row_labels.empty();
    if (has_labels) t.columns.push_back({L"Rótulo", Role::label, {}});
    std::size_t max_len = row_labels.size();
    for (const auto& [cname, vals] : cols) {
        t.columns.push_back({cname, Role::value, {}});
        if (vals.size() > max_len) max_len = vals.size();
    }
    t.rows.resize(max_len, std::vector<Cell>(t.columns.size()));
    for (std::size_t r = 0; r < max_len; ++r) {
        if (has_labels && r < row_labels.size()) t.rows[r][0].text = row_labels[r];
        for (std::size_t c = 0; c < cols.size(); ++c) {
            if (r < cols[c].second.size() && std::isfinite(cols[c].second[r])) {
                t.rows[r][c + (has_labels ? 1 : 0)].text = number_text(cols[c].second[r], 12);
            }
        }
    }
    return t;
}

Table make_grouped(Project& p, std::wstring name, TK kind,
                   std::vector<std::wstring> row_labels,
                   std::vector<std::pair<std::wstring, std::vector<std::vector<double>>>> groups) {
    Table t = new_table(std::move(name), kind);
    t.id = p.id();
    t.columns = {{L"Condição", Role::label, {}}};
    for (const auto& [gname, subcols] : groups) {
        for (std::size_t s = 0; s < subcols.size(); ++s) {
            t.columns.push_back({gname + L" · " + std::to_wstring(s + 1), Role::value, gname});
        }
    }
    t.rows.resize(row_labels.size(), std::vector<Cell>(t.columns.size()));
    for (std::size_t r = 0; r < row_labels.size(); ++r) {
        t.rows[r][0].text = row_labels[r];
        std::size_t col_idx = 1;
        for (const auto& [_, subcols] : groups) {
            for (const auto& sub : subcols) {
                if (r < sub.size() && std::isfinite(sub[r])) {
                    t.rows[r][col_idx].text = number_text(sub[r], 12);
                }
                ++col_idx;
            }
        }
    }
    return t;
}

std::uint32_t attach_analysis(Project& p, Table t, M method, double param = 0.0,
                              std::optional<ComparisonOptions> cmp = std::nullopt,
                              std::optional<FrequencyOptions> freq = std::nullopt,
                              std::optional<UserEquation> eq = std::nullopt,
                              std::array<std::optional<double>, max_builtin_fit_parameters> fixed = {}) {
    const auto tid = t.id;
    auto cols = t.value_columns();
    const auto def_count = default_column_count(method, cols.size());
    if (cols.size() > def_count) cols.resize(def_count);
    Analysis a;
    a.id = p.id();
    a.table = tid;
    a.title = t.name;
    a.method = static_cast<std::uint32_t>(method);
    a.columns = std::move(cols);
    a.parameter = param;
    a.fixed_parameters = fixed;
    a.equation = std::move(eq);
    a.comparisons = std::move(cmp);
    a.frequency = std::move(freq);
    p.tables.push_back(std::move(t));
    p.analyses.push_back(std::move(a));
    return p.analyses.back().id;
}

std::uint32_t attach_graph_for_table(Project& p, std::uint32_t tid, std::wstring title, P kind,
                                     std::wstring xlabel, std::wstring ylabel,
                                     std::uint32_t fit_id = 0, ErrorBars err = ErrorBars::sem) {
    Graph g;
    g.id = p.id();
    g.table = tid;
    g.title = std::move(title);
    g.kind = kind;
    g.xlabel = std::move(xlabel);
    g.ylabel = std::move(ylabel);
    g.error = err;
    g.fit = fit_id;
    apply_graph_preset(g, GraphPresetKind::swiss_scientific);
    p.graphs.push_back(std::move(g));
    return p.graphs.back().id;
}

std::uint32_t attach_graph(Project& p, Table t, P kind, std::wstring xlabel, std::wstring ylabel,
                           std::uint32_t fit_id = 0, ErrorBars err = ErrorBars::sem) {
    const auto tid = t.id;
    auto title = t.name;
    p.tables.push_back(std::move(t));
    return attach_graph_for_table(p, tid, std::move(title), kind, std::move(xlabel), std::move(ylabel), fit_id, err);
}

std::uint32_t attach_transform(Project& p, Table src, T op, double param = 1.0,
                               TransformTarget target = TransformTarget::values, std::uint32_t seed = 1) {
    const auto src_id = src.id;
    Table dst;
    dst.id = p.id();
    dst.name = transform_label(op) + L" · " + src.name;
    dst.transform = TableTransform{src_id, op, target, param, seed};
    calculate_transform(dst, src);
    p.tables.push_back(std::move(src));
    p.tables.push_back(std::move(dst));
    return p.tables.back().id;
}

std::vector<double> linspace(double a, double b, std::size_t n) {
    std::vector<double> xs;
    xs.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double f = n > 1 ? static_cast<double>(i) / static_cast<double>(n - 1) : 0.0;
        xs.push_back(a + (b - a) * f);
    }
    return xs;
}

TutorialEntry make_analysis_entry(M method, std::wstring title, std::wstring group,
                                  std::wstring summary, std::wstring formula,
                                  std::vector<std::wstring> steps, TK kind,
                                  std::function<std::uint32_t(Project&)> loader) {
    return {TC::analysis, static_cast<std::uint32_t>(method), std::move(title), std::move(group),
            std::move(summary), std::move(formula), std::move(steps), kind, std::move(loader)};
}

TutorialEntry make_fit_entry(M method, std::wstring title, std::wstring group,
                             std::wstring summary, std::wstring formula,
                             std::vector<std::wstring> steps,
                             std::function<std::uint32_t(Project&)> loader) {
    return {TC::curve_fit, static_cast<std::uint32_t>(method), std::move(title), std::move(group),
            std::move(summary), std::move(formula), std::move(steps), TK::xy, std::move(loader)};
}

TutorialEntry make_plot_entry(P kind, std::wstring group, std::wstring summary, std::wstring formula,
                              std::vector<std::wstring> steps, TK sample_kind,
                              std::function<std::uint32_t(Project&)> loader) {
    return {TC::plot, static_cast<std::uint32_t>(kind), plot_kind_label(kind), std::move(group),
            std::move(summary), std::move(formula), std::move(steps), sample_kind, std::move(loader)};
}

TutorialEntry make_transform_entry(T op, std::wstring group, std::wstring summary, std::wstring formula,
                                   std::vector<std::wstring> steps, TK sample_kind,
                                   std::function<std::uint32_t(Project&)> loader) {
    return {TC::transform, static_cast<std::uint32_t>(op), transform_label(op), std::move(group),
            std::move(summary), std::move(formula), std::move(steps), sample_kind, std::move(loader)};
}

TutorialEntry make_utility_entry(U id, std::wstring title, std::wstring summary, std::wstring formula,
                                 std::vector<std::wstring> steps, TK sample_kind,
                                 std::function<std::uint32_t(Project&)> loader) {
    return {TC::utility, static_cast<std::uint32_t>(id), std::move(title), L"Utilitários de dados",
            std::move(summary), std::move(formula), std::move(steps), sample_kind, std::move(loader)};
}

TutorialEntry make_table_entry(TK kind, std::wstring summary, std::wstring formula,
                               std::vector<std::wstring> steps,
                               std::function<std::uint32_t(Project&)> loader) {
    return {TC::table_kind, static_cast<std::uint32_t>(kind), table_kind_label(kind), L"Tipos de tabela",
            std::move(summary), std::move(formula), std::move(steps), kind, std::move(loader)};
}

std::vector<TutorialEntry> build_tutorials() {
    std::vector<TutorialEntry> list;
    list.reserve(185);

    // ===== 1. TableKinds (0..7) =====
    list.push_back(make_table_entry(TK::xy,
        L"Tabela XY associa uma coluna numérica independente (X) a uma ou mais séries dependentes (Y). É a estrutura padrão para curvas dose–resposta, cinética e regressões.",
        L"Coluna 0: papel X · Colunas seguintes: séries Y (com réplicas opcionais)",
        {L"Crie uma tabela XY pelo botão Nova tabela.", L"Insira os valores de X na primeira coluna e as medições nas colunas Y.", L"Execute regressão ou crie gráfico de dispersão XY."},
        [](Project& p) {
            auto t = make_xy_fn(p, L"Exemplo · Tabela XY", L"Tempo (min)", L"Resposta",
                                {0, 5, 10, 15, 20, 30, 45, 60}, [](double x) { return 12.0 + 1.8 * x; });
            p.tables.push_back(std::move(t));
            return p.tables.back().id;
        }));

    list.push_back(make_table_entry(TK::column,
        L"Tabela de Colunas organiza cada grupo ou tratamento em uma coluna vertical independente de réplicas. Ideal para testes t, ANOVA de uma via e gráficos de pontos ou caixas.",
        L"Cada coluna representa um grupo; cada linha é uma observação independente",
        {L"Escolha o formato Colunas para comparar grupos independentes.", L"Preencha os valores individuais em cada coluna.", L"Aplique estatística descritiva, teste t ou ANOVA."},
        [](Project& p) {
            auto t = make_columns(p, L"Exemplo · Colunas", TK::column,
                {{L"Controle", {10.2, 11.1, 9.8, 10.7, 11.4, 10.5}},
                 {L"Tratado", {14.6, 15.2, 13.9, 15.8, 14.9, 15.4}}});
            p.tables.push_back(std::move(t));
            return p.tables.back().id;
        }));

    list.push_back(make_table_entry(TK::grouped,
        L"Tabela Agrupada cruza um fator nas linhas com outro fator nas colunas, suportando subcolunas para réplicas individuais em cada célula experimental.",
        L"Fator A = linhas · Fator B = grupos de subcolunas",
        {L"Defina o número de subcolunas (réplicas) por grupo.", L"Nomeie as linhas com os níveis do primeiro fator.", L"Analise com ANOVA de duas ou três vias."},
        [](Project& p) {
            auto t = make_grouped(p, L"Exemplo · Agrupada", TK::grouped,
                {L"Basal", L"1 h", L"4 h"},
                {{L"Veículo", {{10.1, 10.8, 9.9}, {11.2, 10.9, 11.5}, {11.0, 10.6, 11.3}}},
                 {L"Fármaco", {{10.3, 10.0, 10.5}, {15.4, 16.1, 15.8}, {19.2, 18.7, 19.6}}}});
            p.tables.push_back(std::move(t));
            return p.tables.back().id;
        }));

    list.push_back(make_table_entry(TK::contingency,
        L"Tabela de Contingência armazena contagens inteiras de indivíduos classificados simultaneamente em categorias de linha e coluna.",
        L"Células = frequências absolutas inteiras não negativas (R × C)",
        {L"Informe os rótulos das categorias na coluna inicial.", L"Digite apenas contagens inteiras nas colunas de grupo.", L"Use Qui-quadrado, Fisher ou Razão de chances."},
        [](Project& p) {
            auto t = make_columns(p, L"Exemplo · Contingência", TK::contingency,
                {{L"Melhora", {34, 18}}, {L"Sem resposta", {12, 29}}}, {L"Tratamento", L"Placebo"});
            p.tables.push_back(std::move(t));
            return p.tables.back().id;
        }));

    list.push_back(make_table_entry(TK::survival,
        L"Tabela de Sobrevivência registra tempos até o evento ou censura na coluna X e indicadores binários (1 = evento, 0 = censura) nas colunas de cada grupo.",
        L"X ≥ 0 (Tempo) · Colunas de grupo ∈ {0 (censura), 1 (evento)}",
        {L"Registre o tempo de seguimento na coluna Tempo.", L"Preencha 1 para evento observado ou 0 para censura na coluna do grupo.", L"Analise com Kaplan–Meier, Log-rank ou Gehan–Breslow–Wilcoxon."},
        [](Project& p) {
            auto t = make_xy(p, L"Exemplo · Sobrevivência", L"Tempo (dias)",
                {{L"Controle", {1, 1, 1, 0, 1, 1, 1, 0}},
                 {L"Tratado", {0, 1, 0, 1, 1, 0, 1, 0}}},
                {4, 7, 10, 12, 14, 18, 21, 28});
            t.kind = TK::survival;
            p.tables.push_back(std::move(t));
            return p.tables.back().id;
        }));

    list.push_back(make_table_entry(TK::parts,
        L"Tabela Partes de um Todo representa categorias exclusivas e seus valores positivos ou contagens para compor frações, percentuais e gráficos de setor ou rosca.",
        L"fᵢ = xᵢ / Σ xⱼ · %ᵢ = 100 × fᵢ",
        {L"Liste cada categoria na primeira coluna.", L"Insira os valores correspondentes na coluna de valor.", L"Analise com Frações do total, Qui-quadrado de aderência ou gráfico de rosca."},
        [](Project& p) {
            auto t = make_columns(p, L"Exemplo · Partes de um todo", TK::parts,
                {{L"Pacientes", {45, 28, 17, 10}}},
                {L"Resposta completa", L"Resposta parcial", L"Estável", L"Progressão"});
            p.tables.push_back(std::move(t));
            return p.tables.back().id;
        }));

    list.push_back(make_table_entry(TK::variables,
        L"Tabela de Múltiplas Variáveis dispõe uma variável por coluna e um indivíduo ou caso completo por linha, habilitando regressão múltipla e matriz de correlação.",
        L"Linhas = observações/indivíduos · Colunas = variáveis medidas",
        {L"Coloque a variável resposta ou preditoras lado a lado.", L"Mantenha cada linha alinhada ao mesmo indivíduo.", L"Aplique regressão múltipla, matriz de correlação ou modelos logístico/Poisson."},
        [](Project& p) {
            auto t = make_columns(p, L"Exemplo · Múltiplas variáveis", TK::variables,
                {{L"Pressão", {118, 124, 131, 128, 138, 142, 149, 154}},
                 {L"Idade", {32, 38, 45, 41, 52, 56, 61, 65}},
                 {L"IMC", {22.4, 24.1, 25.8, 23.9, 27.5, 28.2, 29.6, 30.1}}});
            p.tables.push_back(std::move(t));
            return p.tables.back().id;
        }));

    list.push_back(make_table_entry(TK::nested,
        L"Tabela Hierárquica (Aninhada) agrupa subcolunas de réplicas técnicas ou amostras biológicas dentro de unidades experimentais maiores pertencentes a cada tratamento.",
        L"Observações ⊂ Subcoluna (unidade) ⊂ Grupo (tratamento)",
        {L"Crie subcolunas para cada unidade experimental independente.", L"Atribua o mesmo nome de grupo às unidades do mesmo tratamento.", L"Execute ANOVA hierárquica de uma via ou Welch por unidade."},
        [](Project& p) {
            auto t = make_grouped(p, L"Exemplo · Hierárquica", TK::nested,
                {L"Corte 1", L"Corte 2", L"Corte 3", L"Corte 4"},
                {{L"Controle", {{11.2, 11.8, 11.5}, {12.4, 12.1, 12.7}, {10.9, 11.3, 11.0}}},
                 {L"Tratado", {{15.8, 16.2, 16.0}, {16.9, 17.3, 16.6}, {15.1, 15.5, 15.4}}}});
            p.tables.push_back(std::move(t));
            return p.tables.back().id;
        }));

    // ===== 2. Analyses (non-fit methods + simulation) =====
    list.push_back(make_analysis_entry(M::describe, L"Estatística descritiva", L"Resumo e exploração",
        L"Resume tendência central, dispersão, quartis e intervalos de confiança de cada coluna selecionada.",
        L"x̄ = (1/n)Σxᵢ · DP = √[Σ(xᵢ−x̄)²/(n−1)] · IC95% = x̄ ± t₀,₀₂₅·EPM",
        {L"Abra Nova análise → Estatística descritiva.", L"Selecione as colunas de valor desejadas.", L"Consulte n, média, mediana, DP, quartis, CV% e média geométrica."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Estatística descritiva", TK::column,
                {{L"Grupo A", {12.1, 13.4, 11.8, 12.9, 14.0, 12.6, 13.1, 12.4}},
                 {L"Grupo B", {15.2, 16.8, 14.9, 16.1, 15.7, 17.0, 15.5, 16.3}}}), M::describe);
        }));

    list.push_back(make_analysis_entry(M::one_sample, L"Teste t de uma amostra", L"Comparação de médias",
        L"Verifica se a média de uma amostra difere significativamente de um valor de referência teórico μ₀.",
        L"t = (x̄ − μ₀) / (DP / √n) · gl = n − 1",
        {L"Selecione uma ou mais colunas numéricas.", L"Informe a média de referência μ₀.", L"Avalie o valor t, p bilateral e o IC95% da diferença."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Teste t de uma amostra", TK::column,
                {{L"Amostra", {11.4, 12.1, 11.8, 12.6, 11.9, 12.3, 11.5, 12.0}}}), M::one_sample, 10.0);
        }));

    list.push_back(make_analysis_entry(M::welch, L"Teste t de Welch", L"Comparação de médias",
        L"Compara duas amostras independentes sem assumir igualdade de variâncias, ajustando os graus de liberdade por Welch–Satterthwaite.",
        L"t = (x̄₁ − x̄₂) / √(s₁²/n₁ + s₂²/n₂)",
        {L"Escolha duas colunas independentes.", L"Use Welch como padrão seguro quando as variâncias podem diferir.", L"Verifique diferença entre médias, gl e p bilateral."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Teste t de Welch", TK::column,
                {{L"Controle", {21.2, 22.0, 20.8, 21.5, 22.4, 21.1}},
                 {L"Tratado", {26.5, 29.1, 24.8, 27.9, 28.4, 25.7}}}), M::welch);
        }));

    list.push_back(make_analysis_entry(M::student, L"Teste t de Student", L"Comparação de médias",
        L"Compara as médias de duas amostras independentes assumindo variância combinada comum entre os grupos.",
        L"t = (x̄₁ − x̄₂) / [s_p √(1/n₁ + 1/n₂)] · gl = n₁ + n₂ − 2",
        {L"Selecione duas colunas independentes com dispersões semelhantes.", L"Execute Teste t de Student.", L"Analise a estimativa pontual da diferença e o IC95%."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Teste t de Student", TK::column,
                {{L"Grupo 1", {14.2, 14.8, 13.9, 15.1, 14.5, 14.0}},
                 {L"Grupo 2", {17.3, 17.9, 16.8, 18.1, 17.5, 17.1}}}), M::student);
        }));

    list.push_back(make_analysis_entry(M::paired, L"Teste t pareado", L"Comparação de médias",
        L"Testa se a média das diferenças pareadas entre duas medições no mesmo sujeito difere de zero.",
        L"dᵢ = xᵢ − yᵢ · t = d̄ / (s_d / √n) · gl = n − 1",
        {L"Alinhe os pares Antes/Depois na mesma linha em duas colunas.", L"Selecione Teste t pareado.", L"Inspecione a diferença média pareada e o p bilateral."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Teste t pareado", TK::column,
                {{L"Pré", {142, 138, 151, 146, 135, 149, 144}},
                 {L"Pós", {129, 126, 137, 134, 125, 136, 131}}}), M::paired);
        }));

    list.push_back(make_analysis_entry(M::ratio_paired_t, L"Teste t pareado por razão", L"Comparação de médias",
        L"Aplica o teste t pareado aos logaritmos das razões B/A quando os efeitos experimentais atuam multiplicativamente em valores estritamente positivos.",
        L"dᵢ = ln(Bᵢ / Aᵢ) · Razão geométrica = exp(d̄)",
        {L"Garanta valores estritamente positivos (> 0) em ambas as colunas.", L"Execute Teste t pareado por razão.", L"Interprete a média geométrica das razões e seu IC95%."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Teste t pareado por razão", TK::column,
                {{L"Basal", {12.4, 18.5, 24.0, 15.2, 29.8, 21.1, 17.6}},
                 {L"Estímulo", {25.1, 36.4, 49.2, 31.0, 58.5, 43.0, 35.8}}}), M::ratio_paired_t);
        }));

    list.push_back(make_analysis_entry(M::anova, L"ANOVA de uma via", L"ANOVA e modelos mistos",
        L"Compara as médias de três ou mais grupos independentes sob homogeneidade de variâncias, decompondo a variância entre e dentro dos grupos.",
        L"F = QM_entre / QM_resíduo · gl₁ = k − 1, gl₂ = N − k",
        {L"Disponha cada grupo em uma coluna.", L"Execute ANOVA de uma via e configure comparações múltiplas se desejar.", L"Verifique F, p e o resumo pós-hoc."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"ANOVA de uma via", TK::column,
                {{L"Controle", {10.2, 10.8, 9.9, 10.5, 11.1, 10.3}},
                 {L"Dose baixa", {13.1, 13.6, 12.8, 13.4, 14.0, 13.2}},
                 {L"Dose alta", {17.5, 18.2, 16.9, 17.8, 18.4, 17.6}}}), M::anova, 0.0,
                ComparisonOptions{ComparisonTest::tukey, ComparisonScope::groups, ComparisonPairs::all, 0.05, true, 0, {}});
        }));

    list.push_back(make_analysis_entry(M::welch_anova, L"ANOVA de Welch", L"ANOVA e modelos mistos",
        L"Compara três ou mais médias independentes sem exigir variâncias iguais entre grupos.",
        L"F_Welch com pesos wᵢ = nᵢ / sᵢ² e gl₂ ajustado",
        {L"Use quando os desvios padrão diferirem entre grupos.", L"Configure comparações Games–Howell, Tamhane T2 ou Dunnett T3.", L"Examine F, gl denominador e p."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"ANOVA de Welch", TK::column,
                {{L"Controle", {10.1, 10.3, 9.9, 10.2, 10.0, 10.4}},
                 {L"Grupo B", {13.5, 15.8, 12.1, 14.9, 16.4, 13.0}},
                 {L"Grupo C", {19.2, 23.4, 17.8, 21.5, 22.1, 18.9}}}), M::welch_anova);
        }));

    list.push_back(make_analysis_entry(M::brown_forsythe_anova, L"ANOVA de Brown–Forsythe", L"ANOVA e modelos mistos",
        L"Testa diferenças entre médias de grupos com variâncias heterogêneas e também avalia a homogeneidade de dispersões via desvios à mediana.",
        L"F* = Σ nᵢ(x̄ᵢ−x̄)² / Σ (1 − nᵢ/N)sᵢ²",
        {L"Selecione três ou mais grupos independentes.", L"Escolha ANOVA de Brown–Forsythe.", L"Analise o teste F* com ajuste de Satterthwaite."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"ANOVA de Brown–Forsythe", TK::column,
                {{L"A", {10.0, 10.4, 9.8, 10.2, 10.1, 9.9}},
                 {L"B", {12.4, 14.8, 11.2, 15.1, 13.7, 12.9}},
                 {L"C", {18.1, 21.5, 16.9, 20.4, 19.2, 22.0}}}), M::brown_forsythe_anova);
        }));

    list.push_back(make_analysis_entry(M::repeated_anova, L"ANOVA de uma via com medidas repetidas", L"ANOVA e modelos mistos",
        L"Analisa três ou mais medições correlacionadas obtidas nos mesmos sujeitos completos ao longo de condições ou tempos.",
        L"F = QM_condição / QM_sujeito×condição · gl = (k−1), (n−1)(k−1)",
        {L"Organize cada linha como um sujeito completo.", L"Execute ANOVA de uma via com medidas repetidas.", L"Avalie o efeito da condição e a variabilidade interindividual."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"ANOVA medidas repetidas", TK::column,
                {{L"Basal", {20.1, 22.3, 19.5, 21.0, 23.1, 20.8}},
                 {L"Semana 2", {24.2, 26.0, 23.8, 25.1, 27.4, 24.5}},
                 {L"Semana 4", {27.5, 29.8, 26.9, 28.4, 30.6, 27.9}}}), M::repeated_anova);
        }));

    list.push_back(make_analysis_entry(M::repeated_gg, L"ANOVA de uma via repetida · Geisser–Greenhouse", L"ANOVA e modelos mistos",
        L"Aplica a correção de esfericidade ε de Geisser–Greenhouse aos graus de liberdade da ANOVA de medidas repetidas.",
        L"gl_ajustado = ε · gl_original · ε ∈ [1/(k−1), 1]",
        {L"Selecione ao menos 3 condições medidas nos mesmos sujeitos.", L"Execute a versão Geisser–Greenhouse para não assumir esfericidade.", L"Consulte ε e o valor p corrigido."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"ANOVA repetida · Geisser–Greenhouse", TK::column,
                {{L"T0", {10.1, 11.4, 9.8, 12.0, 10.6, 11.1}},
                 {L"T1", {13.5, 14.2, 12.9, 16.4, 13.8, 14.0}},
                 {L"T2", {15.1, 17.8, 14.0, 18.2, 16.9, 15.6}},
                 {L"T3", {16.2, 18.4, 15.8, 20.1, 17.5, 16.8}}}), M::repeated_gg);
        }));

    list.push_back(make_analysis_entry(M::mixed_one_way, L"Modelo misto de uma via · REML", L"ANOVA e modelos mistos",
        L"Estima efeitos fixos e variância aleatória de sujeito por máxima verossimilhança restrita (REML), tolerando valores ausentes.",
        L"yᵢⱼ = μⱼ + uᵢ + εᵢⱼ · uᵢ ~ N(0, σ²_suj)",
        {L"Use quando houver sujeitos com observações faltantes.", L"Execute Modelo misto de uma via · REML.", L"Analise as médias marginais e o teste χ² de pareamento."},
        TK::column, [](Project& p) {
            const double nan = std::numeric_limits<double>::quiet_NaN();
            return attach_analysis(p, make_columns(p, L"Modelo misto de uma via · REML", TK::column,
                {{L"Dia 1", {10.2, 11.5, 9.8, 12.1, 10.9, 11.3}},
                 {L"Dia 3", {13.4, 14.8, nan, 15.3, 14.0, 14.5}},
                 {L"Dia 7", {16.1, 17.5, 15.4, 18.0, 16.8, 17.2}}}), M::mixed_one_way);
        }));

    list.push_back(make_analysis_entry(M::holm_welch, L"Comparações de Welch · Holm", L"Comparação de médias",
        L"Executa testes t de Welch para todos os pares de colunas aplicando o ajuste sequencial de Holm para controlar a taxa de erro familiar.",
        L"p_Holm(i) = max_{j ≤ i} min(1, (m − j + 1)·p_(j))",
        {L"Selecione duas ou mais colunas independentes.", L"Execute Comparações de Welch · Holm.", L"Compare os valores de p bruto e p de Holm."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Welch · Holm", TK::column,
                {{L"A", {10.1, 10.6, 9.8, 10.4, 10.2}},
                 {L"B", {12.5, 13.1, 12.2, 12.9, 12.7}},
                 {L"C", {15.8, 16.4, 15.3, 16.0, 15.9}}}), M::holm_welch);
        }));

    list.push_back(make_analysis_entry(M::pearson, L"Correlação de Pearson", L"Correlação e regressão",
        L"Mede a força e direção da associação linear entre pares de variáveis contínuas.",
        L"r = Σ(xᵢ−x̄)(yᵢ−ȳ) / [(n−1) s_x s_y] ∈ [−1, 1]",
        {L"Selecione duas ou mais colunas pareadas por linha.", L"Execute Correlação de Pearson.", L"Inspecione r e o valor p bilateral."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Correlação de Pearson", TK::column,
                {{L"Dose", {1, 2, 3, 4, 5, 6, 7, 8}},
                 {L"Efeito", {2.3, 4.1, 5.8, 8.2, 9.7, 12.1, 13.8, 16.2}}}), M::pearson);
        }));

    list.push_back(make_analysis_entry(M::spearman, L"Correlação de Spearman", L"Correlação e regressão",
        L"Avalia associação monotônica por postos médios entre pares de variáveis, sendo robusta a assimetria e extremos.",
        L"ρ = Pearson(postos(X), postos(Y))",
        {L"Use para relações monotônicas não lineares ou ordinais.", L"Execute Correlação de Spearman.", L"Consulte ρ e o valor p assintótico."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Correlação de Spearman", TK::column,
                {{L"Exposição", {1, 2, 4, 8, 16, 32, 64, 128}},
                 {L"Escore", {2, 3, 5, 8, 13, 21, 34, 55}}}), M::spearman);
        }));

    list.push_back(make_analysis_entry(M::correlation_matrix, L"Matriz de correlação", L"Correlação e regressão",
        L"Calcula todos os coeficientes r de Pearson ou ρ de Spearman em pares entre múltiplas variáveis com R², IC95% e p.",
        L"rᵢⱼ ∈ [−1, 1] · IC95% via transformação z de Fisher",
        {L"Reúna as variáveis em uma tabela Múltiplas variáveis ou Colunas.", L"Escolha Pearson ou Spearman nas opções.", L"Avalie os pares mais correlacionados e sua significância."},
        TK::variables, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Matriz de correlação", TK::variables,
                {{L"Glicose", {88, 94, 102, 110, 118, 126, 135, 144}},
                 {L"Insulina", {6.2, 7.1, 8.5, 9.9, 11.4, 13.0, 14.8, 16.5}},
                 {L"IMC", {21.5, 22.8, 24.0, 25.1, 26.8, 27.9, 29.3, 30.8}},
                 {L"HDL", {62, 58, 55, 51, 48, 45, 42, 39}}}), M::correlation_matrix, 0.0);
        }));

    list.push_back(make_analysis_entry(M::multiple_linear, L"Regressão linear múltipla", L"Correlação e regressão",
        L"Ajusta uma resposta contínua a múltiplos preditores simultâneos por decomposição QR, estimando coeficientes parciais e R² ajustado.",
        L"Y = β₀ + β₁X₁ + … + β_k X_k + ε",
        {L"Coloque a resposta na primeira coluna selecionada e os preditores em seguida.", L"Execute Regressão linear múltipla.", L"Analise coeficientes, EP, t, p e R² ajustado."},
        TK::variables, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Regressão múltipla", TK::variables,
                {{L"Rendimento", {52, 58, 63, 61, 70, 76, 74, 83, 89, 92}},
                 {L"Temperatura", {20, 22, 24, 21, 26, 28, 25, 30, 32, 33}},
                 {L"Catalisador", {1.0, 1.2, 1.5, 1.8, 1.6, 2.0, 2.3, 2.2, 2.6, 2.9}}}), M::multiple_linear);
        }));

    list.push_back(make_analysis_entry(M::area, L"Área sob a curva", L"Correlação e regressão",
        L"Integra numericamente a área sob a curva Y(X) pela regra dos trapézios após calcular a média das réplicas em cada X.",
        L"AUC = Σ ½ (Xᵢ₊₁ − Xᵢ)(Yᵢ + Yᵢ₊₁)",
        {L"Insira os pontos de tempo ou concentração em X.", L"Execute Área sob a curva.", L"Compare a AUC total de cada série Y."},
        TK::xy, [](Project& p) {
            return attach_analysis(p, make_xy(p, L"Área sob a curva", L"Tempo (h)",
                {{L"Fármaco A", {0.0, 8.5, 14.2, 11.6, 7.8, 4.3, 2.1, 0.9}},
                 {L"Fármaco B", {0.0, 6.2, 10.4, 9.5, 6.9, 4.1, 2.4, 1.2}}},
                {0, 1, 2, 4, 6, 8, 12, 24}), M::area);
        }));

    list.push_back(make_analysis_entry(M::compare_linear_slopes, L"Comparação de inclinações e interceptos", L"Correlação e regressão",
        L"Compara retas de regressão entre duas ou mais séries XY por ANCOVA, testando primeiro igualdade de inclinações e depois de elevações.",
        L"H₀: β₁ = … = β_k (F_inclinações) · H₀: α₁ = … = α_k",
        {L"Prepare uma tabela XY com pelo menos duas séries Y.", L"Execute Comparação de inclinações e interceptos.", L"Verifique F_inclinações e o teste de interceptos comum."},
        TK::xy, [](Project& p) {
            return attach_analysis(p, make_xy(p, L"Comparação de retas", L"Concentração",
                {{L"Ensaio 1", {2.1, 4.2, 6.0, 8.1, 10.3, 12.2, 14.0}},
                 {L"Ensaio 2", {5.0, 7.1, 8.9, 11.2, 13.0, 15.1, 17.2}}},
                {1, 2, 3, 4, 5, 6, 7}), M::compare_linear_slopes);
        }));

    list.push_back(make_analysis_entry(M::deming_regression, L"Regressão de Deming (Modelo II)", L"Correlação e regressão",
        L"Ajusta uma relação linear considerando erro de medição tanto em X quanto em Y segundo a razão de variâncias λ = σₓ²/σᵧ².",
        L"Minimiza Σ [(xᵢ − x̂ᵢ)²/λ + (yᵢ − ŷᵢ)²] · EP por Jackknife",
        {L"Informe X e Y sujeitos a erro analítico em uma tabela XY.", L"Defina λ = 1,0 para regressão ortogonal ou ajuste conforme precisão.", L"Avalie inclinação, intercepto e IC95%."},
        TK::xy, [](Project& p) {
            return attach_analysis(p, make_xy(p, L"Regressão de Deming", L"Método de referência",
                {{L"Método novo", {10.4, 19.6, 30.8, 39.5, 50.9, 59.8, 70.6, 80.2}}},
                {10, 20, 30, 40, 50, 60, 70, 80}), M::deming_regression, 1.0);
        }));

    list.push_back(make_analysis_entry(M::logistic_regression, L"Regressão logística binária", L"Correlação e regressão",
        L"Modela a probabilidade de um desfecho binário Y ∈ {0, 1} em função de X por máxima verossimilhança, reportando razão de chances e AUC.",
        L"logit(P(Y=1)) = β₀ + β₁X · OR = exp(β₁)",
        {L"Use valores binários 0 e 1 na coluna resposta.", L"Execute Regressão logística binária.", L"Inspecione β₀, β₁, razão de chances, AIC e AUC."},
        TK::xy, [](Project& p) {
            return attach_analysis(p, make_xy(p, L"Regressão logística", L"Biomarcador",
                {{L"Desfecho (0/1)", {0, 0, 0, 1, 0, 0, 1, 1, 0, 1, 1, 1}}},
                {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12}), M::logistic_regression);
        }));

    list.push_back(make_analysis_entry(M::poisson_regression, L"Regressão de Poisson", L"Correlação e regressão",
        L"Modela contagens inteiras não negativas por função de ligação logarítmica, estimando razões de taxa por unidade de X.",
        L"ln(μ) = β₀ + β₁X · Razão de taxa = exp(β₁)",
        {L"Insira contagens inteiras ≥ 0 em Y.", L"Execute Regressão de Poisson.", L"Avalie β₁, razão de taxa exp(β₁), desvio e AIC."},
        TK::xy, [](Project& p) {
            return attach_analysis(p, make_xy(p, L"Regressão de Poisson", L"Exposição",
                {{L"Eventos", {1, 2, 3, 4, 6, 8, 11, 14, 18}}},
                {0, 1, 2, 3, 4, 5, 6, 7, 8}), M::poisson_regression);
        }));

    list.push_back(make_analysis_entry(M::fit_spline_lowess, L"Spline e suavização LOWESS", L"Correlação e regressão",
        L"Constrói curvas interpoladoras suaves por spline cúbica natural, spline de Akima ou regressão local ponderada LOWESS.",
        L"Spline cúbica natural C² / Akima / LOWESS tricúbico",
        {L"Escolha o método de suavização desejado (Spline ou LOWESS).", L"Execute sobre uma série XY ordenada.", L"Vincule a análise a um gráfico XY para visualizar a curva."},
        TK::xy, [](Project& p) {
            return attach_analysis(p, make_xy(p, L"Spline cúbica e LOWESS", L"Tempo",
                {{L"Sinal", {1.2, 2.8, 5.1, 7.9, 9.4, 8.7, 6.2, 4.1, 2.5, 1.9}}},
                {0, 1, 2, 3, 4, 5, 6, 7, 8, 9}), M::fit_spline_lowess, 0.0);
        }));

    list.push_back(make_analysis_entry(M::smooth_differentiate_integrate, L"Suavização, derivada e integral", L"Correlação e regressão",
        L"Aplica filtro Savitzky–Golay, calcula primeira ou segunda derivada numérica dY/dX ou obtém a integral acumulada ∫Y dX.",
        L"Savitzky–Golay (5 pts) · dY/dX · d²Y/dX² · ∫Y dX",
        {L"Selecione a operação desejada no diálogo de análise.", L"Execute sobre pontos XY em ordem crescente.", L"Consulte a tabela numérica resultante e a curva gerada."},
        TK::xy, [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Derivada e suavização", L"X", L"Sinal",
                linspace(0.0, 10.0, 11), [](double x) { return std::exp(-0.3 * (x - 5.0) * (x - 5.0)) * 10.0; }),
                M::smooth_differentiate_integrate, 0.0);
        }));

    list.push_back(make_analysis_entry(M::mann_whitney, L"Mann–Whitney", L"Testes não paramétricos",
        L"Compara duas amostras independentes pelas somas de postos sem assumir normalidade, usando cálculo exato para amostras pequenas.",
        L"U₁ = R₁ − n₁(n₁+1)/2 · Postos médios para empates",
        {L"Selecione duas colunas independentes.", L"Execute Mann–Whitney.", L"Analise U₁, U₂ e o valor p bilateral."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Mann–Whitney", TK::column,
                {{L"Placebo", {4.2, 5.1, 3.8, 6.4, 4.9, 5.5, 4.1, 5.0}},
                 {L"Ativo", {7.3, 8.6, 6.9, 9.2, 8.1, 7.8, 8.9, 7.5}}}), M::mann_whitney);
        }));

    list.push_back(make_analysis_entry(M::wilcoxon_paired, L"Wilcoxon pareado", L"Testes não paramétricos",
        L"Compara duas amostras pareadas ordenando as magnitudes das diferenças não nulas pelos postos sinalizados.",
        L"W+ = Σ_{dᵢ>0} R(|dᵢ|) · W− = Σ_{dᵢ<0} R(|dᵢ|)",
        {L"Disponha os pares na mesma linha em duas colunas.", L"Execute Wilcoxon pareado.", L"Verifique W+, W− e o p exato ou aproximado."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Wilcoxon pareado", TK::column,
                {{L"Antes", {18, 22, 16, 25, 20, 19, 24, 21}},
                 {L"Depois", {13, 17, 14, 18, 15, 16, 17, 15}}}), M::wilcoxon_paired);
        }));

    list.push_back(make_analysis_entry(M::wilcoxon_one_sample, L"Wilcoxon de uma amostra", L"Testes não paramétricos",
        L"Avalia se a mediana populacional difere de um valor de referência teórico usando os postos das diferenças absolutas.",
        L"dᵢ = xᵢ − m₀ · Postos sinalizados de |dᵢ|",
        {L"Selecione uma coluna de observações.", L"Informe a mediana de referência m₀.", L"Consulte W+, W− e p bilateral."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Wilcoxon de uma amostra", TK::column,
                {{L"Escore", {6.2, 7.1, 5.9, 8.4, 7.5, 6.8, 7.9, 6.5}}}), M::wilcoxon_one_sample, 5.0);
        }));

    list.push_back(make_analysis_entry(M::kruskal_wallis, L"Kruskal–Wallis", L"Testes não paramétricos",
        L"Alternativa não paramétrica à ANOVA de uma via para comparar três ou mais grupos independentes por postos globais.",
        L"H = [12/(N(N+1)) Σ Rⱼ²/nⱼ − 3(N+1)] / correção de empates",
        {L"Selecione três ou mais colunas independentes.", L"Execute Kruskal–Wallis com teste de Dunn opcional.", L"Inspecione a estatística H, gl e p."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Kruskal–Wallis", TK::column,
                {{L"Grupo A", {3.1, 4.0, 3.6, 4.2, 3.8, 4.5, 3.4}},
                 {L"Grupo B", {5.4, 6.1, 5.8, 6.5, 5.9, 6.3, 5.6}},
                 {L"Grupo C", {8.2, 9.1, 8.7, 9.5, 8.9, 9.0, 8.4}}}), M::kruskal_wallis);
        }));

    list.push_back(make_analysis_entry(M::friedman, L"Friedman", L"Testes não paramétricos",
        L"Compara três ou mais condições pareadas ordenando as observações dentro de cada bloco (sujeito) completo.",
        L"χ²_F = [12/(nk(k+1)) Σ Rⱼ² − 3n(k+1)] / correção",
        {L"Mantenha cada sujeito em uma linha com todas as condições.", L"Execute Friedman.", L"Veja χ², gl, p e comparações de Dunn pareadas."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Teste de Friedman", TK::column,
                {{L"Basal", {2.1, 3.0, 2.5, 2.8, 3.2, 2.4}},
                 {L"Trat. 1", {4.2, 5.1, 4.8, 4.9, 5.5, 4.6}},
                 {L"Trat. 2", {6.8, 7.5, 7.1, 7.4, 8.0, 6.9}}}), M::friedman);
        }));

    list.push_back(make_analysis_entry(M::normality_tests, L"Testes de normalidade e lognormalidade", L"Diagnóstico e limpeza",
        L"Executa simultaneamente os testes Shapiro–Wilk, D'Agostino–Pearson, Anderson–Darling e Kolmogorov–Smirnov (Lilliefors) e gera coordenadas Q–Q.",
        L"Shapiro–Wilk W · D'Agostino K² · Anderson–Darling A²* · KS D",
        {L"Escolha escala original ou lognormalidade (ln Y).", L"Execute sobre amostras com n ≥ 8 para todos os testes.", L"Verifique os valores p e gere um gráfico Q–Q."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Testes de normalidade", TK::column,
                {{L"Amostra A", {9.8, 10.4, 11.1, 10.2, 9.5, 10.8, 11.3, 10.0, 10.6, 9.9, 10.3, 10.7}},
                 {L"Amostra B", {14.2, 15.1, 13.8, 14.9, 15.6, 14.4, 15.0, 14.1, 13.9, 14.7, 15.3, 14.5}}}),
                M::normality_tests, 0.0);
        }));

    list.push_back(make_analysis_entry(M::identify_outliers, L"Identificar outliers (ROUT / Grubbs)", L"Diagnóstico e limpeza",
        L"Detecta valores discrepantes pelo método robusto ROUT (controle de FDR Q) ou pelo teste clássico/iterativo de Grubbs.",
        L"ROUT: tᵢ = |yᵢ − mediana| / (1,4826·MAD) · Grubbs: G = max|yᵢ − x̄|/DP",
        {L"Selecione ROUT (Q = 1%) ou Grubbs nas opções.", L"Execute sobre uma ou mais colunas.", L"Inspecione os pontos sinalizados e as estatísticas limpas."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Identificação de outliers", TK::column,
                {{L"Ensaio", {10.2, 10.6, 10.1, 10.8, 10.4, 10.5, 10.3, 10.7, 42.5, 10.2}}}),
                M::identify_outliers, 1.0);
        }));

    list.push_back(make_analysis_entry(M::kolmogorov_smirnov_2sample, L"Kolmogorov–Smirnov (2 amostras)", L"Testes não paramétricos",
        L"Compara globalmente duas distribuições empíricas contínuas pela maior distância vertical entre suas funções acumuladas.",
        L"D = sup_x |F₁(x) − F₂(x)|",
        {L"Selecione exatamente duas colunas independentes.", L"Execute Kolmogorov–Smirnov (2 amostras).", L"Avalie D e o valor p assintótico de Smirnov."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Kolmogorov–Smirnov 2 amostras", TK::column,
                {{L"Distribuição 1", {10.1, 11.2, 10.8, 12.0, 11.5, 10.4, 11.9, 11.0, 10.6, 11.3}},
                 {L"Distribuição 2", {14.2, 15.6, 13.9, 16.4, 15.1, 14.8, 16.0, 15.3, 14.5, 15.8}}}),
                M::kolmogorov_smirnov_2sample);
        }));

    list.push_back(make_analysis_entry(M::roc, L"Curva ROC", L"Diagnóstico clínico e concordância",
        L"Avalia o desempenho discriminatório de um marcador contínuo entre uma classe negativa e uma positiva, calculando AUC e sensibilidade/especificidade por limiar.",
        L"AUC = P(X_pos > X_neg) + ½ P(X_pos = X_neg)",
        {L"Selecione primeiro a coluna negativa e depois a positiva.", L"Execute Curva ROC.", L"Crie um gráfico Curva ROC vinculado a esta análise."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Análise ROC", TK::column,
                {{L"Negativos", {1.2, 1.8, 2.1, 2.5, 1.9, 2.8, 2.3, 1.6}},
                 {L"Positivos", {3.4, 4.1, 3.8, 5.2, 4.6, 3.9, 4.9, 5.5}}}), M::roc);
        }));

    list.push_back(make_analysis_entry(M::bland_altman, L"Bland–Altman", L"Diagnóstico clínico e concordância",
        L"Avalia a concordância entre dois métodos quantitativos analisando o viés médio e os limites de concordância de 95% das diferenças.",
        L"Viés = média(A − B) · Limites = Viés ± 1,96 · DP(A − B)",
        {L"Coloque os dois métodos pareados em duas colunas.", L"Execute Bland–Altman.", L"Vincule ao gráfico de concordância Bland–Altman."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Concordância Bland–Altman", TK::column,
                {{L"Método A", {102, 114, 126, 138, 145, 158, 169, 181, 192, 205}},
                 {L"Método B", {100, 116, 124, 141, 143, 160, 166, 184, 190, 203}}}), M::bland_altman);
        }));

    list.push_back(make_analysis_entry(M::p_values, L"Ajustar valores de p", L"Diagnóstico e limpeza",
        L"Aplica correções para múltiplos testes (FDR BKY, Benjamini–Hochberg, Benjamini–Yekutieli, Holm–Šídák, Bonferroni ou Šídák) sobre uma lista de valores p.",
        L"q_(i) ≤ (m / i) · p_(i) (Benjamini–Hochberg)",
        {L"Liste os valores p brutos em [0, 1] numa coluna.", L"Escolha o método de controle de erro e o limiar α/FDR.", L"Visualize descobertas na tabela ou no gráfico Distribuição de valores de p."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Ajuste de valores de p", TK::column,
                {{L"p bruto", {0.0008, 0.004, 0.013, 0.029, 0.047, 0.11, 0.24, 0.41, 0.67, 0.88}}}),
                M::p_values, 0.0,
                ComparisonOptions{ComparisonTest::benjamini_krieger_yekutieli, ComparisonScope::groups, ComparisonPairs::all, 0.05, true, 0, {}});
        }));

    list.push_back(make_analysis_entry(M::frequency_distribution, L"Distribuição de frequências", L"Resumo e exploração",
        L"Tabula contagens, frações ou percentuais por classes automáticas, definidas ou distribuição acumulada exata.",
        L"Contagem / Fração = nᵢ / N / Percentual = 100·nᵢ / N",
        {L"Selecione uma ou mais colunas de dados.", L"Escolha classe automática, fixa ou acumulada exata.", L"Marque Criar gráfico para gerar o histograma correspondente."},
        TK::column, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Distribuição de frequências", TK::column,
                {{L"Medidas", {12.1, 13.4, 14.0, 14.6, 15.2, 15.5, 15.9, 16.2, 16.4, 16.8,
                              17.1, 17.5, 17.9, 18.3, 18.7, 19.2, 19.8, 20.4, 21.0, 22.1}}}),
                M::frequency_distribution, 0.0, std::nullopt, FrequencyOptions{});
        }));

    list.push_back(make_analysis_entry(M::simulation, L"Simulação com ruído gaussiano", L"Resumo e exploração",
        L"Gera uma tabela vinculada somando ruído normal N(0, DP²) às séries de valor de uma tabela existente, mantendo uma semente reproduzível.",
        L"Y_sim = Y_origem + ε · ε ~ N(0, DP²)",
        {L"Selecione uma tabela de origem com colunas de valor.", L"Informe o desvio padrão do ruído.", L"Use Regenerar simulação para sortear nova semente quando desejar."},
        TK::xy, [](Project& p) {
            auto src = make_xy_fn(p, L"Curva base", L"X", L"Sinal", {1, 2, 3, 4, 5, 6, 7, 8},
                                  [](double x) { return 5.0 + 3.0 * x; });
            const auto src_id = src.id;
            p.tables.push_back(std::move(src));
            return add_simulation(p, src_id, L"Simulação com ruído gaussiano", 0.75, 42);
        }));

    // Grouped / Factorial / Repeated / Mixed / Nested
    list.push_back(make_analysis_entry(M::two_way, L"ANOVA de duas vias", L"ANOVA e modelos mistos",
        L"Avalia efeitos principais de linha, coluna e interação entre dois fatores fixos usando somas de quadrados Tipo III.",
        L"yᵢⱼₖ = μ + αᵢ + βⱼ + (αβ)ᵢⱼ + εᵢⱼₖ",
        {L"Use tabela Agrupada com ao menos 2 linhas e 2 grupos.", L"Forneça réplicas nas subcolunas para estimar o resíduo.", L"Configure comparações pós-hoc por células ou efeitos simples."},
        TK::grouped, [](Project& p) {
            return attach_analysis(p, make_grouped(p, L"ANOVA de duas vias", TK::grouped,
                {L"Dose 1", L"Dose 2", L"Dose 3"},
                {{L"Controle", {{10.1, 10.6, 10.3}, {12.4, 12.9, 12.6}, {14.2, 14.7, 14.5}}},
                 {L"Tratado", {{11.2, 11.7, 11.4}, {16.8, 17.4, 17.0}, {22.1, 22.8, 22.5}}}}), M::two_way);
        }));

    list.push_back(make_analysis_entry(M::three_way, L"ANOVA de três vias", L"ANOVA e modelos mistos",
        L"Testa três fatores principais e suas interações duplas e triplas nomeando os grupos como «nível B | nível C».",
        L"Fatores A (linhas) × B × C (grupos «B | C»)",
        {L"Nomeie os quatro grupos como «B1 | C1», «B1 | C2», «B2 | C1», «B2 | C2».", L"Inclua pelo menos duas linhas e réplicas nas subcolunas.", L"Execute ANOVA de três vias."},
        TK::grouped, [](Project& p) {
            return attach_analysis(p, make_grouped(p, L"ANOVA de três vias", TK::grouped,
                {L"A1", L"A2"},
                {{L"B1 | C1", {{10.1, 10.5}, {12.3, 12.8}}},
                 {L"B1 | C2", {{11.4, 11.9}, {14.1, 14.6}}},
                 {L"B2 | C1", {{13.2, 13.7}, {17.0, 17.5}}},
                 {L"B2 | C2", {{15.1, 15.6}, {20.4, 21.0}}}}), M::three_way);
        }));

    auto make_grouped_3x2 = [](Project& p, std::wstring name) {
        return make_grouped(p, std::move(name), TK::grouped,
            {L"Tempo 1", L"Tempo 2", L"Tempo 3"},
            {{L"Controle", {{10.1, 11.3, 9.8, 12.0}, {11.4, 12.1, 10.9, 13.5}, {12.0, 13.2, 11.6, 14.1}}},
             {L"Tratado",  {{10.5, 11.1, 10.2, 11.8}, {14.8, 15.9, 13.7, 16.6}, {18.2, 19.5, 17.1, 20.8}}}});
    };

    auto make_grouped_3x2_missing = [](Project& p, std::wstring name) {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        return make_grouped(p, std::move(name), TK::grouped,
            {L"Tempo 1", L"Tempo 2", L"Tempo 3"},
            {{L"Controle", {{10.1, 11.3, 9.8, 12.0, 10.7}, {11.4, 12.1, nan, 13.5, 11.9}, {12.0, 13.2, 11.6, 14.1, 12.5}}},
             {L"Tratado",  {{10.5, 11.1, 10.2, 11.8, 10.9}, {14.8, 15.9, 13.7, 16.6, 15.2}, {18.2, 19.5, 17.1, 20.8, nan}}}});
    };

    list.push_back(make_analysis_entry(M::repeated_rows, L"ANOVA de duas vias · pareamento na linha", L"ANOVA e modelos mistos",
        L"Modela medidas repetidas no fator das linhas enquanto diferentes sujeitos compõem os grupos das colunas.",
        L"Fator repetido = Linhas · Entre sujeitos = Grupos",
        {L"Mantenha a mesma ordem de sujeitos nas subcolunas de cada grupo.", L"Execute ANOVA de duas vias · pareamento na linha.", L"Avalie efeito de tempo, grupo e interação."},
        TK::grouped, [=](Project& p) { return attach_analysis(p, make_grouped_3x2(p, L"Pareamento na linha"), M::repeated_rows); }));

    list.push_back(make_analysis_entry(M::repeated_columns, L"ANOVA de duas vias · pareamento na coluna", L"ANOVA e modelos mistos",
        L"Modela medidas repetidas entre as condições das colunas com sujeitos independentes em cada linha.",
        L"Fator repetido = Grupos · Entre sujeitos = Linhas",
        {L"Cada subcoluna dentro da linha pertence ao mesmo sujeito sob condições distintas.", L"Execute pareamento na coluna.", L"Consulte os testes F de estrato."},
        TK::grouped, [=](Project& p) { return attach_analysis(p, make_grouped_3x2(p, L"Pareamento na coluna"), M::repeated_columns); }));

    list.push_back(make_analysis_entry(M::repeated_rows_gg, L"ANOVA pareada na linha · Geisser–Greenhouse", L"ANOVA e modelos mistos",
        L"Aplica correção de esfericidade Geisser–Greenhouse ao fator repetido nas linhas em desenhos de duas vias.",
        L"gl_corrigido = ε · gl (fator linhas e interação)",
        {L"Use com 3 ou mais linhas repetidas.", L"Execute Geisser–Greenhouse na linha.", L"Inspecione ε e os graus de liberdade corrigidos."},
        TK::grouped, [=](Project& p) { return attach_analysis(p, make_grouped_3x2(p, L"Pareada linha · GG"), M::repeated_rows_gg); }));

    list.push_back(make_analysis_entry(M::repeated_columns_gg, L"ANOVA pareada na coluna · Geisser–Greenhouse", L"ANOVA e modelos mistos",
        L"Aplica correção de esfericidade Geisser–Greenhouse ao fator repetido nos grupos das colunas.",
        L"gl_corrigido = ε · gl (fator colunas e interação)",
        {L"Use quando houver medidas repetidas nas colunas.", L"Execute Geisser–Greenhouse na coluna.", L"Verifique ε e os valores p ajustados."},
        TK::grouped, [=](Project& p) { return attach_analysis(p, make_grouped_3x2(p, L"Pareada coluna · GG"), M::repeated_columns_gg); }));

    list.push_back(make_analysis_entry(M::mixed_rows, L"Modelo misto de duas vias · pareamento na linha", L"ANOVA e modelos mistos",
        L"Modelo misto REML equivalente à ANOVA de duas vias com medidas repetidas nas linhas, acomodando dados incompletos.",
        L"REML com intercepto aleatório por sujeito (linhas repetidas)",
        {L"Use quando faltarem observações em algum tempo.", L"Execute Modelo misto · pareamento na linha.", L"Consulte variâncias e testes F."},
        TK::grouped, [=](Project& p) { return attach_analysis(p, make_grouped_3x2_missing(p, L"Misto · linha"), M::mixed_rows); }));

    list.push_back(make_analysis_entry(M::mixed_columns, L"Modelo misto de duas vias · pareamento na coluna", L"ANOVA e modelos mistos",
        L"Modelo misto REML com medidas repetidas entre grupos de colunas, tolerando sujeitos com medições ausentes.",
        L"REML com simetria composta entre colunas",
        {L"Disponha cada sujeito na mesma posição de subcoluna.", L"Execute Modelo misto · pareamento na coluna.", L"Avalie os efeitos fixos e o teste de pareamento."},
        TK::grouped, [=](Project& p) { return attach_analysis(p, make_grouped_3x2_missing(p, L"Misto · coluna"), M::mixed_columns); }));

    list.push_back(make_analysis_entry(M::repeated_both, L"ANOVA de duas vias · dois fatores repetidos", L"ANOVA e modelos mistos",
        L"Analisa sujeitos medidos em todas as combinações de linhas e colunas simultaneamente.",
        L"Três estratos de erro: Sujeito×Linha, Sujeito×Coluna, Sujeito×Linha×Coluna",
        {L"Mantenha as mesmas posições de subcoluna como mesmos sujeitos.", L"Execute ANOVA · dois fatores repetidos.", L"Examine cada fator e a interação."},
        TK::grouped, [=](Project& p) { return attach_analysis(p, make_grouped_3x2(p, L"Dois fatores repetidos"), M::repeated_both); }));

    list.push_back(make_analysis_entry(M::repeated_both_gg, L"ANOVA · dois fatores repetidos · Geisser–Greenhouse", L"ANOVA e modelos mistos",
        L"Aplica correções de esfericidade individuais ε para linhas, colunas e interação quando ambos os fatores são repetidos.",
        L"ε_A, ε_B e ε_AB calculados sobre matrizes de covariância projetadas",
        {L"Requer sujeitos completos em todas as combinações.", L"Execute com correção Geisser–Greenhouse.", L"Observe os valores de ε por efeito."},
        TK::grouped, [=](Project& p) { return attach_analysis(p, make_grouped_3x2(p, L"Dois repetidos · GG"), M::repeated_both_gg); }));

    list.push_back(make_analysis_entry(M::mixed_both, L"Modelo misto · dois fatores repetidos", L"ANOVA e modelos mistos",
        L"Estima por REML componentes de variância aleatória para sujeito, sujeito×linha e sujeito×coluna mesmo com células faltantes.",
        L"REML com três efeitos aleatórios cruzados",
        {L"Garanta sujeitos cobrindo todas as combinações e alguns pares cruzados.", L"Execute Modelo misto · dois fatores repetidos.", L"Consulte as variâncias estimadas."},
        TK::grouped, [=](Project& p) { return attach_analysis(p, make_grouped_3x2_missing(p, L"Misto · dois repetidos"), M::mixed_both); }));

    list.push_back(make_analysis_entry(M::mixed_both_gg, L"Modelo misto · dois fatores repetidos · Geisser–Greenhouse", L"ANOVA e modelos mistos",
        L"Combina estimação REML para dados incompletos nos dois fatores repetidos com correção de esfericidade de Geisser–Greenhouse.",
        L"REML + ε estimado pelos pares observados",
        {L"Use quando houver falhas de coleta em desenho duplamente repetido.", L"Execute Modelo misto · dois repetidos · GG.", L"Inspecione os gl corrigidos e ε."},
        TK::grouped, [=](Project& p) { return attach_analysis(p, make_grouped_3x2_missing(p, L"Misto · dois repetidos · GG"), M::mixed_both_gg); }));

    auto make_three_way_rep = [](Project& p, std::wstring name, bool missing) {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        return make_grouped(p, std::move(name), TK::grouped,
            {L"A1", L"A2"},
            {{L"B1 | C1", {{10.1, 11.2, 9.9, 10.6}, {12.4, 13.5, 12.1, 13.0}}},
             {L"B1 | C2", {{11.3, 12.4, 11.0, 11.8}, {14.2, 15.1, missing ? nan : 13.8, 14.7}}},
             {L"B2 | C1", {{13.0, 14.2, 12.8, 13.5}, {16.8, 17.9, 16.3, 17.2}}},
             {L"B2 | C2", {{14.9, 16.0, 14.5, 15.4}, {19.5, 20.6, 19.1, 20.0}}}});
    };

    list.push_back(make_analysis_entry(M::repeated_three_way, L"ANOVA de três vias · medidas repetidas", L"ANOVA e modelos mistos",
        L"Analisa desenhos fatoriais 2×2×R em que um, dois ou os três fatores são medidas repetidas nos mesmos sujeitos.",
        L"Fatores «nível B | nível C» + máscara de fatores repetidos",
        {L"Nomeie os grupos como «nível B | nível C».", L"Escolha quais fatores têm medidas repetidas e a opção de esfericidade.", L"Analise efeitos principais e interações."},
        TK::grouped, [=](Project& p) { return attach_analysis(p, make_three_way_rep(p, L"3 vias · medidas repetidas", false), M::repeated_three_way, 1.0); }));

    list.push_back(make_analysis_entry(M::mixed_three_way, L"Modelo misto de três vias (REML)", L"ANOVA e modelos mistos",
        L"Estima efeitos fixos e estratos aleatórios em desenhos de três vias com fatores repetidos mesmo diante de dados incompletos.",
        L"REML multivariado por coortes de fatores entre sujeitos",
        {L"Organize os 4 grupos «B | C» e escolha os fatores repetidos.", L"Execute Modelo misto de três vias (REML).", L"Verifique os testes F e componentes de variância."},
        TK::grouped, [=](Project& p) { return attach_analysis(p, make_three_way_rep(p, L"3 vias · modelo misto", true), M::mixed_three_way, 1.0); }));

    list.push_back(make_analysis_entry(M::rowwise_welch, L"Testes t por linha · Welch com Holm", L"ANOVA e modelos mistos",
        L"Executa um teste t de Welch independente para cada linha da tabela agrupada e ajusta os valores p pelo método de Holm.",
        L"Teste t de Welch por linha + p_Holm entre linhas",
        {L"Disponha dois grupos com réplicas em cada linha.", L"Execute Testes t por linha · Welch com Holm.", L"Identifique quais linhas permanecem significativas após correção."},
        TK::grouped, [](Project& p) {
            return attach_analysis(p, make_grouped(p, L"Testes t por linha", TK::grouped,
                {L"Gene 1", L"Gene 2", L"Gene 3", L"Gene 4"},
                {{L"Controle", {{5.1, 5.4, 4.9}, {8.2, 8.5, 8.0}, {3.4, 3.6, 3.5}, {6.1, 6.4, 6.0}}},
                 {L"Tratado",  {{8.9, 9.3, 8.7}, {8.4, 8.3, 8.6}, {6.8, 7.2, 6.9}, {6.2, 6.5, 6.1}}}}), M::rowwise_welch);
        }));

    list.push_back(make_analysis_entry(M::row_statistics, L"Estatísticas por linha", L"Resumo e exploração",
        L"Calcula média, DP, EPM, IC95%, %CV e n em cada linha separadamente por grupo de subcolunas.",
        L"Resumo linha a linha para cada série de réplicas",
        {L"Use em tabelas Agrupada ou XY com réplicas.", L"Execute Estatísticas por linha.", L"Consulte média, erro padrão e variabilidade por ponto."},
        TK::grouped, [](Project& p) {
            return attach_analysis(p, make_grouped(p, L"Estatísticas por linha", TK::grouped,
                {L"0 h", L"2 h", L"4 h", L"8 h"},
                {{L"Controle", {{10.1, 10.5, 9.9}, {11.2, 11.8, 11.4}, {12.5, 12.1, 12.8}, {13.1, 13.6, 13.3}}},
                 {L"Tratado",  {{10.2, 9.8, 10.4}, {14.5, 15.1, 14.8}, {19.2, 18.7, 19.6}, {24.1, 23.6, 24.5}}}}), M::row_statistics);
        }));

    list.push_back(make_analysis_entry(M::nested_welch, L"Welch sobre as médias por unidade", L"ANOVA e modelos mistos",
        L"Evita pseudorreplicação resumindo cada subcoluna independente em sua média antes de comparar dois grupos pelo teste t de Welch.",
        L"x̄_unidade → Teste t de Welch entre grupos",
        {L"Agrupe subcolunas (unidades) sob dois tratamentos.", L"Execute Welch sobre as médias por unidade.", L"Analise n₁, n₂ (unidades) e p bilateral."},
        TK::nested, [](Project& p) {
            return attach_analysis(p, make_grouped(p, L"Welch hierárquico por unidade", TK::nested,
                {L"Rep 1", L"Rep 2", L"Rep 3", L"Rep 4"},
                {{L"Controle", {{10.1, 10.4, 10.2}, {11.3, 11.0, 11.5}, {9.8, 10.1, 9.9}}},
                 {L"Tratado",  {{14.5, 14.9, 14.6}, {15.8, 15.4, 16.0}, {14.1, 14.4, 14.2}}}}), M::nested_welch);
        }));

    list.push_back(make_analysis_entry(M::nested_one_way_anova, L"ANOVA hierárquica de uma via", L"ANOVA e modelos mistos",
        L"Decompõe a variância em entre grupos, entre subcolunas (unidades) dentro dos grupos e residual, reportando ICC e comparações entre tratamentos.",
        L"F_grupos = QM_grupos / QM_unidades(grupos) · ICC",
        {L"Crie pelo menos 2 grupos com ≥ 2 subcolunas cada.", L"Execute ANOVA hierárquica de uma via.", L"Verifique F entre grupos, efeito aleatório de unidade e ICC."},
        TK::nested, [](Project& p) {
            return attach_analysis(p, make_grouped(p, L"ANOVA hierárquica de uma via", TK::nested,
                {L"Medida 1", L"Medida 2", L"Medida 3", L"Medida 4"},
                {{L"Grupo A", {{10.1, 10.5, 10.2}, {11.0, 11.4, 10.8}, {9.9, 10.3, 10.1}}},
                 {L"Grupo B", {{13.4, 13.8, 13.6}, {14.5, 14.1, 14.7}, {13.0, 13.3, 13.2}}},
                 {L"Grupo C", {{17.2, 17.6, 17.4}, {18.1, 18.5, 17.9}, {16.8, 17.1, 17.0}}}}), M::nested_one_way_anova);
        }));

    // Contingency & Parts
    list.push_back(make_analysis_entry(M::contingency, L"Qui-quadrado de independência", L"Tabelas de contingência e proporções",
        L"Testa associação entre duas variáveis categóricas comparando frequências observadas e esperadas sob independência.",
        L"χ² = Σ (Oᵢⱼ − Eᵢⱼ)² / Eᵢⱼ · gl = (R−1)(C−1)",
        {L"Preencha a tabela de contingência com contagens inteiras.", L"Execute Qui-quadrado de independência.", L"Verifique χ², gl, p e o menor valor esperado."},
        TK::contingency, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Qui-quadrado de independência", TK::contingency,
                {{L"Favorável", {42, 28, 16}}, {L"Desfavorável", {14, 26, 38}}},
                {L"Protocolo A", L"Protocolo B", L"Controle"}), M::contingency);
        }));

    list.push_back(make_analysis_entry(M::fisher, L"Teste exato de Fisher", L"Tabelas de contingência e proporções",
        L"Calcula exatamente a probabilidade hipergeométrica bilateral em tabelas 2 × 2, sem depender de aproximações assintóticas.",
        L"P(a) = C(a+b, a) C(c+d, c) / C(N, a+c)",
        {L"Insira uma tabela de contingência 2 × 2.", L"Execute Teste exato de Fisher.", L"Avalie a razão de chances e o valor p exato bilateral."},
        TK::contingency, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Teste exato de Fisher", TK::contingency,
                {{L"Evento", {14, 4}}, {L"Sem evento", {6, 16}}}, {L"Exposto", L"Não exposto"}), M::fisher);
        }));

    list.push_back(make_analysis_entry(M::odds, L"Razão de chances", L"Tabelas de contingência e proporções",
        L"Estima a razão de chances (Odds Ratio) e seu intervalo de confiança aproximado de 95% de Wald em tabelas 2 × 2.",
        L"OR = (a·d) / (b·c) · EP(ln OR) = √(1/a + 1/b + 1/c + 1/d)",
        {L"Configure duas linhas e duas colunas de contagem.", L"Execute Razão de chances.", L"Verifique se o IC95% exclui 1,0."},
        TK::contingency, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Razão de chances", TK::contingency,
                {{L"Caso", {38, 14}}, {L"Controle", {19, 41}}}, {L"Fator +", L"Fator −"}), M::odds);
        }));

    list.push_back(make_analysis_entry(M::chi_square_trend, L"Qui-quadrado de tendência (Cochran–Armitage)", L"Tabelas de contingência e proporções",
        L"Detecta tendência linear nas proporções ao longo de categorias ordenadas (R × 2 ou 2 × C), decompondo o χ² em tendência (gl = 1) e desvio.",
        L"χ²_tendência = [Σ xᵢ(nᵢ₁ − nᵢ p̄)]² / [p̄(1−p̄) Σ nᵢ(xᵢ−x̄)²]",
        {L"Ordene as linhas ou colunas conforme a dose ou estágio crescente.", L"Execute Qui-quadrado de tendência.", L"Avalie χ²_tendência, p_tendência e afastamento da linearidade."},
        TK::contingency, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Tendência Cochran–Armitage", TK::contingency,
                {{L"Positivo", {8, 16, 27, 39}}, {L"Negativo", {42, 34, 23, 11}}},
                {L"Dose 0", L"Dose 1", L"Dose 2", L"Dose 3"}), M::chi_square_trend);
        }));

    list.push_back(make_analysis_entry(M::diagnostic_test, L"Desempenho diagnóstico 2 × 2", L"Diagnóstico clínico e concordância",
        L"Calcula sensibilidade, especificidade, VPP, VPN, razões de verossimilhança e acurácia com intervalos de confiança de Wilson de 95%.",
        L"Sens = VP/(VP+FN) · Esp = VN/(VN+FP) · RV+ = Sens/(1−Esp)",
        {L"Preencha tabela 2 × 2 (linhas = teste +/−, colunas = doença +/−).", L"Execute Desempenho diagnóstico 2 × 2.", L"Consulte métricas e intervalos de confiança de Wilson."},
        TK::contingency, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Teste diagnóstico 2 × 2", TK::contingency,
                {{L"Doente", {44, 6}}, {L"Sadio", {8, 52}}}, {L"Teste +", L"Teste −"}), M::diagnostic_test);
        }));

    list.push_back(make_analysis_entry(M::parts, L"Frações do total", L"Tabelas de contingência e proporções",
        L"Converte valores ou contagens por categoria em frações unitárias e percentuais relativos ao total da coluna.",
        L"fᵢ = vᵢ / Σ vⱼ · %ᵢ = 100 · fᵢ",
        {L"Use tabela Partes de um todo ou Contingência.", L"Execute Frações do total.", L"Crie um gráfico de Composição ou Rosca para ilustrar."},
        TK::parts, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Frações do total", TK::parts,
                {{L"Contagem", {54, 31, 18, 12}}},
                {L"Tipo I", L"Tipo II", L"Tipo III", L"Outros"}), M::parts);
        }));

    list.push_back(make_analysis_entry(M::parts_goodness_of_fit, L"Qui-quadrado de aderência", L"Tabelas de contingência e proporções",
        L"Compara contagens observadas em categorias contra proporções esperadas iguais (ou coluna esperada opcional).",
        L"χ² = Σ (Oᵢ − Eᵢ)² / Eᵢ · gl = k − 1",
        {L"Insira as contagens observadas em Partes de um todo.", L"Execute Qui-quadrado de aderência.", L"Verifique χ², gl, p e resíduos por categoria."},
        TK::parts, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Aderência Qui-quadrado", TK::parts,
                {{L"Observado", {36, 22, 18, 24}}},
                {L"Alelo A", L"Alelo B", L"Alelo C", L"Alelo D"}), M::parts_goodness_of_fit);
        }));

    list.push_back(make_analysis_entry(M::binomial_test, L"Teste binomial exato", L"Tabelas de contingência e proporções",
        L"Calcula o valor p exato bilateral para duas categorias observadas frente a uma proporção teórica p₀.",
        L"P(X = k) = C(n, k) p₀^k (1 − p₀)^(n−k)",
        {L"Informe exatamente 2 linhas (Sucesso e Fracasso).", L"Defina a proporção esperada p₀ ∈ (0, 1).", L"Avalie a proporção observada e o p exato."},
        TK::parts, [](Project& p) {
            return attach_analysis(p, make_columns(p, L"Teste binomial exato", TK::parts,
                {{L"Contagem", {21, 9}}}, {L"Sucesso", L"Fracasso"}), M::binomial_test, 0.5);
        }));

    // Survival
    auto make_surv_2 = [](Project& p, std::wstring name) {
        auto t = make_xy(p, std::move(name), L"Tempo (meses)",
            {{L"Controle", {1, 1, 1, 0, 1, 1, 1, 1, 0, 1}},
             {L"Tratado",  {0, 1, 0, 0, 1, 0, 1, 0, 1, 0}}},
            {2, 4, 6, 8, 10, 13, 16, 19, 22, 26});
        t.kind = TK::survival;
        return t;
    };

    list.push_back(make_analysis_entry(M::kaplan_meier, L"Kaplan–Meier", L"Sobrevivência",
        L"Estima a função de sobrevivência passo a passo em função do tempo considerando eventos observados e indivíduos censurados.",
        L"Ŝ(t) = Π_{tᵢ ≤ t} (1 − dᵢ / nᵢ)",
        {L"Informe o tempo em X e 1/0 (evento/censura) em cada grupo.", L"Execute Kaplan–Meier.", L"Crie o gráfico de sobrevivência correspondente."},
        TK::survival, [=](Project& p) { return attach_analysis(p, make_surv_2(p, L"Curva Kaplan–Meier"), M::kaplan_meier); }));

    list.push_back(make_analysis_entry(M::log_rank, L"Log-rank", L"Sobrevivência",
        L"Compara curvas de sobrevivência de dois ou mais grupos ponderando igualmente os desvios entre eventos observados e esperados ao longo do tempo.",
        L"χ²_LR = Uᵀ V⁻¹ U · gl = k − 1",
        {L"Selecione dois ou mais grupos na tabela Sobrevivência.", L"Execute Log-rank.", L"Inspecione χ², gl e valor p."},
        TK::survival, [=](Project& p) { return attach_analysis(p, make_surv_2(p, L"Teste Log-rank"), M::log_rank); }));

    list.push_back(make_analysis_entry(M::gehan_breslow_wilcoxon, L"Gehan–Breslow–Wilcoxon", L"Sobrevivência",
        L"Compara curvas de sobrevivência dando maior peso aos instantes iniciais onde o número em risco nⱼ é maior.",
        L"U = Σ nⱼ (d₁ⱼ − e₁ⱼ)",
        {L"Use quando diferenças precoces de sobrevivência forem mais relevantes.", L"Execute Gehan–Breslow–Wilcoxon.", L"Compare os resultados com o Log-rank."},
        TK::survival, [=](Project& p) { return attach_analysis(p, make_surv_2(p, L"Gehan–Breslow–Wilcoxon"), M::gehan_breslow_wilcoxon); }));

    list.push_back(make_analysis_entry(M::log_rank_trend, L"Log-rank de tendência", L"Sobrevivência",
        L"Testa tendência monotônica na sobrevivência entre três ou mais grupos ordenados (por exemplo, doses crescentes).",
        L"χ²_tendência com gl = 1 sobre escores ordenados de grupo",
        {L"Ordene as colunas de grupo de forma monotônica (ex.: Controle, Baixa, Alta).", L"Execute Log-rank de tendência.", L"Consulte χ²_tendência e p (gl = 1)."},
        TK::survival, [](Project& p) {
            auto t = make_xy(p, L"Log-rank de tendência", L"Tempo (dias)",
                {{L"Controle",   {1, 1, 1, 1, 0, 1, 1, 1, 0, 1}},
                 {L"Dose baixa", {0, 1, 1, 0, 1, 0, 1, 1, 0, 0}},
                 {L"Dose alta",  {0, 0, 1, 0, 0, 1, 0, 0, 1, 0}}},
                {3, 6, 9, 12, 15, 18, 21, 24, 27, 30});
            t.kind = TK::survival;
            return attach_analysis(p, std::move(t), M::log_rank_trend);
        }));

    // ===== 3. Curve Fits (all is_fit methods) =====
    // Polynomials
    list.push_back(make_fit_entry(M::linear, L"Regressão linear", L"Polinômios e retas",
        L"Ajusta uma reta Y = β₀ + β₁X por mínimos quadrados ordinários, com intervalos de confiança e predição de 95% e interpolação de X.",
        L"Y = Intercepto + Inclinação · X",
        {L"Informe pares (X, Y) em uma tabela XY.", L"Escolha X original ou X centrado na média.", L"Inspecione R², inclinação e vincule ao gráfico XY."},
        [](Project& p) {
            return attach_analysis(p, make_xy(p, L"Regressão linear", L"Concentração (µM)",
                {{L"Absorbância", {0.11, 0.24, 0.39, 0.51, 0.66, 0.78, 0.93}}},
                {1, 2, 3, 4, 5, 6, 7}), M::linear);
        }));

    list.push_back(make_fit_entry(M::quadratic, L"Regressão quadrática", L"Polinômios e retas",
        L"Ajusta uma parábola de 2º grau Y = β₀ + β₁X + β₂X² para descrever curvaturas simples.",
        L"Y = β₀ + β₁X + β₂X²",
        {L"Forneça ao menos 4 valores X distintos.", L"Execute Regressão quadrática.", L"Avalie o termo quadrático e o R²."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Regressão quadrática", L"X", L"Y",
                {0, 1, 2, 3, 4, 5, 6, 7}, [](double x) { return 2.0 + 3.0 * x - 0.35 * x * x; }), M::quadratic);
        }));

    list.push_back(make_fit_entry(M::cubic, L"Regressão polinomial · 3º grau", L"Polinômios e retas",
        L"Ajusta polinômio cúbico para curvas com ponto de inflexão.",
        L"Y = Σ_{k=0..3} β_k X^k",
        {L"Forneça pelo menos 5 pontos X distintos.", L"Execute Regressão polinomial · 3º grau.", L"Observe os intervalos de confiança."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Polinômio cúbico", L"X", L"Y",
                linspace(-2.0, 4.0, 9), [](double x) { return 1.0 - 2.0 * x + 0.8 * x * x + 0.15 * x * x * x; }), M::cubic);
        }));

    list.push_back(make_fit_entry(M::quartic, L"Regressão polinomial · 4º grau", L"Polinômios e retas",
        L"Ajusta polinômio de 4º grau útil em curvas empíricas com dois extremos locais.",
        L"Y = Σ_{k=0..4} β_k X^k",
        {L"Forneça pelo menos 6 valores X distintos.", L"Execute Regressão polinomial · 4º grau.", L"Prefira X centrado para reduzir colinearidade numérica."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Polinômio de 4º grau", L"X", L"Y",
                linspace(-2.0, 3.0, 10), [](double x) { return 2.0 + x - 1.5 * x * x + 0.2 * x * x * x + 0.1 * std::pow(x, 4); }), M::quartic);
        }));

    list.push_back(make_fit_entry(M::quintic, L"Regressão polinomial · 5º grau", L"Polinômios e retas",
        L"Ajusta polinômio de 5º grau em séries XY densas.",
        L"Y = Σ_{k=0..5} β_k X^k",
        {L"Forneça ao menos 7 pontos X distintos.", L"Execute Regressão polinomial · 5º grau.", L"Inspecione a qualidade do ajuste."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Polinômio de 5º grau", L"X", L"Y",
                linspace(-2.0, 2.5, 11), [](double x) { return 1.0 + 0.5 * x - x * x + 0.3 * std::pow(x, 3) + 0.05 * std::pow(x, 5); }), M::quintic);
        }));

    list.push_back(make_fit_entry(M::sextic, L"Regressão polinomial · 6º grau", L"Polinômios e retas",
        L"Ajusta polinômio de 6º grau para calibrações complexas com muitos pontos experimentais.",
        L"Y = Σ_{k=0..6} β_k X^k",
        {L"Forneça pelo menos 8 pontos X distintos.", L"Execute Regressão polinomial · 6º grau.", L"Evite extrapolar além da faixa observada."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Polinômio de 6º grau", L"X", L"Y",
                linspace(-1.8, 2.2, 12), [](double x) { return 2.0 - 0.5 * x + 0.8 * x * x - 0.2 * std::pow(x, 4) + 0.04 * std::pow(x, 6); }), M::sextic);
        }));

    list.push_back(make_fit_entry(M::line_through_origin, L"Reta pela origem (Y = Inclinação · X)", L"Polinômios e retas",
        L"Ajusta regressão proporcional forçando o intercepto exatamente em zero (Y = 0 quando X = 0).",
        L"Y = Inclinação · X",
        {L"Use quando a física ou calibração garantir resposta nula em X = 0.", L"Execute Reta pela origem.", L"Avalie inclinação e IC95%."},
        [](Project& p) {
            return attach_analysis(p, make_xy(p, L"Reta pela origem", L"Padrão",
                {{L"Leitura", {2.4, 4.9, 7.6, 10.1, 12.3, 15.2}}},
                {1, 2, 3, 4, 5, 6}), M::line_through_origin);
        }));

    list.push_back(make_fit_entry(M::segmental_linear, L"Regressão linear segmentada (2 segmentos)", L"Polinômios e retas",
        L"Modela duas fases lineares contínuas conectadas em um ponto de quebra X₀.",
        L"Y = a₁ + b₁X (X ≤ X₀) · Y = a₁ + b₁X₀ + b₂(X − X₀) (X > X₀)",
        {L"Inclua pontos antes e depois da mudança de inclinação.", L"Execute Regressão linear segmentada.", L"Consulte o ponto de transição X₀ e as duas inclinações."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Regressão segmentada", L"Tempo", L"Sinal",
                {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10},
                [](double x) { return x <= 5.0 ? 2.0 + 1.5 * x : 9.5 + 4.0 * (x - 5.0); }), M::segmental_linear);
        }));

    list.push_back(make_fit_entry(M::semilog_line, L"Reta semilogarítmica (Y vs log₁₀ X)", L"Polinômios e retas",
        L"Ajusta relação linear em função do logaritmo decimal de X para valores estritamente positivos.",
        L"Y = Intercepto + Inclinação · log₁₀(X) · X > 0",
        {L"Garanta todos os valores X > 0.", L"Execute Reta semilogarítmica.", L"Ative escala Log X no gráfico para visualizar uma linha reta."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Reta semilog", L"Concentração", L"Sinal",
                {1, 3, 10, 30, 100, 300, 1000}, [](double x) { return 12.0 + 24.0 * std::log10(x); }), M::semilog_line);
        }));

    // Exponential & Growth
    list.push_back(make_fit_entry(M::exponential_decay, L"Decaimento exponencial", L"Exponencial e crescimento",
        L"Descreve decaimento de primeira ordem partindo de Y₀ até um platô assintótico com taxa k > 0.",
        L"Y = Platô + Amplitude · exp(−k·(X − X₀)) · t½ = ln(2)/k",
        {L"Insira tempo em X e resposta decrescente em Y.", L"Execute Decaimento exponencial.", L"Consulte platô, k e meia-vida."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Decaimento exponencial", L"Tempo (min)", L"Sinal",
                {0, 2, 4, 6, 10, 15, 20, 30}, [](double x) { return 10.0 + 90.0 * std::exp(-0.15 * x); }), M::exponential_decay);
        }));

    list.push_back(make_fit_entry(M::two_phase_decay, L"Decaimento exponencial bifásico", L"Exponencial e crescimento",
        L"Soma de dois componentes exponenciais decrescentes (rápido e lento) convergindo ao mesmo platô.",
        L"Y = Platô + Span_rápido · e^(−k₁X) + Span_lento · e^(−k₂X)",
        {L"Forneça pontos cobrindo tanto o início rápido quanto a cauda lenta.", L"Execute Decaimento bifásico.", L"Compare k_rápido e k_lento."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Decaimento bifásico", L"Tempo (s)", L"Sinal",
                {0, 0.5, 1, 2, 4, 8, 12, 18, 25, 35, 50},
                [](double x) { return 5.0 + 50.0 * std::exp(-1.2 * x) + 45.0 * std::exp(-0.08 * x); }), M::two_phase_decay);
        }));

    list.push_back(make_fit_entry(M::exponential_association, L"Associação exponencial", L"Exponencial e crescimento",
        L"Modela aproximação exponencial de primeira ordem de Y₀ até um platô superior.",
        L"Y = Y₀ + (Platô − Y₀)(1 − e^(−k·(X − X₀)))",
        {L"Use para acúmulo ou ligação ao longo do tempo.", L"Execute Associação exponencial.", L"Consulte Y₀, Platô e constante de taxa k."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Associação exponencial", L"Tempo (min)", L"Ligação",
                {0, 2, 4, 6, 10, 15, 22, 30}, [](double x) { return 5.0 + 85.0 * (1.0 - std::exp(-0.18 * x)); }), M::exponential_association);
        }));

    list.push_back(make_fit_entry(M::two_phase_association, L"Associação exponencial bifásica", L"Exponencial e crescimento",
        L"Modela associação composta por duas fases exponenciais independentes (rápida e lenta).",
        L"Y = Y₀ + Span₁(1 − e^(−k₁X)) + Span₂(1 − e^(−k₂X))",
        {L"Inclua amostragem densa no início e tempos tardios.", L"Execute Associação bifásica.", L"Avalie as duas amplitudes e constantes de taxa."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Associação bifásica", L"Tempo (min)", L"Sinal",
                {0, 0.5, 1, 2, 4, 8, 14, 20, 30, 45, 60},
                [](double x) { return 2.0 + 40.0 * (1.0 - std::exp(-1.1 * x)) + 50.0 * (1.0 - std::exp(-0.07 * x)); }), M::two_phase_association);
        }));

    list.push_back(make_fit_entry(M::plateau_then_decay, L"Platô seguido de decaimento", L"Exponencial e crescimento",
        L"Mantém valor constante Y₀ até o instante X₀ e decai exponencialmente a partir de X₀.",
        L"Y = Y₀ (X ≤ X₀) · Y = Platô + (Y₀ − Platô)e^(−k(X − X₀)) (X > X₀)",
        {L"Inclua pontos na fase inicial constante e na fase de queda.", L"Execute Platô seguido de decaimento.", L"Consulte o tempo de atraso X₀ e a taxa k."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Platô e decaimento", L"Tempo (min)", L"Sinal",
                {0, 2, 4, 6, 8, 10, 13, 16, 20, 26},
                [](double x) { return x <= 6.0 ? 100.0 : 10.0 + 90.0 * std::exp(-0.22 * (x - 6.0)); }), M::plateau_then_decay);
        }));

    list.push_back(make_fit_entry(M::exponential_growth, L"Crescimento exponencial", L"Exponencial e crescimento",
        L"Modela crescimento ilimitado proporcional ao tamanho atual com taxa específica k.",
        L"Y = Y₀ · exp(k·(X − X₀)) · Tempo de duplicação = ln(2)/k",
        {L"Aplique durante a fase exponencial inicial.", L"Execute Crescimento exponencial.", L"Consulte Y₀ e a taxa k."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Crescimento exponencial", L"Tempo (h)", L"Células",
                {0, 1, 2, 3, 4, 5, 6, 7}, [](double x) { return 2.0 * std::exp(0.35 * x); }), M::exponential_growth);
        }));

    list.push_back(make_fit_entry(M::exponential_plateau, L"Crescimento exponencial com platô", L"Exponencial e crescimento",
        L"Modela crescimento limitado que parte de Y₀ e desacelera exponencialmente rumo à capacidade máxima YM.",
        L"Y = YM − (YM − Y₀) · exp(−k·X)",
        {L"Forneça observações do início até a saturação.", L"Execute Crescimento exponencial com platô.", L"Analise YM, Y₀ e k."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Exponencial com platô", L"Tempo", L"Massa",
                {0, 2, 4, 6, 8, 12, 16, 20}, [](double x) { return 120.0 - 110.0 * std::exp(-0.2 * x); }), M::exponential_plateau);
        }));

    list.push_back(make_fit_entry(M::logistic_growth, L"Crescimento logístico", L"Exponencial e crescimento",
        L"Descreve crescimento sigmoidal simétrico limitado pela capacidade de suporte YM.",
        L"Y = YM·Y₀ / ((YM − Y₀)e^(−kX) + Y₀)",
        {L"Cubra fase lag, exponencial e estacionária.", L"Execute Crescimento logístico.", L"Verifique YM, Y₀ e k."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Crescimento logístico", L"Tempo (h)", L"DO600",
                {0, 2, 4, 6, 8, 10, 12, 14, 16},
                [](double x) { return (100.0 * 5.0) / ((100.0 - 5.0) * std::exp(-0.45 * x) + 5.0); }), M::logistic_growth);
        }));

    list.push_back(make_fit_entry(M::gompertz_growth, L"Crescimento de Gompertz", L"Exponencial e crescimento",
        L"Crescimento sigmoidal assimétrico com desaceleração mais gradual ao aproximar-se de YM.",
        L"Y = YM · (Y₀ / YM)^exp(−k·X)",
        {L"Use para crescimento tumoral ou populacional assimétrico.", L"Execute Crescimento de Gompertz.", L"Avalie YM, Y₀ e k."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Crescimento de Gompertz", L"Dias", L"Volume",
                {0, 2, 4, 6, 8, 10, 12, 14, 16},
                [](double x) { return 100.0 * std::exp(std::log(5.0 / 100.0) * std::exp(-0.28 * x)); }), M::gompertz_growth);
        }));

    list.push_back(make_fit_entry(M::beta_growth, L"Crescimento beta até o máximo", L"Exponencial e crescimento",
        L"Descreve crescimento biológico determinístico que acelera até atingir o valor máximo Ym em X = Te após passar pela taxa máxima em Tm.",
        L"Y = Ym · (1 + (Te − X)/(Te − Tm)) · (X/Te)^(Te/(Te − Tm)) · 0 ≤ X ≤ Te",
        {L"Mantenha 0 ≤ X ≤ Te com Tm < Te.", L"Execute Crescimento beta.", L"Consulte Ym, Te e Tm."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Crescimento beta", L"Dias", L"Biomassa",
                {0, 2, 4, 6, 8, 10, 12, 14},
                [](double x) {
                    const double ym = 50.0, te = 16.0, tm = 10.0;
                    return ym * (1.0 + (te - x) / (te - tm)) * std::pow(x / te, te / (te - tm));
                }), M::beta_growth);
        }));

    // Dose-response & Receptor / Enzyme
    list.push_back(make_fit_entry(M::dose_response, L"Dose–resposta (4 parâmetros)", L"Dose–resposta e ligação",
        L"Ajusta curva sigmoidal logística de 4 parâmetros diretamente contra a concentração X > 0, reportando log₁₀(EC50) e EC50.",
        L"Y = Fundo + (Topo − Fundo) / (1 + 10^((logEC50 − log₁₀X)·Hill))",
        {L"Use concentrações X > 0 (ou inclua 0 como linha basal).", L"Execute Dose–resposta (4 parâmetros).", L"Ative escala Log X no gráfico vinculado."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Dose–resposta (4P)", L"Concentração (nM)", L"Resposta (%)",
                {0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0},
                [](double x) { return 5.0 + 95.0 / (1.0 + std::pow(3.0 / x, 1.1)); }), M::dose_response);
        }));

    list.push_back(make_fit_entry(M::log_dose_response, L"Log-dose–resposta (4 parâmetros)", L"Dose–resposta e ligação",
        L"Ajusta logística de 4 parâmetros quando X já está expresso em log₁₀ da concentração.",
        L"Y = Fundo + (Topo − Fundo) / (1 + 10^((logEC50 − X)·Hill))",
        {L"Informe log₁₀(dose) na coluna X.", L"Execute Log-dose–resposta (4 parâmetros).", L"Consulte logEC50, EC50 = 10^logEC50 e inclinação de Hill."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Log-dose–resposta (4P)", L"log₁₀[Agonista]", L"Resposta (%)",
                {-9, -8, -7.5, -7, -6.5, -6, -5.5, -5, -4, -3},
                [](double x) { return 8.0 + 90.0 / (1.0 + std::pow(10.0, (-6.2 - x) * 1.15)); }), M::log_dose_response);
        }));

    list.push_back(make_fit_entry(M::log_dose_response_3p, L"Log-dose–resposta (3 parâmetros, Hill = 1)", L"Dose–resposta e ligação",
        L"Versão parcimoniosa da curva logística com inclinação de Hill fixada em 1,0.",
        L"Y = Fundo + (Topo − Fundo) / (1 + 10^(logEC50 − X))",
        {L"Use quando os dados não justificarem estimar Hill livre.", L"Execute Log-dose–resposta (3P).", L"Avalie Fundo, Topo e EC50."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Log-dose–resposta (3P)", L"log₁₀[Dose]", L"Resposta (%)",
                {-9, -8, -7, -6.5, -6, -5.5, -5, -4, -3},
                [](double x) { return 5.0 + 92.0 / (1.0 + std::pow(10.0, -6.0 - x)); }), M::log_dose_response_3p);
        }));

    list.push_back(make_fit_entry(M::dose_response_5p, L"Dose–resposta assimétrica (5 parâmetros)", L"Dose–resposta e ligação",
        L"Introduz parâmetro de assimetria S > 0 para curvas dose–resposta em que os dois platôs diferem em curvatura.",
        L"Y = Fundo + (Topo − Fundo) / (1 + 10^((Xb − X)·Hill))^S",
        {L"Forneça ao menos 7 concentrações em log₁₀(dose).", L"Execute Dose–resposta (5P).", L"Consulte EC50, Hill e S."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Dose–resposta (5P)", L"log₁₀[Dose]", L"Resposta",
                {-10, -9, -8, -7.5, -7, -6.5, -6, -5.5, -5, -4, -3},
                [](double x) {
                    const double s = 1.6, h = 1.1, logec50 = -6.2;
                    const double xb = logec50 + std::log10(std::pow(2.0, 1.0 / s) - 1.0) / h;
                    return 5.0 + 95.0 / std::pow(1.0 + std::pow(10.0, (xb - x) * h), s);
                }), M::dose_response_5p);
        }));

    list.push_back(make_fit_entry(M::bell_shaped_dose_response, L"Dose–resposta em sino", L"Dose–resposta e ligação",
        L"Descreve resposta bifásica em formato de sino que sobe até um pico e cai em concentrações elevadas.",
        L"Soma de componente estimulador (EC50₁) e inibidor (EC50₂)",
        {L"Cubra concentrações suficientes em ambos os ramos da curva.", L"Execute Dose–resposta em sino.", L"Consulte os dois EC50 e o platô máximo."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Dose–resposta em sino", L"log₁₀[Dose]", L"Resposta",
                {-10, -9, -8.5, -8, -7.5, -7, -6.5, -6, -5.5, -5, -4, -3, -2},
                [](double x) {
                    return 10.0 + (95.0 - 10.0) / (1.0 + std::pow(10.0, -7.8 - x))
                                + (15.0 - 95.0) / (1.0 + std::pow(10.0, -4.5 - x));
                }), M::bell_shaped_dose_response);
        }));

    list.push_back(make_fit_entry(M::biphasic_dose_response, L"Dose–resposta bifásica", L"Dose–resposta e ligação",
        L"Modela ativação em duas etapas distintas com dois valores de logEC50 ponderados pela fração Frac ∈ (0, 1).",
        L"Y = Fundo + (Topo−Fundo)[Frac/(1+10^((EC₁−X)nH)) + (1−Frac)/(1+10^((EC₂−X)nH))]",
        {L"Amostre toda a extensão entre os dois degraus de resposta.", L"Execute Dose–resposta bifásica.", L"Analise Frac, EC50₁ e EC50₂."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Dose–resposta bifásica", L"log₁₀[Dose]", L"Resposta",
                {-11, -10, -9, -8.5, -8, -7, -6, -5, -4.5, -4, -3, -2, -1},
                [](double x) {
                    return 5.0 + 95.0 * (0.45 / (1.0 + std::pow(10.0, -8.2 - x)) +
                                         0.55 / (1.0 + std::pow(10.0, -4.2 - x)));
                }), M::biphasic_dose_response);
        }));

    list.push_back(make_fit_entry(M::michaelis_menten, L"Michaelis–Menten", L"Dose–resposta e ligação",
        L"Cinética enzimática clássica relacionando velocidade inicial de reação à concentração de substrato [S] ≥ 0.",
        L"v = Vmax · [S] / (Km + [S])",
        {L"Informe [S] ≥ 0 em X e velocidades em Y.", L"Execute Michaelis–Menten.", L"Consulte Vmax, Km e seus intervalos de 95%."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Cinética de Michaelis–Menten", L"[Substrato] (µM)", L"Velocidade",
                {0, 1, 2, 5, 10, 20, 40, 80, 120}, [](double x) { return 85.0 * x / (12.0 + x); }), M::michaelis_menten);
        }));

    list.push_back(make_fit_entry(M::allosteric_sigmoidal, L"Cinética alostérica sigmoidal", L"Dose–resposta e ligação",
        L"Generaliza Michaelis–Menten com coeficiente de cooperatividade de Hill h > 0 para enzimas alostéricas.",
        L"v = Vmax · [S]^h / (K_half^h + [S]^h)",
        {L"Use [S] ≥ 0 quando a velocidade inicial formar sigmoide.", L"Execute Cinética alostérica sigmoidal.", L"Avalie Vmax, Khalf e o coeficiente h."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Cinética alostérica", L"[S] (µM)", L"Velocidade",
                {0, 1, 2, 4, 6, 8, 12, 18, 28, 45},
                [](double x) { return 90.0 * std::pow(x, 2.2) / (std::pow(10.0, 2.2) + std::pow(x, 2.2)); }), M::allosteric_sigmoidal);
        }));

    list.push_back(make_fit_entry(M::substrate_inhibition, L"Inibição por excesso de substrato", L"Dose–resposta e ligação",
        L"Modela atividade enzimática que aumenta até um pico e declina em altas concentrações de substrato devido à ligação inibitória.",
        L"v = Vmax · [S] / (Km + [S] · (1 + [S] / Ki))",
        {L"Inclua concentrações altas onde ocorre queda da velocidade.", L"Execute Inibição por excesso de substrato.", L"Consulte Vmax, Km e Ki."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Inibição por substrato", L"[S] (mM)", L"Velocidade",
                {0, 0.5, 1, 2, 4, 8, 16, 32, 64, 128},
                [](double x) { return 120.0 * x / (4.0 + x * (1.0 + x / 25.0)); }), M::substrate_inhibition);
        }));

    list.push_back(make_fit_entry(M::competitive_inhibition, L"Inibição competitiva (com [I] fixo)", L"Dose–resposta e ligação",
        L"Ajusta cinética enzimática na presença de concentração fixa conhecida de inibidor competitivo [I] > 0.",
        L"v = Vmax · [S] / (Km · (1 + [I] / Ki) + [S])",
        {L"Fixe o 4º parâmetro [I] na concentração experimental positiva.", L"Execute Inibição competitiva.", L"Inspecione Vmax, Km e Ki estimados."},
        [](Project& p) {
            std::array<std::optional<double>, max_builtin_fit_parameters> fixed{};
            fixed[3] = 1.0;
            return attach_analysis(p, make_xy_fn(p, L"Inibição competitiva", L"[S] (µM)", L"Velocidade",
                {1, 2, 5, 10, 20, 40, 80, 120},
                [](double x) { return 100.0 * x / (10.0 * (1.0 + 1.0 / 2.0) + x); }),
                M::competitive_inhibition, 0.0, std::nullopt, std::nullopt, std::nullopt, fixed);
        }));

    list.push_back(make_fit_entry(M::one_site_binding, L"Ligação em um sítio", L"Dose–resposta e ligação",
        L"Ajusta isoterma de saturação específica em um único sítio receptor (Kd e Bmax).",
        L"Y = Bmax · [L] / (Kd + [L])",
        {L"Informe concentração do ligante [L] ≥ 0 em X.", L"Execute Ligação em um sítio.", L"Consulte Bmax e a constante de dissociação Kd."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Ligação em um sítio", L"[Ligante] (nM)", L"Ligação específica",
                {0, 0.5, 1, 2, 5, 10, 20, 40, 80}, [](double x) { return 240.0 * x / (6.5 + x); }), M::one_site_binding);
        }));

    list.push_back(make_fit_entry(M::one_site_total_ns, L"Ligação em um sítio · total + não específica", L"Dose–resposta e ligação",
        L"Combina saturação específica em um sítio com componente linear não específico NS·X e sinal de fundo.",
        L"Y = Bmax · X / (Kd + X) + NS · X + Fundo",
        {L"Estenda [Ligante] até atingir a região linear de saturação.", L"Execute Ligação total + não específica.", L"Avalie Bmax, Kd, NS e Fundo."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Ligação total + NS", L"[Ligante] (nM)", L"Ligação total",
                {0, 0.5, 1, 2, 5, 10, 20, 40, 60, 80},
                [](double x) { return 180.0 * x / (5.0 + x) + 0.8 * x + 12.0; }), M::one_site_total_ns);
        }));

    list.push_back(make_fit_entry(M::two_site_specific, L"Ligação em dois sítios específicos", L"Dose–resposta e ligação",
        L"Modela ligação específica simultânea a populações de receptores de alta e baixa afinidade.",
        L"Y = Bmax₁·X / (Kd₁ + X) + Bmax₂·X / (Kd₂ + X)",
        {L"Cubra várias ordens de grandeza em concentração do ligante.", L"Execute Ligação em dois sítios.", L"Analise Bmax e Kd de alta e baixa afinidade."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Ligação em dois sítios", L"[Ligante] (nM)", L"Ligação",
                {0, 0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000},
                [](double x) { return 80.0 * x / (0.8 + x) + 160.0 * x / (60.0 + x); }), M::two_site_specific);
        }));

    list.push_back(make_fit_entry(M::one_site_hill, L"Ligação em um sítio com coeficiente de Hill", L"Dose–resposta e ligação",
        L"Estende a isoterma de saturação de um sítio incorporando cooperatividade positiva ou negativa (h).",
        L"Y = Bmax · X^h / (Kd^h + X^h)",
        {L"Forneça concentrações X ≥ 0 cobrindo a transição.", L"Execute Ligação com coeficiente de Hill.", L"Compare h estimado com 1,0."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Ligação com Hill", L"[Ligante] (nM)", L"Ligação",
                {0, 0.5, 1, 2, 4, 8, 16, 32, 64},
                [](double x) { return 200.0 * std::pow(x, 1.7) / (std::pow(6.0, 1.7) + std::pow(x, 1.7)); }), M::one_site_hill);
        }));

    list.push_back(make_fit_entry(M::one_site_competition, L"Competição em um sítio (LogIC50)", L"Dose–resposta e ligação",
        L"Modela deslocamento competitivo de radioligante em um sítio em função de log₁₀ da concentração do competidor.",
        L"Y = Fundo + (Topo − Fundo) / (1 + 10^(X − logIC50))",
        {L"Informe log₁₀[competidor] em X.", L"Execute Competição em um sítio.", L"Consulte logIC50 e IC50."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Competição em um sítio", L"log₁₀[Competidor]", L"Ligação (%)",
                {-10, -9, -8, -7.5, -7, -6.5, -6, -5, -4, -3},
                [](double x) { return 10.0 + 90.0 / (1.0 + std::pow(10.0, x - (-6.6))); }), M::one_site_competition);
        }));

    list.push_back(make_fit_entry(M::two_site_competition, L"Competição em dois sítios (LogIC50)", L"Dose–resposta e ligação",
        L"Descreve deslocamento competitivo bifásico em duas classes de sítios com afinidades distintas.",
        L"Y = Fundo + (Topo−Fundo)[Frac/(1+10^(X−IC₁)) + (1−Frac)/(1+10^(X−IC₂))]",
        {L"Cubra ampla faixa de log₁₀[competidor] entre os dois platôs.", L"Execute Competição em dois sítios.", L"Analise Frac_alta, IC50_alta e IC50_baixa."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Competição em dois sítios", L"log₁₀[Competidor]", L"Ligação (%)",
                {-11, -10, -9, -8.5, -8, -7, -6, -5, -4.5, -4, -3, -2},
                [](double x) {
                    return 5.0 + 95.0 * (0.48 / (1.0 + std::pow(10.0, x - (-8.5))) +
                                         0.52 / (1.0 + std::pow(10.0, x - (-4.5))));
                }), M::two_site_competition);
        }));

    // Oscillatory, Survival model & Custom
    list.push_back(make_fit_entry(M::sine_wave, L"Onda senoidal", L"Oscilação e modelos especiais",
        L"Ajusta oscilação harmônica contínua estimando amplitude, comprimento de onda (período) e deslocamento de fase.",
        L"Y = Amplitude · sen(2πX / Comprimento + Fase)",
        {L"Forneça pontos cobrindo ao menos um ciclo completo.", L"Execute Onda senoidal.", L"Verifique amplitude, período e fase."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Onda senoidal", L"Tempo (h)", L"Expressão",
                linspace(0.0, 48.0, 17),
                [](double x) { return 8.0 * std::sin(2.0 * std::numbers::pi * x / 24.0 + 0.4); }), M::sine_wave);
        }));

    list.push_back(make_fit_entry(M::damped_sine_wave, L"Onda senoidal amortecida", L"Oscilação e modelos especiais",
        L"Modela oscilação cuja amplitude decai exponencialmente ao longo do tempo ou da distância.",
        L"Y = Amplitude · exp(−k·X) · sen(2πX / Comprimento + Fase)",
        {L"Amostre vários ciclos para identificar simultaneamente k e o período.", L"Execute Onda senoidal amortecida.", L"Consulte taxa de amortecimento k e comprimento de onda."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Seno amortecido", L"Tempo (s)", L"Sinal",
                linspace(0.0, 10.0, 21),
                [](double x) { return 10.0 * std::exp(-0.22 * x) * std::sin(2.0 * std::numbers::pi * x / 2.5 + 0.2); }), M::damped_sine_wave);
        }));

    list.push_back(make_fit_entry(M::linear_quadratic_survival, L"Sobrevivência celular linear-quadrática", L"Oscilação e modelos especiais",
        L"Modelo radiobiológico clássico descrevendo fração de sobrevivência celular em função da dose D.",
        L"Y = Y₀ · exp(−(A·X + B·X²))",
        {L"Use dose de radiação em X e fração sobrevivente em Y.", L"Execute Sobrevivência linear-quadrática.", L"Consulte os parâmetros α (A) e β (B)."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Modelo linear-quadrático", L"Dose (Gy)", L"Sobrevivência",
                {0, 1, 2, 3, 4, 5, 6, 8, 10},
                [](double x) { return 1.0 * std::exp(-(0.25 * x + 0.04 * x * x)); }), M::linear_quadratic_survival);
        }));

    list.push_back(make_fit_entry(M::custom_curve, L"Regressão não linear · Equação personalizada", L"Oscilação e modelos especiais",
        L"Permite definir equações explícitas, implícitas ou diferenciais (EDO via RK45) com regras iniciais, limites e compartilhamento entre séries.",
        L"Y = f(X; θ) | f(X, Y; θ) = Y | Y' = f(X, Y; θ)",
        {L"Digite a equação usando parâmetros simbólicos (ex.: Y = A*(1 - EXP(-k*X)) + C).", L"Configure valores iniciais, limites e compartilhamento.", L"Execute o ajuste e vincule ao gráfico XY."},
        [](Project& p) {
            UserEquation eq;
            eq.definition = L"Y = A * (1 - EXP(-k * X)) + C";
            eq.type = EquationType::explicit_value;
            eq.parameters = {
                {L"A", 80.0, StartBasis::constant, ParameterMode::independent, std::nullopt, std::nullopt},
                {L"k", 0.25, StartBasis::constant, ParameterMode::independent, 0.0, std::nullopt},
                {L"C", 10.0, StartBasis::constant, ParameterMode::independent, std::nullopt, std::nullopt}
            };
            return attach_analysis(p, make_xy_fn(p, L"Equação personalizada", L"X", L"Y",
                {0, 1, 2, 4, 6, 9, 12, 16, 20},
                [](double x) { return 80.0 * (1.0 - std::exp(-0.25 * x)) + 10.0; }),
                M::custom_curve, 0.0, std::nullopt, std::nullopt, std::move(eq));
        }));

    // Distribution fits
    list.push_back(make_fit_entry(M::gaussian, L"Gaussiana", L"Distribuições e picos",
        L"Ajusta curva em sino normal de 3 parâmetros (amplitude, média e desvio padrão) sobre dados de frequência ou picos cromatográficos.",
        L"Y = Amplitude · exp(−½ ((X − Média)/DP)²)",
        {L"Forneça pontos cobrindo toda a largura do pico.", L"Execute Gaussiana.", L"Consulte Amplitude, Média (centro) e DP (largura)."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Ajuste gaussiano", L"Tempo (min)", L"Intensidade",
                linspace(10.0, 50.0, 17),
                [](double x) { return 100.0 * std::exp(-0.5 * std::pow((x - 30.0) / 5.5, 2)); }), M::gaussian);
        }));

    list.push_back(make_fit_entry(M::two_gaussians, L"Soma de duas gaussianas", L"Distribuições e picos",
        L"Decompõe dois picos gaussianos sobrepostos ou adjacentes estimando amplitude, centro e largura de cada componente.",
        L"Y = G₁(X) + G₂(X)",
        {L"Inclua pontos suficientes cobrindo ambos os picos.", L"Execute Soma de duas gaussianas.", L"Avalie os dois centros e amplitudes."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Duas gaussianas", L"Canal", L"Contagem",
                linspace(0.0, 100.0, 25),
                [](double x) {
                    return 90.0 * std::exp(-0.5 * std::pow((x - 30.0) / 6.0, 2)) +
                           65.0 * std::exp(-0.5 * std::pow((x - 70.0) / 7.0, 2));
                }), M::two_gaussians);
        }));

    list.push_back(make_fit_entry(M::lognormal, L"Lognormal", L"Distribuições e picos",
        L"Ajusta distribuição lognormal assimétrica à direita sobre valores estritamente positivos X > 0.",
        L"Y = (A / X) · exp(−½ (ln(X / MG) / ln(DPG))²)",
        {L"Mantenha valores X > 0.", L"Execute Lognormal.", L"Consulte média geométrica e desvio padrão geométrico (> 1)."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Ajuste lognormal", L"Tamanho (µm)", L"Frequência",
                {1, 2, 3, 4, 6, 8, 10, 14, 20, 28, 40, 55},
                [](double x) {
                    const double z = std::log(x / 8.0) / std::log(1.8);
                    return (400.0 / x) * std::exp(-0.5 * z * z);
                }), M::lognormal);
        }));

    list.push_back(make_fit_entry(M::lorentzian, L"Lorentziana", L"Distribuições e picos",
        L"Ajusta perfil de Cauchy–Lorentz com caudas mais pesadas que a gaussiana, comum em espectroscopia.",
        L"Y = Amplitude / (1 + ((X − Centro) / Largura)²)",
        {L"Forneça amostragem densa ao redor do pico e das caudas.", L"Execute Lorentziana.", L"Consulte centro e meia-largura à meia-altura."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Ajuste lorentziano", L"Frequência (Hz)", L"Sinal",
                linspace(20.0, 80.0, 17),
                [](double x) { return 85.0 / (1.0 + std::pow((x - 50.0) / 6.0, 2)); }), M::lorentzian);
        }));

    list.push_back(make_fit_entry(M::two_lorentzians, L"Soma de duas lorentzianas", L"Distribuições e picos",
        L"Ajusta soma de dois picos lorentzianos em espectros com bandas parcialmente resolvidas.",
        L"Y = L₁(X) + L₂(X)",
        {L"Amostre ambos os picos com boa resolução em X.", L"Execute Soma de duas lorentzianas.", L"Analise os centros e larguras individuais."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Duas lorentzianas", L"Comprimento de onda", L"Absorbância",
                linspace(0.0, 100.0, 25),
                [](double x) {
                    return 80.0 / (1.0 + std::pow((x - 28.0) / 5.5, 2)) +
                           60.0 / (1.0 + std::pow((x - 72.0) / 6.5, 2));
                }), M::two_lorentzians);
        }));

    list.push_back(make_fit_entry(M::cumulative_gaussian_fraction, L"Gaussiana acumulada · Frações", L"Distribuições e picos",
        L"Ajusta função distribuição acumulada normal variando de 0 a 1 para estimar média e desvio padrão.",
        L"Y = Φ((X − Média) / DP)",
        {L"Use frações acumuladas entre 0 e 1 em Y.", L"Execute Gaussiana acumulada · Frações.", L"Leia Média e DP populacionais."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Acumulada · Frações", L"Valor", L"Fração",
                linspace(5.0, 35.0, 13),
                [](double x) { return 0.5 * std::erfc(-(x - 20.0) / (4.5 * std::numbers::sqrt2)); }), M::cumulative_gaussian_fraction);
        }));

    list.push_back(make_fit_entry(M::cumulative_gaussian_percent, L"Gaussiana acumulada · Percentuais", L"Distribuições e picos",
        L"Ajusta função distribuição acumulada normal escalonada em percentuais de 0% a 100%.",
        L"Y = 100 · Φ((X − Média) / DP)",
        {L"Insira percentuais acumulados entre 0 e 100.", L"Execute Gaussiana acumulada · Percentuais.", L"Consulte Média e DP estimados."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Acumulada · Percentuais", L"Valor", L"Percentual (%)",
                linspace(5.0, 35.0, 13),
                [](double x) { return 50.0 * std::erfc(-(x - 20.0) / (4.5 * std::numbers::sqrt2)); }), M::cumulative_gaussian_percent);
        }));

    list.push_back(make_fit_entry(M::cumulative_gaussian_count, L"Gaussiana acumulada · Contagens", L"Distribuições e picos",
        L"Ajusta função acumulada normal multiplicada pelo total N estimado para dados em contagens brutas.",
        L"Y = N · Φ((X − Média) / DP)",
        {L"Use contagens acumuladas crescentes em Y.", L"Execute Gaussiana acumulada · Contagens.", L"Avalie Média, DP e N."},
        [](Project& p) {
            return attach_analysis(p, make_xy_fn(p, L"Acumulada · Contagens", L"Valor", L"Contagem acumulada",
                linspace(5.0, 35.0, 13),
                [](double x) { return 100.0 * std::erfc(-(x - 20.0) / (4.5 * std::numbers::sqrt2)); }), M::cumulative_gaussian_count);
        }));

    // ===== 4. Plots (0..23) =====
    list.push_back(make_plot_entry(P::scatter, L"Gráficos XY",
        L"Representa pontos individuais (X, Y) com sobreposição opcional de ajuste de regressão e faixas de 95%.",
        L"Coordenadas cartesianas (X, Y) + curvas e bandas",
        {L"Selecione uma tabela XY.", L"Crie gráfico Dispersão XY e vincule uma análise de ajuste se houver.", L"Ajuste escalas linear ou logarítmica."},
        TK::xy, [](Project& p) {
            auto t = make_xy_fn(p, L"Dispersão XY", L"Concentração (µM)", L"Resposta",
                                {1, 2, 4, 6, 8, 10, 12}, [](double x) { return 2.5 + 1.9 * x; });
            const auto tid = t.id;
            const auto title = t.name;
            const auto fit_id = attach_analysis(p, std::move(t), M::linear);
            return attach_graph_for_table(p, tid, title, P::scatter, L"Concentração (µM)", L"Resposta", fit_id, ErrorBars::none);
        }));

    list.push_back(make_plot_entry(P::line, L"Gráficos XY",
        L"Conecta pontos ordenados em X por segmentos contínuos, podendo exibir barras de erro de réplicas e curva ajustada.",
        L"Série temporal ou perfil contínuo X → Y",
        {L"Organize X em ordem crescente.", L"Escolha Linhas XY ao criar o gráfico.", L"Configure barras de erro (DP ou EPM) quando houver réplicas."},
        TK::xy, [](Project& p) {
            return attach_graph(p, make_xy(p, L"Linhas XY", L"Tempo (h)",
                {{L"Série A", {10.2, 14.8, 19.5, 22.1, 18.4, 15.0}},
                 {L"Série B", {10.0, 12.1, 14.3, 16.0, 15.2, 13.8}}},
                {0, 2, 4, 8, 12, 24}), P::line, L"Tempo (h)", L"Sinal");
        }));

    list.push_back(make_plot_entry(P::area_plot, L"Gráficos XY",
        L"Destaca magnitude acumulada ou evolução temporal preenchendo com transparência a área entre a curva XY e a linha de base.",
        L"Polígono translúcido sob a trajetória Y(X)",
        {L"Crie a partir de uma tabela XY.", L"Escolha Gráfico de área.", L"Compare áreas sobrepostas entre múltiplas séries."},
        TK::xy, [](Project& p) {
            return attach_graph(p, make_xy(p, L"Gráfico de área", L"Tempo (h)",
                {{L"Concentração plasmática", {0.0, 12.4, 24.8, 29.5, 21.3, 13.7, 7.2, 3.1}}},
                {0, 1, 2, 4, 6, 8, 12, 18}), P::area_plot, L"Tempo (h)", L"Concentração (mg/L)", 0, ErrorBars::none);
        }));

    list.push_back(make_plot_entry(P::volcano, L"Gráficos especializados",
        L"Visualiza resultados de triagens ou expressão diferencial exibindo log₂(Fold Change) em X versus −log₁₀(p) em Y com limiares destacados.",
        L"X = log₂(FC) · Y = −log₁₀(p) · Limiares p = 0,05 e |log₂FC| = 1",
        {L"Informe log₂(FC) em X e valores p ∈ (0, 1] em Y (ou 2 colunas de valor).", L"Crie Gráfico de vulcão.", L"Identifique pontos significativos nos quadrantes superiores."},
        TK::xy, [](Project& p) {
            return attach_graph(p, make_xy(p, L"Gráfico de vulcão", L"log₂(Fold Change)",
                {{L"Valor de p", {0.42, 0.002, 0.0004, 0.31, 0.008, 0.65, 0.0009, 0.03, 0.19, 0.0015}}},
                {-0.4, -1.8, -2.6, 0.3, 1.5, -0.1, 2.4, 1.2, -0.7, -1.4}),
                P::volcano, L"log₂(Fold Change)", L"−log₁₀(p)", 0, ErrorBars::none);
        }));

    list.push_back(make_plot_entry(P::dots, L"Gráficos por coluna",
        L"Exibe cada observação individual por coluna com leve dispersão horizontal para evitar sobreposição.",
        L"Todos os pontos individuais por grupo",
        {L"Use em tabelas Colunas ou Hierárquica.", L"Escolha Pontos por coluna.", L"Ideal para revelar distribuições e possíveis outliers."},
        TK::column, [](Project& p) {
            return attach_graph(p, make_columns(p, L"Pontos por coluna", TK::column,
                {{L"Controle", {10.1, 10.8, 9.7, 11.2, 10.4, 10.6}},
                 {L"Tratado", {14.5, 15.2, 13.9, 15.8, 14.7, 15.1}}}), P::dots, L"Grupo", L"Medida");
        }));

    list.push_back(make_plot_entry(P::bars, L"Gráficos por coluna",
        L"Resume cada coluna com barra na altura da média acompanhada de barra de erro (DP ou EPM).",
        L"Altura = média · Erro = DP ou EPM",
        {L"Selecione uma tabela Colunas.", L"Escolha Médias e erro.", L"Selecione DP ou EPM nas propriedades do gráfico."},
        TK::column, [](Project& p) {
            return attach_graph(p, make_columns(p, L"Médias e erro", TK::column,
                {{L"Basal", {12.1, 12.6, 11.8, 12.4, 12.9}},
                 {L"Estímulo", {21.4, 22.8, 20.9, 22.1, 23.0}},
                 {L"Bloqueio", {14.2, 14.9, 13.7, 14.5, 14.1}}}), P::bars, L"Condição", L"Atividade");
        }));

    list.push_back(make_plot_entry(P::bars_dots, L"Gráficos por coluna",
        L"Combina barras de média e erro com todos os pontos individuais sobrepostos para transparência amostral completa.",
        L"Barra (média ± erro) + observações individuais",
        {L"Selecione uma tabela Colunas com réplicas.", L"Escolha Barras com pontos.", L"Exibe simultaneamente resumo e distribuição bruta."},
        TK::column, [](Project& p) {
            return attach_graph(p, make_columns(p, L"Barras com pontos", TK::column,
                {{L"Veículo", {8.4, 9.1, 8.7, 9.5, 8.9, 9.2}},
                 {L"Dose 1",  {12.1, 13.0, 11.8, 12.6, 12.4, 12.9}},
                 {L"Dose 2",  {16.5, 17.8, 15.9, 17.2, 16.8, 17.4}}}), P::bars_dots, L"Grupo", L"Resposta");
        }));

    list.push_back(make_plot_entry(P::before_after, L"Gráficos por coluna",
        L"Conecta por segmentos os valores pareados do mesmo sujeito entre colunas ou condições experimentais.",
        L"Trajetórias individuais pareadas linha a linha",
        {L"Alinhe cada sujeito na mesma linha entre as colunas.", L"Escolha Antes e depois.", L"Observe a direção consistente de variação por sujeito."},
        TK::column, [](Project& p) {
            return attach_graph(p, make_columns(p, L"Antes e depois", TK::column,
                {{L"Pré-tratamento", {42, 48, 39, 55, 45, 51}},
                 {L"Pós-tratamento", {31, 35, 29, 41, 34, 38}}}), P::before_after, L"Momento", L"Escore");
        }));

    list.push_back(make_plot_entry(P::horizontal_bars, L"Gráficos por coluna",
        L"Dispõe barras horizontais partindo de zero com barras de erro, facilitando a leitura de rótulos longos.",
        L"Comprimento horizontal = média (ou valor) ± erro",
        {L"Use em tabelas Colunas ou Partes de um todo.", L"Escolha Barras horizontais.", L"Ideal para rankings e comparações categóricas."},
        TK::column, [](Project& p) {
            return attach_graph(p, make_columns(p, L"Barras horizontais", TK::column,
                {{L"Via Metabólica", {28, 31, 26, 30}},
                 {L"Ciclo Celular",  {45, 49, 43, 47}},
                 {L"Resposta Imune", {62, 68, 59, 65}}}), P::horizontal_bars, L"Enriquecimento (%)", L"");
        }));

    list.push_back(make_plot_entry(P::forest, L"Gráficos especializados",
        L"Representa estimativas pontuais e intervalos de confiança de 95% horizontais frente a uma linha vertical de efeito nulo.",
        L"Estimativa + [IC95% inf., IC95% sup.] ou Média ± IC95% por grupo",
        {L"Forneça rótulos + colunas (Estimativa, IC inf., IC sup.) ou amostras.", L"Escolha Gráfico de floresta.", L"Verifique quais intervalos cruzam a linha de referência."},
        TK::column, [](Project& p) {
            return attach_graph(p, make_columns(p, L"Gráfico de floresta", TK::column,
                {{L"Estimativa", {0.82, 1.15, 0.45, 1.38, 0.94}},
                 {L"IC95% inf.", {0.35, 0.62, -0.05, 0.88, 0.54}},
                 {L"IC95% sup.", {1.29, 1.68, 0.95, 1.88, 1.34}}},
                {L"Estudo Silva 2022", L"Estudo Costa 2023", L"Estudo Lima 2024", L"Estudo Reis 2025", L"Combinado"}),
                P::forest, L"Diferença de médias (IC95%)", L"", 0, ErrorBars::none);
        }));

    list.push_back(make_plot_entry(P::qq_plot, L"Gráficos especializados",
        L"Compara os quantis observados da amostra aos quantis teóricos de uma distribuição normal padrão com reta de referência.",
        L"Y_(i) vs Φ⁻¹((i − 0,375)/(n + 0,25))",
        {L"Selecione uma tabela de Colunas.", L"Crie Gráfico Q–Q normal (ou vincule Testes de normalidade).", L"Desvios sistemáticos nas extremidades indicam não normalidade."},
        TK::column, [](Project& p) {
            return attach_graph(p, make_columns(p, L"Gráfico Q–Q normal", TK::column,
                {{L"Resíduos", {-1.4, -0.9, -0.5, -0.2, 0.0, 0.2, 0.4, 0.7, 1.0, 1.5, -0.7, 0.5}}}),
                P::qq_plot, L"Quantis teóricos normais", L"Valores observados", 0, ErrorBars::none);
        }));

    list.push_back(make_plot_entry(P::boxplot, L"Gráficos por coluna",
        L"Exibe mediana, intervalo interquartil (Q1–Q3), bigodes configuráveis (mín/máx, Tukey ou percentis) e marcador opcional da média.",
        L"Caixa = [Q1, Q3] · Linha interna = Mediana · Bigodes configuráveis",
        {L"Selecione tabela Colunas ou Agrupada.", L"Escolha Diagrama de caixa e configure os bigodes.", L"Identifique assimetria e pontos extremos."},
        TK::column, [](Project& p) {
            return attach_graph(p, make_columns(p, L"Diagrama de caixa", TK::column,
                {{L"Controle", {8.2, 9.5, 10.1, 10.8, 11.2, 11.9, 12.6, 13.4}},
                 {L"Tratado",  {12.0, 13.8, 14.5, 15.1, 15.9, 16.4, 17.8, 19.2}}}), P::boxplot, L"Grupo", L"Valor");
        }));

    list.push_back(make_plot_entry(P::violin, L"Gráficos por coluna",
        L"Combina estimativa de densidade por núcleo (KDE) espelhada com linhas de mediana e quartis configuráveis.",
        L"f̂(y) = (1 / nh) Σ K((y − yᵢ)/h)",
        {L"Ideal para amostras médias ou grandes revelando multimodalidade.", L"Escolha Diagrama de violino.", L"Ajuste suavização e exibição de pontos individuais."},
        TK::column, [](Project& p) {
            return attach_graph(p, make_columns(p, L"Diagrama de violino", TK::column,
                {{L"Amostra A", {8.1, 9.2, 9.8, 10.4, 10.9, 11.3, 11.8, 12.5, 13.1, 14.0}},
                 {L"Amostra B", {11.0, 12.1, 12.8, 13.4, 15.9, 16.5, 17.2, 17.8, 18.4, 19.1}}}), P::violin, L"Grupo", L"Distribuição");
        }));

    list.push_back(make_plot_entry(P::histogram, L"Gráficos por coluna",
        L"Agrupa valores numéricos em classes contínuas para inspecionar frequência, simetria e dispersão, podendo vincular a análise de frequência.",
        L"Largura de classe · Contagem, fração ou acumulado",
        {L"Crie a partir de Colunas ou direto pela análise Distribuição de frequências.", L"Compare classes automáticas ou definidas.", L"Avalie aderência visual à normalidade."},
        TK::column, [](Project& p) {
            return attach_graph(p, make_columns(p, L"Histograma", TK::column,
                {{L"Medidas", {11.2, 12.5, 13.1, 13.8, 14.2, 14.5, 14.9, 15.1, 15.4, 15.8,
                               16.0, 16.3, 16.7, 17.1, 17.6, 18.2, 18.9, 19.5}}}), P::histogram, L"Valor", L"Frequência");
        }));

    list.push_back(make_plot_entry(P::grouped, L"Gráficos agrupados",
        L"Exibe barras agrupadas lado a lado por grupo dentro de cada categoria de linha, com barras de erro por réplica.",
        L"Barra por grupo × categoria de linha",
        {L"Use em tabelas Agrupada ou Contingência.", L"Escolha Barras agrupadas.", L"Compare efeitos entre grupos em cada nível de linha."},
        TK::grouped, [](Project& p) {
            return attach_graph(p, make_grouped(p, L"Barras agrupadas", TK::grouped,
                {L"Dia 1", L"Dia 3", L"Dia 7"},
                {{L"Controle", {{10.1, 10.5, 9.8}, {11.2, 11.6, 11.0}, {12.4, 12.8, 12.1}}},
                 {L"Tratado",  {{10.4, 10.0, 10.3}, {15.2, 15.8, 14.9}, {21.5, 22.1, 21.0}}}}),
                P::grouped, L"Tempo", L"Resposta");
        }));

    list.push_back(make_plot_entry(P::grouped_dots, L"Gráficos agrupados",
        L"Desenha todas as réplicas individuais lado a lado por grupo e linha, acompanhadas da média e barra de erro.",
        L"Réplicas individuais + média ± erro em desenho fatorial",
        {L"Selecione uma tabela Agrupada com subcolunas de réplica.", L"Escolha Pontos agrupados.", L"Preserve a visibilidade de cada réplica experimental."},
        TK::grouped, [](Project& p) {
            return attach_graph(p, make_grouped(p, L"Pontos agrupados", TK::grouped,
                {L"Basal", L"Estimulado"},
                {{L"WT", {{10.2, 10.8, 9.9, 10.5}, {18.4, 19.1, 17.9, 18.8}}},
                 {L"KO", {{10.0, 10.4, 9.7, 10.3}, {12.1, 12.6, 11.8, 12.4}}}}),
                P::grouped_dots, L"Condição", L"Sinal");
        }));

    list.push_back(make_plot_entry(P::stacked, L"Gráficos agrupados",
        L"Empilha contribuições positivas ou negativas de cada série dentro de cada categoria ou linha.",
        L"Altura acumulada = Σ médias por categoria",
        {L"Use em tabelas Agrupada, Contingência ou Partes.", L"Escolha Barras empilhadas.", L"Compare totais compostos entre categorias."},
        TK::grouped, [](Project& p) {
            return attach_graph(p, make_grouped(p, L"Barras empilhadas", TK::grouped,
                {L"Amostra 1", L"Amostra 2", L"Amostra 3"},
                {{L"Fração A", {{24, 28, 20}, {26, 30, 22}}},
                 {L"Fração B", {{16, 22, 30}, {18, 20, 28}}}}),
                P::stacked, L"Amostra", L"Total", 0, ErrorBars::none);
        }));

    list.push_back(make_plot_entry(P::heatmap, L"Gráficos agrupados",
        L"Codifica valores numéricos de uma matriz bidimensional em gradiente cromático contínuo.",
        L"Cor(i, j) = escala normalizada de [mín, máx]",
        {L"Use em matrizes de expressão, correlação ou tabelas Agrupada.", L"Escolha Mapa de calor.", L"Observe padrões em blocos de linhas e colunas."},
        TK::grouped, [](Project& p) {
            return attach_graph(p, make_grouped(p, L"Mapa de calor", TK::grouped,
                {L"Gene A", L"Gene B", L"Gene C", L"Gene D"},
                {{L"Cond. 1", {{1.2}, {3.8}, {6.4}, {2.1}}},
                 {L"Cond. 2", {{2.5}, {5.9}, {4.1}, {7.3}}},
                 {L"Cond. 3", {{7.8}, {2.2}, {1.5}, {8.4}}}}),
                P::heatmap, L"", L"", 0, ErrorBars::none);
        }));

    list.push_back(make_plot_entry(P::survival, L"Sobrevivência",
        L"Traça curvas degrau de Kaplan–Meier com marcas verticais nos instantes de censura.",
        L"S(t) ∈ [0, 1] · Degraus nos eventos, marcas nas censuras",
        {L"Crie a partir de uma tabela Sobrevivência.", L"Escolha Kaplan–Meier.", L"Compare a separação entre os grupos ao longo do tempo."},
        TK::survival, [=](Project& p) {
            return attach_graph(p, make_surv_2(p, L"Gráfico Kaplan–Meier"), P::survival, L"Tempo (meses)", L"Sobrevivência", 0, ErrorBars::none);
        }));

    list.push_back(make_plot_entry(P::pie, L"Composição",
        L"Representa frações de um todo como setores angulares proporcionais a 360°.",
        L"Ângulo θᵢ = 360° · (vᵢ / Σ vⱼ)",
        {L"Use uma tabela Partes de um todo com valores não negativos.", L"Escolha Composição.", L"Mantenha poucas categorias para leitura imediata."},
        TK::parts, [](Project& p) {
            return attach_graph(p, make_columns(p, L"Gráfico de composição", TK::parts,
                {{L"Participação", {48, 27, 15, 10}}},
                {L"Grupo A", L"Grupo B", L"Grupo C", L"Outros"}), P::pie, L"", L"", 0, ErrorBars::none);
        }));

    list.push_back(make_plot_entry(P::donut, L"Composição",
        L"Variante em anel do gráfico de composição que exibe o total agregado ou resumo no centro recortado.",
        L"Setor em anel (r_int / r_ext ≈ 0,55) + total central",
        {L"Crie sobre uma tabela Partes de um todo.", L"Escolha Gráfico de rosca.", L"Confira os percentuais na legenda e o total central."},
        TK::parts, [](Project& p) {
            return attach_graph(p, make_columns(p, L"Gráfico de rosca", TK::parts,
                {{L"Casos", {55, 30, 20, 15}}},
                {L"Estágio I", L"Estágio II", L"Estágio III", L"Estágio IV"}), P::donut, L"", L"", 0, ErrorBars::none);
        }));

    list.push_back(make_plot_entry(P::roc, L"Gráficos especializados",
        L"Plota Sensibilidade versus 1 − Especificidade vinculada a uma análise Curva ROC com diagonal de referência aleatória.",
        L"Sensibilidade(c) vs 1 − Especificidade(c)",
        {L"Execute primeiro a análise Curva ROC.", L"Crie o gráfico Curva ROC vinculado à análise.", L"Quanto mais próxima do canto superior esquerdo, maior a AUC."},
        TK::column, [](Project& p) {
            auto t = make_columns(p, L"Curva ROC", TK::column,
                {{L"Negativo", {1.2, 1.8, 2.1, 2.5, 1.9, 2.8, 2.3, 1.6}},
                 {L"Positivo", {3.4, 4.1, 3.8, 5.2, 4.6, 3.9, 4.9, 5.5}}});
            const auto tid = t.id;
            const auto title = t.name;
            const auto aid = attach_analysis(p, std::move(t), M::roc);
            return attach_graph_for_table(p, tid, title, P::roc, L"1 − Especificidade", L"Sensibilidade", aid, ErrorBars::none);
        }));

    list.push_back(make_plot_entry(P::bland_altman, L"Gráficos especializados",
        L"Exibe a diferença (A − B) contra a média (A + B)/2 entre dois métodos com linhas de viés e limites de 95%.",
        L"Eixo X = (A + B)/2 · Eixo Y = A − B · Linhas = Viés ± 1,96·DP",
        {L"Execute a análise Bland–Altman sobre duas colunas pareadas.", L"Crie o gráfico Concordância Bland–Altman vinculado.", L"Verifique tendência proporcional ou dispersão fora dos limites."},
        TK::column, [](Project& p) {
            auto t = make_columns(p, L"Bland–Altman", TK::column,
                {{L"Método A", {102, 114, 126, 138, 145, 158, 169, 181, 192, 205}},
                 {L"Método B", {100, 116, 124, 141, 143, 160, 166, 184, 190, 203}}});
            const auto tid = t.id;
            const auto title = t.name;
            const auto aid = attach_analysis(p, std::move(t), M::bland_altman);
            return attach_graph_for_table(p, tid, title, P::bland_altman, L"Média do par", L"Diferença A − B", aid, ErrorBars::none);
        }));

    list.push_back(make_plot_entry(P::p_distribution, L"Gráficos especializados",
        L"Ordena os valores de p brutos obtidos em múltiplos testes para inspeção visual frente ao limiar de descoberta.",
        L"p_(i) vs posição ordenada i = 1..m",
        {L"Execute a análise Ajustar valores de p.", L"Crie o gráfico Distribuição de valores de p vinculado.", L"Observe a inclinação dos valores na cauda inferior."},
        TK::column, [](Project& p) {
            auto t = make_columns(p, L"Distribuição de valores de p", TK::column,
                {{L"p bruto", {0.0008, 0.004, 0.013, 0.029, 0.047, 0.11, 0.24, 0.41, 0.67, 0.88}}});
            const auto tid = t.id;
            const auto title = t.name;
            const auto aid = attach_analysis(p, std::move(t), M::p_values, 0.0,
                ComparisonOptions{ComparisonTest::benjamini_krieger_yekutieli, ComparisonScope::groups, ComparisonPairs::all, 0.05, true, 0, {}});
            return attach_graph_for_table(p, tid, title, P::p_distribution, L"Posição ordenada", L"Valor de p", aid, ErrorBars::none);
        }));

    // ===== 5. Transforms (0..24) =====
    auto make_pos_col = [](Project& p, std::wstring name) {
        return make_columns(p, std::move(name), TK::column,
            {{L"Controle", {10.0, 12.0, 25.0, 50.0, 100.0}},
             {L"Tratado",  {15.0, 20.0, 40.0, 80.0, 160.0}}});
    };

    list.push_back(make_transform_entry(T::offset, L"Aritmética básica",
        L"Adiciona uma constante numérica fixa k a todas as células do destino selecionado (Y, X ou ambos).",
        L"v' = v + k",
        {L"Escolha Transformar dados.", L"Selecione Somar constante e informe k.", L"A tabela resultante atualiza-se automaticamente se a origem mudar."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Base"), T::offset, 10.0); }));

    list.push_back(make_transform_entry(T::scale, L"Aritmética básica",
        L"Multiplica cada valor por um fator constante k para conversão de unidades ou reescalonamento.",
        L"v' = v · k",
        {L"Abra Transformar dados.", L"Escolha Multiplicar por constante e informe o fator.", L"Confira a nova tabela derivada."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Base"), T::scale, 2.5); }));

    list.push_back(make_transform_entry(T::divide, L"Aritmética básica",
        L"Divide os valores por uma constante não nula k (ex.: conversão de µg para mg dividindo por 1000).",
        L"v' = v / k · k ≠ 0",
        {L"Escolha Dividir por constante.", L"Informe um divisor diferente de zero.", L"Avalie o resultado na tabela vinculada."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Base"), T::divide, 10.0); }));

    list.push_back(make_transform_entry(T::power, L"Aritmética básica",
        L"Eleva os valores ao expoente p configurado (ex.: p = 2 para elevar ao quadrado).",
        L"v' = v^p",
        {L"Escolha Elevar a uma potência.", L"Informe o expoente desejado.", L"Verifique valores válidos na tabela transformada."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Base"), T::power, 2.0); }));

    list.push_back(make_transform_entry(T::absolute_value, L"Aritmética básica",
        L"Substitui cada número por sua magnitude não negativa |x|.",
        L"v' = |v|",
        {L"Use quando o sinal algébrico não importar para a análise.", L"Escolha Valor absoluto |x|.", L"Confira os valores positivos resultantes."},
        TK::column, [](Project& p) {
            return attach_transform(p, make_columns(p, L"Base", TK::column,
                {{L"Desvios", {-4.2, -1.8, 0.0, 2.5, -6.1, 3.4}}}), T::absolute_value);
        }));

    list.push_back(make_transform_entry(T::log10, L"Logaritmos e potências",
        L"Aplica logaritmo decimal log₁₀(x) a valores estritamente positivos, ideal para converter doses em log-doses.",
        L"v' = log₁₀(v) · v > 0",
        {L"Selecione Alvo X para transformar concentrações em log₁₀[dose].", L"Valores ≤ 0 ficam sem resultado.", L"Use diretamente em ajustes Log-dose–resposta."},
        TK::xy, [](Project& p) {
            return attach_transform(p, make_xy(p, L"Doses", L"Concentração",
                {{L"Resposta", {10, 22, 48, 76, 92, 98}}}, {0.01, 0.1, 1, 10, 100, 1000}),
                T::log10, 1.0, TransformTarget::x);
        }));

    list.push_back(make_transform_entry(T::natural_log, L"Logaritmos e potências",
        L"Calcula o logaritmo natural ln(x) para linearizar decaimentos exponenciais ou estabilizar variância multiplicativa.",
        L"v' = ln(v) · v > 0",
        {L"Garanta valores positivos na coluna de origem.", L"Escolha Logaritmo natural.", L"Aplique regressão linear ou testes paramétricos sobre os dados transformados."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Base"), T::natural_log); }));

    list.push_back(make_transform_entry(T::exp10, L"Logaritmos e potências",
        L"Converte valores logarítmicos na base 10 de volta para a escala linear calculando 10^x.",
        L"v' = 10^v",
        {L"Selecione colunas já em escala log₁₀.", L"Escolha 10 elevado ao valor.", L"Recupere as concentrações originais."},
        TK::column, [](Project& p) {
            return attach_transform(p, make_columns(p, L"Log-doses", TK::column,
                {{L"log10(C)", {-3, -2, -1, 0, 1, 2}}}), T::exp10);
        }));

    list.push_back(make_transform_entry(T::square_root, L"Logaritmos e potências",
        L"Extrai √x de valores não negativos para estabilizar a variância em dados de contagem (Poisson).",
        L"v' = √v · v ≥ 0",
        {L"Verifique que não há valores negativos.", L"Escolha Raiz quadrada.", L"Execute análises de variância sobre a tabela transformada."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Contagens"), T::square_root); }));

    list.push_back(make_transform_entry(T::reciprocal, L"Logaritmos e potências",
        L"Calcula 1/x para valores não nulos (ex.: gráficos duplamente recíprocos ou conversão de período em frequência).",
        L"v' = 1 / v · v ≠ 0",
        {L"Evite zeros na coluna selecionada.", L"Escolha Recíproco (1/x).", L"Confira os valores invertidos."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Base"), T::reciprocal); }));

    list.push_back(make_transform_entry(T::logit, L"Proporções e escalas especiais",
        L"Transforma proporções estritas p ∈ (0, 1) para a escala log-odds real (−∞, +∞).",
        L"v' = ln(v / (1 − v)) · 0 < v < 1",
        {L"Use proporções entre 0 e 1 (ex.: 0,25).", L"Escolha Logito.", L"Analise em escala linear sem limites artificiais."},
        TK::column, [](Project& p) {
            return attach_transform(p, make_columns(p, L"Proporções", TK::column,
                {{L"Fração", {0.08, 0.22, 0.45, 0.68, 0.87, 0.94}}}), T::logit);
        }));

    list.push_back(make_transform_entry(T::arcsine_sqrt, L"Proporções e escalas especiais",
        L"Aplica a transformação angular arcsin(√p) clássica para estabilizar variâncias de proporções em [0, 1].",
        L"v' = arcsin(√v) (radianos) · 0 ≤ v ≤ 1",
        {L"Converta percentuais para frações em [0, 1] antes.", L"Escolha Arco-seno da raiz.", L"Execute ANOVA sobre os valores transformados."},
        TK::column, [](Project& p) {
            return attach_transform(p, make_columns(p, L"Proporções", TK::column,
                {{L"Taxa", {0.05, 0.18, 0.42, 0.67, 0.89, 0.97}}}), T::arcsine_sqrt);
        }));

    list.push_back(make_transform_entry(T::rank_values, L"Normalização e ordenação",
        L"Substitui valores pelos seus postos (1 a n) dentro de cada série, atribuindo posto médio aos empates.",
        L"v' = posto_médio(v) ∈ [1, n]",
        {L"Escolha Postos (1 a n por série).", L"Ideal para inspecionar estatísticas baseadas em ranqueamento.", L"Valores excluídos permanecem vazios."},
        TK::column, [](Project& p) {
            return attach_transform(p, make_columns(p, L"Escores", TK::column,
                {{L"Série", {14.2, 9.5, 22.0, 14.2, 31.8, 18.4}}}), T::rank_values);
        }));

    list.push_back(make_transform_entry(T::normalize_range, L"Normalização e ordenação",
        L"Reescalona cada série linearmente de forma que o menor valor seja 0% e o maior valor seja 100%.",
        L"v' = 100 · (v − mín) / (máx − mín)",
        {L"Escolha Normalizar entre 0 e 100%.", L"Útil para comparar formas de curvas dose–resposta em amplitudes diferentes.", L"Requer ao menos dois valores distintos por série."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Curvas"), T::normalize_range); }));

    list.push_back(make_transform_entry(T::percent_constant, L"Normalização e ordenação",
        L"Expressa cada valor como percentual de uma referência constante k especificada pelo usuário.",
        L"v' = 100 · v / k · k ≠ 0",
        {L"Escolha Percentual da referência constante.", L"Informe o valor de referência 100%.", L"Leia os resultados em percentual."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Base"), T::percent_constant, 50.0); }));

    list.push_back(make_transform_entry(T::percent_first, L"Linhas de base",
        L"Normaliza cada série em % da média das primeiras k linhas (baseline inicial).",
        L"v' = 100 · v / média(primeiras k linhas)",
        {L"Informe quantas linhas iniciais formam a linha de base.", L"Escolha Percentual da média das primeiras linhas.", L"A linha de base passa a oscilar em torno de 100%."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Cinética"), T::percent_first, 2.0); }));

    list.push_back(make_transform_entry(T::percent_last, L"Linhas de base",
        L"Normaliza cada série em % da média das últimas k linhas (platô final).",
        L"v' = 100 · v / média(últimas k linhas)",
        {L"Informe quantas linhas finais representam o platô.", L"Escolha Percentual da média das últimas linhas.", L"Útil para normalizar saturação máxima em 100%."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Cinética"), T::percent_last, 2.0); }));

    list.push_back(make_transform_entry(T::subtract_first, L"Linhas de base",
        L"Subtrai a média das primeiras k linhas de toda a série para zerar a linha de base inicial.",
        L"v' = v − média(primeiras k linhas)",
        {L"Informe k linhas de referência inicial.", L"Escolha Subtrair a média das primeiras linhas.", L"Avalie apenas a variação líquida acima do basal."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Basal"), T::subtract_first, 2.0); }));

    list.push_back(make_transform_entry(T::subtract_last, L"Linhas de base",
        L"Subtrai a média das últimas k linhas de cada valor da série.",
        L"v' = v − média(últimas k linhas)",
        {L"Informe k linhas finais de referência.", L"Escolha Subtrair a média das últimas linhas.", L"Útil para remover sinal residual final."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Residual"), T::subtract_last, 2.0); }));

    list.push_back(make_transform_entry(T::divide_first_mean, L"Linhas de base",
        L"Calcula a razão direta (fold change) de cada observação pela média das primeiras k linhas.",
        L"v' = v / média(primeiras k linhas)",
        {L"Informe k linhas basais com média não nula.", L"Escolha Dividir pela média das primeiras linhas.", L"Resultados próximos de 1,0 representam o nível basal."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Fold change"), T::divide_first_mean, 2.0); }));

    list.push_back(make_transform_entry(T::divide_last_mean, L"Linhas de base",
        L"Divide cada observação pela média das últimas k linhas da série.",
        L"v' = v / média(últimas k linhas)",
        {L"Informe k linhas finais com média diferente de zero.", L"Escolha Dividir pela média das últimas linhas.", L"Compare os valores relativos ao estado final."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Platô"), T::divide_last_mean, 2.0); }));

    list.push_back(make_transform_entry(T::percent_diff_baseline, L"Linhas de base",
        L"Calcula a variação percentual relativa à média das primeiras k linhas (ex.: +50% ou −25%).",
        L"v' = 100 · (v − base) / base",
        {L"Informe k linhas iniciais de controle.", L"Escolha Diferença percentual da média inicial (%).", L"Valores zero significam nenhuma mudança em relação ao basal."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Variação %"), T::percent_diff_baseline, 2.0); }));

    list.push_back(make_transform_entry(T::z_score, L"Normalização e ordenação",
        L"Padroniza cada série subtraindo sua média e dividindo pelo desvio padrão amostral.",
        L"z = (v − x̄) / DP",
        {L"Escolha Escore z por série.", L"Média resultante = 0 e DP = 1 em cada série.", L"Facilita comparar variáveis em unidades distintas."},
        TK::column, [=](Project& p) { return attach_transform(p, make_pos_col(p, L"Padronização"), T::z_score); }));

    list.push_back(make_transform_entry(T::cumulative_sum, L"Normalização e ordenação",
        L"Calcula a soma acumulada linha a linha ao longo de cada coluna numérica.",
        L"Sᵢ = Σ_{j ≤ i} vⱼ",
        {L"Ordene as linhas na sequência desejada.", L"Escolha Soma acumulada.", L"Útil para curvas acumuladas de produção, chuva ou eventos."},
        TK::column, [](Project& p) {
            return attach_transform(p, make_columns(p, L"Série diária", TK::column,
                {{L"Vendas", {12, 18, 15, 22, 19, 25}}}), T::cumulative_sum);
        }));

    list.push_back(make_transform_entry(T::gaussian_noise, L"Simulação",
        L"Adiciona ruído aleatório normal N(0, DP²) a uma tabela vinculada usando semente determinística.",
        L"v' = v + N(0, DP²)",
        {L"Use o comando Simular dados com ruído no menu Dados ou Análise.", L"Informe o desvio padrão do ruído.", L"Use Regenerar simulação para testar diferentes realizações."},
        TK::xy, [](Project& p) {
            auto src = make_xy_fn(p, L"Sinal limpo", L"X", L"Y", {1, 2, 3, 4, 5, 6, 7}, [](double x) { return 4.0 * x; });
            return attach_transform(p, std::move(src), T::gaussian_noise, 0.8, TransformTarget::values, 7);
        }));

    // ===== 6. Utilities (1..7) =====
    list.push_back(make_utility_entry(U::transpose, L"Transpor tabela",
        L"Inverte linhas e colunas criando uma nova tabela de Colunas onde os nomes de coluna viram rótulos de linha e vice-versa.",
        L"T' [j, i] = T [i, j]",
        {L"Abra o menu Dados → Transpor tabela.", L"Informe o nome da nova tabela transposta.", L"Analise as séries agora organizadas verticalmente."},
        TK::column, [](Project& p) {
            auto src = make_columns(p, L"Matriz original", TK::column,
                {{L"T0", {10.2, 11.4, 9.8}}, {L"T1", {14.5, 15.1, 13.9}}, {L"T2", {18.2, 19.0, 17.6}}},
                {L"Sujeito 1", L"Sujeito 2", L"Sujeito 3"});
            auto tr = transpose_table(src, L"Tabela transposta");
            tr.id = p.id();
            p.tables.push_back(std::move(src));
            p.tables.push_back(std::move(tr));
            return p.tables.back().id;
        }));

    list.push_back(make_utility_entry(U::sort_rows, L"Ordenar linhas",
        L"Ordena as linhas da tabela em ordem crescente ou decrescente por uma coluna escolhida, mantendo células vazias ao final.",
        L"Ordenação estável numérica (ou alfabética para texto)",
        {L"Abra Dados → Ordenar linhas.", L"Escolha a coluna-chave e o sentido crescente ou decrescente.", L"Tabelas vinculadas recalculam automaticamente."},
        TK::xy, [](Project& p) {
            auto t = make_xy(p, L"Tabela ordenada", L"X", {{L"Y", {30, 10, 50, 20, 40}}}, {3, 1, 5, 2, 4});
            sort_table_rows(t, 0, true);
            p.tables.push_back(std::move(t));
            return p.tables.back().id;
        }));

    list.push_back(make_utility_entry(U::reverse_rows, L"Inverter ordem das linhas",
        L"Inverte completamente a ordem vertical das linhas de uma tabela editável.",
        L"Linha i ↔ Linha (N − 1 − i)",
        {L"Selecione uma tabela que não seja transformada.", L"Acione Dados → Inverter ordem das linhas.", L"Use Ctrl+Z para desfazer se necessário."},
        TK::xy, [](Project& p) {
            auto t = make_xy(p, L"Ordem invertida", L"Ordem", {{L"Sinal", {10, 20, 30, 40, 50}}}, {1, 2, 3, 4, 5});
            reverse_table_rows(t);
            p.tables.push_back(std::move(t));
            return p.tables.back().id;
        }));

    list.push_back(make_utility_entry(U::prune_rows, L"Reduzir linhas (amostragem / médias)",
        L"Compacta tabelas densas mantendo 1 a cada k linhas ou substituindo blocos consecutivos de k linhas pela sua média.",
        L"Passo k ≥ 2 · Amostragem i = 0, k, 2k… ou média por bloco",
        {L"Abra Dados → Reduzir linhas.", L"Informe o passo k ≥ 2 e escolha entre amostragem ou média por blocos.", L"Uma nova tabela compacta é adicionada ao projeto."},
        TK::xy, [](Project& p) {
            auto src = make_xy_fn(p, L"Série densa", L"Tempo (s)", L"Sinal", linspace(0.0, 18.0, 19),
                                  [](double x) { return 10.0 + 2.0 * x; });
            auto pruned = prune_table_rows(src, 2, true, L"Série reduzida (média 2×)");
            pruned.id = p.id();
            p.tables.push_back(std::move(src));
            p.tables.push_back(std::move(pruned));
            return p.tables.back().id;
        }));

    list.push_back(make_utility_entry(U::remove_baseline, L"Remover linha de base",
        L"Cria nova tabela subtraindo, dividindo ou calculando diferença percentual em relação a uma coluna de referência.",
        L"Modo 0: v − base · Modo 1: v / base · Modo 2: 100·(v − base)/base",
        {L"Abra Dados → Remover linha de base.", L"Escolha a coluna de referência (ex.: Branco/Controle) e a operação.", L"Use a tabela limpa resultante para análises e gráficos."},
        TK::column, [](Project& p) {
            auto src = make_columns(p, L"Ensaio bruto", TK::column,
                {{L"Branco", {2.0, 2.1, 1.9, 2.0, 2.2}},
                 {L"Amostra 1", {12.4, 13.1, 11.8, 12.6, 13.0}},
                 {L"Amostra 2", {24.2, 25.0, 23.8, 24.5, 25.1}}});
            auto clean = remove_baseline_table(src, 0, 0, L"Ensaio sem branco");
            clean.id = p.id();
            p.tables.push_back(std::move(src));
            p.tables.push_back(std::move(clean));
            return p.tables.back().id;
        }));

    list.push_back(make_utility_entry(U::create_series, L"Gerar série de X",
        L"Cria automaticamente uma tabela XY com n valores de X espaçados linear ou logaritmicamente entre Início e Fim.",
        L"Linear: xᵢ = a + t(b − a) · Log: xᵢ = 10^(log₁₀a + t·log₁₀(b/a))",
        {L"Abra Dados → Gerar série de X.", L"Defina início, fim, quantidade de pontos e escala linear ou logarítmica.", L"Preencha os valores de Y medidos na tabela gerada."},
        TK::xy, [](Project& p) {
            auto t = create_series_table(L"Série logarítmica de doses", 0.01, 100.0, 9, true);
            t.id = p.id();
            for (std::size_t r = 0; r < t.rows.size(); ++r) {
                const double x = *number(t.rows[r][0].text);
                t.rows[r][1].text = number_text(100.0 * x / (1.0 + x), 8);
            }
            p.tables.push_back(std::move(t));
            return p.tables.back().id;
        }));

    list.push_back(make_utility_entry(U::paste_transpose, L"Colar transposto",
        L"Permite colar dados copiados da área de transferência invertendo imediatamente linhas e colunas a partir da célula ativa.",
        L"Clipboard[r][c] → Tabela[row + c][col + r]",
        {L"Copie uma faixa tabular de qualquer planilha.", L"Selecione a célula inicial na grade de Dados.", L"Use Editar / Dados → Colar transposto."},
        TK::column, [](Project& p) {
            auto t = make_columns(p, L"Dados colados transpostos", TK::column,
                {{L"Grupo 1", {10.4, 11.1, 10.8, 10.6}},
                 {L"Grupo 2", {14.2, 14.8, 14.0, 14.5}},
                 {L"Grupo 3", {18.6, 19.1, 18.4, 18.9}}});
            p.tables.push_back(std::move(t));
            return p.tables.back().id;
        }));

    // ===== 7. Layout (0) =====
    list.push_back({TC::layout, 0u, L"Painel de gráficos (Layout)", L"Composição e publicação",
        L"Organiza múltiplos gráficos do projeto em uma grade limpa de 1 a 4 colunas pronta para exportação em SVG, PNG ou TIFF.",
        L"Grade configurável de 1..4 colunas combinando gráficos existentes",
        {L"Crie pelo menos dois gráficos no projeto.", L"Abra Painel → Novo painel e escolha os gráficos e o número de colunas.", L"Exporte a prancha completa em alta resolução."},
        TK::xy, [](Project& p) {
            const auto g1 = attach_graph(p, make_xy_fn(p, L"Painel · Curva", L"Tempo (min)", L"Sinal",
                {0, 2, 4, 6, 8, 10}, [](double x) { return 10.0 + 4.5 * x; }),
                P::scatter, L"Tempo (min)", L"Sinal", 0, ErrorBars::none);
            const auto g2 = attach_graph(p, make_columns(p, L"Painel · Comparação", TK::column,
                {{L"Controle", {11.2, 11.8, 10.9, 11.5}},
                 {L"Tratado",  {17.4, 18.1, 16.9, 17.7}}}),
                P::bars_dots, L"Grupo", L"Resposta");
            Layout l{p.id(), L"Figura composta · Curva e grupos", 2, {g1, g2}};
            p.layouts.push_back(std::move(l));
            return p.layouts.back().id;
        }});

    return list;
}

}

const std::vector<TutorialEntry>& all_tutorials() {
    static const std::vector<TutorialEntry> registry = build_tutorials();
    return registry;
}

const TutorialEntry* find_tutorial(TutorialCategory category, std::uint32_t id) {
    const auto& items = all_tutorials();
    for (const auto& entry : items) {
        if (entry.category == category && entry.id == id) return &entry;
    }
    if (category == TutorialCategory::analysis || category == TutorialCategory::curve_fit) {
        const auto alt = category == TutorialCategory::analysis ? TutorialCategory::curve_fit : TutorialCategory::analysis;
        for (const auto& entry : items) {
            if (entry.category == alt && entry.id == id) return &entry;
        }
    }
    if (category == TutorialCategory::utility && id == static_cast<std::uint32_t>(UtilityId::layout_panel)) {
        for (const auto& entry : items) {
            if (entry.category == TutorialCategory::layout && entry.id == 0u) return &entry;
        }
    }
    return nullptr;
}

}
