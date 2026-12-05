#include "analysis.hpp"

namespace graphium {

Project example_project() {
    Project p;
    p.name = L"Estudo de exemplo";
    auto assay = new_table(L"Curva de calibração", TableKind::xy);
    assay.id = p.id();
    assay.columns = {{L"Concentração (µM)", Role::x}, {L"Medida A"}, {L"Medida B"}};
    const double a[] = {1.3, 3.4, 5.2, 7.5, 9.4, 11.3};
    const double b[] = {2.1, 4.2, 5.9, 8.3, 10.2, 12.2};
    for (std::size_t i = 0; i < 6; ++i) {
        assay.rows.push_back({{std::to_wstring(i)}, {number_text(a[i])}, {number_text(b[i])}});
    }
    assay.notes = L"Dados fictícios de calibração incluídos para explorar os gráficos e a regressão.";
    auto lots = new_table(L"Comparação de lotes", TableKind::column);
    lots.id = p.id();
    lots.columns = {{L"Referência"}, {L"Experimental"}};
    const double first[] = {14.2, 13.7, 15.1, 14.8, 13.9, 15.3, 14.6};
    const double second[] = {16.8, 17.1, 16.1, 18.4, 17.4, 16.7, 17.6};
    for (std::size_t i = 0; i < 7; ++i) lots.rows.push_back({{number_text(first[i])}, {number_text(second[i])}});
    const auto id_a = assay.id, id_b = lots.id;
    p.tables = {std::move(assay), std::move(lots)};
    const auto fit = p.id();
    p.analyses.push_back({fit, id_a, L"Regressão de calibração", static_cast<unsigned>(Method::linear), {1, 2}});
    p.analyses.push_back({p.id(), id_b, L"Resumo por lote", static_cast<unsigned>(Method::describe), {0, 1}});
    const auto g1 = p.id(), g2 = p.id();
    p.graphs.push_back({g1, id_a, L"Curva de calibração", PlotKind::scatter, L"Concentração (µM)", L"Sinal",
                        ErrorBars::none, true, false, false, fit});
    p.graphs.push_back({g2, id_b, L"Comparação de lotes", PlotKind::dots, L"", L"Sinal"});
    p.layouts.push_back({p.id(), L"Figura 1 · Calibração e lotes", 2, {g1, g2}});
    return p;
}

}
