<p align="center">
  <img src="docs/logo.png" alt="Graphium" width="128" />
</p>

<h1 align="center">Graphium</h1>

<p align="center">
  <strong>Aplicativo nativo Windows para bioestatística, regressão não linear e gráficos científicos.</strong><br/>
  Desenvolvido em C++20, Win32 e GDI+.
</p>

---

**Graphium** reúne edição tabular experimental, análise estatística, ajuste de curvas e composição de figuras vetoriais em um executável nativo leve, sem dependências externas.

## Recursos

- **Tabelas científicas:** oito estruturas especializadas (`XY`, `Colunas`, `Agrupada`, `Contingência`, `Sobrevivência`, `Partes de um todo`, `Múltiplas variáveis` e `Hierárquica`), com pré-visualização visual e guia de uso na criação, exclusão seletiva de células e transformações vinculadas (`log10`, `ln`, normalização percentual, escore z e ruído gaussiano).
- **Estatística e comparações múltiplas:** estatística descritiva, testes *t* (Student, Welch, pareado, uma amostra), Mann–Whitney, Wilcoxon, Kruskal–Wallis, Friedman, ANOVA (uma a três vias, Welch e medidas repetidas com Geisser–Greenhouse), modelos mistos REML, sobrevivência (Kaplan–Meier e log-rank), curvas ROC, Bland–Altman e comparações pós-hoc (Tukey, Dunnett, Dunnett T3, Games–Howell, Tamhane T2, Bonferroni, Šídák, Holm–Šídák, Dunn e FDR).
- **Regressão e equações personalizadas:** regressão linear, polinomial (até 6º grau) com faixas de confiança/predição, regressão múltipla e ajustes não lineares (dose–resposta 4P, decaimento/associação/crescimento exponencial, logístico, Gompertz, Michaelis–Menten, ligação em um sítio, onda senoidal e distribuições gaussianas/lorentzianas/lognormal). Suporta ajuste global, ponderação, limites, interpolação de desconhecidos e equações personalizadas explícitas, implícitas e diferenciais (Dormand–Prince).
- **Gráficos e painéis:** dispersão, linhas, barras, histogramas, diagramas de caixa, violino, mapa de calor, setores, sobrevivência, ROC e Bland–Altman, com escalas lineares/logarítmicas, paletas científicas (incluindo *Okabe–Ito* acessível para daltonismo), linhas de grade, painéis multi-gráficos e exportação em **PNG**, **SVG**, **JPEG**, **BMP** e **TIFF**.
- **Interoperabilidade e automação:** projetos `.graphium`, importação/exportação em **CSV**, **TSV** e XML científico (`.pzfx`), além de execução em lote e simulações de Monte Carlo por linha de comando (`--script`).

## Instalação

Baixe o instalador padrão **Windows x64 (`.msi`)** na página de [Releases](https://github.com/gllhRm/Graphium/releases) (`Graphium-1.1.0-x64.msi`). A instalação configura o aplicativo diretamente no sistema (Menu Iniciar, Área de Trabalho e associação de arquivos `.graphium`), executando de forma nativa sem depender de terminal aberto.

## Compilar e executar

### Zig 0.15.2 (Windows)

```powershell
.\build.ps1 -Test -Msi
.\dist\Graphium.exe
```

### CMake e Visual Studio (C++ Desktop)

```powershell
cmake -S . -B build -A x64
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
.\build\Release\Graphium.exe
```

## Automação por linha de comando

```powershell
.\dist\Graphium.exe --script roteiro.pzc modelo.graphium saida.graphium
```

## Créditos

Desenvolvido com assistência dos agentes de engenharia de software **OpenAI Codex** e **Antigravity (Google DeepMind)**.

## Licença

Distribuído sob a licença MIT. Consulte o arquivo [LICENSE](LICENSE) para mais detalhes.
