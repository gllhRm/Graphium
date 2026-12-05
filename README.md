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

- **Tabelas científicas e utilitários:** oito estruturas especializadas (`XY`, `Colunas`, `Agrupada`, `Contingência`, `Sobrevivência`, `Partes de um todo`, `Múltiplas variáveis` e `Hierárquica`), grade virtual de alta capacidade com exclusão seletiva de células, 25 transformações vinculadas (`log10`, `ln`, `logito`, `arcsin √x`, postos, soma acumulada, normalização por linha de base, escore z e ruído gaussiano) e utilitários para transpor, ordenar, inverter, podar/amostrar, remover linha de base e gerar séries numéricas.
- **Estatística e comparações múltiplas:** estatística descritiva estendida (quartis, IQR, CV% e média geométrica), testes de normalidade e lognormalidade (Shapiro–Wilk, D'Agostino–Pearson, Anderson–Darling e Lilliefors), detecção de outliers (ROUT e Grubbs com criação de tabela limpa), testes *t* (Student, Welch, pareado, razão pareada e uma amostra), Mann–Whitney, Wilcoxon, Kolmogorov–Smirnov de duas amostras, Kruskal–Wallis, Friedman, ANOVA (uma a três vias, Welch, Brown–Forsythe, hierárquica aninhada e medidas repetidas com Geisser–Greenhouse), modelos mistos REML, contingência (qui-quadrado, tendência de Cochran–Armitage, Fisher, razão de chances e acurácia diagnóstica), aderência e teste binomial, sobrevivência (Kaplan–Meier, log-rank, Gehan–Breslow–Wilcoxon e tendência), matriz de correlação, estatísticas por linha, ROC, Bland–Altman e comparações pós-hoc (Tukey, Newman–Keuls, Dunnett, Dunnett T3, Games–Howell, Tamhane T2, Bonferroni, Šídák, Holm–Šídák, Dunn e FDR).
- **Regressão, ajuste de curvas e cálculo numérico:** regressão linear, comparação de inclinações/elevações (ANCOVA), regressão de Deming (Modelo II), regressão logística e de Poisson, polinomial (até 6º grau) com faixas de confiança/predição, regressão múltipla, *splines* (cúbica natural e Akima), LOWESS, suavização Savitzky–Golay, derivação e integração numérica, além de mais de 35 modelos não lineares (dose–resposta 3P/4P/5P, bifásica e em sino; decaimento/associação em uma ou duas fases, platô seguido de decaimento e platô exponencial; crescimento exponencial, logístico, Gompertz e beta; ligação em um ou dois sítios, Hill e competição; cinética enzimática Michaelis–Menten, alostérica sigmoidal, inibição por substrato e competitiva; reta pela origem, segmentada e semilog; onda senoidal/amortecida; sobrevivência linear-quadrática; e distribuições gaussianas/lorentzianas/lognormal). Suporta ajuste global, ponderação, limites, interpolação de desconhecidos e equações personalizadas explícitas, implícitas e diferenciais (Dormand–Prince).
- **Gráficos e painéis:** 24 tipos de visualização (dispersão, linhas, área, pontos, barras, barras com pontos, barras horizontais, agrupado, agrupado com pontos, empilhado, antes–depois, diagrama de caixa, violino, mapa de calor, histograma, Q-Q normal, floresta, *volcano*, setores, rosca, sobrevivência, ROC, Bland–Altman e distribuição de valores *p*), com escalas lineares/logarítmicas, paletas científicas (incluindo *Okabe–Ito* acessível para daltonismo), linhas de grade, painéis multi-gráficos e exportação em **PNG**, **SVG**, **JPEG**, **BMP** e **TIFF**.
- **Guias interativos, predefinições e fluidez:** guias contextuais integrados (`F1` e botão `? Guia` em cada diálogo) com resumo, fórmula e carregamento imediato de dados de exemplo para cada função; predefinições em estilo *Swiss* para interface, gráficos e tabelas; renderização com buffer duplo e transições rápidas (`<= 250 ms`) sem bloqueio da interface.
- **Interoperabilidade e automação:** projetos `.graphium`, importação/exportação em **CSV**, **TSV** e XML científico (`.pzfx`), importação de arquivos `.pzf`/`.pzt`, além de execução em lote e simulações de Monte Carlo por linha de comando (`--script`).

## Instalação

Baixe o instalador padrão **Windows x64 (`.msi`)** na página de [Releases](https://github.com/gllhRm/Graphium/releases) (`Graphium-1.2.1-x64.msi`). A instalação configura o aplicativo diretamente no sistema (Menu Iniciar, Área de Trabalho e associação de arquivos `.graphium`), executando de forma nativa sem depender de terminal aberto.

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
