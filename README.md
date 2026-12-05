<p align="center">
  <img src="docs/logo.png" alt="Graphium" width="140" />
</p>

<h1 align="center">Graphium</h1>

<p align="center">
  <strong>Análise bioestatística, ajuste de curvas não lineares e visualização científica nativa para Windows.</strong><br/>
  Desenvolvido em C++20, Win32 e GDI+ com suporte a tabelas e roteiros do GraphPad Prism 8.
</p>

---

Graphium é um aplicativo Windows nativo e leve para organizar dados experimentais em oito famílias de tabelas (`XY`, `Colunas`, `Agrupada`, `Contingência`, `Sobrevivência`, `Partes de um todo`, `Múltiplas variáveis` e `Hierárquica`), executar análises estatísticas paramétricas, não paramétricas, ANOVAs e modelos mistos REML, ajustar regressões lineares e não lineares (incluindo equações personalizadas implícitas e diferenciais), gerar gráficos de qualidade editorial e automatizar fluxos de pesquisa em lote.

## Executar

Com Zig 0.15.2 disponível no Windows, compile a partir da raiz do projeto.

```powershell
.\build.ps1 -Test
.\dist\Graphium.exe
```

Também é possível compilar com CMake e Visual Studio, com o componente **Desenvolvimento para desktop com C++** instalado.

```powershell
cmake -S . -B build -A x64
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
.\build\Release\Graphium.exe
```

Os testes de integração podem usar os exemplos XML e os modelos binários de uma instalação local do Prism 8.0.2.

```powershell
.\build.ps1 -Test -PrismSamples 'C:\Program Files\GraphPad\Prism 8\SampleData'
```

## Fluxo de trabalho

Para experimentar sem preparar arquivos, abra o **Estudo de exemplo**. A tabela **Curva de calibração** permite percorrer **Dados → Resultados → Gráficos** com dados de demonstração. A tabela **Comparação de lotes** mostra como organizar medidas de grupos independentes.

1. Abra o estudo de exemplo, crie uma tabela em **Tabela → Nova tabela** ou use **Arquivo → Importar dados** para abrir CSV, TSV e tabelas do Prism (`.xml`, `.pzfx`, `.pzf` e `.pzt`). Ao criar uma tabela ou escolher o formato da importação de texto, confira a descrição e a prévia com duas linhas de exemplo.
2. Selecione uma célula, digite o valor no campo acima da tabela e pressione **Enter**. Para colar várias células, selecione a posição inicial e pressione **Ctrl+V** com foco na grade. **Tabela → Incluir ou excluir célula dos cálculos** mantém o valor visível e controla seu uso nas análises.
3. Use **Tabela → Transformar ou normalizar** para criar uma tabela vinculada à origem. É possível transformar X, valores Y ou ambos, criar um gráfico do resultado e usar a nova tabela em outras análises.
4. Em **Resultados**, use **Nova análise** e busque o método pelo nome. Informe as posições das colunas. Os resultados são recalculados quando selecionados. Na grade de dados, use as setas para mover a seleção e **Enter** para aplicar o valor editado.
5. Em **Gráficos** e **Painéis**, ajuste os eixos, paletas de cores (incluindo **Okabe–Ito** acessível para daltonismo), linhas de grade, barras de erro e legenda ou reúna várias figuras. Gráficos de regressão, ROC e Bland–Altman podem ser vinculados a resultados. Exporte em PNG, SVG, JPEG, BMP ou TIFF. Dados e resultados podem ser exportados em CSV ou TSV, e as tabelas do projeto podem ser exportadas em **Prism XML (`.pzfx`)**.
6. Use **Ctrl+S** para salvar o projeto em `.graphium`.

## Compatibilidade com o Prism

Em **Propriedades do gráfico**, configure o mínimo, o máximo e o espaçamento das marcações de um eixo numérico. Campos vazios usam valores automáticos. Em escala logarítmica, o espaçamento é medido em décadas. Os ajustes são salvos no projeto e aplicados ao gráfico, aos painéis e à exportação. [Intervalos dos eixos no Prism](https://www.graphpad.com/guides/prism/latest/user-guide/format_of_each_axis.htm)

O importador foi verificado com 59 arquivos XML da instalação de referência, incluindo as famílias XY, Colunas, Agrupada, Contingência, Sobrevivência, Partes de um todo, Múltiplas variáveis e Hierárquica. Para sobrevivência, indique o tempo na coluna X e use 1 para evento ou 0 para censura. Em tabelas hierárquicas, cada subcoluna é uma unidade.

O Graphium também lê tabelas binárias de entrada em arquivos `.pzf` e `.pzt` com assinatura `PCFFGRA4`. A importação preserva rótulos, réplicas, células vazias, exclusões e os formatos resumidos verificados. O Prism é usado para conferir os testes de referência e a leitura funciona sem ele. Para projetos com gráficos, análises e painéis, a importação traz as tabelas de entrada.

O Graphium inclui regressão linear múltipla com preditores numéricos, ajustes não lineares, ANOVA de uma a três vias, testes t, testes de postos, correlações, Fisher, Kaplan–Meier e log-rank. A ANOVA de Welch usa variâncias distintas. A correção de Geisser–Greenhouse está disponível quando um fator tem medidas repetidas e os sujeitos são completos.

Para medidas repetidas com dados ausentes, escolha **Modelo misto de uma via · REML** em tabelas de colunas. Em tabelas agrupadas, escolha o modelo de duas vias conforme a posição das medidas do mesmo sujeito, na linha ou na coluna. Deixe as medidas ausentes em branco. O modelo usa as medidas disponíveis, assume simetria composta e apresenta as médias estimadas, seus erros padrão, as variâncias residual e entre sujeitos e um teste de efetividade do pareamento. Os testes F usam graus de liberdade aproximados definidos pelo desenho.

Quando cada sujeito é medido em todas as linhas e grupos, use a mesma posição de subcoluna para identificá-lo em todos os grupos. Escolha **dois fatores repetidos** nas opções de ANOVA ou de modelo misto. A ANOVA usa sujeitos completos. O modelo misto usa as medidas disponíveis e estima as variâncias de sujeito, sujeito × linhas, sujeito × colunas e resíduo. Ambos oferecem Geisser–Greenhouse por efeito. Com dados ausentes, a correção do modelo misto usa os pares observados.

Na ANOVA de três vias, use as linhas para o fator A e nomeie cada grupo como `nível B | nível C`. Na opção de medidas repetidas, use quatro grupos. Também é possível usar nomes simples nos quatro grupos, desde que estejam na ordem B1–C1, B1–C2, B2–C1 e B2–C2. Mantenha cada sujeito na mesma posição de subcoluna nas condições em que foi medido e selecione os fatores correspondentes.

Por padrão, a ANOVA de três vias com medidas repetidas passa a usar o modelo misto REML quando há dados incompletos. Em **Dados incompletos**, escolha **Usar apenas sujeitos completos** para fazer ANOVA descartando os sujeitos com medidas parciais. Selecione **Modelo misto de três vias (REML)** para usar o modelo misto também com dados completos. Ele informa testes F de tipo III, componentes de variância e médias estimadas. Na ANOVA com pareamento apenas nas linhas, a opção Geisser–Greenhouse segue a regra observada no Prism 8.0.2. Nos arranjos multifatoriais, a correção por estratos pode produzir valores de p diferentes dos do Prism. Os modelos mistos estimam variâncias não negativas.

Para a regressão múltipla, selecione primeiro a variável resposta e depois os preditores. Para ROC, selecione a coluna de casos negativos seguida da coluna de casos positivos.

Em tabelas de colunas, agrupadas e de múltiplas variáveis, selecione **Diagrama de caixa** nas propriedades do gráfico. Os bigodes podem representar a amplitude, as cercas de Tukey ou percentis. É possível marcar a média e, na opção de amplitude, mostrar todos os pontos. Em tabelas agrupadas, cada caixa usa as réplicas brutas de uma combinação de linha e grupo.

Selecione **Diagrama de violino** para mostrar a densidade suavizada das observações. O Graphium oferece suavização leve, média e forte, preenchimento opcional, traçados independentes para a mediana e os quartis e sobreposição de pontos individuais. Em tabelas XY, as réplicas com o mesmo X compartilham um violino por série. Em tabelas agrupadas, cada violino usa as réplicas da combinação de linha e grupo.

### Comparações após ANOVA

Ao criar ou editar uma ANOVA independente, escolha **Comparações → Configurar comparações**. Selecione todos os pares, uma posição de controle ou pares de posições, como `1-2, 1-3`. As posições seguem a ordem das médias no conjunto analisado. Na ANOVA de duas vias, é possível comparar médias marginais ou células. Para efeitos simples, escolha uma família por linha ou grupo, ou reúna os pares em uma família. A ANOVA de três vias oferece comparações entre células ou entre médias das linhas.

Os testes incluem Tukey, Dunnett, Bonferroni, Šídák, Holm–Šídák, LSD de Fisher e FDR de Benjamini–Hochberg, Benjamini–Yekutieli e Benjamini–Krieger–Yekutieli. Com variâncias distintas, o Graphium apresenta as ANOVAs de Welch e Brown–Forsythe e oferece Games–Howell e Tamhane T2 para todos os pares. Use **Comparações** na tela de resultados para ver os valores de p, os intervalos quando disponíveis e exportar a tabela.

Kruskal–Wallis e Friedman também oferecem **Configurar comparações**. Escolha Dunn com ou sem ajuste, ou use as probabilidades de Dunn com controle da taxa de falsas descobertas. As opções incluem todos os pares, um grupo de controle ou pares selecionados. Em Friedman, a comparação usa os sujeitos com todas as medidas selecionadas.

### Ajuste de valores de p

Em uma tabela **Colunas**, insira os valores de p calculados em uma única coluna e procure **Ajustar valores de p**. Escolha Bonferroni, Šídák, Holm–Šídák ou um dos três métodos de FDR. O método de Benjamini–Krieger–Yekutieli é a opção inicial. A tabela mantém a ordem de entrada e exibe cada posição ordenada. Use **Descobertas** ou **Significativos** para ver a lista filtrada. Em **Novo gráfico**, selecione **Distribuição de valores de p** e vincule a análise.

### Distribuição de frequências

Em **Nova análise**, procure **Distribuição de frequências** e selecione as colunas de valores. Escolha classes automáticas ou defina a largura e o primeiro e último centros. Um valor que cai na borda comum pertence à classe de valores maiores. A distribuição exata acumula observações em seus valores originais. Em tabelas com réplicas, é possível contar cada medida ou a média das réplicas por linha.

A frequência pode ser expressa como contagem, fração ou percentual. **Observações** mostra quantos valores de cada série ficaram dentro e fora dos limites escolhidos. A opção **Criar gráfico** vincula o histograma ou a curva acumulada aos dados e às configurações da análise.

## Transformações vinculadas

As operações incluem logaritmos, potências, mudanças de escala, normalização de 0 a 100%, escore z e normalização ou subtração com base na média das primeiras ou últimas linhas de cada série. As réplicas de um grupo compartilham a referência. Células excluídas não contribuem para a referência. Valores fora do domínio da transformação deixam a célula do resultado vazia.

Edite os dados na tabela de origem e use **Tabela → Editar transformação** para ajustar o cálculo. Projetos da primeira versão do Graphium continuam abrindo. O formato atual grava a definição da transformação e recalcula a tabela ao reabrir.

Use **Tabela → Duplicar tabela** para copiar apenas os valores e a estrutura da tabela selecionada. **Duplicar tabela e vínculos** copia também as transformações, análises, gráficos e painéis que pertencem à família. Nos painéis que combinam famílias, os gráficos de outras tabelas continuam vinculados às origens.

## Ajuste global

Em tabelas XY, os modelos polinomiais vão da reta ao sexto grau. Escolha **X centrado na média** para expressar os coeficientes em torno da média de X de cada série. Os resultados incluem erros padrão e intervalos de confiança de 95% quando há graus de liberdade residuais. O gráfico vinculado exibe a curva ajustada. [Modelos polinomiais do Prism 8](https://www.graphpad.com/guides/prism/8/pdf/Prism-8-Curve-Fitting.pdf#page=672)

Para visualizar a incerteza da curva, vincule a regressão linear ou polinomial a um gráfico XY. Em **Faixa da regressão**, selecione o intervalo pontual de 95% para a resposta média ou para uma nova observação. A faixa acompanha o gráfico nos painéis e nas exportações. [Faixas de confiança e predição no Prism](https://www.graphpad.com/support/faq/how-does-prism-compute-confidence-and-prediction-bands-for-nonlinear-regression/)

Em uma regressão não linear, escolha **Por série** ou **Compartilhado entre séries** para cada parâmetro. O ajuste global está disponível para decaimento exponencial, Michaelis–Menten, curvas de dose–resposta de quatro parâmetros, modelos de distribuição e equações personalizadas. Os resultados incluem estimativas, intervalos de 95% aproximados e, quando os ajustes individuais podem ser estimados, o teste F de soma de quadrados extra.

Escolha **Fixo** para usar o mesmo valor conhecido em todas as séries e removê-lo da estimação. A ponderação pode usar X, X², o Y previsto pela curva ou o desvio padrão. Os pesos derivados de Y são recalculados durante o ajuste. O teste F fica disponível quando as duas versões do modelo usam os mesmos pesos fixos. [Ponderação no guia do Prism 8](https://www.graphpad.com/guides/prism/8/pdf/Prism-8-Curve-Fitting.pdf#page=332)

Para comparar duas curvas de dose–resposta, use a ordem de colunas **controle, tratamento**, deixe `log₁₀(EC50)` por série e compartilhe os dois platôs e a inclinação de Hill. O Graphium informa a razão tratamento/controle e seu intervalo. A razão também pode ser calculada com outras combinações de parâmetros compartilhados, mas nesses casos as curvas podem diferir na forma. [Fluxo de comparação de EC50 da GraphPad](https://www.graphpad.com/support/faq/fitting-the-ratio-of-two-ec50-values/)

## Ajuste de distribuições

Em **Resultados → Nova análise**, selecione uma tabela XY com os centros de classe em X e as frequências em Y. Escolha **Gaussiana**, **Lognormal** ou **Lorentziana** para ajustar um pico. As opções de soma de duas gaussianas ou lorentzianas estimam a amplitude, o centro e a largura de cada componente. As estimativas iniciais de dois picos são calculadas a partir do perfil observado. [Modelos gaussianos](https://www.graphpad.com/guides/prism/latest/curve-fitting/reg_how_to_gaussian.htm) · [Modelos lorentzianos](https://www.graphpad.com/guides/prism/8/pdf/Prism-8-Curve-Fitting.pdf#page=681)

Para frequências acumuladas, escolha a variante da gaussiana acumulada que corresponde à unidade de Y. Em **Contagens**, você pode fixar **N** no total conhecido de observações ou estimá-lo junto com a média e o desvio padrão. Os ajustes de distribuição mostram erros padrão e intervalos locais de 95% quando a covariância dos parâmetros pode ser estimada. [Gaussiana acumulada](https://www.graphpad.com/guides/prism/latest/curve-fitting/reg_howto_cumulative_gaussian.htm)

## Equações personalizadas

Em uma tabela XY, selecione **Regressão não linear · Equação personalizada** e escolha o tipo de equação. Você pode definir variáveis intermediárias em linhas anteriores à instrução final.

- **Explícita** calcula `Y` diretamente. Exemplo `Y = C + A*EXP(-k*X)`.
- **Implícita** resolve uma expressão com `Y` nos dois lados. Exemplo `Y = B*(X-Y)/(Kd+X-Y)`. Quando há mais de uma raiz, o cálculo usa as observações como ponto de partida e segue a solução ao longo dos valores de X.
- **Diferencial** define a derivada. Exemplo `Y' = -k*Y`. Informe `X0` e configure o parâmetro `Y[0]`, que é o valor da resposta em `X0`. O ajuste integra uma equação escalar para valores de X dos dois lados de `X0`. A integração adaptativa usa o método de Dormand–Prince para problemas não rígidos. [Método numérico](https://doi.org/10.1016/0771-050X(80)90013-3)

O Graphium identifica os parâmetros pela primeira ocorrência. Informe o valor inicial de cada um ou use um multiplicador de uma estatística da série, como o mínimo de Y ou a amplitude de X. Cada parâmetro pode ser ajustado por série, compartilhado ou fixado. Os parâmetros livres admitem limites inferior e superior opcionais.

A linguagem inclui aritmética, potências, comparações, `IF`, `EXP`, `LN`, `LOG` decimal, raízes, trigonometria, `MIN`, `MAX` e `ZDIST` para a normal padrão acumulada. O projeto guarda o tipo, a fórmula, as opções e o vínculo com o gráfico. Os intervalos locais de 95% ficam disponíveis nos ajustes identificáveis no interior dos limites. [Sintaxe de equações do Prism](https://www.graphpad.com/guides/prism/latest/curve-fitting/reg_writinguserdefinedequations.htm)

## Lotes de importação e análise

Use **Arquivo → Executar script de lote** em um projeto que já contém a tabela e a análise do lote. Também é possível executar sem abrir a janela.

```powershell
.\dist\Graphium.exe --script roteiro.pzc modelo.graphium
```

Neste exemplo, a primeira tabela já tem as colunas X e Y, e a primeira análise é uma regressão linear. A terceira coluna dos resultados do Graphium contém o coeficiente, no intercepto da primeira linha e na inclinação da segunda.

```text
SetPath "."
OpenOutput Results.csv, Clear
Table CSV
ForEach dados-*.csv
  GoTo D 1
  ClearTable
  Import
  WTable "Arquivo", %F
  GoTo R 1
  WTable "Intercepto", 1, 3
  WTable "Inclinação", 2, 3
Next
```

Os caminhos relativos partem da pasta do script. Cada entrada contém linhas de dados com a mesma ordem de colunas da tabela de origem. A saída é publicada após todas as entradas serem processadas. Em linha de comando, o projeto de entrada fica como modelo para o próximo lote. Na interface, o último conjunto importado fica no projeto aberto e pode ser desfeito.

Use `Open` para carregar projetos Graphium ou tabelas do Prism, `Save` para gravar um projeto `.graphium` e `Close` para fechar o projeto selecionado no roteiro. Um roteiro que contém seu próprio `Open` pode ser chamado com apenas `Graphium.exe --script roteiro.pzc`. Use `ExportTable` para CSV, TXT ou TSV, `ExportSVG` e `ExportPNG` para figuras, e `ForEachSheet` para percorrer as folhas da seção selecionada. [Comandos documentados pela GraphPad](https://www.graphpad.com/support/faq/list-of-all-script-commands-for-graphpad-prism/)

`ExportJPG`, `ExportBMP` e `ExportTIF` gravam figuras em RGB. A resolução dos formatos raster pode ser 100, 300, 600 ou 1200 dpi, com padrão de 300 dpi. Os modos de cor especiais e as opções de compressão TIFF do Prism seguem pendentes. [Exportação de figuras no Prism](https://www.graphpad.com/guides/prism/latest/user-guide/exporting_a_graph_or_layout.htm)

Depois de `GoTo G`, use `SetGraphTitle` e `SetAxisTitle` para editar títulos. `SetAxisLimits Y Bottom 10`, `SetAxisLimits Y Top 50` e `SetAxisLimits Y Interval 5` definem a escala do eixo Y. Use `Auto` para devolver um campo ao cálculo automático do Graphium. O suporte cobre os eixos X e Y em um único segmento. [Sintaxe dos comandos de gráfico no Prism](https://www.graphpad.com/guides/prism/latest/user-guide/changing_graphs.htm)

`DuplicateDataTable Clear` copia o formato de uma tabela. `DuplicateFamily "Lote B " Clear` copia a família com um prefixo nos nomes e seleciona a nova tabela de origem para receber dados. Omita `Clear` para conservar os valores. [Duplicação de folhas por roteiro no Prism](https://www.graphpad.com/guides/prism/latest/user-guide/creating_new_sheets.htm)

`InsertData` insere os valores de um bloco `<Data>` diretamente na tabela ativa. Coloque cada delimitador do bloco em uma linha própria, com os valores separados por vírgula, ponto e vírgula ou tabulação. Use linha 0 para os títulos, coluna 0 para X, coluna −1 para rótulos e coluna 1 para a primeira série Y. [Dados embutidos em roteiros do Prism](https://graphpad.com/guides/prism/latest/user-guide/including_data_and_info_constants_in_the_script_file.htm)

```text
GoTo D 1
InsertData 1,0
<Data>
0,2.1
5,3.8
</Data>
```

### Monte Carlo

Crie uma tabela **Colunas** vazia para receber os resultados. Em uma segunda tabela, informe a curva esperada que servirá de origem. Use **Tabela → Simular valores de Y** para criar uma amostra com ruído gaussiano, desvio padrão e semente definidos. Ajuste a curva usando a tabela simulada. Para este roteiro, a simulação precisa ser o primeiro resultado do projeto e o ajuste de log-dose–resposta, o segundo.

```text
Table Prism 1 Clear
ForEach 500
  GoTo R 1
  Regenerate
  GoTo R 2
  WTable "logEC50", 3, 3
  WTable "Hill", 4, 3
Next
```

Cada repetição altera a semente, recalcula a amostra e registra os coeficientes do novo ajuste. Na interface, use **Arquivo → Executar script de lote** e depois salve o projeto. Em linha de comando, indique também o caminho de saída.

```powershell
.\dist\Graphium.exe --script monte-carlo.pzc modelo.graphium simulacoes.graphium
```

## Referência técnica e verificação

Os testes nativos em `tests/core.cpp` validam métodos numéricos, estatísticas descritivas e inferenciais, ANOVAs/modelos mistos REML, comparações múltiplas (Tukey, Dunnett, Dunnett T3, Games–Howell, Tamhane T2, Holm–Šídák, Dunn e FDR), ajustes lineares/polinomiais/não lineares com interpolação de desconhecidos, gráficos/exportações e os 59 arquivos XML + 33 modelos binários de referência do Prism 8.0.2. Os detalhes da inspeção estática e da paridade verificada estão em [docs/inspecao-prism.md](docs/inspecao-prism.md).
