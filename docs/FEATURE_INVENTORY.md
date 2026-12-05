# Graphium Feature Inventory & Clean-Room Implementation Map

## 1. Clean-Room Integrity Statement

All statistical routines, multiple-comparison procedures, nonlinear regression solvers and built-in equations, chart layouts, GDI+ rendering, linked data transformations, table manipulation utilities, contextual interactive tutorials, Swiss visual presets, and bounded non-blocking animations in **Graphium** are implemented **natively and independently in C++20** from standard mathematical and statistical definitions.

- **Zero third-party source code** was copied into the codebase.
- **Zero binary code** was extracted or copied from external executables or libraries.
- Functional discovery via **Reverse Engineer Anything (REA)** against `C:\Program Files\GraphPad\Prism 8` (version `8.0.2`, `prism.exe` PE32+ x64 SHA-256 `dc5343ed2337c99bb6a8c9f443df076863cb167832aaf6f75689f0d65f0144ea`) cataloged only functional feature names, parameter labels, UI workflows, and sample dataset schemas:
  - Installation inventory (`ev_d8de6b162cf78e563d6a8a18471d11575805f92c2774009c411737bcb63b2857` / `ev_b172acc0c87a59428f0c76c08e3a1c89b866f7b7a4c7d1d11dde0a0aff336b36`): 244 files across 15 directories.
  - PE resources & imports (`ev_39e15c5bc97df26c11b1b13b96136907257f11f895bd04e6477d39624c13b629`): 1,872 resources (`RT_MENU`, `RT_DIALOG`, `RT_STRING`, `AFX_DIALOG_LAYOUT`, `PNG`, `TEXT`, `COLORS`) and standard Win32/GDI+ imports.
  - Functional catalog of `Equations\*.pzt` (17 binary equation templates), `SampleData\*\order.xml` (59 XML datasets across 8 table families), `Portfolio\` (48 templates), and `SampleScripts\` (`Monte Carlo simulations.pzc`, `Repeatedly Import Data.pzc`).

---

## 2. Core Architecture & Module Locations

| Component | Purpose | Source Files |
| --- | --- | --- |
| Project Model & Persistence | `Project`, `Table` (8 `TableKind`s), `Analysis`, `Graph`, `Layout`, `GRAPHM01`–`GRAPHM17` binary serialization, validation, delimited I/O | `src/project.hpp`, `src/project.cpp` |
| Statistical & Curve-Fitting Engine | Core parametric/nonparametric tests, ANOVA/RM/REML mixed models, Levenberg–Marquardt nonlinear solver, global sharing, weighting, interpolation | `src/analysis.hpp`, `src/analysis.cpp` |
| Extended R2 Statistical Engine | 20 clean-room statistical/regression/smoothing analyses + outlier-cleaned table generator | `src/analysis_extra.hpp`, `src/analysis_extra.cpp` |
| Custom Equation Parser & Solvers | Recursive-descent evaluator for explicit, implicit (Newton + bisection), and ODE (`Dormand–Prince RK45`) custom equations | `src/equation.hpp`, `src/equation.cpp` |
| Frequency & ECDF | Automatic/fixed/exact histogram binning and cumulative empirical distributions | `src/frequency.hpp`, `src/frequency.cpp` |
| Transforms & Table Utilities | 25 linked `TransformOperation`s, Gaussian noise simulation, and 6 table manipulation utilities | `src/project.hpp`, `src/transform.cpp` |
| Plotting & Export | Scene-graph `Figure` (`Shape`s), 24 `PlotKind`s, double-buffered GDI+ renderer, SVG & raster (`PNG`/`JPEG`/`BMP`/`TIFF`) export, `animate_figure` | `src/plot.hpp`, `src/plot.cpp` |
| External File Interoperability | `.xml`/`.pzfx` importer/exporter and `PCFFGRA4` `.pzf`/`.pzt` binary template importer | `src/prism_xml.cpp`, `src/prism_binary.cpp` |
| Batch Automation | `.pzc` batch script interpreter and `--script` CLI execution | `src/script.hpp`, `src/script.cpp` |
| Contextual Interactive Tutorials | Complete tutorial registry (`all_tutorials()`, `find_tutorial()`) with self-contained `load_sample(Project&)` builders | `src/tutorial.hpp`, `src/tutorial.cpp` |
| Swiss Presets | UI, Graph, and Table presets preserving `#FFFFFF` / `#F7F7F8` / `#002FA7` / `Segoe UI` / `[4, 8]` px corners + atomic `%LOCALAPPDATA%` persistence | `src/presets.hpp`, `src/presets.cpp` |
| Fast Bounded Animations | `Tween`, `AnimationManager`, cubic ease-out (`<= 250 ms`), `SPI_GETCLIENTAREAANIMATION` reduced-motion support | `src/animation.hpp`, `src/animation.cpp` |
| Win32 Desktop GUI | Main window, virtual `LVS_OWNERDATA` grid, double-buffered canvas/navigation, tutorial browser (`F1`), contextual `? Guia`, preset picker, `WM_TIMER` transitions (`PE Subsystem = 2`) | `src/app.cpp` |

---

## 3. Statistical Analyses Inventory (Prism 8 REA vs. Graphium)

### 3.1 Existing Core Analyses (Maintained & Hardened)

| Category | Prism 8 Feature (REA) | Graphium `Method` / Symbol | Module | Verification |
| --- | --- | --- | --- | --- |
| Column / Descriptive | Descriptive statistics (`n`, mean, median, SD, SEM, min, max, 95% CI) + **enriched Q1, Q3, IQR, CV (%), Geometric Mean** | `Method::describe` | `src/analysis.cpp` | `tests/core.cpp` + `test_installation` + `tutorial.cpp` |
| Column / 1-Sample | One-sample *t* test; Wilcoxon signed-rank test | `Method::one_sample`, `Method::wilcoxon_one_sample` | `src/analysis.cpp` | `tests/core.cpp` (`test_numerics`, `test_rank_tests_and_roc`) |
| Column / 2-Sample | Unpaired Student/Welch *t* test, Paired *t* test, Mann–Whitney, Wilcoxon matched-pairs | `Method::student`, `Method::welch`, `Method::paired`, `Method::mann_whitney`, `Method::wilcoxon_paired` | `src/analysis.cpp` | `tests/core.cpp` + `SampleData` |
| Column / One-Way | Ordinary 1-way ANOVA, Welch ANOVA, RM 1-way ANOVA (sphericity / GG), Mixed REML, Kruskal–Wallis, Friedman | `Method::anova`, `Method::welch_anova`, `Method::repeated_anova`, `Method::repeated_gg`, `Method::mixed_one_way`, `Method::kruskal_wallis`, `Method::friedman` | `src/analysis.cpp` | `tests/core.cpp` (`test_mixed_models`, `test_multiple_comparisons`, `test_rank_tests_and_roc`) |
| Column / Special | Stack of *P* values (BKY, BH, BY, Holm–Šídák, Bonferroni, Šídák) | `Method::p_values` | `src/analysis.cpp` | `tests/core.cpp` (`test_adjusted_p_values`) |
| Column / Special | Frequency distribution & Histogram (automatic, fixed, exact) | `Method::frequency_distribution` | `src/analysis.cpp`, `src/frequency.cpp` | `tests/core.cpp` (`test_frequency_distribution`) |
| Column / Special | ROC curve; Bland–Altman method comparison | `Method::roc`, `Method::bland_altman` | `src/analysis.cpp` | `tests/core.cpp` (`test_rank_tests_and_roc`) |
| Grouped | 2-way & 3-way ANOVA (Ordinary, RM, GG, Mixed REML), Multiple *t* tests per row | `Method::two_way`, `Method::three_way`, `Method::repeated_*`, `Method::mixed_*`, `Method::rowwise_welch`, `Method::holm_welch` | `src/analysis.cpp` | `tests/core.cpp` (`test_linear_models`, `test_crossed_repeated_measures`, `test_repeated_factorial`) |
| Contingency | Chi-square, Fisher's exact, Odds/Relative risk | `Method::contingency`, `Method::fisher`, `Method::odds` | `src/analysis.cpp` | `tests/core.cpp` + `SampleData` |
| Parts of Whole | Fractions of total | `Method::parts` | `src/analysis.cpp` | `tests/core.cpp` + `SampleData` |
| Survival | Kaplan–Meier survival curves, Log-rank (Mantel–Cox) | `Method::kaplan_meier`, `Method::log_rank` | `src/analysis.cpp` | `tests/core.cpp` + `SampleData` |
| Nested | Nested *t* test (2 groups) | `Method::nested_welch` | `src/analysis.cpp` | `tests/core.cpp` + `SampleData` |
| Multiple Variables | Multiple linear regression | `Method::multiple_linear` | `src/analysis.cpp` | `tests/core.cpp` + `SampleData` |
| XY / Basic Regression | Pearson/Spearman correlation, Linear, Polynomial (degrees 2–6), Area under curve | `Method::pearson`, `Method::spearman`, `Method::linear`, `Method::quadratic`..`Method::sextic`, `Method::area` | `src/analysis.cpp` | `tests/core.cpp` (`test_polynomial_fits`, `SampleData`) |
| Multiple Comparisons | Tukey, Dunnett, Bonferroni, Šídák, Holm–Šídák, Fisher LSD, BH, BY, BKY, Games–Howell, Tamhane T2, Dunnett T3, Dunn | `ComparisonTest::tukey` .. `ComparisonTest::dunnett_t3` | `src/project.hpp`, `src/analysis.cpp` | `tests/core.cpp` (`test_multiple_comparisons`) |

### 3.2 New Clean-Room Statistical & Smoothing Analyses (`Method` 72..91 & `ComparisonTest::newman_keuls`)

| # | Prism 8 Feature (REA) | Graphium Symbol | Module | Key Capabilities & Edge-Case Guards |
| --- | --- | --- | --- | --- |
| 1 | Normality & Lognormality Tests | `Method::normality_tests` | `src/analysis_extra.cpp` | Shapiro–Wilk ($3 \le n \le 5000$), D'Agostino–Pearson $K^2$ ($n \ge 8$), Anderson–Darling $A^{2*}$ ($n \ge 5$), Lilliefors K-S ($n \ge 5$); original or $\ln Y$ mode (`parameter == 1.0`); outputs Q-Q curves; guards $n < 3$, constant variance, and $y \le 0$ in lognormality |
| 2 | Identify Outliers (ROUT / Grubbs / Iterative Grubbs) | `Method::identify_outliers` + `create_cleaned_table_without_outliers()` | `src/analysis_extra.cpp`, `src/app.cpp` | ROUT with robust MAD scale & Benjamini–Hochberg FDR ($Q \in \{0.1\%, 1\%, 5\%\}$), single Grubbs ($\alpha = 0.05$), Iterative Grubbs; UI action generates cleaned table with detected outliers marked `excluded = true` |
| 3 | Two-sample Kolmogorov–Smirnov test | `Method::kolmogorov_smirnov_2sample` | `src/analysis_extra.cpp` | Computes $D = \sup_x |F_1(x) - F_2(x)|$ and asymptotic Smirnov $p$-value; enforces $n_1 \ge 2, n_2 \ge 2$ |
| 4 | Ratio paired *t* test | `Method::ratio_paired_t` | `src/analysis_extra.cpp` | Paired *t* on $\ln(B_i / A_i)$; reports geometric mean of ratios, 95% CI, $t$, $df$, $p$, pairing $r$; rejects $\le 0$ pairs cleanly |
| 5 | Brown–Forsythe ANOVA | `Method::brown_forsythe_anova` | `src/analysis_extra.cpp`, `src/analysis.cpp` | Computes $F^*$ with Satterthwaite $df_2$ and median-deviation Levene/Brown–Forsythe $F$; supports `games_howell`, `tamhane_t2`, `dunnett_t3`, `bonferroni`, `sidak`, `holm_sidak`, `fisher_lsd`, and FDR comparisons |
| 6 | Nested one-way ANOVA ($\ge 2$ groups) | `Method::nested_one_way_anova` | `src/analysis_extra.cpp`, `src/analysis.cpp` | Hierarchical mixed-effects/GLM variance components (Among Groups, Among Subcolumns within Groups, Residual), $F$, $p$, ICC, plus post-hoc group comparisons via `nested_comparison_input()` |
| 7 | Chi-square test for trend | `Method::chi_square_trend` | `src/analysis_extra.cpp` | Cochran–Armitage trend test on $R \times 2$ or $2 \times C$ contingency tables with $\chi^2_{\text{trend}}$, $df = 1$, $p_{\text{trend}}$, and departure from linearity $\chi^2_{\text{dep}}$ |
| 8 | Diagnostic test accuracy ($2 \times 2$) | `Method::diagnostic_test` | `src/analysis_extra.cpp` | Sensitivity, Specificity, PPV, NPV, LR+, LR−, Accuracy, Prevalence, with Wilson 95% confidence intervals |
| 9 | Goodness-of-fit (Parts of whole) | `Method::parts_goodness_of_fit` | `src/analysis_extra.cpp` | Chi-square GOF comparing observed counts against equal proportions or optional expected-proportion column |
| 10 | Binomial test | `Method::binomial_test` | `src/analysis_extra.cpp` | Exact two-tailed binomial test against expected proportion $p_0 \in (0, 1)$ (default `0.5`) |
| 11 | Gehan–Breslow–Wilcoxon survival test | `Method::gehan_breslow_wilcoxon` | `src/analysis_extra.cpp` | Survival comparison weighting early time points by number at risk $n_j$ with hypergeometric variance |
| 12 | Log-rank test for trend | `Method::log_rank_trend` | `src/analysis_extra.cpp` | Trend test across $\ge 3$ ordered survival groups ($\chi^2_{\text{trend}}, df = 1$) |
| 13 | Correlation matrix | `Method::correlation_matrix` | `src/analysis_extra.cpp` | All-pairs Pearson $r$ or Spearman $\rho$ (`parameter == 1.0`) with $R^2$, 95% CI, two-tailed $p$, and $n$ |
| 14 | Compare linear slopes & intercepts (ANCOVA) | `Method::compare_linear_slopes` | `src/analysis_extra.cpp` | Tests $H_0: \beta_1 = \dots = \beta_k$ ($F_{\text{slopes}}$) and common-slope elevation difference ($F_{\text{intercepts}}$) across $\ge 2$ XY series |
| 15 | Deming (Model II) regression | `Method::deming_regression` | `src/analysis_extra.cpp` | Errors-in-both-$X$-and-$Y$ regression for $\lambda = \sigma_x^2 / \sigma_y^2 > 0$, Jackknife SE, 95% CI, and fitted curve |
| 16 | Simple logistic regression | `Method::logistic_regression` | `src/analysis_extra.cpp` | Binary $Y \in \{0, 1\}$ damped IRLS MLE; reports $\beta_0$, $\beta_1$, SE, Wald $z$, $p$, Odds Ratio + 95% CI, Deviance, McFadden/Tjur $R^2$, AIC, AUC, and probability curve |
| 17 | Simple Poisson regression | `Method::poisson_regression` | `src/analysis_extra.cpp` | Count $Y \in \mathbb{Z}_{\ge 0}$ log-linear IRLS MLE; reports $\beta_0$, $\beta_1$, SE, Wald $z$, $p$, Rate Ratio + 95% CI, Deviance, Pearson $\chi^2$, AIC, and rate curve |
| 18 | Splines & LOWESS | `Method::fit_spline_lowess` | `src/analysis_extra.cpp` | Natural Cubic Spline (`0`), Akima Spline (`1`), and tricube-weighted LOWESS (`2`) producing smooth interpolated curves |
| 19 | Smooth, Differentiate, & Integrate | `Method::smooth_differentiate_integrate` | `src/analysis_extra.cpp` | 5-point Savitzky–Golay smoothing (`0`), $dY/dX$ (`1`), $d^2Y/dX^2$ (`2`), and cumulative trapezoidal $\int Y\,dX$ (`3`) |
| 20 | Row statistics | `Method::row_statistics` | `src/analysis_extra.cpp` | Per-row Mean, SD, SEM, 95% CI, %CV, and $n$ across replicate subcolumns of `grouped` or `xy` tables |
| + | Student–Newman–Keuls post-hoc test | `ComparisonTest::newman_keuls` | `src/project.hpp`, `src/analysis.cpp` | Step-down studentized range multiple comparison procedure in 1-way/2-way/3-way ANOVA |

---

## 4. Nonlinear Regression & Curve-Fitting Models Inventory (`Equations\*.pzt`)

### 4.1 Existing Built-In Models & Custom Equations
- **Built-in (`Method`)**: `exponential_decay`, `exponential_association`, `exponential_growth`, `logistic_growth`, `gompertz_growth`, `michaelis_menten`, `one_site_binding`, `dose_response` (4PL), `log_dose_response` (4PL), `sine_wave`, `gaussian`, `two_gaussians`, `lognormal`, `lorentzian`, `two_lorentzians`, `cumulative_gaussian_fraction`, `cumulative_gaussian_percent`, `cumulative_gaussian_count`.
- **Custom Equations (`src/equation.hpp/.cpp`)**: Explicit (`Y = f(X)`), Implicit (`Y = f(X, Y)` via Newton + bracketing bisection), and Differential (`Y' = f(X, Y)` via Dormand–Prince RK45), with global sharing, fixed parameters, bounds, weighting (`FitWeighting`), and unknown interpolation.

### 4.2 22 New Clean-Room Nonlinear Curve Models (`src/analysis.hpp`, `src/analysis.cpp`)

All 22 models integrate with `is_fit()`, `nonlinear_parameter_labels()`, `compatible_methods(TableKind::xy)`, `weighted_step()`, `curve_problem()`, global parameter sharing, fixed parameters, weighting, unknown interpolation, and `ec50_parameter_indices()` reporting:

| # | Model (`Method`) | Parameters (`nonlinear_parameter_labels`) | Mathematical Definition | Domain & Scale Notes |
| --- | --- | --- | --- | --- |
| 1 | `two_phase_decay` | `Plateau`, `SpanFast`, `KFast`, `SpanSlow`, `KSlow` | $Y = \text{Plateau} + \text{Span}_1 e^{-k_1 X} + \text{Span}_2 e^{-k_2 X}$ | Positive rate scales; allows negative $X$ |
| 2 | `two_phase_association` | `Y0`, `SpanFast`, `KFast`, `SpanSlow`, `KSlow` | $Y = Y_0 + \text{Span}_1(1 - e^{-k_1 X}) + \text{Span}_2(1 - e^{-k_2 X})$ | Positive rate scales; allows negative $X$ |
| 3 | `plateau_then_decay` | `Y0`, `Plateau`, `K`, `X0` | $Y = Y_0$ for $X < X_0$, else $\text{Plateau} + (Y_0 - \text{Plateau})e^{-k(X - X_0)}$ | Positive $K$; allows negative $X$ |
| 4 | `log_dose_response_3p` | `Bottom`, `Top`, `LogEC50` | $Y = \text{Bottom} + \frac{\text{Top} - \text{Bottom}}{1 + 10^{\log\text{EC}_{50} - X}}$ | Fixed Hill $= 1$; reports $\text{EC}_{50} = 10^{\log\text{EC}_{50}}$ |
| 5 | `dose_response_5p` | `Bottom`, `Top`, `LogEC50`, `Hill`, `S` | Asymmetric Richards 5PL with asymmetry $S > 0$ | Positive $S$; reports $\text{EC}_{50}$ |
| 6 | `bell_shaped_dose_response` | `Plateau1`, `Dip`, `Plateau2`, `LogEC50_1`, `LogEC50_2`, `nH` | Biphasic agonist/inhibitor bell-shaped response | Reports $\text{EC}_{50,1}$ and $\text{EC}_{50,2}$ |
| 7 | `biphasic_dose_response` | `Bottom`, `Top`, `Frac`, `LogEC50_1`, `LogEC50_2`, `nH` | Two-phase sigmoidal dose-response (`Frac` $\in (0, 1)$) | Reports $\text{EC}_{50,1}$ and $\text{EC}_{50,2}$ |
| 8 | `one_site_total_ns` | `Bmax`, `Kd`, `NS`, `Background` | $Y = \frac{B_{\max} X}{K_d + X} + NS \cdot X + \text{Background}$ | Requires $X \ge 0$; positive $K_d$ |
| 9 | `two_site_specific` | `BmaxHi`, `KdHi`, `BmaxLo`, `KdLo` | $Y = \frac{B_{\max,\text{Hi}} X}{K_{d,\text{Hi}} + X} + \frac{B_{\max,\text{Lo}} X}{K_{d,\text{Lo}} + X}$ | Requires $X \ge 0$; positive $K_d$ |
| 10 | `one_site_hill` | `Bmax`, `Kd`, `h` | $Y = \frac{B_{\max} X^h}{K_d^h + X^h}$ | Guards $X \ge 0$; positive $K_d, h$ |
| 11 | `one_site_competition` | `Bottom`, `Top`, `LogIC50` | $Y = \text{Bottom} + \frac{\text{Top} - \text{Bottom}}{1 + 10^{X - \log\text{IC}_{50}}}$ | Reports $\text{IC}_{50} = 10^{\log\text{IC}_{50}}$ |
| 12 | `two_site_competition` | `Bottom`, `Top`, `FracHi`, `LogIC50Hi`, `LogIC50Lo` | Two-site competitive binding (`FracHi` $\in (0, 1)$) | Reports $\text{IC}_{50,\text{Hi}}$ and $\text{IC}_{50,\text{Lo}}$ |
| 13 | `allosteric_sigmoidal` | `Vmax`, `Khalf`, `h` | $Y = \frac{V_{\max} X^h}{K_{\text{half}}^h + X^h}$ | Guards $X \ge 0$; positive $V_{\max}, K_{\text{half}}, h$ |
| 14 | `substrate_inhibition` | `Vmax`, `Km`, `Ki` | $Y = \frac{V_{\max} X}{K_m + X(1 + X/K_i)}$ | Requires $X \ge 0$; positive $V_{\max}, K_m, K_i$ |
| 15 | `competitive_inhibition` | `Vmax`, `Km`, `Ki`, `[I]` | $Y = \frac{V_{\max} X}{K_m(1 + [I]/K_i) + X}$ | Requires $X \ge 0$; `[I]` enforced fixed positive constant (default `1.0`) |
| 16 | `line_through_origin` | `Slope` | $Y = \text{Slope} \cdot X$ | Allows negative $X$ |
| 17 | `segmental_linear` | `Intercept1`, `Slope1`, `X0`, `Slope2` | Continuous two-segment piecewise linear regression at $X_0$ | Allows negative $X$ |
| 18 | `semilog_line` | `Intercept`, `Slope` | $Y = \text{Intercept} + \text{Slope} \cdot \log_{10}(X)$ | Enforces $X > 0$ |
| 19 | `beta_growth` | `Ym`, `Te`, `Tm` | $Y = Y_m \left(1 + \frac{T_e - X}{T_e - T_m}\right)\left(\frac{X}{T_e}\right)^{T_e/(T_e - T_m)}$ | Domain guard $0 \le X \le T_e$ and $T_e > T_m > 0$ |
| 20 | `damped_sine_wave` | `Amplitude`, `K`, `Wavelength`, `Phase` | $Y = A e^{-k X} \sin\left(\frac{2\pi X}{\lambda} + \phi\right)$ | Positive $A, K, \lambda$; allows negative $X$ |
| 21 | `exponential_plateau` | `YM`, `Y0`, `K` | $Y = Y_M - (Y_M - Y_0)e^{-k X}$ | Positive $K$; allows negative $X$ |
| 22 | `linear_quadratic_survival` | `Y0`, `A`, `B` | $Y = Y_0 \exp(-(A X + B X^2))$ | Radiobiological LQ model; positive $Y_0$ |

---

## 5. Plot Types Inventory (`PlotKind` 0..23 in `src/plot.hpp` & `src/plot.cpp`)

### 5.1 Existing Plot Types (0..14)
`scatter`, `line`, `dots`, `bars`, `grouped`, `stacked`, `heatmap`, `histogram`, `survival`, `pie`, `roc`, `bland_altman`, `boxplot`, `p_distribution`, `violin`.

### 5.2 New Clean-Room Plot Types (15..23)

| # | Prism 8 Graph Type (REA) | Graphium `PlotKind` | Compatible `TableKind`s | Implementation Details (`src/plot.cpp`) |
| --- | --- | --- | --- | --- |
| 1 | Before–after | `PlotKind::before_after` | `column`, `variables`, `grouped` | Paired points per row connected by segments across columns with optional mean trend |
| 2 | Column bar + individual points | `PlotKind::bars_dots` | `column`, `variables` | Mean vertical bars + SD/SEM error bars + jittered raw individual data points |
| 3 | Area fill XY | `PlotKind::area_plot` | `xy` | Line plot with translucent polygon fill (`alpha = 64`) down to baseline, honored in GDI+ and SVG `fill-opacity` |
| 4 | Donut / Ring chart | `PlotKind::donut` | `parts` | Ring sectors with centered white cutout and total/summary label |
| 5 | Forest plot | `PlotKind::forest` | `column`, `variables`, `grouped` | Horizontal effect-size markers + 95% CI whiskers + dashed vertical null reference line (`0`); supports `(Estimate, Lower, Upper)` columns or auto-computed column Mean $\pm 95\%$ CI |
| 6 | Volcano plot | `PlotKind::volcano` | `xy`, `column`, `variables` | $\log_2\text{FC}$ vs $-\log_{10}(p)$ scatter with $p = 0.05$ and $|\log_2\text{FC}| = 1$ threshold lines and cobalt/coral significance coloring |
| 7 | Normal Q-Q plot | `PlotKind::qq_plot` | `column`, `variables` | Theoretical normal quantiles vs ordered sample values with $y = \mu + \sigma z$ reference line; links to `Method::normality_tests` via `linked_plot_method()` or computes standalone |
| 8 | Grouped scatter / replicate dots | `PlotKind::grouped_dots` | `grouped` | Raw replicate points per group & row overlaid with group mean/error bars |
| 9 | Horizontal bars | `PlotKind::horizontal_bars` | `column`, `variables`, `parts` | Horizontal bars with horizontal error bars extending from zero |

All data marks set `Shape::data_mark = true` while axes, ticks, gridlines, titles, and legends keep `data_mark = false` so `animate_figure()` animates plotted data without distorting frames or typography. `paint_figure()` renders via an offscreen compatible memory DC (`BitBlt`) for zero-flicker GDI+ drawing.

---

## 6. Linked Transformations & Data Utilities (`src/project.hpp`, `src/transform.cpp`)

### 6.1 `TransformOperation` (0..24)
- **Existing (`0..16`)**: `offset`, `scale`, `divide`, `power`, `log10`, `natural_log`, `exp10`, `square_root`, `reciprocal`, `normalize_range`, `percent_constant`, `percent_first`, `percent_last`, `subtract_first`, `subtract_last`, `z_score`, `gaussian_noise`.
- **New (`17..24`)**:
  1. `logit`: $\ln(v / (1 - v))$ for $0 < v < 1$
  2. `rank_values`: Average ranks $1..n$ per series (handling ties)
  3. `absolute_value`: $|v|$
  4. `arcsine_sqrt`: $\arcsin(\sqrt{v})$ for $0 \le v \le 1$
  5. `divide_first_mean`: $v / \bar{v}_{\text{first } k}$ (baseline $k$)
  6. `divide_last_mean`: $v / \bar{v}_{\text{last } k}$ (baseline $k$)
  7. `percent_diff_baseline`: $100 \cdot (v - \bar{v}_{\text{first } k}) / \bar{v}_{\text{first } k}$ (baseline $k$)
  8. `cumulative_sum`: Running cumulative sum down rows

### 6.2 Table Manipulation Utilities

| Utility | Graphium Function / Symbol | Module | Behavior |
| --- | --- | --- | --- |
| Transpose table | `transpose_table(source, name)` | `src/project.hpp`, `src/transform.cpp` | Swaps rows and columns, mapping headers to row labels and row labels to column names |
| Sort rows | `sort_table_rows(table, col_index, ascending)` | `src/project.hpp`, `src/transform.cpp` | Enforces editable (non-transformed) table; sorts numerically with lexical fallback and keeps empty/excluded rows at bottom |
| Reverse row order | `reverse_table_rows(table)` | `src/project.hpp`, `src/transform.cpp` | Enforces editable table; reverses row sequence cleanly |
| Prune / downsample rows | `prune_table_rows(source, step, average_blocks, name)` | `src/project.hpp`, `src/transform.cpp` | Keeps every `step`-th row or averages consecutive blocks of `step` rows (`step >= 2`) |
| Remove baseline | `remove_baseline_table(source, baseline_col, mode, name)` | `src/project.hpp`, `src/transform.cpp` | Creates table subtracting (`0`), dividing (`1`), or computing % difference (`2`) against `baseline_col` |
| Create X series | `create_series_table(name, start, end, count, logarithmic)` | `src/project.hpp`, `src/transform.cpp` | Generates `count` linearly or logarithmically spaced X values in a new `TableKind::xy` table |
| Cleaned outlier table | `create_cleaned_table_without_outliers(source, analysis)` | `src/analysis_extra.hpp/.cpp` | Duplicates source table with ROUT/Grubbs-detected outliers marked `excluded = true` |

---

## 7. Contextual Interactive Tutorials, Swiss Presets, & Bounded Animations

### 7.1 Contextual Interactive Tutorials (`src/tutorial.hpp`, `src/tutorial.cpp`, `src/app.cpp`)
- **Coverage (`all_tutorials()`, `find_tutorial()`)**: Includes entries across `TutorialCategory::{analysis, curve_fit, plot, transform, utility, table_kind, layout}` covering:
  - Every `Method` returned by `compatible_methods()` across all 8 `TableKind`s + `Method::simulation`.
  - Every `PlotKind` returned by `compatible_plots()` (`0..23`).
  - Every `TransformOperation` (`0..24`).
  - Every `UtilityId` (`transpose`, `sort_rows`, `reverse_rows`, `prune_rows`, `remove_baseline`, `create_series`, `paste_transpose`, `layout_panel`) and `Layout`.
  - Every `TableKind` (`0..7`).
- **UI Workflows**:
  - `Ajuda` → `Guias interativos…` (`F1`): Searchable, category-filtered tutorial browser showing summary, key formula/rule, step-by-step workflow, **"Carregar dados de exemplo"**, and **"Testar agora"**.
  - Contextual `? Guia` button inside `form_proc`, `choose_method()`, and `table_picker_proc()` resolving the live selected item and supporting immediate sample loading via `load_sample(Project&)`.

### 7.2 Swiss Visual Presets (`src/presets.hpp`, `src/presets.cpp`, `src/app.cpp`)
All presets enforce the Swiss palette and typography guardrails (`#FFFFFF` paper, `#F7F7F8` surface/rail, `#002FA7` cobalt blue accent, `#EAEFFC` active tint, `#D9DBE1` rule, `#191A1E` ink, `Segoe UI`, corner radius `[4, 8]` px) and persist atomically to `%LOCALAPPDATA%\Graphium\presets.cfg`:
- **UI Presets (`UiPresetKind`)**: `swiss_standard` (224 px rail, 15 px font, 34 px sidebar row, 6 px radius), `swiss_compact` (196 / 14 / 28 / 4), `swiss_comfort` (248 / 16 / 40 / 8).
- **Graph Presets (`GraphPresetKind`, persisted in `GRAPHM17` on `Graph::preset`)**: `swiss_scientific`, `publication_minimal`, `accessible_okabe`, `presentation_contrast`.
- **Table Presets (`TablePresetKind`)**: `swiss_grid` (28 px grid row height, zebra ON), `compact_analytical` (23 px, zebra ON), `clean_paper` (32 px, zebra OFF, horizontal dividers only).

### 7.3 Fast Bounded Animations & Fluidity (`src/animation.hpp`, `src/animation.cpp`, `src/plot.cpp`, `src/app.cpp`)
- **Timing & Easing**: Hard upper bound `max_transition_ms = 250` ms with cubic ease-out (`ease_out_cubic`), non-blocking `WM_TIMER` (~16 ms) auto-cancellation on completion, and automatic zero-duration fallback when `!presets.animations_enabled` or OS `SPI_GETCLIENTAREAANIMATION` is disabled.
- **Animated Targets**:
  - Navigation active bar slide (`160 ms`) and control/sidebar hover tint (`120 ms`).
  - Chart data reveal via `animate_figure()` (`220 ms`, double-buffered offscreen GDI+ `paint_figure`).
  - Table edit/load/outlier highlight fade (`180 ms`) using `ListView_RedrawItems` on a virtual `LVS_OWNERDATA` ListView.

---

## 8. Persistence, Packaging & Verification

- **Project Format**: `GRAPHM17` (`src/project.cpp`) persists `Graph::preset`, `stroke_width`, `marker_radius`, `title_size`, and all expanded enum ranges while maintaining backward-compatible loading of `GRAPHM01`–`GRAPHM16`.
- **MSI Packaging (`scripts/build_msi.py`)**: Builds `dist/Graphium-1.2.1-x64.msi` (`VERSION = "1.2.1"`, preserved `UPGRADE_CODE = "{B7A6F4C0-8E2B-4E91-9A2D-7F3E912C4B10}"`, Start Menu & Desktop shortcuts, `.graphium` file association, and `GraphiumDocsComp` bundling `README.md` and `LICENSE`).
- **Verification**: Validated via `tests/core.cpp` (unit, edge-case, Gate 2 adversarial hardening via `test_gate2_adversarial()`, `GRAPHM16`/`GRAPHM17` roundtrip, and 59-file `SampleData` installation checks), `build.ps1 -Test -Msi -PrismSamples`, and `PE Subsystem == 2` verification on `dist/Graphium.exe`.
