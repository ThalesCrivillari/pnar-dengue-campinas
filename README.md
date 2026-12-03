# pnar-dengue-campinas

Poisson network autoregression for dengue in the Campinas Metropolitan Region.

## About

This code produces every table and figure in my ME731 (Multivariate Analysis, UNICAMP) project report.
I fit the PNAR model (Poisson network autoregression, by Armillotta and Fokianos) to weekly dengue
cases in the 20 municipalities of the Campinas Metropolitan Region (RMC), Brazil, from 2015 to 2024,
using data from InfoDengue. The model is estimated on 2015 to 2023, and 2024 is held out to test the
forecasts.

The whole analysis is in one script, `analise.R`. The report (`ME731_P1_236312.pdf`) is in
Portuguese, as the course requires, and so are the variable names and labels in the code.

## Files

```
ME731_P1/
  analise.R           analysis script (writes all tables and figures)
  ME731_P1_236312.pdf final report (Portuguese)
  dados/
    infodengue/       one CSV per municipality (weekly cases, 2015-2024)
    SP_Municipios_2025.*  municipal boundaries of Sao Paulo state (IBGE)
    sedes_sp.csv      coordinates of the municipal seats
  tabelas/            .tex/.csv outputs read by the report
  figuras/            .pdf outputs read by the report
  relatorio/relatorio.tex
```

## How to run

You need R 4.5 or later. Install the packages once:

```r
install.packages(c("PNAR", "sf", "spdep", "igraph", "surveillance", "ggplot2",
                   "patchwork", "dplyr", "tidyr", "readr", "tseries"))
```

Then set `ME731_P1` as the working directory and run `source("analise.R")`. The `geobr` package is
only needed if the boundaries or the seat coordinates are missing from `dados/`.

The data ship with the repository, so the script runs offline. It calls the InfoDengue API only for a
municipality whose CSV is missing from `dados/infodengue/`. The seed is fixed
(`set.seed(236312)`), so every run gives the same results.

To build the report, compile `relatorio/relatorio.tex`. It reads the tables and figures straight from
`tabelas/` and `figuras/`.

## What `analise.R` does

### 1. Setup

The script reads the Sao Paulo boundaries and seat coordinates, and defines the 20 IBGE codes of the
RMC and a larger region, the Campinas Intermediate Geographic Region (87 municipalities). Setting
`REGIAO_GRANDE` to `"140"` switches the larger region to the 140 municipalities closest to Campinas.

It then merges the InfoDengue CSVs and keeps weeks 2015/01 to 2024/52. The function `prepara()` builds
the case matrix $Y$ (weeks $\times$ municipalities), the population of each municipality, and four
networks. In the contiguity network, two municipalities are neighbours when they share a border. In
the k-nearest network, each one links to the 4 closest seats. The inverse distance network uses
weight $1/d_{ij}$ up to a radius $d^*$, the smallest distance that gives every municipality at least
one neighbour (18.3 km in the RMC). The gravity network uses weight $\text{pop}_j / d_{ij}^2$. Each
network is row-normalized, so every row of $W$ sums to 1.

### 2. Check against the package example

Before touching the dengue data, the script fits the linear PNAR to the influenza data (`fluBYBW`) from
the package paper in the R Journal, to confirm the package returns the same numbers as the paper
(`tabelas/validacao.tex`).

### 3. Describing the data (report sections 3.1 to 3.3)

| Output | What it shows |
|---|---|
| `redes.tex`, `redes.pdf` | Size of each network and its links drawn on the map |
| `series.pdf` | Total RMC cases and a heat map by municipality |
| `descritiva.tex` | Mean, variance, variance/mean ratio and % of zeros by municipality |
| `cor_qq.pdf` | Correlation between municipalities and a Mahalanobis distance QQ plot, which rules out the Normal |
| `moran.tex` | Moran's I test of incidence on each network |
| `acf_ccf.pdf` | Autocorrelation for 4 municipalities and lag relative to Campinas |
| `estacionariedade.tex` | ADF and KPSS tests by municipality |
| `media_variancia.pdf` | Mean against variance in 13-week blocks (slope 1.59) |

### 4. Estimation (section 3.4)

The function `ajusta_grade()` fits 32 models, crossing 4 networks, 2 forms (linear and log-linear) and
orders $p$ from 1 to 4. All of them use the population share as a covariate and are estimated with
`lin_estimnarpq` and `log_lin_estimnarpq` from the PNAR package. For each form, the model with the
lowest QIC is kept.

| Output | What it shows |
|---|---|
| `qic.csv`, `qic.pdf` | QIC of every model |
| `comparacao_redes.tex` | The four networks compared at the chosen order |
| `coeficientes.tex` | Estimates, standard errors and p-values of the two chosen models |

The linear model picks $p = 1$ with the inverse distance network ($\beta_{11} = 0.0097$,
$\beta_{21} = 0.968$). The log-linear model picks $p = 2$ with the gravity network
($\beta_{11} = 0.60$, $\beta_{12} = -0.57$). Since the two network coefficients have opposite signs and
nearly the same size, what enters the model is the week-to-week growth of cases in the neighbours.

### 5. Seasonal extension (section 3.7)

The package does not handle seasonality, so `pnar_sazonal()` refits the log-linear model by hand with
`glm.fit`. It adds sines and cosines with a 52-week period ($K = 1$ or $2$ harmonics) and computes
sandwich (QMLE) standard errors and the QIC. With $K = 0$ it reproduces the package result exactly,
which checks the implementation. Outputs: `sazonal.tex` and `coef_sazonal.tex`.

### 6. Diagnostics (section 3.5)

For the Pearson residuals of each model, the script computes the dispersion, runs Ljung-Box tests by
municipality (on the residuals and on their squares) and the multivariate Hosking test
(`diagnostico.tex`, `diagnostico.pdf`). It also runs the package's score test for linearity
(`score_test_nonlinpq_h0`). The p-value is 0.29, so the data give no reason to move to the nonlinear
model (`teste_linearidade.txt`).

### 7. 2024 forecasts (section 3.6)

The function `preve()` makes one-step-ahead forecasts for each of the 52 weeks of 2024. Models are
compared by MAE, RMSE and RPS (ranked probability score). The RPS scores the whole forecast Poisson
distribution, while MAE and RMSE look only at the mean.

| Model | RPS |
|---|---|
| Seasonal log-linear PNAR | 39.9 |
| Log-linear PNAR | 43.2 |
| Linear PNAR | 48.2 |
| Naive (repeats last week) | 48.4 |
| Unrestricted Poisson VAR | 83.0 |

Outputs: `previsao.tex` and `previsao.pdf`.

### 8. Larger region (section 3.8)

The script repeats model selection and forecasting on the 87 municipalities of the Campinas region, to
see whether the conclusions hold. There, k-nearest wins for the linear model ($p = 1$) and gravity for
the log-linear one ($p = 1$), and the seasonal log-linear model still forecasts best. Outputs:
`redes_grande.tex`, `qic_grande.csv`, `sensibilidade_coef.tex`, `sensibilidade_selecao.tex`,
`previsao_grande.tex` and `mapa_grande.pdf`.

At the end, the main objects are saved to `tabelas/resultados.RData`.

## Functions in the script

| Function | Purpose |
|---|---|
| `prepara()` | Builds $Y$, population and the four networks for a set of municipalities |
| `ajusta_grade()` | Fits the grid of PNAR models and selects by QIC |
| `lambda_pnar()` | Computes the conditional mean $\lambda_t$ of a fitted PNAR, used in diagnostics and forecasting |
| `pnar_sazonal()` | Log-linear PNAR with seasonal harmonics and sandwich standard errors |
| `preve()` | 2024 forecasts with MAE, RMSE and RPS |
| `rps_pois()` | RPS for the Poisson distribution |
| `hosking()` | Hosking's multivariate portmanteau test |
| `salva_tex()`, `salva_fig()` | Write tables as LaTeX and figures as PDF |

## References

- Armillotta, M. and Fokianos, K. (2024). Count network autoregression. *Journal of Time Series
  Analysis*, 45(4), 584-612.
- Armillotta, M., Tsagris, M. and Fokianos, K. (2023). Inference for network count time series with the
  R package PNAR. *The R Journal*, RJ-2023-094.
- InfoDengue: <https://info.dengue.mat.br>
