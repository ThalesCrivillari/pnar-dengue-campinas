---
title: "README: código do P1 de ME731"
subtitle: "PNAR aplicado à dengue na Região Metropolitana de Campinas"
author: "Thales de Souza Crivillari (RA 236312)"
lang: pt-BR
geometry: margin=2.3cm
fontsize: 11pt
colorlinks: true
---

# O que é isto

Este código gera todas as tabelas e figuras do relatório do P1. Nele eu ajusto o PNAR (autorregressão de
Poisson em rede, de Armillotta e Fokianos) aos casos semanais de dengue dos 20 municípios da Região
Metropolitana de Campinas (RMC), de 2015 a 2024, com dados do InfoDengue. Estimo o modelo com 2015 a 2023
e guardo 2024 para testar as previsões.

A análise toda está num script só, o `analise.R`.

# Arquivos

```
ME731_P1/
  analise.R           script da análise (gera tabelas e figuras)
  dados/
    infodengue/       um CSV por município (casos semanais, 2015-2024)
    SP_Municipios_2025.*  malha municipal de SP (IBGE)
    sedes_sp.csv      coordenadas das sedes municipais
  tabelas/            saídas .tex/.csv que o relatório lê
  figuras/            saídas .pdf que o relatório lê
  relatorio/relatorio.tex
```

# Como rodar

Use o R 4.5 ou mais novo. Instale os pacotes uma vez:

```r
install.packages(c("PNAR", "sf", "spdep", "igraph", "surveillance", "ggplot2",
                   "patchwork", "dplyr", "tidyr", "readr", "tseries"))
```

Depois, com a pasta `ME731_P1` como diretório de trabalho, rode `source("analise.R")`. O `geobr` só
é usado se a malha ou as sedes não estiverem em `dados/`.

Os dados já vêm na pasta, então o script roda sem internet. Ele só vai à API do InfoDengue se faltar o
CSV de algum município em `dados/infodengue/`. A semente é fixa (`set.seed(236312)`), então os
resultados se repetem a cada execução.

Para gerar o PDF, compile `relatorio/relatorio.tex`. Ele lê as tabelas e figuras direto de `tabelas/`
e `figuras/`.

# O que o `analise.R` faz

## 1. Preparação

O script lê a malha de SP e as coordenadas das sedes, define os 20 códigos IBGE da RMC e a região
ampliada, que é a Região Geográfica Intermediária de Campinas (87 municípios). Trocando `REGIAO_GRANDE`
para `"140"`, a região ampliada passa a ser os 140 municípios mais próximos de Campinas.

Em seguida junta os CSVs do InfoDengue e fica só com as semanas de 2015/01 a 2024/52. A função
`prepara()` monta a matriz de casos $Y$ (semanas $\times$ municípios), a população de cada município e
quatro redes. Na de contiguidade, dois municípios são vizinhos quando fazem fronteira. Na de k vizinhos,
cada um se liga às 4 sedes mais próximas. A de distância inversa dá peso $1/d_{ij}$ até um raio $d^*$,
a menor distância que deixa todo município com pelo menos um vizinho (18,3 km na RMC). A gravitacional
dá peso $\text{pop}_j / d_{ij}^2$. Cada rede é normalizada por linha, de modo que cada linha de $W$
soma 1.

## 2. Validação com o exemplo do pacote

Antes de mexer na dengue, o script ajusta o PNAR linear aos dados de influenza (`fluBYBW`) usados no
artigo do pacote no R Journal. Assim dá para conferir se o pacote devolve os mesmos números do artigo
(`tabelas/validacao.tex`).

## 3. Descrição dos dados (seções 3.1 a 3.3 do relatório)

| Saída | O que mostra |
|---|---|
| `redes.tex`, `redes.pdf` | Tamanho de cada rede e as ligações desenhadas no mapa |
| `series.pdf` | Total de casos na RMC e mapa de calor por município |
| `descritiva.tex` | Média, variância, razão variância/média e % de zeros por município |
| `cor_qq.pdf` | Correlação entre municípios e QQ-plot da distância de Mahalanobis, que mostra que a Normal não serve |
| `moran.tex` | Teste I de Moran da incidência em cada rede |
| `acf_ccf.pdf` | Autocorrelação de 4 municípios e defasagem em relação a Campinas |
| `estacionariedade.tex` | Testes ADF e KPSS por município |
| `media_variancia.pdf` | Média contra variância em blocos de 13 semanas (inclinação 1,59) |

## 4. Estimação (seção 3.4)

A função `ajusta_grade()` ajusta 32 modelos, combinando 4 redes, 2 formas (linear e log-linear) e
ordens $p$ de 1 a 4. Todos usam a fatia da população como covariável e são estimados com
`lin_estimnarpq` e `log_lin_estimnarpq`, do pacote PNAR. Em cada forma fica o modelo de menor QIC.

| Saída | O que mostra |
|---|---|
| `qic.csv`, `qic.pdf` | QIC de todos os modelos |
| `comparacao_redes.tex` | As quatro redes comparadas na ordem escolhida |
| `coeficientes.tex` | Estimativas, erros padrão e p-valores dos dois modelos escolhidos |

No linear, ganha $p = 1$ com a rede de distância inversa ($\beta_{11} = 0{,}0097$ e
$\beta_{21} = 0{,}968$). No log-linear, ganha $p = 2$ com a rede gravitacional ($\beta_{11} = 0{,}60$ e
$\beta_{12} = -0{,}57$). Como os dois coeficientes da rede têm sinais opostos e quase o mesmo tamanho, o
que entra no modelo é o crescimento dos casos nos vizinhos de uma semana para a outra.

## 5. Extensão sazonal (seção 3.7)

O pacote não aceita sazonalidade, então a função `pnar_sazonal()` refaz o log-linear à mão com
`glm.fit`. Ela acrescenta senos e cossenos de período 52 semanas ($K = 1$ ou $2$ harmônicos) e calcula
o erro padrão sanduíche (QMLE) e o QIC. Com $K = 0$ ela devolve exatamente o resultado do pacote, o que
confere a implementação. Saídas: `sazonal.tex` e `coef_sazonal.tex`.

## 6. Diagnóstico (seção 3.5)

Para os resíduos de Pearson de cada modelo, o script calcula a dispersão, faz o teste de Ljung-Box por
município (nos resíduos e nos quadrados) e o teste multivariado de Hosking (`diagnostico.tex`,
`diagnostico.pdf`). Também roda o teste escore de linearidade do pacote (`score_test_nonlinpq_h0`). O
p-valor dá 0,29, então os dados não pedem o modelo não linear (`teste_linearidade.txt`).

## 7. Previsão de 2024 (seção 3.6)

A função `preve()` prevê um passo à frente cada uma das 52 semanas de 2024. Os modelos são comparados
pelo MAE, pelo RMSE e pelo RPS (*ranked probability score*). O RPS avalia a distribuição de Poisson
prevista inteira, enquanto o MAE e o RMSE olham só a média.

| Modelo | RPS |
|---|---|
| PNAR log-linear sazonal | 39,9 |
| PNAR log-linear | 43,2 |
| PNAR linear | 48,2 |
| Ingênuo (repete a semana anterior) | 48,4 |
| VAR de Poisson sem restrição | 83,0 |

Saídas: `previsao.tex` e `previsao.pdf`.

## 8. Região ampliada (seção 3.8)

O script repete a escolha dos modelos e a previsão nos 87 municípios da região de Campinas, para ver se
as conclusões continuam valendo. Ali ganham k vizinhos no linear ($p = 1$) e gravitacional no
log-linear ($p = 1$), e o log-linear sazonal segue com a melhor previsão. Saídas: `redes_grande.tex`,
`qic_grande.csv`, `sensibilidade_coef.tex`, `sensibilidade_selecao.tex`, `previsao_grande.tex` e
`mapa_grande.pdf`.

No fim, os objetos principais são salvos em `tabelas/resultados.RData`.

# Funções do script

| Função | Para que serve |
|---|---|
| `prepara()` | Monta $Y$, a população e as quatro redes de um conjunto de municípios |
| `ajusta_grade()` | Ajusta a grade de modelos PNAR e escolhe pelo QIC |
| `lambda_pnar()` | Calcula a média condicional $\lambda_t$ de um PNAR ajustado, usada no diagnóstico e na previsão |
| `pnar_sazonal()` | PNAR log-linear com harmônicos sazonais e erro padrão sanduíche |
| `preve()` | Previsões de 2024 com MAE, RMSE e RPS |
| `rps_pois()` | RPS da distribuição de Poisson |
| `hosking()` | Teste portmanteau multivariado de Hosking |
| `salva_tex()`, `salva_fig()` | Gravam as tabelas em LaTeX e as figuras em PDF |

# Referências

- Armillotta, M. e Fokianos, K. (2024). Count network autoregression. *Journal of Time Series
  Analysis*, 45(4), 584-612.
- Armillotta, M., Tsagris, M. e Fokianos, K. (2023). Inference for network count time series with the
  R package PNAR. *The R Journal*, RJ-2023-094.
- InfoDengue: <https://info.dengue.mat.br>
