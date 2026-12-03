suppressPackageStartupMessages({
  library(PNAR); library(sf); library(spdep); library(igraph)
  library(surveillance); library(ggplot2); library(patchwork)
  library(dplyr); library(tidyr); library(readr); library(tseries)
})
set.seed(236312)
sf_use_s2(FALSE)
for (d in c("dados", "dados/infodengue", "figuras", "tabelas")) dir.create(d, showWarnings = FALSE)
theme_set(theme_bw(base_size = 9))

REGIAO_GRANDE <- "rgint"   # "rgint": Regiao Geografica Intermediaria de Campinas; "140": 140 mais proximos

salva_fig <- function(arq, g, ...) {
  ggsave(arq, g, ...)
  if (interactive()) print(g)
  cat("figura salva:", normalizePath(arq), "\n")
}

salva_tex <- function(df, arq, dig = 3, cap = FALSE) {
  num <- sapply(df, is.numeric)
  df[num] <- lapply(df[num], function(x)
    ifelse(cap & abs(x) > 1e6, "$>10^6$",
           if (all(x == round(x))) format(x) else formatC(x, digits = dig, format = "f")))
  linhas <- apply(df, 1, paste, collapse = " & ")
  writeLines(c(paste(names(df), collapse = " & "), "\\\\ \\midrule",
               paste0(linhas, " \\\\"), "\\bottomrule"), file.path("tabelas", arq))
}

# Malha e regioes -------------------------------------------------------------
shp <- list.files("dados", "^SP_Municipios.*\\.shp$", full.names = TRUE)
malha_sp <- if (length(shp) > 0) {
  st_read(shp[1], quiet = TRUE) |> transmute(cod = as.numeric(CD_MUN), nome = NM_MUN, rgint = NM_RGINT)
} else {
  geobr::read_municipality(code_muni = "SP", year = 2020, showProgress = FALSE) |>
    transmute(cod = as.numeric(code_muni), nome = name_muni, rgint = NA)
}
malha_sp <- st_make_valid(st_transform(malha_sp, 4326))
if (!file.exists("dados/sedes_sp.csv")) {
  sedes <- tryCatch(geobr::read_municipal_seat(year = 2010, showProgress = FALSE) |>
                      filter(abbrev_state == "SP"), error = function(e) NULL)
  if (!is.null(sedes)) {
    xy <- st_coordinates(st_transform(sedes, 4326))
    write_csv(data.frame(geocode = as.numeric(sedes$code_muni), lon = xy[, 1], lat = xy[, 2]),
              "dados/sedes_sp.csv")
  }
}
if (file.exists("dados/sedes_sp.csv")) {
  sedes <- read_csv("dados/sedes_sp.csv", show_col_types = FALSE)
  xy_sp <- as.matrix(sedes[match(malha_sp$cod, sedes$geocode), c("lon", "lat")])
} else {
  xy_sp <- st_coordinates(st_transform(st_point_on_surface(st_transform(malha_sp, 5880)), 4326))
}
stopifnot(!anyNA(xy_sp))
malha_plot <- st_transform(st_simplify(st_transform(malha_sp, 5880), preserveTopology = TRUE,
                                       dTolerance = 400), 4326)

cod_rmc <- c(3501608, 3503802, 3509502, 3512803, 3515152, 3519055, 3519071, 3520509,
             3523404, 3524709, 3531803, 3532009, 3533403, 3536505, 3537107, 3545803,
             3548005, 3552403, 3556206, 3556701)
if (REGIAO_GRANDE == "rgint") {
  cod_grande <- malha_sp$cod[malha_sp$rgint %in% "Campinas"]
} else {
  c0 <- xy_sp[malha_sp$cod == 3509502, ]
  dc <- sqrt(((xy_sp[, 1] - c0[1]) * cos(c0[2] * pi / 180))^2 + (xy_sp[, 2] - c0[2])^2)
  cod_grande <- malha_sp$cod[order(dc)[1:140]]
}
stopifnot(all(cod_rmc %in% malha_sp$cod), all(cod_rmc %in% cod_grande))

# Coleta InfoDengue -----------------------------------------------------------
padroniza <- function(d, geocode = NULL) {
  names(d) <- tolower(names(d))
  if (is.null(geocode)) geocode <- if ("geocode" %in% names(d)) d$geocode else
    as.numeric(substr(format(d$id, scientific = FALSE), 1, 7))
  tibble(geocode = as.numeric(geocode), SE = as.integer(d$se), casos = as.integer(d$casos),
         pop = if ("pop" %in% names(d)) as.numeric(d$pop) else NA_real_)
}
locais <- list.files("dados/infodengue", "\\.csv$", full.names = TRUE)
dengue <- bind_rows(lapply(locais, function(a) padroniza(read_csv(a, show_col_types = FALSE))))

baixa <- function(geocode) {
  url <- paste0("https://info.dengue.mat.br/api/alertcity?geocode=", geocode,
                "&disease=dengue&format=csv&ew_start=1&ew_end=53",
                "&ey_start=2015&ey_end=2024")
  for (k in 1:3) {
    d <- tryCatch(read_csv(url, show_col_types = FALSE), error = function(e) NULL)
    if (!is.null(d) && nrow(d) > 0) {
      d <- padroniza(d, geocode)
      write_csv(d, sprintf("dados/infodengue/%d.csv", geocode))
      Sys.sleep(1)
      return(d)
    }
    Sys.sleep(3)
  }
  stop("Falha no download: ", geocode)
}
faltam <- setdiff(cod_grande, unique(dengue$geocode))
for (g in faltam) { cat("baixando", g, "\n"); dengue <- bind_rows(dengue, baixa(g)) }
dengue <- dengue |>
  filter(geocode %in% cod_grande, SE >= 201501, SE <= 202452) |>
  distinct(geocode, SE, .keep_all = TRUE)

# Preparacao ------------------------------------------------------------------
distancia <- function(lon, lat) {
  f0 <- mean(lat) * pi / 180
  as.matrix(dist(cbind(111.195 * cos(f0) * lon, 111.195 * lat)))
}
normaliza <- function(A) { W <- A / rowSums(A); W[is.na(W)] <- 0; W }

prepara <- function(cods) {
  cods <- sort(cods)
  ii <- match(cods, malha_sp$cod)
  Yw <- dengue |> filter(geocode %in% cods) |> select(SE, geocode, casos) |>
    pivot_wider(names_from = geocode, values_from = casos) |> arrange(SE)
  SE <- Yw$SE
  Y <- as.matrix(Yw[, as.character(cods)])
  Y[is.na(Y)] <- 0
  colnames(Y) <- malha_sp$nome[ii]
  pop <- dengue |> filter(geocode %in% cods) |> group_by(geocode) |>
    summarise(pop = median(pop, na.rm = TRUE)) |> arrange(geocode) |> pull(pop)
  stopifnot(!anyNA(pop))
  xy <- xy_sp[ii, ]
  D <- distancia(xy[, 1], xy[, 2]); diag(D) <- Inf
  malha <- malha_sp[ii, ]
  A_cont <- nb2mat(poly2nb(malha, queen = TRUE), style = "B", zero.policy = TRUE)
  A_knn <- t(apply(D, 1, function(d) as.numeric(rank(d, ties.method = "first") <= 4)))
  dstar <- max(apply(D, 1, min))
  A_dist <- ifelse(D <= dstar, 1 / D, 0)
  A_grav <- sweep(1 / D^2, 2, pop, "*")
  diag(A_cont) <- diag(A_knn) <- diag(A_dist) <- diag(A_grav) <- 0
  redes <- list("Contiguidade" = A_cont, "k-vizinhos (k=4)" = A_knn,
                "Dist\u00e2ncia inversa" = A_dist, "Gravitacional" = A_grav)
  treino <- SE < 202401
  list(cods = cods, Y = Y, SE = SE, pop = pop, share = pop / sum(pop), xy = xy,
       malha = malha, malha_plot = malha_plot[ii, ], redes = redes, Ws = lapply(redes, normaliza), dstar = dstar,
       treino = treino, Tn = sum(treino), Ytr = Y[treino, ], N = length(cods), TT = nrow(Y),
       datas = as.Date(paste0(substr(SE, 1, 4), "-01-01")) + (SE %% 100 - 1) * 7)
}

tabela_redes <- function(r) bind_rows(lapply(names(r$redes), function(n) {
  B <- r$redes[[n]] > 0
  g <- graph_from_adjacency_matrix(B * 1, mode = "directed")
  setNames(data.frame(n, sum(B), mean(B[row(B) != col(B)]), mean(rowSums(B)),
                      min(rowSums(B)), components(g, mode = "weak")$no),
           c("Rede", "Liga\u00e7\u00f5es", "Densidade", "Grau m\u00e9dio",
             "Grau m\u00ednimo", "Componentes"))
}))

# Ajuste, diagnostico e previsao -------------------------------------------------
ajusta_grade <- function(r, ps = 1:4) {
  Zl <- list("Linear" = matrix(r$share, ncol = 1), "Log-linear" = matrix(log(r$share), ncol = 1))
  grade <- expand.grid(rede = names(r$Ws), tipo = c("Linear", "Log-linear"), p = ps,
                       stringsAsFactors = FALSE)
  fits <- lapply(seq_len(nrow(grade)), function(i) {
    f <- if (grade$tipo[i] == "Linear") lin_estimnarpq else log_lin_estimnarpq
    f(r$Ytr, r$Ws[[grade$rede[i]]], grade$p[i], Z = Zl[[grade$tipo[i]]],
      uncons = grade$tipo[i] == "Log-linear", maxeval = 1000)
  })
  grade$QIC <- sapply(fits, function(f) f$ic["QIC"])
  grade$soma <- sapply(seq_along(fits), function(i)
    sum(abs(fits[[i]]$coefs[2:(2 * grade$p[i] + 1), 1])))
  melhor <- grade |> group_by(tipo) |> slice_min(QIC, n = 1) |> ungroup()
  best <- list()
  for (i in seq_len(nrow(melhor))) {
    j <- which(grade$rede == melhor$rede[i] & grade$tipo == melhor$tipo[i] & grade$p == melhor$p[i])
    best[[melhor$tipo[i]]] <- list(fit = fits[[j]], W = r$Ws[[melhor$rede[i]]], p = melhor$p[i],
                                   rede = melhor$rede[i], Z = Zl[[melhor$tipo[i]]])
  }
  list(grade = grade, melhor = melhor, best = best)
}

lambda_pnar <- function(obj, tipo, Yall, t_idx) {
  b <- obj$fit$coefs[, 1]; p <- obj$p; W <- obj$W
  f <- if (tipo == "Linear") identity else log1p
  t(sapply(t_idx, function(t) {
    eta <- b[1] + b[2 * p + 2] * obj$Z[, 1]
    for (h in 1:p) {
      x <- f(Yall[t - h, ])
      eta <- eta + b[1 + h] * as.vector(W %*% x) + b[1 + p + h] * x
    }
    if (tipo == "Linear") eta else exp(eta)
  }))
}

tabela_coef <- function(best) bind_rows(lapply(names(best), function(m) {
  cf <- best[[m]]$fit$coefs
  par_tex <- sub("^beta0$", "$\\\\beta_0$", rownames(cf))
  par_tex <- sub("^beta([12])([0-9]+)$", "$\\\\beta_{\\1\\2}$", par_tex)
  par_tex <- sub("^delta1$", "$\\\\delta$", par_tex)
  setNames(data.frame(m, par_tex, cf[, 1], cf[, 2], cf[, 3], cf[, 4]),
           c("Modelo", "Par\u00e2metro", "Estimativa", "EP", "z", "p-valor"))
}))

rps_pois <- function(y, mu) {
  mapply(function(yy, m) {
    if (!is.finite(m) || m > 1e5) return(abs(yy - min(m, 1e12)))
    k <- 0:max(yy, qpois(1 - 1e-10, m))
    sum((ppois(k, m) - (yy <= k))^2)
  }, c(y), c(mu))
}

preve <- function(r, best, extra = list()) {
  idx <- which(!r$treino); Y <- r$Y; Yte <- Y[idx, ]
  prev <- list()
  for (m in names(best)) prev[[paste("PNAR", m)]] <- lambda_pnar(best[[m]], m, Y, idx)
  Xlag <- log1p(Y[-r$TT, ])
  prev[["VAR Poisson irrestrito"]] <- suppressWarnings(sapply(1:r$N, function(i) {
    df <- data.frame(y = Y[-1, i], Xlag)
    g <- glm(y ~ ., family = poisson, data = df[1:(r$Tn - 1), ])
    predict(g, newdata = df[idx - 1, ], type = "response")
  }))
  prev[["Ing\u00eanuo"]] <- pmax(Y[idx - 1, ], 0.5)
  for (m in names(extra)) prev[[m]] <- extra[[m]]
  tab <- bind_rows(lapply(names(prev), function(m) {
    mu <- prev[[m]]
    rps <- mean(rps_pois(Yte, mu))
    data.frame(Modelo = m, MAE = mean(abs(Yte - mu)), RMSE = sqrt(mean((Yte - mu)^2)), RPS = rps)
  }))
  list(prev = prev, tab = tab[order(tab$RPS), ], idx = idx)
}

pnar_sazonal <- function(r, W, p, K) {
  ly <- log1p(r$Y); wly <- ly %*% t(W)
  sem <- r$SE %% 100
  monta <- function(tt) {
    X <- cbind(1, do.call(cbind, lapply(1:p, function(h) c(t(wly[tt - h, , drop = FALSE])))),
               do.call(cbind, lapply(1:p, function(h) c(t(ly[tt - h, , drop = FALSE])))),
               rep(log(r$share), length(tt)))
    if (K > 0) for (k in 1:K)
      X <- cbind(X, rep(sin(2 * pi * k * sem[tt] / 52), each = r$N),
                    rep(cos(2 * pi * k * sem[tt] / 52), each = r$N))
    colnames(X) <- c("beta0", paste0("beta1", 1:p), paste0("beta2", 1:p), "delta1",
                     if (K > 0) paste0(rep(c("sen", "cos"), K), rep(1:K, each = 2)))
    X
  }
  tt <- (p + 1):r$Tn
  X <- monta(tt); y <- c(t(r$Y[tt, ]))
  fit <- glm.fit(X, y, family = poisson())
  b <- fit$coefficients; lam <- as.vector(exp(X %*% b))
  H <- crossprod(X * lam, X)
  S <- rowsum(X * (y - lam), rep(tt, each = r$N))
  B <- crossprod(S)
  V <- solve(H) %*% B %*% solve(H)
  ep <- sqrt(diag(V))
  list(coefs = data.frame(Estimativa = b, EP = ep, z = b / ep, p = 2 * pnorm(-abs(b / ep)),
                          row.names = colnames(X)),
       QIC = -2 * sum(y * log(lam) - lam) + 2 * sum(diag(B %*% solve(H))),
       soma = sum(abs(b[2:(2 * p + 1)])), p = p, K = K, b = b, monta = monta)
}

prev_sazonal <- function(obj, r, idx) {
  matrix(exp(obj$monta(idx) %*% obj$b), nrow = length(idx), byrow = TRUE)
}

hosking <- function(E, m) {
  E <- scale(E, scale = FALSE); n <- nrow(E)
  C0i <- solve(crossprod(E) / n)
  Q <- n^2 * sum(sapply(1:m, function(h) {
    Ch <- crossprod(E[-(1:h), ], E[1:(n - h), ]) / n
    sum(diag(t(Ch) %*% C0i %*% Ch %*% C0i)) / (n - h)
  }))
  pchisq(Q, ncol(E)^2 * m, lower.tail = FALSE)
}

# Validacao: exemplo do artigo do pacote (influenza, fluBYBW) -----------------
data(fluBYBW)
fit_flu <- lin_estimnarpq(observed(fluBYBW), (neighbourhood(fluBYBW) == 1) * 1, p = 2,
                          Z = matrix(population(fluBYBW)[1, ], ncol = 1), maxeval = 1000)
tab_val <- setNames(data.frame(c("$\\beta_0$", "$\\beta_{11}$", "$\\beta_{12}$", "$\\beta_{21}$", "$\\beta_{22}$", "$\\delta$"),
                               fit_flu$coefs[, 1], fit_flu$coefs[, 2]),
                    c("Par\u00e2metro", "Estimativa", "EP"))
salva_tex(tab_val, "validacao.tex", 4)

# =============================================================================
# RMC (20 municipios)
# =============================================================================
r <- prepara(cod_rmc)
Y <- r$Y; Ytr <- r$Ytr; N <- r$N; Tn <- r$Tn; pop <- r$pop; datas <- r$datas
cod <- r$cods

salva_tex(tabela_redes(r), "redes.tex", 2)
cat(sprintf("d* = %.1f km\n", r$dstar))

arestas <- bind_rows(lapply(names(r$Ws), function(n) {
  W <- r$Ws[[n]]; id <- which(W > 0, arr.ind = TRUE)
  data.frame(rede = n, x = r$xy[id[, 1], 1], y = r$xy[id[, 1], 2],
             xend = r$xy[id[, 2], 1], yend = r$xy[id[, 2], 2], w = W[id])
}))
arestas$rede <- factor(arestas$rede, levels = names(r$Ws))
g_redes <- ggplot() +
  geom_sf(data = r$malha_plot, fill = "grey95", colour = "grey60", linewidth = 0.2) +
  geom_segment(data = arestas, aes(x, y, xend = xend, yend = yend, linewidth = w, alpha = w),
               colour = "#1f5a99") +
  scale_alpha(range = c(0.35, 0.9), guide = "none") +
  geom_point(data = data.frame(lon = r$xy[, 1], lat = r$xy[, 2], pop = pop),
             aes(lon, lat, size = pop), colour = "#b2182b") +
  scale_linewidth(range = c(0.35, 1.6), guide = "none") +
  scale_size(range = c(0.6, 3.5), guide = "none") +
  facet_wrap(~rede, ncol = 2) +
  labs(x = NULL, y = NULL) +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
salva_fig("figuras/redes.pdf", g_redes, device = cairo_pdf, width = 6.5, height = 6.2)

# Identificacao ---------------------------------------------------------------
long <- data.frame(data = rep(datas, N), mun = rep(colnames(Y), each = r$TT), y = c(Y))
ordem <- colnames(Y)[order(pop)]
g_calor <- ggplot(long, aes(data, factor(mun, levels = ordem), fill = log1p(y))) +
  geom_tile() +
  scale_fill_viridis_c(name = "log(1+Y)") +
  scale_x_date(expand = c(0, 0)) +
  labs(x = NULL, y = NULL)
g_total <- ggplot(data.frame(data = datas, total = rowSums(Y)), aes(data, total)) +
  geom_line(linewidth = 0.3) +
  scale_y_continuous(trans = "log1p", breaks = c(0, 10, 100, 1000, 10000)) +
  geom_vline(xintercept = as.Date("2024-01-01"), linetype = 2, colour = "red") +
  labs(x = NULL, y = "Casos na RMC (escala log)")
salva_fig("figuras/series.pdf", g_total / g_calor + plot_layout(heights = c(1, 2.2)),
       device = cairo_pdf, width = 6.5, height = 6)

tab_desc <- data.frame(colnames(Y), pop / 1000, colSums(Ytr), colMeans(Ytr), apply(Ytr, 2, var),
                       apply(Ytr, 2, var) / colMeans(Ytr), 100 * colMeans(Ytr == 0))
tab_desc <- tab_desc[order(-pop), ]
names(tab_desc) <- c("Munic\u00edpio", "Pop.", "Total", "M\u00e9dia", "Vari\u00e2ncia", "Var/M\u00e9dia", "Zeros (\\%)")
salva_tex(tab_desc, "descritiva.tex", 1)

L <- log1p(Ytr)
R <- cor(L); dimnames(R) <- list(colnames(Y), colnames(Y))
g_cor <- ggplot(as.data.frame(as.table(R)),
                aes(factor(Var1, ordem), factor(Var2, ordem), fill = Freq)) +
  geom_tile() +
  scale_fill_gradient2(limits = c(-1, 1), low = "#2166ac", high = "#b2182b", name = "r") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
qq_mahal <- function(X, rot) {
  d2 <- mahalanobis(X, colMeans(X), cov(X)); n <- length(d2)
  data.frame(teo = qchisq((1:n - 0.5) / n, ncol(X)), obs = sort(d2), rot = rot)
}
qq <- rbind(qq_mahal(Ytr, "Y"), qq_mahal(L, "log(1+Y)"))
qq$rot <- factor(qq$rot, c("Y", "log(1+Y)"))
g_qq <- ggplot(qq, aes(teo, obs)) +
  geom_point(size = 0.5) +
  geom_abline(colour = "red") +
  facet_wrap(~rot, scales = "free_y", ncol = 1) +
  labs(x = expression(paste("Quantis ", chi[20]^2)), y = expression(d[t]^2))
salva_fig("figuras/cor_qq.pdf", g_cor + g_qq + plot_layout(widths = c(1.6, 1)),
       device = cairo_pdf, width = 6.5, height = 4)

inc <- 1e5 * colMeans(Ytr) / pop
tab_moran <- bind_rows(lapply(names(r$Ws), function(n) {
  mt <- moran.test(inc, mat2listw(r$Ws[[n]], style = "W"), zero.policy = TRUE)
  setNames(data.frame(n, unname(mt$estimate[1]), unname(mt$estimate[2]), mt$p.value),
           c("Rede", "I", "E(I)", "p-valor"))
}))
salva_tex(tab_moran, "moran.tex", 3)

sel <- colnames(Y)[match(c(3509502, 3552403, 3520509, 3532009), cod)]
acf_df <- bind_rows(lapply(sel, function(m) {
  a <- acf(L[, m], lag.max = 104, plot = FALSE)
  data.frame(mun = m, lag = a$lag[-1], r = a$acf[-1])
}))
g_acf_s <- ggplot(acf_df, aes(lag, r)) +
  geom_col(width = 0.4) +
  geom_hline(yintercept = c(-1, 1) * 1.96 / sqrt(Tn), linetype = 2, colour = "blue") +
  geom_vline(xintercept = 52, linetype = 3, colour = "red") +
  facet_wrap(~factor(mun, sel), ncol = 1) +
  labs(x = "Defasagem (semanas)", y = "FAC")
camp <- which(cod == 3509502)
dL <- diff(L)
ccf_df <- bind_rows(lapply(setdiff(1:N, camp), function(i) {
  cc <- ccf(dL[, camp], dL[, i], lag.max = 8, plot = FALSE)
  k <- which.max(cc$acf)
  data.frame(mun = colnames(Y)[i], lag = -cc$lag[k], r = cc$acf[k])
}))
g_ccf <- ggplot(ccf_df, aes(lag, reorder(mun, lag), fill = r)) +
  geom_col() +
  scale_fill_viridis_c(name = "r m\u00e1x.") +
  labs(x = "Defasagem de m\u00e1xima correla\u00e7\u00e3o com Campinas (semanas)", y = NULL)
salva_fig("figuras/acf_ccf.pdf", g_acf_s + g_ccf + plot_layout(widths = c(1, 1.2)),
       device = cairo_pdf, width = 6.5, height = 5)

tab_estac <- setNames(data.frame(colnames(Y),
  sapply(1:N, function(i) suppressWarnings(adf.test(L[, i])$p.value)),
  sapply(1:N, function(i) suppressWarnings(kpss.test(L[, i])$p.value))),
  c("Munic\u00edpio", "ADF", "KPSS"))
salva_tex(tab_estac[order(-pop), ], "estacionariedade.tex", 3)

bloco <- rep(seq_len(ceiling(Tn / 13)), each = 13)[1:Tn]
mv <- bind_rows(lapply(1:N, function(i)
  data.frame(m = tapply(Ytr[, i], bloco, mean), v = tapply(Ytr[, i], bloco, var)))) |>
  filter(m > 0, v > 0)
incl <- coef(lm(log(v) ~ log(m), data = mv))[2]
cat(sprintf("Inclina\u00e7\u00e3o m\u00e9dia-vari\u00e2ncia = %.2f\n", incl))
ref <- data.frame(m = range(mv$m))
g_mv <- ggplot(mv, aes(m, v)) +
  geom_point(size = 0.6, alpha = 0.4) +
  geom_line(data = rbind(transform(ref, v = m, curva = "Poisson: inclina\u00e7\u00e3o 1"),
                         transform(ref, v = m^2, curva = "Binomial negativa: inclina\u00e7\u00e3o 2"),
                         transform(ref, v = exp(coef(lm(log(v) ~ log(m), data = mv))[1]) * m^incl,
                                   curva = sprintf("Ajustada: inclina\u00e7\u00e3o %.2f", incl))),
            aes(m, v, colour = curva, linetype = curva), linewidth = 0.7) +
  scale_colour_manual(values = c("#b2182b", "black", "#2166ac"), name = NULL) +
  scale_linetype_manual(values = c(2, 1, 2), name = NULL) +
  scale_x_log10() + scale_y_log10() +
  labs(x = "M\u00e9dia no bloco de 13 semanas", y = "Vari\u00e2ncia no bloco") +
  theme(legend.position = "bottom", legend.direction = "vertical")
salva_fig("figuras/media_variancia.pdf", g_mv, device = cairo_pdf, width = 3.8, height = 4.2)

# Estimacao -------------------------------------------------------------------
aj <- ajusta_grade(r)
grade <- aj$grade; melhor <- aj$melhor; fit_best <- aj$best
write_csv(grade, "tabelas/qic.csv")
print(melhor)
g_qic <- ggplot(grade, aes(p, QIC, colour = rede)) +
  geom_line() + geom_point() +
  facet_wrap(~tipo, scales = "free_y") +
  labs(x = "Ordem p", colour = NULL) +
  theme(legend.position = "bottom")
salva_fig("figuras/qic.pdf", g_qic, device = cairo_pdf, width = 6.5, height = 3.2)

tab_redes_qic <- grade |>
  semi_join(melhor |> select(tipo, p), by = c("tipo", "p")) |>
  group_by(tipo) |> mutate(dQIC = QIC - min(QIC)) |> ungroup() |>
  select(Modelo = tipo, p, Rede = rede, QIC, dQIC)
salva_tex(as.data.frame(tab_redes_qic), "comparacao_redes.tex", 1)
tab_coef <- tabela_coef(fit_best)
salva_tex(tab_coef, "coeficientes.tex", 4)
for (m in names(fit_best)) {
  b <- fit_best[[m]]$fit$coefs[, 1]; p <- fit_best[[m]]$p
  s <- if (m == "Linear") sum(b[2:(2 * p + 1)]) else sum(abs(b[2:(2 * p + 1)]))
  cat(sprintf("%s: soma dos coeficientes de defasagem = %.3f\n", m, s))
}

# Extensao sazonal ------------------------------------------------------------
W_ll <- fit_best[["Log-linear"]]$W; p_ll <- fit_best[["Log-linear"]]$p
saz <- lapply(0:2, function(K) pnar_sazonal(r, W_ll, p_ll, K))
tab_saz <- setNames(data.frame(
  c("Pacote PNAR", "Implementa\u00e7\u00e3o pr\u00f3pria, K = 0", "Sazonal, K = 1", "Sazonal, K = 2"),
  c(sum(abs(fit_best[["Log-linear"]]$fit$coefs[2:(2 * p_ll + 1), 1])), sapply(saz, `[[`, "soma")),
  c(fit_best[["Log-linear"]]$fit$ic["QIC"], sapply(saz, `[[`, "QIC"))),
  c("Modelo log-linear", "$\\sum_h(|\\beta_{1h}|+|\\beta_{2h}|)$", "QIC"))
print(tab_saz)
salva_tex(tab_saz, "sazonal.tex", 3)
K_best <- which.min(sapply(saz[2:3], `[[`, "QIC"))
cf_s <- saz[[K_best + 1]]$coefs
par_s <- sub("^beta0$", "$\\\\beta_0$", rownames(cf_s))
par_s <- sub("^beta([12])([0-9]+)$", "$\\\\beta_{\\1\\2}$", par_s)
par_s <- sub("^delta1$", "$\\\\delta$", par_s)
par_s <- sub("^(sen|cos)([0-9])$", "\\1$_{\\2}$", par_s)
salva_tex(setNames(data.frame(par_s, cf_s), c("Par\u00e2metro", "Estimativa", "EP", "z", "p-valor")),
          "coef_sazonal.tex", 4)

# Diagnostico -----------------------------------------------------------------
diag_res <- lapply(setNames(names(fit_best), names(fit_best)), function(m) {
  idx <- (fit_best[[m]]$p + 1):Tn
  lam <- lambda_pnar(fit_best[[m]], m, Y, idx)
  (Y[idx, ] - lam) / sqrt(lam)
})
tab_diag <- bind_rows(lapply(names(diag_res), function(m) {
  E <- diag_res[[m]]
  setNames(data.frame(m, sum(E^2) / (length(E) - nrow(fit_best[[m]]$fit$coefs)),
    sum(apply(E, 2, function(x) Box.test(x, 10, "Ljung-Box")$p.value < 0.05)),
    sum(apply(E, 2, function(x) Box.test(x^2, 10, "Ljung-Box")$p.value < 0.05)),
    { h <- hosking(E, 4); if (h < 0.001) "$<$0.001" else sprintf("%.3f", h) }),
    c("Modelo", "Dispers\u00e3o", "LB($e$)", "LB($e^2$)", "Hosking $p$"))
}))
print(tab_diag)
salva_tex(tab_diag, "diagnostico.tex", 3)

Em <- diag_res[["Log-linear"]]
acf_res <- sapply(1:26, function(l) mean(sapply(1:N, function(i)
  cor(Em[-(1:l), i], Em[1:(nrow(Em) - l), i]))))
g_acf <- ggplot(data.frame(lag = 1:26, r = acf_res), aes(lag, r)) +
  geom_col(width = 0.3) +
  geom_hline(yintercept = c(-1, 1) * 1.96 / sqrt(nrow(Em)), linetype = 2, colour = "blue") +
  labs(x = "Defasagem (semanas)", y = "ACF m\u00e9dia dos res\u00edduos")
Rres <- cor(Em); dimnames(Rres) <- list(colnames(Y), colnames(Y))
g_rescor <- ggplot(as.data.frame(as.table(Rres)),
                   aes(factor(Var1, ordem), factor(Var2, ordem), fill = Freq)) +
  geom_tile() +
  scale_fill_gradient2(limits = c(-1, 1), low = "#2166ac", high = "#b2182b", name = "r") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.text = element_text(size = 6))
salva_fig("figuras/diagnostico.pdf", g_acf + g_rescor + plot_layout(widths = c(1, 1.3)),
       device = cairo_pdf, width = 6.5, height = 3.3)

fl <- fit_best[["Linear"]]
lin_test <- score_test_nonlinpq_h0(fl$fit$coefs[, 1], Ytr, fl$W, fl$p, d = 1, Z = fl$Z)
print(lin_test)
capture.output(print(lin_test), file = "tabelas/teste_linearidade.txt")

# Previsao 2024 ---------------------------------------------------------------
pv <- preve(r, fit_best, list("PNAR log-linear sazonal" =
  prev_sazonal(saz[[K_best + 1]], r, which(!r$treino))))
print(pv$tab)
salva_tex(pv$tab, "previsao.tex", 2, cap = TRUE)

idx_te <- pv$idx
mods <- c(paste("PNAR", names(fit_best)), "PNAR log-linear sazonal")
dp <- bind_rows(lapply(mods, function(m) data.frame(
  data = rep(datas[idx_te], length(sel)), mun = rep(sel, each = length(idx_te)),
  mu = c(pv$prev[[m]][, match(sel, colnames(Y))]), modelo = m)))
do <- data.frame(data = rep(datas[idx_te], length(sel)), mun = rep(sel, each = length(idx_te)),
                 y = c(Y[idx_te, sel]))
g_prev <- ggplot() +
  geom_point(data = do, aes(data, y), size = 0.6) +
  geom_line(data = dp, aes(data, mu, colour = modelo), linewidth = 0.4) +
  facet_wrap(~factor(mun, sel), scales = "free_y") +
  scale_x_date(date_labels = "%b") +
  labs(x = NULL, y = "Casos semanais (2024)", colour = NULL) +
  theme(legend.position = "bottom")
salva_fig("figuras/previsao.pdf", g_prev, device = cairo_pdf, width = 6.5, height = 4.5)

# =============================================================================
# Sensibilidade: regiao maior
# =============================================================================
g <- prepara(cod_grande)
cat(sprintf("Regi\u00e3o maior: N = %d\n", g$N))
salva_tex(tabela_redes(g), "redes_grande.tex", 2)
aj_g <- ajusta_grade(g)
write_csv(aj_g$grade, "tabelas/qic_grande.csv")
print(aj_g$melhor)

tab_sens <- bind_rows(
  cbind(Regiao = sprintf("RMC (N=%d)", N), tab_coef),
  cbind(Regiao = sprintf("Maior (N=%d)", g$N), tabela_coef(aj_g$best)))[, 1:5]
names(tab_sens)[1] <- "Regi\u00e3o"
salva_tex(tab_sens, "sensibilidade_coef.tex", 4)
tab_sens_sel <- rbind(cbind(Regiao = "RMC", aj$melhor[, c("tipo", "rede", "p")]),
                      cbind(Regiao = sprintf("Maior (N=%d)", g$N), aj_g$melhor[, c("tipo", "rede", "p")]))
names(tab_sens_sel) <- c("Regi\u00e3o", "Modelo", "Rede", "$p$")
salva_tex(as.data.frame(tab_sens_sel), "sensibilidade_selecao.tex", 0)

saz_g <- pnar_sazonal(g, aj_g$best[["Log-linear"]]$W, aj_g$best[["Log-linear"]]$p, K_best)
pv_g <- preve(g, aj_g$best, list("PNAR log-linear sazonal" =
  prev_sazonal(saz_g, g, which(!g$treino))))
print(pv_g$tab)
salva_tex(pv_g$tab, "previsao_grande.tex", 2, cap = TRUE)

inc_g <- 1e5 * colMeans(g$Ytr) / g$pop
g_mapa <- ggplot(cbind(g$malha_plot, inc = inc_g)) +
  geom_sf(aes(fill = inc), colour = "grey40", linewidth = 0.1) +
  geom_sf(data = st_union(malha_plot[malha_plot$cod %in% cod_rmc, ]), fill = NA,
          colour = "red", linewidth = 0.5) +
  scale_fill_viridis_c(trans = "log10", name = "Casos/100 mil\npor semana") +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
salva_fig("figuras/mapa_grande.pdf", g_mapa, device = cairo_pdf, width = 5.5, height = 4.2)

save(grade, melhor, aj_g, tab_coef, tab_sens, file = "tabelas/resultados.RData")
