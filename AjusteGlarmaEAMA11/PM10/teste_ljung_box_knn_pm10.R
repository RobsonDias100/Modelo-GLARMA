# teste_ljung_box_knn_pm10.R
cat("=== Teste de Ljung-Box para Modelo Baseline AR(1,2) - KNN Tendência PM10 ===\n")

data_file <- "EAMA11-tendênciaKNN - Página1.csv"
if (!file.exists(data_file)) {
  stop(sprintf("Erro: Arquivo %s não encontrado.", data_file))
}

lines <- readLines(data_file, warn = FALSE)
cleaned <- gsub('"', "", lines)
cleaned <- gsub(",", ".", cleaned)
vals <- as.numeric(cleaned)

y_hourly <- vals[3:length(vals)]
n_hourly <- length(y_hourly)
n_weeks <- floor(n_hourly / 168)
y_truncated <- y_hourly[1:(n_weeks * 168)]
y_matrix <- matrix(y_truncated, ncol = 168, byrow = TRUE)
y_weekly <- rowMeans(y_matrix)
y_weekly <- y_weekly[1:200]
n <- length(y_weekly)

source("like_general.R")

x_base <- matrix(1, nrow = n, ncol = 1)
lags_ar <- c(1, 2)
np_ar <- length(lags_ar)

init_params <- c(log(mean(y_weekly)), rep(0.3, np_ar), 2.0)
lower_bounds <- c(-Inf, rep(-0.999, np_ar), 0.001)
upper_bounds <- c(Inf, rep(0.999, np_ar), Inf)

fit_base <- optim(
  par = init_params,
  fn = Like_general,
  y = y_weekly,
  nb = 1,
  np = np_ar,
  nq = 0,
  x = x_base,
  lags = lags_ar,
  ind = 0,
  method = "L-BFGS-B",
  lower = lower_bounds,
  upper = upper_bounds,
  control = list(trace = 0, maxit = 300),
  hessian = TRUE
)

est <- fit_base$par
nu <- est[length(est)]

res <- Like_general(fit_base$par, y = y_weekly, nb = 1, np = np_ar, nq = 0, x = x_base, lags = lags_ar, ind = 1)
erro_raw <- res[, 1]
pearson_std <- erro_raw * sqrt(nu)

cat("\n--- Teste de Ljung-Box no Lag 18 ---\n")
lb_18 <- Box.test(erro_raw, lag = 18, type = "Ljung-Box")
print(lb_18)

lb_18_fitdf <- Box.test(erro_raw, lag = 18, type = "Ljung-Box", fitdf = 2)
cat("\n--- Teste de Ljung-Box no Lag 18 (ajustado por graus de liberdade fitdf = 2) ---\n")
print(lb_18_fitdf)

cat("\n================ Tabela Completa de Ljung-Box (Lags 1 a 18) ================\n")
lags_vec <- 1:18
df_lb <- data.frame(
  Lag = lags_vec,
  Estatistica_Q = sapply(lags_vec, function(k) Box.test(erro_raw, lag = k, type = "Ljung-Box")$statistic),
  P_Valor_Padrao = sapply(lags_vec, function(k) Box.test(erro_raw, lag = k, type = "Ljung-Box")$p.value),
  P_Valor_Ajustado_AR2 = sapply(lags_vec, function(k) {
    if (k > 2) Box.test(erro_raw, lag = k, type = "Ljung-Box", fitdf = 2)$p.value else NA
  })
)
print(df_lb, row.names = FALSE)
cat("===========================================================================\n")
