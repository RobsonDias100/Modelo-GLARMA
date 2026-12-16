# ajuste_ar13_baseline_pm10.R
cat("=== Ajuste Modelo AR(1,3) Baseline para PM10 (MICE Tendência) ===\n")

# Carregar dados
data_file <- "EAMA11-tendênciaMICE - Página1.csv"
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

# Likelihood function
source("like_general.R")

x_base <- matrix(1, nrow = n, ncol = 1)
lags_ar <- c(1, 3)
np_ar <- length(lags_ar)

init_params <- c(log(mean(y_weekly)), rep(0.3, np_ar), 2.0)
lower_bounds <- c(-Inf, rep(-0.999, np_ar), 0.001)
upper_bounds <- c(Inf, rep(0.999, np_ar), Inf)

cat("Iniciando otimização optim()...\n")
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

# Extract params
est <- fit_base$par
cov_matrix <- solve(fit_base$hessian)
se <- sqrt(diag(cov_matrix))
z_val <- est / se
p_val <- 2 * pnorm(abs(z_val), lower.tail = FALSE)
sig <- ifelse(p_val < 0.05, "Sim *", "Não")

param_names <- c("Intercepto", "Phi_1 (AR lag 1)", "Phi_2 (AR lag 3)", "Nu (Shape)")

stats_df <- data.frame(
  Parametro = param_names,
  Estimativa = est,
  Erro_Padrao = se,
  Z_Value = z_val,
  P_Value = p_val,
  Significativo = sig
)

cat("\n================ RESULTADOS =================\n")
print(stats_df, row.names = FALSE)
cat("=============================================\n")

# Residuos
res <- Like_general(fit_base$par, y = y_weekly, nb = 1, np = np_ar, nq = 0, x = x_base, lags = lags_ar, ind = 1)
pearson <- res[, 1]

# Plot
png("acf_ar13_baseline_pm10.png", width = 1200, height = 800, res = 150)
acf(pearson, lag.max = 20, main = "ACF dos Resíduos: Baseline AR(1,3)", col = "#9B2C2C", lwd = 2, xlab="Lag (Semanas)", ylab="Autocorrelação")
dev.off()

png("pacf_ar13_baseline_pm10.png", width = 1200, height = 800, res = 150)
pacf(pearson, lag.max = 20, main = "PACF dos Resíduos: Baseline AR(1,3)", col = "#2B6CB0", lwd = 2, xlab="Lag (Semanas)", ylab="Autocorrelação Parcial")
dev.off()
cat("Gráficos salvos com sucesso.\n")
