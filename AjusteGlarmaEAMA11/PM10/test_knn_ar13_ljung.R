# test_knn_ar13_ljung.R
data_file <- "EAMA11-tendênciaKNN - Página1.csv"
lines <- readLines(data_file, warn = FALSE)
cleaned <- gsub('"', "", lines)
cleaned <- gsub(",", ".", cleaned)
vals <- as.numeric(cleaned)

y_hourly <- vals[3:length(vals)]
n_weeks <- floor(length(y_hourly) / 168)
y_truncated <- y_hourly[1:(n_weeks * 168)]
y_matrix <- matrix(y_truncated, ncol = 168, byrow = TRUE)
y_weekly <- rowMeans(y_matrix)[1:200]
n <- length(y_weekly)

source("like_general.R")

x_base <- matrix(1, nrow = n, ncol = 1)

# Fit AR(1,2)
fit_ar12 <- optim(
  par = c(log(mean(y_weekly)), 0.3, 0.3, 2.0),
  fn = Like_general, y = y_weekly, nb = 1, np = 2, nq = 0, x = x_base, lags = c(1, 2), ind = 0,
  method = "L-BFGS-B", lower = c(-Inf, -0.999, -0.999, 0.001), upper = c(Inf, 0.999, 0.999, Inf),
  hessian = TRUE
)

# Fit AR(1,3)
fit_ar13 <- optim(
  par = c(log(mean(y_weekly)), 0.3, 0.3, 2.0),
  fn = Like_general, y = y_weekly, nb = 1, np = 2, nq = 0, x = x_base, lags = c(1, 3), ind = 0,
  method = "L-BFGS-B", lower = c(-Inf, -0.999, -0.999, 0.001), upper = c(Inf, 0.999, 0.999, Inf),
  hessian = TRUE
)

res12 <- Like_general(fit_ar12$par, y = y_weekly, nb = 1, np = 2, nq = 0, x = x_base, lags = c(1, 2), ind = 1)[, 1]
res13 <- Like_general(fit_ar13$par, y = y_weekly, nb = 1, np = 2, nq = 0, x = x_base, lags = c(1, 3), ind = 1)[, 1]

cat("=== COMPARACAO KNN BASELINE: AR(1,2) vs AR(1,3) ===\n")
cat("LogLik AR(1,2):", -fit_ar12$value, " AIC:", 2*4 + 2*fit_ar12$value, "\n")
cat("LogLik AR(1,3):", -fit_ar13$value, " AIC:", 2*4 + 2*fit_ar13$value, "\n\n")

cat("--- Ljung-Box AR(1,2) ---\n")
print(Box.test(res12, lag = 18, type = "Ljung-Box", fitdf = 2))

cat("--- Ljung-Box AR(1,3) ---\n")
print(Box.test(res13, lag = 18, type = "Ljung-Box", fitdf = 2))

cat("\n--- P-Valores Lags 1 a 6 --- \n")
df_comp <- data.frame(
  Lag = 1:6,
  p_val_AR12 = sapply(1:6, function(k) if(k>2) Box.test(res12, lag=k, type="Ljung-Box", fitdf=2)$p.value else Box.test(res12, lag=k, type="Ljung-Box")$p.value),
  p_val_AR13 = sapply(1:6, function(k) if(k>2) Box.test(res13, lag=k, type="Ljung-Box", fitdf=2)$p.value else Box.test(res13, lag=k, type="Ljung-Box")$p.value)
)
print(df_comp)
