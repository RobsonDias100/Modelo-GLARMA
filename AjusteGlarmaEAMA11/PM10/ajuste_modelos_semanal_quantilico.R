# ajuste_modelos_semanal_quantilico.R
# Script para ajuste dos modelos GLARMA com Média Semanal e Sazonalidades
# Utilizando resíduos quantílicos (Quantile Residuals) para diagnóstico

cat("=== Iniciando o processamento dos dados semanais (Resíduos Quantílicos) ===\n")

# Nome do arquivo de dados e sufixo para os resultados
data_file <- "EAMA11-tendênciaMICE - Página1.csv"

# Extrai um sufixo para os nomes de arquivos de saída (ex: "knn_tendencia" ou "mice_tendencia")
suffix <- if (grepl("MICE", data_file)) {
  if (grepl("tendência", data_file)) {
    "mice_tendencia"
  } else if (grepl("temporal", data_file)) {
    "mice_temporal"
  } else {
    "mice"
  }
} else if (grepl("SARIMAX", data_file)) {
  if (grepl("tendência", data_file)) {
    "sarimax_tendencia"
  } else {
    "sarimax"
  }
} else {
  if (grepl("tendência", data_file)) {
    "knn_tendencia"
  } else {
    "knn"
  }
}

cat(sprintf("=== Iniciando o processamento dos dados semanais (Resíduos Quantílicos) com o arquivo: %s ===\n", data_file))

# 1. Carregamento e pré-processamento dos dados
if (!file.exists(data_file)) {
  stop(sprintf("Erro: Arquivo %s não encontrado no diretório atual.", data_file))
}

lines <- readLines(data_file, warn = FALSE)
cleaned <- gsub('"', "", lines)
cleaned <- gsub(",", ".", cleaned)
vals <- as.numeric(cleaned)

# Remove as duas primeiras linhas de cabeçalho
y_hourly <- vals[3:length(vals)]
n_hourly <- length(y_hourly)
cat("Número de observações horárias:", n_hourly, "\n")

# Calcular média semanal por blocos de 168h (24h * 7 dias)
n_weeks <- floor(n_hourly / 168)
y_truncated <- y_hourly[1:(n_weeks * 168)]
y_matrix <- matrix(y_truncated, ncol = 168, byrow = TRUE)
y_weekly <- rowMeans(y_matrix)

# Limitar para as primeiras 200 semanas conforme solicitado pela professora
y_weekly <- y_weekly[1:200]

n <- length(y_weekly)
cat("Número total de observações semanais (semanas completas para o ajuste):", n, "\n")

# 2. Carregar a função de verossimilhança genérica
if (!file.exists("like_general.R")) {
  stop("Erro: Arquivo like_general.R não encontrado.")
}
source("like_general.R")

# 3. Construção das matrizes de covariáveis sazonais (t_seq semanal)
t_seq <- 1:n
year_period <- 365.25 / 7 # ~52.17857 semanas por ano

# Períodos das sazonalidades em semanas
p_mensal <- year_period / 12 # ~4.348 semanas
p_bim <- year_period / 6 # ~8.696 semanas
p_quadri <- year_period / 3 # ~17.393 semanas
p_semest <- year_period / 2 # ~26.089 semanas
p_anual <- year_period # ~52.179 semanas

# Harmônicas
sin_m <- sin(2 * pi * t_seq / p_mensal)
cos_m <- cos(2 * pi * t_seq / p_mensal)
sin_b <- sin(2 * pi * t_seq / p_bim)
cos_b <- cos(2 * pi * t_seq / p_bim)
sin_q <- sin(2 * pi * t_seq / p_quadri)
cos_q <- cos(2 * pi * t_seq / p_quadri)
sin_s <- sin(2 * pi * t_seq / p_semest)
cos_s <- cos(2 * pi * t_seq / p_semest)
sin_a <- sin(2 * pi * t_seq / p_anual)
cos_a <- cos(2 * pi * t_seq / p_anual)

# Modelos
x_base <- matrix(1, nrow = n, ncol = 1)
x_mensal <- cbind(1, sin_m, cos_m)
x_bim <- cbind(1, sin_b, cos_b)
x_quadri <- cbind(1, sin_q, cos_q)
x_semest <- cbind(1, sin_s, cos_s)
x_anual <- cbind(1, sin_a, cos_a)

# Estrutura AR(1, 2, 3)
lags_ar <- c(1, 2, 3)
np_ar <- length(lags_ar)

# Função auxiliar de ajuste
ajustar_glarma <- function(x_mat, nb, nome) {
  cat(sprintf("\n--- Ajustando %s ---\n", nome))
  init_params <- c(log(mean(y_weekly)), rep(0, nb - 1), rep(0.2, np_ar), 2.0)
  lower_bounds <- c(rep(-Inf, nb), rep(-0.999, np_ar), 0.001)
  upper_bounds <- c(rep(Inf, nb), rep(0.999, np_ar), Inf)

  fit <- optim(
    par = init_params,
    fn = Like_general,
    y = y_weekly,
    nb = nb,
    np = np_ar,
    nq = 0,
    x = x_mat,
    lags = lags_ar,
    ind = 0,
    method = "L-BFGS-B",
    lower = lower_bounds,
    upper = upper_bounds,
    control = list(trace = 1, maxit = 300),
    hessian = TRUE # Habilita o calculo da Hessiana para desvios padrao
  )

  if (fit$convergence != 0) {
    warning(sprintf("Aviso: O modelo %s não convergiu perfeitamente (código %d)", nome, fit$convergence))
  } else {
    cat(sprintf("%s convergido com sucesso (código 0)!\n", nome))
  }
  return(fit)
}

# Ajustando apenas o modelo baseline
fit_base <- ajustar_glarma(x_base, 1, "Modelo Baseline (Apenas Intercepto)")
fit_mensal <- ajustar_glarma(x_mensal, 3, "Modelo Sazonalidade Mensal")
fit_bim <- ajustar_glarma(x_bim, 3, "Modelo Sazonalidade Bimestral")
fit_quadri <- ajustar_glarma(x_quadri, 3, "Modelo Sazonalidade Quadrimestral (4 meses)")
fit_semest <- ajustar_glarma(x_semest, 3, "Modelo Sazonalidade Semestral")
fit_anual <- ajustar_glarma(x_anual, 3, "Modelo Sazonalidade Anual")

# 4. Extração de Métricas de Qualidade de Ajuste
calcular_metricas <- function(fit) {
  log_lik <- -fit$value
  k <- length(fit$par)
  aic <- 2 * k - 2 * log_lik
  bic <- k * log(n) - 2 * log_lik
  return(list(log_lik = log_lik, k = k, aic = aic, bic = bic))
}

m_base <- calcular_metricas(fit_base)
m_mensal <- calcular_metricas(fit_mensal)
m_bim <- calcular_metricas(fit_bim)
m_quadri <- calcular_metricas(fit_quadri)
m_semest <- calcular_metricas(fit_semest)
m_anual <- calcular_metricas(fit_anual)

# 5. Extração de resíduos e valores estimados
obter_residuos <- function(fit, x_mat, nb) {
  res <- Like_general(fit$par, y = y_weekly, nb = nb, np = np_ar, nq = 0, x = x_mat, lags = lags_ar, ind = 1)
  mi <- res[, 3]
  nu <- fit$par[length(fit$par)]

  # Resíduo Quantílico para Distribuição Gama:
  # pgamma calcula a probabilidade acumulada F(y; shape, rate)
  # qnorm calcula a inversa da CDF da normal padrão (Z-score)
  u <- pgamma(y_weekly, shape = nu, rate = nu / mi)

  # Limitar probabilidade a [1e-15, 1 - 1e-15] para evitar -Inf/Inf
  u <- pmax(pmin(u, 1 - 1e-15), 1e-15)

  residuo <- qnorm(u)
  return(list(mi = mi, residuo = residuo))
}

res_base <- obter_residuos(fit_base, x_base, 1)
res_mensal <- obter_residuos(fit_mensal, x_mensal, 3)
res_bim <- obter_residuos(fit_bim, x_bim, 3)
res_quadri <- obter_residuos(fit_quadri, x_quadri, 3)
res_semest <- obter_residuos(fit_semest, x_semest, 3)
res_anual <- obter_residuos(fit_anual, x_anual, 3)

# 6. Salvar relatório de resultados em TXT
resultados_file <- sprintf("resultados_ajuste_semanal_quantilico_%s.txt", suffix)
sink(resultados_file)
cat("=========================================================\n")
cat("RELATÓRIO DE AJUSTE DO MODELO GLARMA SEMANAL (RESÍDUOS QUANTÍLICOS)\n")
cat("=========================================================\n\n")

cat("Amostra total:", n, "semanas completas\n\n")

imprimir_estimativas <- function(fit, nb, nome, coef_names) {
  cat("---------------------------------------------------------\n")
  cat(nome, "\n")
  cat("---------------------------------------------------------\n")

  # Nomes dos parametros
  param_names <- c(coef_names, paste0("Phi_", 1:np_ar, " (AR lag ", lags_ar, ")"), "Nu (Shape)")

  est <- fit$par
  se <- rep(NA, length(est))
  z_val <- rep(NA, length(est))
  p_val <- rep(NA, length(est))
  sig <- rep("Erro", length(est))

  tryCatch(
    {
      cov_matrix <- solve(fit$hessian)
      se <- sqrt(diag(cov_matrix))
      z_val <- est / se
      p_val <- 2 * pnorm(abs(z_val), lower.tail = FALSE)
      sig <- ifelse(p_val < 0.05, "Sim *", "Não")
    },
    error = function(e) {
      # Em caso de erro na Hessiana
    }
  )

  stats_df <- data.frame(
    Parametro = param_names,
    Estimativa = est,
    Erro_Padrao = se,
    Z_Value = z_val,
    P_Value = p_val,
    Significativo = sig
  )

  cat("Parâmetros Estimados e Significância (Teste de Wald):\n")
  print(stats_df, row.names = FALSE)

  metr <- calcular_metricas(fit)
  cat("\nMétricas:\n")
  cat("  Log-Verossimilhança:    ", metr$log_lik, "\n")
  cat("  AIC:                    ", metr$aic, "\n")
  cat("  BIC:                    ", metr$bic, "\n\n")
}

imprimir_estimativas(fit_base, 1, "1. Modelo Baseline (Apenas Intercepto + AR(1, 2, 3))", "Intercepto")
imprimir_estimativas(fit_mensal, 3, "2. Modelo Sazonalidade Mensal + AR(1, 2, 3)", c("Intercepto", "sin_mensal", "cos_mensal"))
imprimir_estimativas(fit_bim, 3, "3. Modelo Sazonalidade Bimestral + AR(1, 2, 3)", c("Intercepto", "sin_bimestral", "cos_bimestral"))
imprimir_estimativas(fit_quadri, 3, "4. Modelo Sazonalidade Quadrimestral + AR(1, 2, 3)", c("Intercepto", "sin_quadri", "cos_quadri"))
imprimir_estimativas(fit_semest, 3, "5. Modelo Sazonalidade Semestral + AR(1, 2, 3)", c("Intercepto", "sin_semestral", "cos_semestral"))
imprimir_estimativas(fit_anual, 3, "6. Modelo Sazonalidade Anual + AR(1, 2, 3)", c("Intercepto", "sin_anual", "cos_anual"))

cat("---------------------------------------------------------\n")
cat("7. Comparação Geral dos Modelos\n")
cat("---------------------------------------------------------\n")
df_comp <- data.frame(
  Modelo = c(
    "M1 (Baseline)", "M2 (Sazonal Mensal)", "M3 (Sazonal Bimestral)",
    "M4 (Sazonal Quadrimestral)", "M5 (Sazonal Semestral)", "M6 (Sazonal Anual)"
  ),
  LogLik = c(m_base$log_lik, m_mensal$log_lik, m_bim$log_lik, m_quadri$log_lik, m_semest$log_lik, m_anual$log_lik),
  AIC = c(m_base$aic, m_mensal$aic, m_bim$aic, m_quadri$aic, m_semest$aic, m_anual$aic),
  BIC = c(m_base$bic, m_mensal$bic, m_bim$bic, m_quadri$bic, m_semest$bic, m_anual$bic)
)
print(df_comp)
sink()

cat("Relatório textual exportado para:", resultados_file, "\n")

# 7. Geração de Gráficos Individuais
cat("\n=== Gerando gráficos individuais para análise ===\n")

# Gráfico de previsões (Previsões vs Observados) para as primeiras 200 semanas
png(sprintf("glarma_previsoes_semanal_quantilico_%s.png", suffix), width = 1600, height = 1000, res = 150)
plot(1:n, y_weekly,
  type = "l", col = "#718096", lwd = 2,
  xlab = "Tempo (Semanas)", ylab = "Média Semanal de PM10 (ug/m3)",
  main = "Média Semanal Observada vs. Ajuste GLARMA (Primeiras 200 Semanas - Quantílico)",
  cex.main = 1.3, cex.lab = 1.1
)
lines(1:n, res_mensal$mi, col = "#3182CE", lwd = 1.8, lty = 2)
lines(1:n, res_bim$mi, col = "#319795", lwd = 1.8, lty = 3)
lines(1:n, res_quadri$mi, col = "#805AD5", lwd = 1.8, lty = 4)
lines(1:n, res_semest$mi, col = "#DD6B20", lwd = 1.8, lty = 5)
lines(1:n, res_anual$mi, col = "#E53E3E", lwd = 2.0, lty = 1)
legend("topright",
  legend = c("Observado", "Mensal", "Bimestral", "Quadrimestral (4m)", "Semestral", "Anual"),
  col = c("#718096", "#3182CE", "#319795", "#805AD5", "#DD6B20", "#E53E3E"), lwd = c(2, 1.8, 1.8, 1.8, 1.8, 2), lty = c(1, 2, 3, 4, 5, 1), bty = "n", cex = 0.9
)
dev.off()
cat(sprintf("Gráfico salvo: glarma_previsoes_semanal_quantilico_%s.png\n", suffix))

# Função para salvar ACF e PACF dos resíduos
salvar_acf_pacf <- function(resid_val, modelo_nome, file_prefix) {
  acf_file <- sprintf("acf_residuos_semanal_quantilico_%s_%s.png", suffix, file_prefix)
  png(acf_file, width = 1200, height = 800, res = 150)
  acf(resid_val,
    lag.max = 20, main = sprintf("ACF dos Resíduos Quantílicos: %s", modelo_nome),
    col = "#9B2C2C", lwd = 2, xlab = "Lag (Semanas)", ylab = "Autocorrelação"
  )
  dev.off()
  cat("Gráfico salvo:", acf_file, "\n")

  pacf_file <- sprintf("pacf_residuos_semanal_quantilico_%s_%s.png", suffix, file_prefix)
  png(pacf_file, width = 1200, height = 800, res = 150)
  pacf(resid_val,
    lag.max = 20, main = sprintf("PACF dos Resíduos Quantílicos: %s", modelo_nome),
    col = "#2B6CB0", lwd = 2, xlab = "Lag (Semanas)", ylab = "Autocorrelação Parcial"
  )
  dev.off()
  cat("Gráfico salvo:", pacf_file, "\n")
}

# Salvar gráficos de resíduos para cada um dos modelos
salvar_acf_pacf(res_base$residuo, "Baseline [AR(1, 2, 3)]", "baseline")
salvar_acf_pacf(res_mensal$residuo, "Sazonal Mensal + AR(1, 2, 3)", "mensal")
salvar_acf_pacf(res_bim$residuo, "Sazonal Bimestral + AR(1, 2, 3)", "bimestral")
salvar_acf_pacf(res_quadri$residuo, "Sazonal Quadrimestral + AR(1, 2, 3)", "quadrimestral")
salvar_acf_pacf(res_semest$residuo, "Sazonal Semestral + AR(1, 2, 3)", "semestral")
salvar_acf_pacf(res_anual$residuo, "Sazonal Anual + AR(1, 2, 3)", "anual")

cat("=== Processamento concluído com sucesso ===\n")
