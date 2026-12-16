# ajuste_modelos_diario.R
# Script para ajuste dos modelos GLARMA com Média Diária e Sazonalidades (Semanal, Mensal, Bimestral, Quadrimestral, Semestral e Anual)

# Nome do arquivo de dados e sufixo para os resultados
data_file <- "EAMA11-tendênciaSARIMAX - Página1.csv"

# Extrai um sufixo para os nomes de arquivos de saída (ex: "knn_tendencia" ou "mice_tendencia")
suffix <- if (grepl("MICE", data_file)) {
  if (grepl("tendência", data_file)) "mice_tendencia"
  else if (grepl("temporal", data_file)) "mice_temporal"
  else "mice"
} else if (grepl("SARIMAX", data_file)) {
  if (grepl("tendência", data_file)) "sarimax_tendencia"
  else "sarimax"
} else {
  if (grepl("tendência", data_file)) "knn_tendencia"
  else "knn"
}

cat(sprintf("=== Iniciando o processamento dos dados diários com o arquivo: %s ===\n", data_file))

# 1. Carregamento e pré-processamento dos dados
if (!file.exists(data_file)) {
  stop(sprintf("Erro: Arquivo %s não encontrado no diretório atual.", data_file))
}

lines <- readLines(data_file, warn = FALSE)
cleaned <- gsub('"', '', lines)
cleaned <- gsub(',', '.', cleaned)
vals <- as.numeric(cleaned)

# Remove as duas primeiras linhas de cabeçalho
y_hourly <- vals[3:length(vals)]
n_hourly <- length(y_hourly)
cat("Número de observações horárias:", n_hourly, "\n")

# Calcular média diária por blocos de 24h (truncando as horas excedentes)
n_days <- floor(n_hourly / 24)
y_truncated <- y_hourly[1:(n_days * 24)]
y_matrix <- matrix(y_truncated, ncol = 24, byrow = TRUE)
y_daily <- rowMeans(y_matrix)
n <- length(y_daily)
cat("Número total de observações diárias (dias completos):", n, "\n")

# 2. Carregar a função de verossimilhança genérica
if (!file.exists("like_general.R")) {
  stop("Erro: Arquivo like_general.R não encontrado.")
}
source("like_general.R")

# 3. Construção das matrizes de covariáveis sazonais (t_seq diário)
t_seq <- 1:n
year_period <- 365.25  # Período médio anual em dias

# Períodos em dias
p_semanal  <- 7
p_mensal   <- 30
p_bimest   <- 60
p_quadri   <- year_period / 3  # ~121.75 dias
p_semest   <- year_period / 2  # ~182.625 dias
p_anual    <- year_period      # 365.25 dias

# Harmônicas
sin_w  <- sin(2 * pi * t_seq / p_semanal)
cos_w  <- cos(2 * pi * t_seq / p_semanal)
sin_m  <- sin(2 * pi * t_seq / p_mensal)
cos_m  <- cos(2 * pi * t_seq / p_mensal)
sin_b  <- sin(2 * pi * t_seq / p_bimest)
cos_b  <- cos(2 * pi * t_seq / p_bimest)
sin_q  <- sin(2 * pi * t_seq / p_quadri)
cos_q  <- cos(2 * pi * t_seq / p_quadri)
sin_s  <- sin(2 * pi * t_seq / p_semest)
cos_s  <- cos(2 * pi * t_seq / p_semest)
sin_a  <- sin(2 * pi * t_seq / p_anual)
cos_a  <- cos(2 * pi * t_seq / p_anual)

# Modelos
x_base    <- matrix(1, nrow = n, ncol = 1)
x_semanal <- cbind(1, sin_w, cos_w)
x_mensal  <- cbind(1, sin_m, cos_m)
x_bimest  <- cbind(1, sin_b, cos_b)
x_quadri  <- cbind(1, sin_q, cos_q)
x_semest  <- cbind(1, sin_s, cos_s)
x_anual   <- cbind(1, sin_a, cos_a)

# Estrutura AR(1, 7) para capturar curto prazo e sazonalidade semanal no termo autorregressivo
lags_ar <- c(1, 7)
np_ar <- length(lags_ar)

# Função auxiliar de ajuste com optim
ajustar_glarma <- function(x_mat, nb, nome) {
  cat(sprintf("\n--- Ajustando %s ---\n", nome))
  init_params <- c(log(mean(y_daily)), rep(0, nb - 1), rep(0.3, np_ar), 2.0)
  lower_bounds <- c(rep(-Inf, nb), rep(-0.999, np_ar), 0.001)
  upper_bounds <- c(rep(Inf, nb), rep(0.999, np_ar), Inf)
  
  fit <- optim(
    par = init_params,
    fn = Like_general,
    y = y_daily,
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
fit_base     <- ajustar_glarma(x_base, 1, "Modelo Baseline (Apenas Intercepto)")
# fit_semanal  <- ajustar_glarma(x_semanal, 3, "Modelo Sazonalidade Semanal")
# fit_mensal   <- ajustar_glarma(x_mensal, 3, "Modelo Sazonalidade Mensal")
# fit_bimest   <- ajustar_glarma(x_bimest, 3, "Modelo Sazonalidade Bimestral")
# fit_quadri   <- ajustar_glarma(x_quadri, 3, "Modelo Sazonalidade Quadrimestral (4 meses)")
# fit_semest   <- ajustar_glarma(x_semest, 3, "Modelo Sazonalidade Semestral")
# fit_anual    <- ajustar_glarma(x_anual, 3, "Modelo Sazonalidade Anual")

# 4. Extração de Métricas de Qualidade de Ajuste
calcular_metricas <- function(fit) {
  log_lik <- -fit$value
  k <- length(fit$par)
  aic <- 2 * k - 2 * log_lik
  bic <- k * log(n) - 2 * log_lik
  return(list(log_lik = log_lik, k = k, aic = aic, bic = bic))
}

m_base     <- calcular_metricas(fit_base)
# m_semanal  <- calcular_metricas(fit_semanal)
# m_mensal   <- calcular_metricas(fit_mensal)
# m_bimest   <- calcular_metricas(fit_bimest)
# m_quadri   <- calcular_metricas(fit_quadri)
# m_semest   <- calcular_metricas(fit_semest)
# m_anual    <- calcular_metricas(fit_anual)

# 5. Extração de resíduos e valores estimados
obter_residuos <- function(fit, x_mat, nb) {
  res <- Like_general(fit$par, y = y_daily, nb = nb, np = np_ar, nq = 0, x = x_mat, lags = lags_ar, ind = 1)
  mi <- res[, 3]
  nu <- fit$par[length(fit$par)]
  
  # Resíduo Quantílico para Distribuição Gama:
  u <- pgamma(y_daily, shape = nu, rate = nu / mi)
  u <- pmax(pmin(u, 1 - 1e-15), 1e-15)
  residuo <- qnorm(u)
  return(list(mi = mi, residuo = residuo))
}

res_base     <- obter_residuos(fit_base, x_base, 1)
# res_semanal  <- obter_residuos(fit_semanal, x_semanal, 3)
# res_mensal   <- obter_residuos(fit_mensal, x_mensal, 3)
# res_bimest   <- obter_residuos(fit_bimest, x_bimest, 3)
# res_quadri   <- obter_residuos(fit_quadri, x_quadri, 3)
# res_semest   <- obter_residuos(fit_semest, x_semest, 3)
# res_anual    <- obter_residuos(fit_anual, x_anual, 3)

# 6. Salvar relatório de resultados em TXT
resultados_file <- sprintf("resultados_ajuste_diario_%s.txt", suffix)
sink(resultados_file)
cat("=========================================================\n")
cat("RELATÓRIO DE AJUSTE DO MODELO GLARMA DIÁRIO - PM2,5 EAMA11\n")
cat("=========================================================\n\n")

cat("Amostra total:", n, "dias completos\n\n")

imprimir_estimativas <- function(fit, nb, nome, coef_names) {
  cat("---------------------------------------------------------\n")
  cat(nome, "\n")
  cat("---------------------------------------------------------\n")
  
  # Nomes dos parametros
  param_names <- c(coef_names, "Phi_1 (AR lag 1)", "Phi_2 (AR lag 7)", "Nu (Shape)")
  
  est <- fit$par
  se <- rep(NA, length(est))
  z_val <- rep(NA, length(est))
  p_val <- rep(NA, length(est))
  sig <- rep("Erro", length(est))
  
  tryCatch({
    cov_matrix <- solve(fit$hessian)
    se <- sqrt(diag(cov_matrix))
    z_val <- est / se
    p_val <- 2 * pnorm(abs(z_val), lower.tail = FALSE)
    sig <- ifelse(p_val < 0.05, "Sim *", "Não")
  }, error = function(e) {
    # Em caso de erro na Hessiana
  })
  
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

imprimir_estimativas(fit_base, 1, "1. Modelo Baseline (Apenas Intercepto + AR(1, 7))", "Intercepto")
# imprimir_estimativas(fit_semanal, 3, "2. Modelo Sazonalidade Semanal + AR(1, 7)", c("Intercepto", "sin_semanal", "cos_semanal"))
# imprimir_estimativas(fit_mensal, 3, "3. Modelo Sazonalidade Mensal + AR(1, 7)", c("Intercepto", "sin_mensal", "cos_mensal"))
# imprimir_estimativas(fit_bimest, 3, "4. Modelo Sazonalidade Bimestral + AR(1, 7)", c("Intercepto", "sin_bimestral", "cos_bimestral"))
# imprimir_estimativas(fit_quadri, 3, "5. Modelo Sazonalidade Quadrimestral + AR(1, 7)", c("Intercepto", "sin_quadri", "cos_quadri"))
# imprimir_estimativas(fit_semest, 3, "6. Modelo Sazonalidade Semestral + AR(1, 7)", c("Intercepto", "sin_semestral", "cos_semestral"))
# imprimir_estimativas(fit_anual, 3, "7. Modelo Sazonalidade Anual + AR(1, 7)", c("Intercepto", "sin_anual", "cos_anual"))

cat("---------------------------------------------------------\n")
cat("8. Comparação Geral dos Modelos\n")
cat("---------------------------------------------------------\n")
df_comp <- data.frame(
  Modelo = c("M1 (Baseline)"),
  LogLik = c(m_base$log_lik),
  AIC = c(m_base$aic),
  BIC = c(m_base$bic)
)
print(df_comp)
sink()

cat("Relatório textual exportado para:", resultados_file, "\n")

# 7. Geração de Gráficos Individuais
cat("\n=== Gerando gráficos individuais para análise ===\n")

# Gráfico de previsões (Previsões vs Observados) para os primeiros 365 dias (1 ano completo)
# png(sprintf("glarma_previsoes_diario_%s.png", suffix), width = 1600, height = 1000, res = 150)
# obs_plot <- 365 # 1 ano de observações diárias para ver o ciclo anual e semestral claramente
# plot(1:obs_plot, y_daily[1:obs_plot], type = "l", col = "#718096", lwd = 2,
#      xlab = "Tempo (Dias)", ylab = "Média Diária de PM2,5 (ug/m3)",
#      main = "Média Diária Observada vs. Ajuste GLARMA Sazonalidades Macro (365 dias)",
#      cex.main = 1.3, cex.lab = 1.1)
# lines(1:obs_plot, res_quadri$mi[1:obs_plot], col = "#805AD5", lwd = 1.8, lty = 2)
# lines(1:obs_plot, res_semest$mi[1:obs_plot], col = "#DD6B20", lwd = 1.8, lty = 3)
# lines(1:obs_plot, res_anual$mi[1:obs_plot], col = "#E53E3E", lwd = 2.0, lty = 1)
# legend("topright", legend = c("Observado", "Quadrimestral (4m)", "Semestral (6m)", "Anual (12m)"),
#        col = c("#718096", "#805AD5", "#DD6B20", "#E53E3E"), lwd = c(2, 1.8, 1.8, 2), lty = c(1, 2, 3, 1), bty = "n", cex = 0.9)
# dev.off()
# cat(sprintf("Gráfico salvo: glarma_previsoes_diario_%s.png\n", suffix))

# Função para salvar ACF e PACF dos resíduos quantílicos
salvar_acf_pacf <- function(resid_val, modelo_nome, file_prefix) {
  acf_file <- sprintf("acf_residuos_diario_quantilico_%s_%s.png", suffix, file_prefix)
  png(acf_file, width = 1200, height = 800, res = 150)
  acf(resid_val, lag.max = 30, main = sprintf("ACF dos Resíduos Quantílicos: %s", modelo_nome), 
      col = "#9B2C2C", lwd = 2, xlab = "Lag (Dias)", ylab = "Autocorrelação")
  dev.off()
  cat("Gráfico salvo:", acf_file, "\n")
  
  pacf_file <- sprintf("pacf_residuos_diario_quantilico_%s_%s.png", suffix, file_prefix)
  png(pacf_file, width = 1200, height = 800, res = 150)
  pacf(resid_val, lag.max = 30, main = sprintf("PACF dos Resíduos Quantílicos: %s", modelo_nome), 
       col = "#2B6CB0", lwd = 2, xlab = "Lag (Dias)", ylab = "Autocorrelação Parcial")
  dev.off()
  cat("Gráfico salvo:", pacf_file, "\n")
}

# Salvar gráficos de resíduos para cada um dos modelos
salvar_acf_pacf(res_base$residuo, "Baseline [AR(1, 7)]", "baseline")
# salvar_acf_pacf(res_semanal$residuo, "Sazonal Semanal + AR(1, 7)", "semanal")
# salvar_acf_pacf(res_mensal$residuo, "Sazonal Mensal + AR(1, 7)", "mensal")
# salvar_acf_pacf(res_bimest$residuo, "Sazonal Bimestral + AR(1, 7)", "bimestral")
# salvar_acf_pacf(res_quadri$residuo, "Sazonal Quadrimestral + AR(1, 7)", "quadrimestral")
# salvar_acf_pacf(res_semest$residuo, "Sazonal Semestral + AR(1, 7)", "semestral")
# salvar_acf_pacf(res_anual$residuo, "Sazonal Anual + AR(1, 7)", "anual")

cat("=== Processamento concluído com sucesso ===\n")
