# ajuste_modelos.R
# Script para ajuste dos modelos GLARMA com Sazonalidade Semanal e Gráficos de Diagnóstico Individuais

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

cat(sprintf("=== Iniciando o processamento dos dados com o arquivo: %s ===\n", data_file))

# 1. Carregamento e pré-processamento dos dados
if (!file.exists(data_file)) {
  stop(sprintf("Erro: Arquivo %s não encontrado no diretório atual.", data_file))
}
lines <- readLines(data_file, warn = FALSE)
cleaned <- gsub('"', '', lines)
cleaned <- gsub(',', '.', cleaned)
vals <- as.numeric(cleaned)

# Remove as duas primeiras linhas de cabeçalho
y <- vals[3:length(vals)]
n <- length(y)
cat("Número total de observações:", n, "\n")

# Ajuste para dados SARIMAX que contêm valores não-positivos (distribuição Gama exige valores estritamente positivos)
if (any(y <= 0, na.rm = TRUE)) {
  cat("Aviso: Foram encontrados", sum(y <= 0, na.rm = TRUE), "valores <= 0. Substituindo por 0.1 para o ajuste do modelo Gama.\n")
  y[y <= 0] <- 0.1
}

# 2. Carregar a função de verossimilhança genérica
source("like_general.R")

# 3. Construção das matrizes de covariáveis sazonais
t_seq <- 1:n

# Componentes de Sazonalidade (Harmônicas)
sin_d24   <- sin(2 * pi * t_seq / 24)      # Diária 24h
cos_d24   <- cos(2 * pi * t_seq / 24)
sin_d12   <- sin(2 * pi * t_seq / 12)      # Sub-diária 12h
cos_d12   <- cos(2 * pi * t_seq / 12)
sin_w168  <- sin(2 * pi * t_seq / 168)     # Semanal 168h
cos_w168  <- cos(2 * pi * t_seq / 168)
sin_a8760 <- sin(2 * pi * t_seq / 8760)    # Anual 8760h (sazonalidade de queimadas/chuva)
cos_a8760 <- cos(2 * pi * t_seq / 8760)

# Modelo Baseline: apenas intercepto
x_base <- matrix(1, nrow = n, ncol = 1)
nb_base <- 1

# Modelo Sazonal: intercepto + diária (24h/12h) + semanal (168h) + anual (8760h)
x_saz <- cbind(1, sin_d24, cos_d24, sin_d12, cos_d12, sin_w168, cos_w168, sin_a8760, cos_a8760)
nb_saz <- ncol(x_saz)

# 4. Ajuste do Modelo 1: Baseline [AR(1, 6) com Intercepto apenas]
cat("\n=== Ajustando Modelo 1 (Baseline: Intercepto apenas + AR(1, 6)) ===\n")
init_params_m1 <- c(log(mean(y)), 0.5, 0.1, 2.0)
fit_m1 <- optim(
  par = init_params_m1,
  fn = Like_general,
  y = y,
  nb = nb_base,
  np = 2,
  nq = 0,
  x = x_base,
  lags = c(1, 6),
  ind = 0,
  method = "L-BFGS-B",
  lower = c(-Inf, -0.999, -0.999, 0.001),
  upper = c(Inf, 0.999, 0.999, Inf),
  control = list(trace = 1, maxit = 200),
  hessian = TRUE # Calcula a matriz Hessiana para erros padrao
)
cat("Modelo 1 convergido! Código:", fit_m1$convergence, "\n")

# 5. Ajuste do Modelo 2: Sazonalidade Semanal + AR(1, 6)
# cat("\n=== Ajustando Modelo 2 (Sazonalidade Completa + AR(1, 6)) ===\n")
# init_params_m2 <- c(log(mean(y)), rep(0, nb_saz - 1), 0.5, 0.1, 2.0)
# fit_m2 <- optim(
#   par = init_params_m2,
#   fn = Like_general,
#   y = y,
#   nb = nb_saz,
#   np = 2,
#   nq = 0,
#   x = x_saz,
#   lags = c(1, 6),
#   ind = 0,
#   method = "L-BFGS-B",
#   lower = c(rep(-Inf, nb_saz), -0.999, -0.999, 0.001),
#   upper = c(rep(Inf, nb_saz), 0.999, 0.999, Inf),
#   control = list(trace = 1, maxit = 200),
#   hessian = TRUE # Calcula a matriz Hessiana para erros padrao
# )
# cat("Modelo 2 convergido! Código:", fit_m2$convergence, "\n")

# 6. Ajuste do Modelo 3: Sazonalidade Semanal + AR(1, 24) [NOSSO MELHOR MODELO]
# cat("\n=== Ajustando Modelo 3 (Sazonalidade Completa + AR(1, 24)) ===\n")
# init_params_m3 <- c(log(mean(y)), rep(0, nb_saz - 1), 0.5, 0.1, 2.0)
# fit_m3 <- optim(
#   par = init_params_m3,
#   fn = Like_general,
#   y = y,
#   nb = nb_saz,
#   np = 2,
#   nq = 0,
#   x = x_saz,
#   lags = c(1, 24),
#   ind = 0,
#   method = "L-BFGS-B",
#   lower = c(rep(-Inf, nb_saz), -0.999, -0.999, 0.001),
#   upper = c(rep(Inf, nb_saz), 0.999, 0.999, Inf),
#   control = list(trace = 1, maxit = 200),
#   hessian = TRUE # Calcula a matriz Hessiana para erros padrao
# )
# cat("Modelo 3 convergido! Código:", fit_m3$convergence, "\n")

# 7. Métricas de Qualidade de Ajuste e Estatísticas de Significância
# Função auxiliar para calcular erros padrão, estatística Z, p-valores e significância
calc_stats <- function(fit, param_names) {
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
    # Em caso de erro numérico na inversão da Hessiana
  })
  
  df <- data.frame(
    Parametro = param_names,
    Estimativa = est,
    Erro_Padrao = se,
    Z_Value = z_val,
    P_Value = p_val,
    Significativo = sig
  )
  return(df)
}

# Nomes dos parâmetros para os relatórios
param_names_m1 <- c("Intercepto (beta0)", "Phi_1 (AR lag 1)", "Phi_2 (AR lag 6)", "Nu (Shape)")
param_names_m2 <- c("Intercepto (beta0)", "sin_24h (beta1)", "cos_24h (beta2)", 
                    "sin_12h (beta3)", "cos_12h (beta4)", "sin_168h (beta5)", 
                    "cos_168h (beta6)", "sin_8760h (beta7)", "cos_8760h (beta8)", 
                    "Phi_1 (AR lag 1)", "Phi_2 (AR lag 6)", "Nu (Shape)")
param_names_m3 <- c("Intercepto (beta0)", "sin_24h (beta1)", "cos_24h (beta2)", 
                    "sin_12h (beta3)", "cos_12h (beta4)", "sin_168h (beta5)", 
                    "cos_168h (beta6)", "sin_8760h (beta7)", "cos_8760h (beta8)", 
                    "Phi_1 (AR lag 1)", "Phi_2 (AR lag 24)", "Nu (Shape)")

# Calcular as tabelas estatísticas de Wald
stats_m1 <- calc_stats(fit_m1, param_names_m1)
# stats_m2 <- calc_stats(fit_m2, param_names_m2)
# stats_m3 <- calc_stats(fit_m3, param_names_m3)

# Modelo 1 Métricas
log_lik_m1 <- -fit_m1$value
k_m1 <- length(fit_m1$par)
aic_m1 <- 2 * k_m1 - 2 * log_lik_m1
bic_m1 <- k_m1 * log(n) - 2 * log_lik_m1

# Modelo 2 Métricas
# log_lik_m2 <- -fit_m2$value
# k_m2 <- length(fit_m2$par)
# aic_m2 <- 2 * k_m2 - 2 * log_lik_m2
# bic_m2 <- k_m2 * log(n) - 2 * log_lik_m2

# Modelo 3 Métricas
# log_lik_m3 <- -fit_m3$value
# k_m3 <- length(fit_m3$par)
# aic_m3 <- 2 * k_m3 - 2 * log_lik_m3
# bic_m3 <- k_m3 * log(n) - 2 * log_lik_m3

# 8. Extração das séries estimadas e resíduos quantílicos
# Modelo 1
res_m1     <- Like_general(fit_m1$par, y = y, nb = nb_base, np = 2, nq = 0, x = x_base, lags = c(1, 6), ind = 1)
mi_m1      <- res_m1[, 3]
nu_m1      <- fit_m1$par[4]
u_m1       <- pgamma(y, shape = nu_m1, rate = nu_m1 / mi_m1)
u_m1       <- pmax(pmin(u_m1, 1 - 1e-15), 1e-15)
quantilico_m1 <- qnorm(u_m1)

# Modelo 2
# res_m2     <- Like_general(fit_m2$par, y = y, nb = nb_saz, np = 2, nq = 0, x = x_saz, lags = c(1, 6), ind = 1)
# mi_m2      <- res_m2[, 3]
# nu_m2      <- fit_m2$par[length(fit_m2$par)]
# u_m2       <- pgamma(y, shape = nu_m2, rate = nu_m2 / mi_m2)
# u_m2       <- pmax(pmin(u_m2, 1 - 1e-15), 1e-15)
# quantilico_m2 <- qnorm(u_m2)

# Modelo 3
# res_m3     <- Like_general(fit_m3$par, y = y, nb = nb_saz, np = 2, nq = 0, x = x_saz, lags = c(1, 24), ind = 1)
# mi_m3      <- res_m3[, 3]
# nu_m3      <- fit_m3$par[length(fit_m3$par)]
# u_m3       <- pgamma(y, shape = nu_m3, rate = nu_m3 / mi_m3)
# u_m3       <- pmax(pmin(u_m3, 1 - 1e-15), 1e-15)
# quantilico_m3 <- qnorm(u_m3) # Resíduos Quantílicos

# 9. Salvar relatório textual dos resultados
resultados_file <- sprintf("resultados_ajuste_%s.txt", suffix)
sink(resultados_file)
cat("=========================================================\n")
cat("RELATÓRIO DE AJUSTE DO MODELO GLARMA - PM2,5 EAMA11\n")
cat("=========================================================\n\n")

cat("Amostra total:", n, "observações\n\n")

cat("---------------------------------------------------------\n")
cat("1. Modelo 1: Baseline [Apenas Intercepto + AR(1, 6)]\n")
cat("---------------------------------------------------------\n")
cat("Parâmetros Estimados e Significância (Teste de Wald):\n")
print(stats_m1, row.names = FALSE)
cat("\nMétricas:\n")
cat("  Log-Verossimilhança:    ", log_lik_m1, "\n")
cat("  AIC:                    ", aic_m1, "\n")
cat("  BIC:                    ", bic_m1, "\n\n")

# cat("---------------------------------------------------------\n")
# cat("2. Modelo 2: Sazonalidade Completa + AR(1, 6)\n")
# cat("---------------------------------------------------------\n")
# cat("Parâmetros Estimados e Significância (Teste de Wald):\n")
# print(stats_m2, row.names = FALSE)
# cat("\nMétricas:\n")
# cat("  Log-Verossimilhança:    ", log_lik_m2, "\n")
# cat("  AIC:                    ", aic_m2, "\n")
# cat("  BIC:                    ", bic_m2, "\n\n")

# cat("---------------------------------------------------------\n")
# cat("3. Modelo 3: Sazonalidade Completa + AR(1, 24) [MELHOR MODELO]\n")
# cat("---------------------------------------------------------\n")
# cat("Parâmetros Estimados e Significância (Teste de Wald):\n")
# print(stats_m3, row.names = FALSE)
# cat("\nMétricas:\n")
# cat("  Log-Verossimilhança:    ", log_lik_m3, "\n")
# cat("  AIC:                    ", aic_m3, "\n")
# cat("  BIC:                    ", bic_m3, "\n\n")

cat("---------------------------------------------------------\n")
cat("4. Comparação Geral dos Modelos\n")
cat("---------------------------------------------------------\n")
df_comp <- data.frame(
  Modelo = c("M1 (Baseline)"),
  LogLik = c(log_lik_m1),
  AIC = c(aic_m1),
  BIC = c(bic_m1)
)
print(df_comp, row.names = FALSE)
sink()

cat("Resultados textuais exportados para:", resultados_file, "\n")

# 10. Geração de Gráficos Individuais
cat("\n=== Gerando gráficos individuais para a professora ===\n")

# Gráfico 1: Previsões (Previsoes vs Observados)
# png(sprintf("glarma_previsoes_%s.png", suffix), width = 1600, height = 1000, res = 150)
# obs_plot <- 168 # 1 semana de observações para melhor visualização dos padrões diários/semanais
# plot(1:obs_plot, y[1:obs_plot], type = "l", col = "gray60", lwd = 2,
#      xlab = "Tempo (Horas)", ylab = "Concentração de PM2,5 (ug/m3)",
#      main = "Dados Observados vs. Ajuste GLARMA (1 semana)",
#      cex.main = 1.3, cex.lab = 1.1)
# lines(1:obs_plot, mi_m1[1:obs_plot], col = "blue", lwd = 2, lty = 2)
# lines(1:obs_plot, mi_m3[1:obs_plot], col = "red", lwd = 2.5, lty = 1)
# legend("topright", legend = c("PM2,5 Observado", "Modelo 1 (Baseline: Intercepto + AR1,6)", "Modelo 3 (Sazonalidade Completa + AR1,24)"),
#        col = c("gray60", "blue", "red"), lwd = c(2, 2, 2.5), lty = c(1, 2, 1), bty = "n", cex = 0.9)
# dev.off()
# cat(sprintf("Gráfico salvo: glarma_previsoes_%s.png\n", suffix))

# --- MODELO 1: BASELINE (Apenas Intercepto + AR(1, 6)) ---
png(sprintf("acf_residuos_quantilico_modelo_1_AR1_6_%s.png", suffix), width = 1200, height = 800, res = 150)
acf(quantilico_m1, lag.max = 48, main = "ACF dos Resíduos Quantílicos: Modelo 1 (Apenas Intercepto + AR(1, 6))", 
    col = "darkred", lwd = 2, xlab = "Lag (Horas)", ylab = "Autocorrelação")
dev.off()
cat(sprintf("Gráfico salvo: acf_residuos_quantilico_modelo_1_AR1_6_%s.png\n", suffix))

png(sprintf("pacf_residuos_quantilico_modelo_1_AR1_6_%s.png", suffix), width = 1200, height = 800, res = 150)
pacf(quantilico_m1, lag.max = 48, main = "PACF dos Resíduos Quantílicos: Modelo 1 (Apenas Intercepto + AR(1, 6))", 
     col = "darkblue", lwd = 2, xlab = "Lag (Horas)", ylab = "Autocorrelação Parcial")
dev.off()
cat(sprintf("Gráfico salvo: pacf_residuos_quantilico_modelo_1_AR1_6_%s.png\n", suffix))

# --- MODELO 2: SAZONALIDADE COMPLETA + AR(1, 6) ---
# png(sprintf("acf_residuos_quantilico_modelo_2_AR1_6_%s.png", suffix), width = 1200, height = 800, res = 150)
# acf(quantilico_m2, lag.max = 48, main = "ACF dos Resíduos Quantílicos: Modelo 2 (Sazonal + AR(1, 6))", 
#     col = "darkred", lwd = 2, xlab = "Lag (Horas)", ylab = "Autocorrelação")
# dev.off()
# cat(sprintf("Gráfico salvo: acf_residuos_quantilico_modelo_2_AR1_6_%s.png\n", suffix))

# png(sprintf("pacf_residuos_quantilico_modelo_2_AR1_6_%s.png", suffix), width = 1200, height = 800, res = 150)
# pacf(quantilico_m2, lag.max = 48, main = "PACF dos Resíduos Quantílicos: Modelo 2 (Sazonal + AR(1, 6))", 
#      col = "darkblue", lwd = 2, xlab = "Lag (Horas)", ylab = "Autocorrelação Parcial")
# dev.off()
# cat(sprintf("Gráfico salvo: pacf_residuos_quantilico_modelo_2_AR1_6_%s.png\n", suffix))

# --- MODELO 3: SAZONALIDADE COMPLETA + AR(1, 24) ---
# png(sprintf("acf_residuos_quantilico_modelo_3_AR1_24_%s.png", suffix), width = 1200, height = 800, res = 150)
# acf(quantilico_m3, lag.max = 48, main = "ACF dos Resíduos Quantílicos: Modelo 3 (Sazonal + AR(1, 24))", 
#     col = "darkred", lwd = 2, xlab = "Lag (Horas)", ylab = "Autocorrelação")
# dev.off()
# cat(sprintf("Gráfico salvo: acf_residuos_quantilico_modelo_3_AR1_24_%s.png\n", suffix))

# png(sprintf("pacf_residuos_quantilico_modelo_3_AR1_24_%s.png", suffix), width = 1200, height = 800, res = 150)
# pacf(quantilico_m3, lag.max = 48, main = "PACF dos Resíduos Quantílicos: Modelo 3 (Sazonal + AR(1, 24))", 
#      col = "darkblue", lwd = 2, xlab = "Lag (Horas)", ylab = "Autocorrelação Parcial")
# dev.off()
# cat(sprintf("Gráfico salvo: pacf_residuos_quantilico_modelo_3_AR1_24_%s.png\n", suffix))

cat("=== Processamento concluído com sucesso ===\n")
