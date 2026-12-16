# like_general.R
# Função de verossimilhança genérica para modelo GLARMA Gama com lags arbitrários

Like_general <- function(Parametros, y, nb, np, nq, x, lags, ind) {
  n  <- length(y)
  b1 <- as.matrix(Parametros[1:nb])
  fi <- Parametros[(1+nb):(nb+np)]
  nu <- Parametros[length(Parametros)]
  
  # Salvaguarda para parâmetro de forma positivo
  if (nu <= 0) {
    if (ind == 0) return(1e10)
    return(NULL)
  }
  
  z    <- rep(0, n)
  w    <- rep(0, n)
  mi   <- rep(0, n)
  erro <- rep(0, n)
  
  w[1]    <- x[1, ] %*% b1
  mi[1]   <- exp(w[1])
  erro[1] <- (y[1] - mi[1]) / mi[1]
  
  # Log-verossimilhança da distribuição Gama para t = 1
  L <- nu * log(nu / mi[1]) - lgamma(nu) + (nu - 1) * log(y[1]) - (nu / mi[1]) * y[1]
  
  for (t in 2:n) {
    # Componente autorregressiva generalizada para lags arbitrários
    z_t <- 0
    for (j in 1:np) {
      lag_j <- lags[j]
      if (t > lag_j) {
        z_t <- z_t + fi[j] * (z[t - lag_j] + erro[t - lag_j])
      }
    }
    z[t] <- z_t
    
    w[t]    <- x[t, ] %*% b1 + z[t]
    mi[t]   <- exp(w[t])
    erro[t] <- (y[t] - mi[t]) / mi[t]
    
    L <- L + nu * log(nu / mi[t]) - lgamma(nu) + (nu - 1) * log(y[t]) - (nu / mi[t]) * y[t]
  }
  
  L <- L * (-1)
  
  if (ind == 0) {
    if (!is.finite(L)) return(1e10)
    return(L)
  }
  
  valores <- cbind(erro, z, mi)
  return(valores)
}
