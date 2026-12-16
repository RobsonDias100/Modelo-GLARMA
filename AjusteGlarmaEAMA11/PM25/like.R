Like <- function(Parametros, y, nb, np, nq, x,ind) {
  
  n     <- length(y)
  b1 <- as.matrix(Parametros[1:nb])
  
  if (np>0) {
    fi <- Parametros[(1+nb):(nb+np)]
  }
  if (nq>0) {
    teta <- Parametros[(nb+np+1):(nb+np+nq)]
  }
  nu <- Parametros[length(Parametros)]
  
  # C lculo de Z, W, mi e Erro dados os par metros fornecidos
  z    <- rep(0, n)
  w    <- rep(0, n)
  mi   <- rep(0, n)
  erro <- rep(0, n)
  
  w[1]    <- x[1,]%*%b1
  mi[1]   <- exp(w[1])
  # Usando Deviance residuals
  #	  if(y[1]==0){erro[1] = (sign(y[1]-mi[1]))*sqrt(2*(mi[1]-y[1]))}
  #        if(y[1]>0){erro[1] = (sign(y[1]-mi[1])*sqrt(2*(y[1]*log(y[1]/mi[1]+0.0001)-(y[1]-mi[1]))))} 
  # Usando residuos de Pearson
  #erro[1] <- (y[1] - mi[1])/(mi[1]^lamb)
  erro[1] <- (y[1] - mi[1])/(mi[1])
  L <- nu*log(nu/mi[1]) - lgamma(nu) +(nu-1)*log(y[1]) - (nu/mi[1])*y[1]
  
  for (t in 2:6) {
    
    z[t] = fi[1]*(z[t-1] + erro[t-1]) 	
    w[t]    <- x[t,]%*%b1 + z[t]
    mi[t]   <- exp(w[t])
    # Usando Deviance residuals
    #	  if(y[t]==0){erro[t] = (sign(y[t]-mi[t]))*sqrt(2*(mi[t]-y[t]))}
    #        if(y[t]>0){erro[t] = (sign(y[t]-mi[t])*sqrt(2*(y[t]*log(y[t]/mi[t]+0.0001)-(y[t]-mi[t]))))} 
    # Usando residuos de Pearson
    erro[t] <- (y[t] - mi[t])/(mi[t])
    L <- L + nu*log(nu/mi[t]) - lgamma(nu) +(nu-1)*log(y[t]) - (nu/mi[t])*y[t]
  }
  
  
  for (t in 7:n) {
    
    z[t] = fi[1]*(z[t-1] + erro[t-1]) + fi[2]*(z[t-6] + erro[t-6])
    w[t]    <- x[t,]%*%b1 + z[t]
    mi[t]   <- exp(w[t])
    # Usando Deviance residuals
    #	  if(y[t]==0){erro[t] = (sign(y[t]-mi[t]))*sqrt(2*(mi[t]-y[t]))}
    #        if(y[t]>0){erro[t] = (sign(y[t]-mi[t])*sqrt(2*(y[t]*log(y[t]/mi[t]+0.0001)-(y[t]-mi[t]))))} 
    # Usando residuos de Pearson
    erro[t] <- (y[t] - mi[t])/(mi[t])
    L <- L + nu*log(nu/mi[t]) - lgamma(nu) +(nu-1)*log(y[t]) - (nu/mi[t])*y[t]
  }
  
  
  L=L*(-1)
  valores = cbind(erro,z,mi)
  if(ind==0){
    if(!is.finite(L)){return(1e10)}
    return(L)
  }
  
  if(ind==1){return(valores)}
  
  
  #valores = cbind(L, NL)
  #return(valores)
  
} # Fim da funcao