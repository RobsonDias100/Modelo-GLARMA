Like_AR1 <- function(Parametros, y, x, ind = 0){
  
  n <- length(y)
  
  beta <- Parametros[1]
  phi  <- Parametros[2]
  nu   <- Parametros[3]
  
  z    <- rep(0,n)
  w    <- rep(0,n)
  mi   <- rep(0,n)
  erro <- rep(0,n)
  
  w[1]  <- x[1,] * beta
  mi[1] <- exp(w[1])
  
  erro[1] <- (y[1]-mi[1])/mi[1]
  
  L <- nu*log(nu/mi[1]) -
    lgamma(nu) +
    (nu-1)*log(y[1]) -
    (nu/mi[1])*y[1]
  
  for(t in 2:n){
    
    z[t] <- phi*(z[t-1] + erro[t-1])
    
    w[t]  <- x[t,]*beta + z[t]
    
    mi[t] <- exp(w[t])
    
    erro[t] <- (y[t]-mi[t])/mi[t]
    
    L <- L +
      nu*log(nu/mi[t]) -
      lgamma(nu) +
      (nu-1)*log(y[t]) -
      (nu/mi[t])*y[t]
  }
  
  if(ind==0){
    val <- -L
    if(!is.finite(val)){return(1e10)}
    return(val)
  }
  
  if(ind==1){
    return(cbind(erro,z,mi))
  }
}