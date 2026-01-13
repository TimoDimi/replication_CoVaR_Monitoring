#============================================================
# Estimate CoVaR and CoES Violation sequences for a multivariate t-distribution (e.g., from a DCC-GARCH(1,1) process with t-innovations)
# ===========================================================

# Inputs: 
# data_OOS     = (n) x (K+1)-matrix of out-of-sample log-losses used for evaluation 
# R.t          = (K+1) x (K+1) x (n) array of correlation matrices 
# D.t          = (K+1) x (n) array of volatilities 
# nu           = (K+1) vector of DoF of the multivariate t-distribution
# alpha        = quantile for X2 | X1 > VaR_beta
# beta         = quantile level for X1 (defines the VaR threshold)


ViolSeq_tDist <- function(data_OOS, R.t, D.t, nu, alpha, beta){
  
  K     <- ncol(data_OOS) - 1
  n     <- nrow(data_OOS)
  
  # Compute the VaR and Rev Var forecasts
  VaR_FC <- D.t[1,] / sqrt(nu[1]/(nu[1]-2)) * qt(beta, df=nu[1]) # Divide by sd as D.t is the sqrt(variance) at qt has variance nu/(nu-2)
  VaR_Rev_FC <- array(0, dim = c(K, n))
  for(k in 1:K){
    VaR_Rev_FC[k,] <- D.t[k+1,] / sqrt(nu[k+1]/(nu[k+1]-2)) * qt(beta, df=nu[k+1])
  }
  
  # Compute covariance matrices and the CoVaR and Rev CoVaR forecasts (plus xi value)
  D.t.array <- array(0, dim = c(K+1, K+1, n))
  H.t.array <- array(0, dim = c(K+1, K+1, n))
  CoVaR_FC <- array(0, dim = c(K, n))
  CoVaR_Rev_FC <- array(0, dim = c(K, n))
  xi <- matrix(NA, nrow=K, ncol=n)
  for (i in 1:n) {
    diag(D.t.array[,,i]) <- D.t[, i]
    H.t.array[,,i] <- D.t.array[,,i] %*% R.t[,,i] %*% D.t.array[,,i]
    
    for(k in 1:K){
      CoVaR_FC[k,i] <- CoVaR.true.t(alpha=alpha, beta=beta, nu=nu[k+1], H=H.t.array[c(1,k+1),c(1,k+1),i])
      CoVaR_Rev_FC[k,i] <- CoVaR.true.t(alpha=alpha, beta=beta, nu=nu[1], H=H.t.array[c(k+1,1),c(k+1,1),i])
      
      # Compute the xi for the cumulative CoVaR detector for the CoES
      xi[k,i] <- 1/(1-beta) * mvtnorm::pmvt(lower=c(VaR_FC[i], data_OOS[i,k+1]),
                                            upper=c(Inf, Inf), 
                                            df=nu[k+1], 
                                            sigma=(nu[k+1] - 2) / nu[k+1] * H.t.array[c(1,k+1),c(1,k+1),i])
    }
  }
  
  # Indicator sequences
  I_VaR <- 1 * (data_OOS[,1] > VaR_FC)
  
  I_CoVaR <- matrix(NA, nrow=K, ncol=n)
  H_CoES <- matrix(NA, nrow=K, ncol=n)
  H_MES <- matrix(NA, nrow=K, ncol=n)
  I_VaR_Rev <- matrix(NA, nrow=K, ncol=n)
  I_CoVaR_Rev <- matrix(NA, nrow=K, ncol=n)
  for(k in 1:K){
    I_CoVaR[k,] <- 1 * I_VaR * (data_OOS[,k+1] > CoVaR_FC[k,])
    H_CoES[k,] <- I_VaR/(1-alpha) * (xi[k,] > alpha) * (xi[k,] - alpha)
    H_MES[k,] <- I_VaR * xi[k,]
    
    I_VaR_Rev[k,] <- 1 * (data_OOS[,k+1] > VaR_Rev_FC[k,])
    I_CoVaR_Rev[k,] <- 1 * I_VaR_Rev[k,] * (data_OOS[,1] > CoVaR_Rev_FC[k,])
  }
  
  return(
    list(I_VaR = I_VaR, 
         I_CoVaR = I_CoVaR,
         H_CoES = H_CoES,
         H_MES = H_MES,
         I_VaR_Rev = I_VaR_Rev,
         I_CoVaR_Rev = I_CoVaR_Rev)
  )
}



CoVaR.true.t <- function(alpha, beta, nu, H){
  root.CoVaR.t <- function(x){
    sigma <-  (nu - 2) / nu * H
    sd.wt <- sqrt(nu / (nu-2) )
    VaR   <- qt(p = beta, df = nu) / sd.wt * sqrt( H[1,1] )
    prob  <- mvtnorm::pmvt(lower=c(VaR, x), upper=c(Inf, Inf), df=nu, sigma=sigma)
    
    return( prob - (1-alpha) * (1-beta) )
  }
  uniroot(root.CoVaR.t, interval = c(0, 10), extendInt = "yes")$root
}

