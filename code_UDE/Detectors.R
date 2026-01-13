
CoVaR_Detector <- function(I, m, n, p, musigma_CoVaR){    # Calculate sequence of finite-sample detectors

  # UC detector
  I_cummean <- zoo::rollapply(I, width = m, FUN = mean, align = "right", fill = NULL)
  Det_UC <- (abs(I_cummean - p) - musigma_CoVaR$mu_UC ) / musigma_CoVaR$sd_UC   # Calculate and standardize the detector
  
  # IID detector
  Det_IID <- numeric(n-m+1)
  for(t in m:n){
    I_t <- I[(t-m+1):t]
    t_i <- which(I_t  == 1)
    if((length(t_i) > 0) && (length(t_i) < m)){   # otherwise if length(t_i)==0 or ==m, there are no/all violations s.t. Detector=0
      d_i <- diff(c(0, t_i))          # duration between exceedances
      S <- length(t_i)              # number of (Co)VaR violations in moving window
      Det_IID[t-m+1] <- (1 / S^2) * 2 * sum( as.numeric(dist(d_i, method = "manhattan")) ) / (2 * mean(d_i)) # Gini coefficient
    }
  }
  
  # Standardize the detector
  Det_IID <- (Det_IID - musigma_CoVaR$mu_IID ) / musigma_CoVaR$sd_IID
  
  return(list(Det_UC=Det_UC, Det_IID=Det_IID))
}




CoES_Detector <- function(H, m, n, alpha, beta, musigma_CoES){    # Calculate sequence of finite-sample detectors
  
  kernel <- function(z) {sin(pi*z)/(pi*z)}
  
  Det_UC <- Det_IID <- numeric(n-m+1)
  for(t in m:n){
    Ht <- H[(t-m+1):t]
    Det_UC[t-m+1] <- KS.stat(Ht, alpha, beta)
    
    if (sd(Ht) != 0){ # If H is constant (0), no evidence, so detector is equals 0
      ACF_obj <- stats::acf(Ht, lag.max = m-1, , plot = FALSE)
      ACF_values <- ACF_obj$acf[-1,1,1]
      Det_IID[t-m+1] <- m * sum(kernel( (1:(m-1)) / log(2:m) )^2 * ACF_values^2)
    }
  }
  
  # Standardize the detectors
  Det_UC <- (Det_UC - musigma_CoES$mu_UC ) / musigma_CoES$sd_UC
  Det_IID <- (Det_IID - musigma_CoES$mu_IID ) / musigma_CoES$sd_IID
  
  return(list(Det_UC=Det_UC, Det_IID=Det_IID))
}  

