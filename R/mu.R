# ===========================================================
# Calculate mu.uc for VaR and CoVaR detectors
# ===========================================================


musigma_CoVaR_fct <- function(m, p, reps=10^5){
  Det_UC <- Det_IID <- numeric(reps)
  for(rep in 1:reps){
    U <- runif(m)
    I <- 1*(U <= p)
    
    # UC detector
    Det_UC[rep] <- abs(mean(I) - p)
    
    # IID detector
    t_i <- which(I  == 1)
    if((length(t_i) > 0) && (length(t_i) < m)){   # otherwise if length(t_i)==0 or ==m, there are no/all violations s.t. Detector=0
      d_i <- diff(c(0, t_i))          # duration between exceedances
      S <- length(t_i)              # number of (Co)VaR violations in moving window
      Det_IID[rep] <- (1 / S^2) * 2 * sum( as.numeric(dist(d_i, method = "manhattan")) ) / (2 * mean(d_i)) # Gini coefficient
    }
  }
  
  mu_UC <- mean(Det_UC)
  sd_UC <- sd(Det_UC)
  
  mu_IID <- mean(Det_IID)
  sd_IID  <- sd(Det_IID)
  
  return(list(mu_UC=mu_UC, sd_UC=sd_UC,
              mu_IID=mu_IID, sd_IID=sd_IID))
}


musigma_CoES_fct <- function(m, alpha, beta, reps=10^5){
  kernel <- function(z) {sin(pi*z)/(pi*z)}
  
  Det_UC <- Det_IID <- numeric(reps)
  for(rep in 1:reps){
    U1 <- runif(m)
    U2 <- runif(m)
    H <- ( 1*(U1 > beta)*(U2 > alpha) ) * (U2 - alpha)/(1 - alpha)
    
    Det_UC[rep] <- KS.stat(H, alpha, beta)
    
    if (sd(H) != 0){ # If H is constant (0), no evidence, so detector is equals 0
      ACF_obj <- stats::acf(H, lag.max = m-1, , plot = FALSE)
      ACF_values <- ACF_obj$acf[-1,1,1]
      Det_IID[rep] <- m * sum(kernel( (1:(m-1)) / log(2:m) )^2 * ACF_values^2)
    }
  }
  
  mu_UC <- mean(Det_UC, na.rm=T)
  sd_UC <- sd(Det_UC, na.rm=T)
  
  mu_IID <- mean(Det_IID, na.rm=T)
  sd_IID <- sd(Det_IID, na.rm=T)
  
  return(list(mu_UC=mu_UC, sd_UC=sd_UC,
              mu_IID=mu_IID, sd_IID=sd_IID))
}




# ===========================================================
# cdf H from Proposition 1
# ===========================================================

# Inputs: 
# x: argument of function
# alpha, beta: risk levels

H.cdf <- function(x, alpha, beta){
  H.x <- ( x*(1-alpha) + alpha ) * (1-beta) + beta
  return( H.x )
}


# ===========================================================
# Computes Kolmogorov-Smirnov test statistic
# ===========================================================

# Inputs: 
# H:           sequence of H variables
# alpha, beta: risk levels

KS.stat <- function(H, alpha, beta){
  F.x    <- ecdf(H)
  x.i    <- sort(H)
  max.1  <- max( abs( F.x(x.i) - H.cdf(x.i, alpha, beta) ) )
  max.2  <- max( abs( c(sum(x.i == 0) / length(x.i), F.x(x.i[-length(x.i)])) - H.cdf(x.i, alpha, beta) ) )
  KS     <- max(max.1, max.2)
  
  return( KS )
}


