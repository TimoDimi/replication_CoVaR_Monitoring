#============================================================
# Simulate DCC-GARCH(1,1) process with t-innovations
# ===========================================================

# Inputs: 
# GARCH.coef.pre  = pre-break GARCH parameters (3x1)
# GARCH.coef.post = post-break GARCH parameters (3x1)
# DCC.coef.pre    = (2x1) DCC coefficients (pre-break)
# DCC.coef.post   = (2x1) DCC coefficients (post-break)
# nu              = degrees of freedom of innovations
# rho.si          = unconditional correlation of scaled innovations, i.e., the off-diagonal elements of Q.bar in the notation of the paper 
# K               = dimensionality K in the notation of the paper
# n               = sample size
# t.ast           = break point (in 1,...,n)
# ntrans          = length of burn-in period


DCC.GARCH.t.sim <- function(GARCH.coef.pre, GARCH.coef.post,  
                            DCC.coef.pre, DCC.coef.post, 
                            break_in_X=FALSE,
                            nu, 
                            Q.bar, 
                            K, n, t.ast, n.trans=100){
  
  m          <- n + n.trans
  # sigma      <- (nu - 2) / nu * diag(1, K+1) # 
  # eps        <- mvtnorm::rmvt(m, sigma, df = nu)  # t_{nu}-variables with unit variance and zero correlation
  
  DCC.coef   <- suppressWarnings( cbind( matrix(DCC.coef.pre, nrow=2, ncol=n.trans + t.ast), 
                                         matrix(DCC.coef.post, nrow=2, ncol=n-t.ast+1) ) )       # unify DCC coefficients
  GARCH.coef <- suppressWarnings( cbind( matrix(GARCH.coef.pre, nrow=3, ncol=n.trans + t.ast), 
                                         matrix(GARCH.coef.post, nrow=3, ncol=n-t.ast+1) ) )   # unify GARCH coefficients
  
  
  # 1. DCC-GARCH(1,1) process
  Y             <- matrix(0, nrow=K+1, ncol=m)         # initializes vector for observations
  eps           <- matrix(0, nrow=K+1, ncol=m)         # initializes vector for innovations
  sigma.sq      <- matrix(0, nrow=K+1, ncol=m)         # initializes vector for volatilities
  
  Y[, 1]        <- rnorm(K+1)                          # start value
  eps[, 1]      <- rnorm(K+1)                          # start value
  sigma.sq[, 1] <- rnorm(K+1)^2                        # start value
  # Q.bar         <- rho.si + diag(1, K+1) - diag(rho.si, K+1) # unconditional correlation matrix Q.bar of scaled innovations (=S in the notation of Engle, 2002)
  Q.t           <- Q.bar                               # initialize Q.t matrix from DCC recursion
  for(i in 2 : m){
    sigma.sq[, i] <- GARCH.coef[1, i] + GARCH.coef[2, i] * Y[, i-1]^2 + GARCH.coef[3, i] * sigma.sq[, i-1]       # standard univariate GARCH(1,1)
    if (break_in_X==FALSE){  sigma.sq[1, i]<- GARCH.coef.pre[1] + GARCH.coef.pre[2] * Y[1, i-1]^2 + GARCH.coef.pre[3] * sigma.sq[1, i-1] } # volatility for X_t without break
    
    D.t           <- diag( sqrt( sigma.sq[, i] ) )     # [Eng02, Eqn. (13)]
    
    Q.t           <- (1 - DCC.coef[1, i] - DCC.coef[2, i]) * Q.bar + 
                        DCC.coef[1, i] * (eps[, i-1] %*% t(eps[, i-1]) ) +
                        DCC.coef[2, i] * Q.t           # [Eng02, Eqn. (23)] DCC recursion
    
    R.t           <- diag( diag(Q.t)^(-1/2) ) %*% Q.t %*% 
                        diag( diag(Q.t)^(-1/2) )       # [Eng02, Two lines below Eqn. (25)]

    eps[, i] <- mvtnorm::rmvt(n=1, sigma = (nu-2)/nu * R.t, df = nu )   # Error terms with covariance matrix (!) R.t and DoF nu
    
    Y[, i]        <- D.t %*% eps[, i]                                          # actual observations
  }
  
  return( Y[, (n.trans + 1) : m] )
}


############
### TEST ###
############

# library( copula )
# library( rmgarch )
# ts <- DCC.GARCH.t.sim(GARCH.coef.pre = c(0.1, 0.1, 0.85), GARCH.coef.post = c(0.1, 0.1, 0.85),  
#                       DCC.coef.pre = c(0.1, 0.7), DCC.coef.post = c(0.1, 0.7), 
#                       nu=5, rho.si = 0.5,
#                       K=10, n=2000, t.ast=200, n.trans=100)
# GARCH.coef.pre = c(0.1, 0.1, 0.85); GARCH.coef.post = c(0.1, 0.1, 0.85)
# DCC.coef.pre = c(0.1, 0.7); DCC.coef.post = c(0.1, 0.7)
# nu=5; rho.si = 0.5
# K=1; n=1000; t.ast=200; n.trans=100
# 
# 
# 
# garch11.spec = ugarchspec(mean.model = list(armaOrder = c(0,0), include.mean=FALSE), 
#                           variance.model = list(garchOrder = c(1,1), 
#                                                 model = "sGARCH"), 
#                           distribution.model = "norm")
# 
# # dcc specification - GARCH(1,1) for conditional correlations
# dcc.garch11.spec = dccspec(uspec = multispec( replicate(11, garch11.spec) ), 
#                            dccOrder = c(1,1), 
#                            distribution = "mvt")
# 
# dcc.fit = dccfit(dcc.garch11.spec, data = t(ts),
#                  fit.control = list(eval.se = FALSE, stationarity = TRUE, scale = FALSE))
# 
# 



DCC.GARCH.t.Forecast <- function(Y,
                                 GARCH.coef,
                                 DCC.coef,
                                 nu, 
                                 Q.bar){
  
  # Dimensions
  n <- dim(Y)[1]
  K <- dim(Y)[2] - 1
  
  # 1. DCC-GARCH(1,1) process
  eps           <- matrix(0, nrow=n, ncol=K+1)         # initializes vector for innovations
  sigma.sq      <- matrix(0, nrow=n, ncol=K+1)         # initializes vector for volatilities
  D.t           <- array(0, dim=c(K+1, K+1, n))         # initializes vector for volatilities
  Q.t           <- array(0, dim=c(K+1, K+1, n))         # initializes vector for volatilities
  R.t           <- array(0, dim=c(K+1, K+1, n))         # initializes vector for volatilities
  H.t           <- array(0, dim=c(K+1, K+1, n))         # initializes vector for volatilities
  
  sigma.sq[1,] <- rnorm(K+1)^2                        # arbitrary starting value
  eps[1,]      <- Y[1,] / sqrt(sigma.sq[1,])        # implied starting value
  # Q.bar <- rho.si + diag(1, K+1) - diag(rho.si, K+1) # unconditional correlation matrix Q.bar of scaled innovations (=S in the notation of Engle, 2002)
  Q.t[,,1] <- Q.bar                               # initialize Q.t matrix from DCC recursion
  for(i in 2:n){
    # Univariate stuff
    sigma.sq[i,] <- GARCH.coef[1] + GARCH.coef[2] * Y[i-1,]^2 + GARCH.coef[3] * sigma.sq[i-1,]       # standard univariate GARCH(1,1)
    D.t[,,i] <- diag( sqrt( sigma.sq[i,] ) )     # [Eng02, Eqn. (13)]
    eps[i,] <- solve(D.t[,,i]) %*% Y[i,]
    
    # Q matrix 
    Q.t[,,i] <- (1 - DCC.coef[1] - DCC.coef[2]) * Q.bar +  DCC.coef[1] * (eps[i-1,] %*% t(eps[i-1,]) ) + DCC.coef[2] * Q.t[,,i-1]           # [Eng02, Eqn. (23)] DCC recursion
    
    # Conditional correlation matrix
    R.t[,,i] <- diag( diag(Q.t[,,i])^(-1/2) ) %*% Q.t[,,i] %*% diag( diag(Q.t[,,i])^(-1/2) )       # [Eng02, Two lines below Eqn. (25)]
    
    # Conditional covariance matrix
    H.t[,,i] <- D.t[,,i] %*% R.t[,,i] %*% D.t[,,i]
  }
  
  return(list(D.t=D.t, Q.t=Q.t, R.t=R.t, H.t=H.t))
}



