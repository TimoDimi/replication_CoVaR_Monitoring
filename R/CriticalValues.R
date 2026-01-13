Critical_values <- function(m, n, K, alpha, beta, B, iota, a, parallel=TRUE, core.max=Inf){    
  # Calculate sequence of finite-sample detectors
  # 0. Preliminaries
  source("R/Detectors.R", local=TRUE)
  source("R/mu.R",        local=TRUE)
  
  library(tidyverse)
  library(foreach)
  library(doParallel)
  
  # Calculate the different mu's
  musigma_VaR_list <- musigma_CoVaR_fct(m=m, p=(1-beta), reps=10^5)
  musigma_CoVaR_list <- musigma_CoVaR_fct(m=m, p=(1-beta)*(1-alpha), reps=10^5)
  musigma_CoES_list <- musigma_CoES_fct(m=m, alpha=alpha, beta=beta, reps=10^5)
  musigma_MES_list <- musigma_CoES_fct(m=m, alpha=0, beta=beta, reps=10^5)
  
  # Carries out steps 1-3 of Algorithms 1 and 2
  sup.RM.MCS <- function(){
    # Step 1
    U.1 <- runif(n)
    U.2 <- runif(n)
    
    # Step 2
    I      <- 1*(U.1 > beta)
    I.1    <- 1*(U.1 > beta)*(U.2 > alpha)
    H      <- ( 1*(U.1 > beta)*(U.2 > alpha) ) * (U.2 - alpha)/(1 - alpha)
    H.alpha.0 <- ( 1*(U.1 > beta) ) * U.2
    
    # Step 3: Compute sup of the detectors for ...
    # ... VaR:
    VaR_Detector_list <- CoVaR_Detector(I=I, m=m, n=n, p=(1-beta), musigma_CoVaR=musigma_VaR_list)
    sup_VaR_detector <- max(a * VaR_Detector_list$Det_UC + (1-a) * VaR_Detector_list$Det_IID)

    # ... CoVaR:
    CoVaR_Detector_list <- CoVaR_Detector(I=I.1, m=m, n=n, p=(1-alpha)*(1-beta), musigma_CoVaR=musigma_CoVaR_list)
    sup_CoVaR_detector <- max(a * CoVaR_Detector_list$Det_UC + (1-a) * CoVaR_Detector_list$Det_IID)
    
    # ... CoES:
    CoES_Detector_list <- CoES_Detector(H=H, m=m, n=n, alpha=alpha, beta=beta, musigma_CoES=musigma_CoES_list)
    sup_CoES_detector <- max(a * CoES_Detector_list$Det_UC + (1-a) * CoES_Detector_list$Det_IID)
    
    # ... MES:
    MES_Detector_list <- CoES_Detector(H=H.alpha.0, m=m, n=n, alpha=0, beta=beta, musigma_CoES=musigma_MES_list)
    sup_MES_detector <- max(a * MES_Detector_list$Det_UC + (1-a) * MES_Detector_list$Det_IID)
    
    return( c(sup_VaR_detector, sup_CoVaR_detector, sup_CoES_detector, sup_MES_detector) )
  }
  
  
  
  # Either parallel or not
  if (parallel==TRUE){
    doParallel::registerDoParallel(min(parallel::detectCores()-1, core.max))
    sup <- foreach::foreach(b = 1:B, .combine = rbind) %dopar% sup.RM.MCS()
    doParallel::stopImplicitCluster()
  } else {
    sup <- foreach::foreach(b = 1:B, .combine = rbind) %do% sup.RM.MCS()
  }
  
  sup.VaR.MCS   <- as.numeric( sup[, 1] )
  sup.CoVaR.MCS <- as.numeric( sup[, 2] )
  sup.CoES.MCS  <- as.numeric( sup[, 3] )
  sup.MES.MCS   <- as.numeric( sup[, 4] )
  
  # Step 4: (1-nu)-quantiles of sup Measure_{MCS}(T)
  nu.grid    <- seq.int(0, 1, by=0.0001)
  c.nu.VaR   <- quantile( sup.VaR.MCS, probs = 1-nu.grid )
  c.nu.CoVaR <- quantile( sup.CoVaR.MCS, probs = 1-nu.grid )
  c.nu.CoES  <- quantile( sup.CoES.MCS, probs = 1-nu.grid )
  c.nu.MES   <- quantile( sup.MES.MCS, probs = 1-nu.grid )
  
  
  # Step 5 (i): For CoVaR monitoring
  cv.help <- numeric( length(nu.grid) )
  for(i in 1:length(nu.grid)){
    cv.help[i] <- mean( 1*(sup.VaR.MCS >= c.nu.VaR[i]) ) + K * mean( 1*(sup.CoVaR.MCS >= c.nu.CoVaR[i]) ) -
      K * mean( 1*(sup.CoVaR.MCS >= c.nu.CoVaR[i])*(sup.VaR.MCS >= c.nu.VaR[i]) )
  }
  target.index <- which.min( abs(cv.help - iota) )
  c.iota.VaR.V <- c.nu.VaR[target.index]
  c.iota.CoVaR <- c.nu.CoVaR[target.index]
  
  # Step 5 (ii): For CoES monitoring
  cv.help <- numeric( length(nu.grid) )
  for(i in 1:length(nu.grid)){
    cv.help[i] <- mean( 1*(sup.VaR.MCS >= c.nu.VaR[i]) ) + K * mean( 1*(sup.CoES.MCS >= c.nu.CoES[i]) ) -
      K * mean( 1*(sup.CoES.MCS >= c.nu.CoES[i])*(sup.VaR.MCS >= c.nu.VaR[i]) )
  }
  target.index <- which.min( abs(cv.help - iota) )
  c.iota.VaR.E <- c.nu.VaR[target.index]
  c.iota.CoES  <- c.nu.CoES[target.index]
  
  # Step 5 (iii): For MES monitoring
  cv.help <- numeric( length(nu.grid) )
  for(i in 1:length(nu.grid)){
    cv.help[i] <- mean( 1*(sup.VaR.MCS >= c.nu.VaR[i]) ) + K * mean( 1*(sup.MES.MCS >= c.nu.MES[i]) ) -
      K * mean( 1*(sup.MES.MCS >= c.nu.MES[i])*(sup.VaR.MCS >= c.nu.VaR[i]) )
  }
  target.index <- which.min( abs(cv.help - iota) )
  c.iota.VaR.M <- c.nu.VaR[target.index]
  c.iota.MES   <- c.nu.MES[target.index]
  
  
  # Step 5 (iv): For Reverse CoVaR monitoring
  cv.help <- numeric( length(nu.grid) )
  for(i in 1:length(nu.grid)){
    cv.help[i] <- mean( 1*(sup.VaR.MCS >= c.nu.VaR[i] | sup.CoVaR.MCS >= c.nu.CoVaR[i]) ) 
  }
  target.index <- which.min( abs(cv.help - iota/K) )
  c.iota.VaR.CRev <- c.nu.VaR[target.index]
  c.iota.CoVaR.Rev <- c.nu.CoVaR[target.index]
  

  return(data.frame(SysRisk = c("CoVaR", "CoES", "MES", "CoVaR_Reverse"),
                    c_VaR = c(c.iota.VaR.V, c.iota.VaR.E, c.iota.VaR.M, c.iota.VaR.CRev),
                    c_SysRisk = c(c.iota.CoVaR, c.iota.CoES, c.iota.MES, c.iota.CoVaR.Rev),
                    mu_VaR_UC = musigma_VaR_list$mu_UC,
                    sd_VaR_UC = musigma_VaR_list$sd_UC,
                    mu_VaR_IID = musigma_VaR_list$mu_IID,
                    sd_VaR_IID = musigma_VaR_list$sd_IID,
                    mu_SysRisk_UC = c(musigma_CoVaR_list$mu_UC, musigma_CoES_list$mu_UC, musigma_MES_list$mu_UC, musigma_CoVaR_list$mu_UC),
                    sd_SysRisk_UC = c(musigma_CoVaR_list$sd_UC, musigma_CoES_list$sd_UC, musigma_MES_list$sd_UC, musigma_CoVaR_list$sd_UC),
                    mu_SysRisk_IID = c(musigma_CoVaR_list$mu_IID, musigma_CoES_list$mu_IID, musigma_MES_list$mu_IID, musigma_CoVaR_list$mu_IID),
                    sd_SysRisk_IID = c(musigma_CoVaR_list$sd_IID, musigma_CoES_list$sd_IID, musigma_MES_list$sd_IID, musigma_CoVaR_list$sd_IID),
                    alpha=c(alpha,alpha,0,alpha),
                    beta=beta,
                    n=n,
                    m=m,
                    K=K,
                    iota=iota,
                    B=B,
                    a=a))
}


