

SysRisk_Monitoring <- function(I_VaR, I_CoVaR, H_CoES=NA, H_MES=NA, dates=NULL, asset_names=NULL,
                               iota=0.05, m, alpha, beta, risk_measures=c("CoVaR"), a=0.5,
                               critical_values=NULL, B=1000, parallel_CV=TRUE) {
  
  n <- dim(I_CoVaR)[2]
  K <-  dim(I_CoVaR)[1] 
  
  # asset names
  if (is.null(asset_names)){
    asset_names <- paste(0:K) 
  }
  
  # Check whether CoVaR or Reversed CoVaR is used
  if (!is.matrix(I_VaR)){
    CoVaR_type <- "CoVaR"
  } else if (dim(as.matrix(I_VaR))[1] == K){
    CoVaR_type <- "Reverse_CoVaR"
  } else {
    error("Incorrect dimension of I_VaR. Must be either a vector or of the same dimension than I_CoVaR")
  }
    
  if (is.null(dates)){
    dates <- as_date(1:n)
  }
  
  if (is.null(critical_values)){
    critical_values <- Critical_values(m=m, n=n, K=K, alpha=alpha, beta=beta, B=B, iota=iota, a=a, parallel=parallel_CV) %>%
      arrange(SysRisk)
  } 
  
  
  cv_CoVaR <- critical_values %>% filter(SysRisk=="CoVaR")
  cv_CoVaR_Rev <- critical_values %>% filter(SysRisk=="CoVaR_Reverse")
  cv_CoES <- critical_values %>% filter(SysRisk=="CoES")
  cv_MES <- critical_values %>% filter(SysRisk=="MES")
  
  musigma_VaR_list <- list(mu_UC=as.numeric(cv_CoVaR[1,"mu_VaR_UC"]), 
                           sd_UC=as.numeric(cv_CoVaR[1,"sd_VaR_UC"]), 
                           mu_IID=as.numeric(cv_CoVaR[1,"mu_VaR_IID"]), 
                           sd_IID=as.numeric(cv_CoVaR[1,"sd_VaR_IID"]))
  
  musigma_CoVaR_list <- list(mu_UC=as.numeric(cv_CoVaR[1,"mu_SysRisk_UC"]), 
                             sd_UC=as.numeric(cv_CoVaR[1,"sd_SysRisk_UC"]),
                             mu_IID=as.numeric(cv_CoVaR[1,"mu_SysRisk_IID"]), 
                             sd_IID=as.numeric(cv_CoVaR[1,"sd_SysRisk_IID"]))
  
  musigma_CoES_list <- list(mu_UC=as.numeric(cv_CoES[1,"mu_SysRisk_UC"]), 
                            sd_UC=as.numeric(cv_CoES[1,"sd_SysRisk_UC"]), 
                            mu_IID=as.numeric(cv_CoES[1,"mu_SysRisk_IID"]), 
                            sd_IID=as.numeric(cv_CoES[1,"sd_SysRisk_IID"]))
  
  musigma_MES_list <- list(mu_UC=as.numeric(cv_MES[1,"mu_SysRisk_UC"]), 
                           sd_UC=as.numeric(cv_MES[1,"sd_SysRisk_UC"]), 
                           mu_IID=as.numeric(cv_MES[1,"mu_SysRisk_IID"]), 
                           sd_IID=as.numeric(cv_MES[1,"sd_SysRisk_IID"]))
  
  # Case classical CoVaR
  if (CoVaR_type == "CoVaR"){
    # Compute VaR, CoVaR and CoES (MES for alpha=0) detector values
    VaR_Detector_list <- CoVaR_Detector(I=I_VaR, m=m, n=n, p=(1-beta), musigma_CoVaR=musigma_VaR_list)
    VaR_detector <- a * VaR_Detector_list$Det_UC + (1-a) * VaR_Detector_list$Det_IID

    
    CoVaR_detector <- CoES_detector <- MES_detector <- matrix(NA, nrow=n-m+1, ncol=K)
    # Loop over all assets K
    for (k in 1:K){
      # Always check the CoVaR, otherwise it does not make a lot of sense...
      CoVaR_Detector_list <- CoVaR_Detector(I=as.numeric(I_CoVaR[k,]), m=m, n=n, p=(1-alpha)*(1-beta), musigma_CoVaR=musigma_CoVaR_list)
      CoVaR_detector[,k] <- a * CoVaR_Detector_list$Det_UC + (1-a) * CoVaR_Detector_list$Det_IID
      
      # CoES
      if (any(risk_measures %in% c("CoES"))){
        CoES_Detector_list <- CoES_Detector(H=as.numeric(H_CoES[k,]), m=m, n=n, alpha=alpha, beta=beta, musigma_CoES=musigma_CoES_list)
        CoES_detector[,k] <- a * CoES_Detector_list$Det_UC + (1-a) * CoES_Detector_list$Det_IID
      }
      
      # MES
      if (any(risk_measures %in% c("MES"))){  
        MES_Detector_list <- CoES_Detector(H=as.numeric(H_MES[k,]), m=m, n=n, alpha=0, beta=beta, musigma_CoES=musigma_MES_list)
        MES_detector[,k] <- a * MES_Detector_list$Det_UC + (1-a) * MES_Detector_list$Det_IID
      }
    }
    
    # Detections: Careful, VaR detections are different for CoVaR, MES and CoES!
    CoVaR_det_normalized <- (cbind(VaR_detector, CoVaR_detector) / matrix(as.numeric(cv_CoVaR[1,c("c_VaR",rep("c_SysRisk",K))]), nrow=n-m+1, ncol=K+1, byrow=TRUE))
    CoVaR_viol <- (CoVaR_det_normalized > 1)
    CoVaR_RunLength <- apply(CoVaR_viol, 2, FUN=function(x){min(Inf, which(x == TRUE))}) # Detect the first violation, and save Inf instead
    
    colnames(CoVaR_det_normalized) <- c("VaR", paste0("CoVaR_", tail(asset_names,-1)))
    df_CoVaR_detector <- as_tibble(CoVaR_det_normalized) %>% 
      mutate(Date=tail(dates,n-m+1)) 

    
    # Save entire information compactly in day number where the separate detectors rejected.
    # The RunLength is then the column-wise minimum over all rows, and the decision is a columns-wise is.finite(RunLength)...
    df_rej <- data.frame(Asset=c("X", tail(asset_names,-1), "Joint"),
                         RiskMeasure=c("VaR", rep("SystemicRisk", K), "Joint"),
                         CoVaR_RunLength=c(CoVaR_RunLength, min(CoVaR_RunLength)))
  } else {
    # Case Reversed CoVaR
    VaR_detector <- CoVaR_detector <- matrix(NA, nrow=n-m+1, ncol=K)
    # Loop over all assets K
    for (k in 1:K){
      VaR_Detector_list <- CoVaR_Detector(I=I_VaR[k,], m=m, n=n, p=(1-beta), musigma_CoVaR=musigma_VaR_list)
      VaR_detector[,k] <- a * VaR_Detector_list$Det_UC + (1-a) * VaR_Detector_list$Det_IID
      
      CoVaR_Detector_list <- CoVaR_Detector(I=as.numeric(I_CoVaR[k,]), m=m, n=n, p=(1-alpha)*(1-beta), musigma_CoVaR=musigma_CoVaR_list)
      CoVaR_detector[,k] <- a * CoVaR_Detector_list$Det_UC + (1-a) * CoVaR_Detector_list$Det_IID
    }
    
    # Detections: Use Reversed CoVaR critical values here!
    CoVaR_det_normalized <- (cbind(VaR_detector, CoVaR_detector) / matrix(as.numeric(cv_CoVaR_Rev[1,c(rep("c_VaR",K),rep("c_SysRisk",K))]), nrow=n-m+1, ncol=2*K, byrow=TRUE))
    CoVaR_viol <- (CoVaR_det_normalized > 1)
    CoVaR_RunLength <- apply(CoVaR_viol, 2, FUN=function(x){min(Inf, which(x == TRUE))}) # Detect the first violation, and save Inf instead
    
    colnames(CoVaR_det_normalized) <- c(paste0("VaR_", tail(asset_names,-1)), paste0("CoVaR_", tail(asset_names,-1)))
    df_CoVaR_detector <- as_tibble(CoVaR_det_normalized) %>% 
      mutate(Date=tail(dates,n-m+1)) 
    
    # dj_rej for reverse CoVaR
    df_rej <- data.frame(Asset=c(paste0("VaR_",tail(asset_names,-1)), paste0("CoVaR_",tail(asset_names,-1)) , "Joint"),
                         RiskMeasure=c(rep("VaR", K), rep("SystemicRisk", K), "Joint"),
                         RevCoVaR_RunLength=c(CoVaR_RunLength, min(CoVaR_RunLength)))
  }
  
  

                       
  
  # CoES and MES violations, only apply if wanted by the user
  df_CoES_detector <- df_MES_detector <- NULL
  if (any(risk_measures %in% c("CoES"))){
    CoES_det_normalized <- (cbind(VaR_detector, CoES_detector) / matrix(as.numeric(cv_CoES[1,c("c_VaR",rep("c_SysRisk",K))]), nrow=n-m+1, ncol=K+1, byrow=TRUE))
    CoES_viol <- (CoES_det_normalized > 1)
    CoES_RunLength <- apply(CoES_viol, 2, FUN=function(x){min(Inf, which(x == TRUE))}) # Detect the first violation, and save Inf instead
    df_rej <- df_rej %>% mutate(CoES_RunLength=c(CoES_RunLength, min(CoES_RunLength)))
    
    colnames(CoES_det_normalized) <- c("VaR", paste0("CoES_", tail(asset_names,-1)))
    df_CoES_detector <- as_tibble(CoES_det_normalized) %>% 
      mutate(Date=tail(dates,n-m+1)) 
  }
  
  
  if (any(risk_measures %in% c("MES"))){  
    MES_det_normalized <- (cbind(VaR_detector, MES_detector) / matrix(as.numeric(cv_MES[1,c("c_VaR",rep("c_SysRisk",K))]), nrow=n-m+1, ncol=K+1, byrow=TRUE))
    MES_viol <- (MES_det_normalized > 1)
    MES_RunLength <- apply(MES_viol, 2, FUN=function(x){min(Inf, which(x == TRUE))}) # Detect the first violation, and save Inf instead
    df_rej <- df_rej %>% mutate(MES_RunLength=c(MES_RunLength, min(MES_RunLength)))
    
    colnames(MES_det_normalized) <- c("VaR", paste0("MES_", tail(asset_names,-1)))
    df_MES_detector <- as_tibble(MES_det_normalized) %>% 
      mutate(Date=tail(dates,n-m+1)) 
  }  
  
  return(list(run_length=df_rej, df_CoVaR_detector=df_CoVaR_detector, df_CoES_detector=df_CoES_detector, df_MES_detector=df_MES_detector))
}

