# ===========================================================
# Load packages and source files
# ===========================================================
library(tidyverse)
library(tibble)
library(rmgarch)
library(copula)
library(doParallel)
library(foreach)
library(abind)
library(lubridate)
library(R.utils)


source("DGP.R", echo=FALSE)
source("CriticalValues.R", echo=FALSE)
source("mu.R", echo=FALSE)
source("ViolSeq_tDist.R", echo=FALSE)
source("Detectors.R", echo=FALSE)
source("SysRisk_Monitoring.R", echo=FALSE)


sim_monitoring_function <- function(name,
                                    M,
                                    t.ast_set, 
                                    DCC_coef_post_set,
                                    break_in_X_set,
                                    prob_level_list,
                                    E_set,
                                    n_set,
                                    m_set,
                                    K_set,
                                    Q_bar_setting_set,
                                    iota = 0.1,
                                    a = 0.5,
                                    core.max = 15,
                                    max_runtime_secs = 10^6,
                                    df_CritVal
){
  # Loop in parallel
  start.time <- Sys.time()
  cl <- makeCluster(min(parallel::detectCores()-1, M, core.max) )
  registerDoParallel(cl)
  res_df_MC <- foreach(
    i_MC = 1:M,
    .combine=rbind,
    .packages=c("tidyverse", "tibble", "lubridate", "abind", "rmgarch", "copula", "foreach", "mvtnorm", "R.utils"),
    .export=c("df_CritVal"),
    .errorhandling="remove"
  )%dopar%{
    
    set.seed(i_MC) # set seed for reproducibility
    
    # Load R functions
    source("DGP.R", echo=FALSE)
    source("CriticalValues.R", echo=FALSE)
    source("mu.R", echo=FALSE)
    source("ViolSeq_tDist.R", echo=FALSE)
    source("Detectors.R", echo=FALSE)
    source("SysRisk_Monitoring.R", echo=FALSE)
    
    # Give the code a maximum run_time
    res_out <- tryCatch({
      withTimeout({
        # -------------------------------------
        # The expensive computation here
        # -------------------------------------
        
        res_df <- tibble()
        
        for (KK in K_set){
          for (nn in n_set){
            for (EE in E_set){
              for (t.ast in t.ast_set){
                for (break_in_X_logical in break_in_X_set){
                  for (DCC_coef_post in DCC_coef_post_set){
                    for (Q_bar_setting in Q_bar_setting_set){
                      # Simulate only a break in the DCC coefficient, not the overall level!!!
                      nu_sim <- 5 # degrees of freedom of multivariate t-distribution
                      
                      
                      # Function that assigns a factor structure to Qbar
                      Factor_Q_mat <- function(K){
                        if (K==1) {
                          Q_bar <- 0.5 + diag(1, K+1) - diag(0.5, K+1)
                        } else {
                          k_2F <- floor(K/2) + 1
                          Q_bar <- matrix(0.2, K+1, K+1)
                          Q_bar[2:k_2F, 2:k_2F] <- Q_bar[(k_2F+1):(K+1), (k_2F+1):(K+1)] <- 0.5
                          Q_bar[1, ] <- Q_bar[, 1] <- 0.6
                          diag(Q_bar) <- 1
                        }
                        return(Q_bar)
                      }

                      Q.bar <- case_when(
                        Q_bar_setting=="low" ~ 0.2 + diag(1, KK+1) - diag(0.2, KK+1),
                        Q_bar_setting=="medium" ~ 0.5 + diag(1, KK+1) - diag(0.5, KK+1),
                        Q_bar_setting=="high" ~ 0.8 + diag(1, KK+1) - diag(0.8, KK+1),
                        Q_bar_setting=="3factor" ~ Factor_Q_mat(KK),
                        TRUE ~ 0.5 + diag(1, KK+1) - diag(0.5, KK+1)
                      )
                      
                      GARCH.coef.pre  = c(0.1, 0.1, 0.7)      # pre-break GARCH parameters
                      GARCH.coef.post = c(0.1, 0.1, DCC_coef_post)      # post-break GARCH parameters
                      DCC.coef.pre    = c(0.1, 0.7)           # pre-break DCC coefficients
                      DCC.coef.post <-  c(0.1, DCC_coef_post) 
                      
                      # Simulate a t-DCC-GARCH with parameter break in t.ast
                      ts <- DCC.GARCH.t.sim(GARCH.coef.pre, GARCH.coef.post,
                                            DCC.coef.pre, DCC.coef.post,
                                            break_in_X=break_in_X_logical,
                                            nu_sim,
                                            Q.bar,
                                            KK, EE+nn, EE+t.ast, n.trans=100) %>%
                        t()
                      
                      
                      # If estimation period is finite, estimate all parameters.
                      # If EE <= 5000, estimate the parameters, otherwise, use EE>=5001 as a placeholder and use fix (true) parameters
                      if (EE <= 5000){
                        # Marginal GARCH model specification
                        garch11.spec = ugarchspec(mean.model = list(armaOrder = c(0,0), include.mean=FALSE), 
                                                  variance.model = list(garchOrder = c(1,1),model = "sGARCH"), 
                                                  distribution.model = "norm")
                        
                        # DCC GARCH specification - GARCH(1,1) for conditional correlations
                        DCC.spec = dccspec(uspec = multispec(replicate(KK+1, garch11.spec)), dccOrder = c(1,1), 
                                           distribution = "mvt")  # to-be-estimated DCC-GARCH specification
                        
                        # DCC model fitting
                        dcc.fit = dccfit(DCC.spec, data=ts, out.sample=nn, 
                                         solver=c("hybrid", "solnp"), solver.control = list(tol=1e-12), 
                                         fit.control = list(eval.se = FALSE, stationarity = TRUE, scale = FALSE))
                        
                        dcc.forecast <- dccforecast(dcc.fit, n.ahead = 1, n.roll = nn)  # compute forecasts based on an estimation window
                        R.t.list <- rcor( dcc.forecast, type = "R")                # extract conditional correlation matrices R.t for out-of-sample period
                        R.t.longer <- array(as.numeric(unlist(R.t.list)), dim=c(KK+1, KK+1, nn+1)) 
                        R.t <- R.t.longer[,,-dim(R.t.longer)[3]]
                        
                        cov.list <- rcov(dcc.forecast)
                        cov.array <- array(as.numeric(unlist(cov.list)), dim=c(KK+1, KK+1, nn+1))
                        # Get standard deviations (sqrt of diagonal elements) for each forecast step
                        D.t.longer <- sapply(1:dim(cov.array)[3], function(i) sqrt(diag(cov.array[,,i])))
                        D.t <- D.t.longer[,-dim(D.t.longer)[2]]
                        
                        # Extract degree of freedoms
                        if( DCC.spec@umodel$modeldesc$distribution[1] == "norm" ){
                          nu <- dcc.fit@mfit$coef[names(dcc.fit@mfit$coef) == "[Joint]mshape"] %>% round() # extract degrees of freedom parameter 
                          nu <- rep.int(nu, times = KK+2)
                        }
                        if( DCC.spec@umodel$modeldesc$distribution[1] == "std" ){
                          nu <- dcc.fit@mfit$coef[grep("shape", names(dcc.fit@mfit$coef))]  %>% round() # extract all degrees of freedom parameters
                        }
                        
                      } else {
                        # Fix most of the parameters!
                        FC_list <- DCC.GARCH.t.Forecast(Y=ts,
                                                        GARCH.coef = GARCH.coef.pre,
                                                        DCC.coef = DCC.coef.pre,
                                                        nu = nu_sim, 
                                                        Q.bar = Q.bar)
                        
                        R.t <- FC_list$R.t[,,(EE+1):(EE+nn)]
                        D.t.array <- FC_list$D.t[,,(EE+1):(EE+nn)]
                        D.t <- sapply(1:dim(D.t.array)[3], function(i) diag(D.t.array[,,i]))
                        
                        nu <- rep(nu_sim, KK+2)
                      }
                      
                      
                      # Compute indicator values I and H
                      for (index_prob_level in 1:length(prob_level_list)){
                        aalpha <- prob_level_list[[index_prob_level]][1]
                        bbeta <- prob_level_list[[index_prob_level]][2]
                        
                        ViolSeq_values <- ViolSeq_tDist(data_OOS = ts[(EE+1):(EE+nn),], 
                                                        R.t = R.t,
                                                        D.t = D.t,
                                                        nu = nu,
                                                        alpha = aalpha, 
                                                        beta = bbeta)
                        
                        I_VaR <- ViolSeq_values$I_VaR
                        I_CoVaR <- ViolSeq_values$I_CoVaR
                        H_CoES <- ViolSeq_values$H_CoES
                        H_MES <- ViolSeq_values$H_MES
                        I_VaR_Exposure <- ViolSeq_values$I_VaR_Rev
                        I_CoVaR_Exposure <- ViolSeq_values$I_CoVaR_Rev
                        
                        
                        for (mm in m_set){
                          
                          if (mm <= nn){
                            
                            # filter critical value tibble
                            df_CritVal_select <- df_CritVal %>% 
                              dplyr::filter(alpha %in% c(0,aalpha), beta==bbeta, m==mm, K==KK, n==nn, iota==!!iota)
                            
                            # Run SysRisk_Monitoring procedure
                            res_tmp <- SysRisk_Monitoring(I_VaR=I_VaR, I_CoVaR=I_CoVaR, H_CoES=H_CoES, H_MES=H_MES,
                                                          iota=iota, m=mm, alpha=aalpha, beta=bbeta, risk_measure=c("CoVaR","CoES","MES"), a=a,
                                                          critical_values=df_CritVal_select)
                            
                            res_df <- bind_rows(res_df, 
                                                res_tmp$run_length %>% 
                                                  mutate(Break_point=t.ast, i_MC=i_MC, n=nn, m=mm, E=EE, K=KK, alpha=aalpha, beta=bbeta, DCC_coef_post=DCC_coef_post, break_in_X=break_in_X_logical, Q_bar=Q_bar_setting))
                            
                            # Only calculate Exposure CoVaR for k>1, otherwise it makes little sense...
                            if (KK > 1){
                              res_tmp_Exposure <- SysRisk_Monitoring(I_VaR=I_VaR_Exposure, I_CoVaR=I_CoVaR_Exposure, 
                                                                     iota=iota, m=mm, alpha=aalpha, beta=bbeta, risk_measure=c("CoVaR"), a=a,
                                                                     critical_values=df_CritVal_select)
                              
                              res_df <- bind_rows(res_df, 
                                                  res_tmp_Exposure$run_length %>% 
                                                    mutate(Break_point=t.ast, i_MC=i_MC, n=nn, m=mm, E=EE, K=KK, alpha=aalpha, beta=bbeta, DCC_coef_post=DCC_coef_post, break_in_X=break_in_X_logical, Q_bar=Q_bar_setting))
                            }
                          }
                        }
                      }
                    }
                  }
                }
              }
            }
          }
        }
        
        res_df
        
      }, timeout = max_runtime_secs, onTimeout = "error")  # timeout in seconds
    },
    TimeoutException = function(e) {
      # What to do if this iteration takes too long:
      return(NULL)  # or NA / or something else
    })
    
    
    ### Save temporary files (and make sure the folder exists)!
    folder_path <- file.path("/Users/timodimitriadis/Dropbox/Research/CoVaR Monitoring/code_UDE/data/tmp")
    dir.create(folder_path, showWarnings = FALSE)
    
    file_path <- file.path(folder_path, paste0(name,"_MC_", i_MC, ".rds"))
    saveRDS(res_out, file_path)
    
    
    res_out
  }  
  stopCluster(cl)
  end.time <- Sys.time()
  (run.time <- end.time - start.time)
  
  return(list(res_df_MC=res_df_MC, df_CritVal=df_CritVal, run_time_sim=run.time)) 
}


