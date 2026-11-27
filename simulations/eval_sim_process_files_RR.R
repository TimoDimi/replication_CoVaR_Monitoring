library(tidyverse)
library(stringr)
library(scales)

# Load and merge data frames
res_MC_BreakPoint <- readRDS("simulations/data/sim_BreakPoint_20251006.rds") %>%
  mutate(Q_bar = "medium")

res_MC_ParamMisspec <- readRDS("simulations/data/sim_ParamMisspec_20251006.rds") %>%
  mutate(Q_bar = "medium")

res_MC_MonitoringLengths <- readRDS("simulations/data/sim_MonitoringLengths_20260908.rds") %>%
  mutate(Q_bar = "medium")

res_MC_CorrelationQ <- readRDS("simulations/data/sim_BreakPoint_Q_20260908.rds")

res_MC_EstWindow1 <- readRDS("simulations/data/sim_EstWindow_20251107_1.rds")
res_MC_EstWindow2 <- readRDS("simulations/data/sim_EstWindow_20251107_2.rds")
res_MC_EstWindow3 <- readRDS("simulations/data/sim_EstWindow_20251107_3.rds")
res_MC_EstWindow4 <- readRDS("simulations/data/sim_EstWindow_20251107_4.rds")
res_MC_EstWindow5 <- readRDS("simulations/data/sim_EstWindow_20251107_5.rds")
res_MC_EstWindow6 <- readRDS("simulations/data/sim_EstWindow_20251107_6.rds")
res_MC_EstWindow <- bind_rows(res_MC_EstWindow1,
                              res_MC_EstWindow2 %>% mutate(i_MC=i_MC+1000),
                              res_MC_EstWindow3 %>% mutate(i_MC=i_MC+3000),
                              res_MC_EstWindow4 %>% mutate(i_MC=i_MC+4000),
                              res_MC_EstWindow5 %>% mutate(i_MC=i_MC+5000),
                              res_MC_EstWindow6 %>% mutate(i_MC=i_MC+6000)) %>%
  mutate(Q_bar = "medium")


# compute detection rates and average run length sequentially due to memory issues
df_list <- c("BreakPoint", "MonitoringLengths", "ParamMisspec", "EstWindow", "CorrelationQ") 

eval_byAsset <- tibble()
eval_FirstDetection <- tibble()
for (df_name in df_list){
  eval_byAsset_tmp <- get(paste0("res_MC_",df_name)) %>% 
    group_by(Asset, Break_point, n, m , E, K, alpha, beta, DCC_coef_post, break_in_X, Q_bar) %>%
    summarize(CoVaR_DetectionRate = mean(CoVaR_RunLength < Inf,  na.rm=TRUE),
              CoVaR_ARL = mean(CoVaR_RunLength[CoVaR_RunLength < Inf],  na.rm=TRUE),
              RevCoVaR_DetectionRate = mean(RevCoVaR_RunLength < Inf,  na.rm=TRUE),
              RevCoVaR_ARL = mean(RevCoVaR_RunLength[RevCoVaR_RunLength < Inf],  na.rm=TRUE),
              CoES_DetectionRate = mean(CoES_RunLength < Inf,  na.rm=TRUE),
              CoES_ARL = mean(CoES_RunLength[CoES_RunLength < Inf],  na.rm=TRUE),
              MES_DetectionRate = mean(MES_RunLength < Inf,  na.rm=TRUE),
              MES_ARL = mean(MES_RunLength[MES_RunLength < Inf],  na.rm=TRUE),
              # sim_replications = n()) %>%
              sim_replications = sum(!is.na(CoVaR_RunLength)),
              sim_replications_RevCoVaR = sum(!is.na(RevCoVaR_RunLength))) %>%
    mutate(sim_setting = df_name) %>% 
    arrange(K, Asset)
  
  eval_byAsset <- bind_rows(eval_byAsset, eval_byAsset_tmp)
  
  
  
  # Now evaluate first detections
  eval_FirstDetection_tmp <- get(paste0("res_MC_",df_name)) %>% 
    group_by(i_MC, Break_point, n, m , E, K, alpha, beta, DCC_coef_post, break_in_X, Q_bar) %>%
    mutate(across(
      c("CoVaR_RunLength", "CoES_RunLength", "MES_RunLength", "RevCoVaR_RunLength"),
      ~ ifelse(. == min(., na.rm = TRUE), ., Inf)
    )) %>%
    ungroup() %>%
    group_by(Asset, Break_point, n, m , E, K, alpha, beta, DCC_coef_post, break_in_X, Q_bar) %>%
    summarize(CoVaR_DetectionRate = mean(CoVaR_RunLength < Inf,  na.rm=TRUE),
              CoVaR_ARL = mean(CoVaR_RunLength[CoVaR_RunLength < Inf],  na.rm=TRUE),
              RevCoVaR_DetectionRate = mean(RevCoVaR_RunLength < Inf,  na.rm=TRUE),
              RevCoVaR_ARL = mean(RevCoVaR_RunLength[RevCoVaR_RunLength < Inf],  na.rm=TRUE),
              CoES_DetectionRate = mean(CoES_RunLength < Inf,  na.rm=TRUE),
              CoES_ARL = mean(CoES_RunLength[CoES_RunLength < Inf],  na.rm=TRUE),
              MES_DetectionRate = mean(MES_RunLength < Inf,  na.rm=TRUE),
              MES_ARL = mean(MES_RunLength[MES_RunLength < Inf],  na.rm=TRUE),
              sim_replications = sum(!is.na(CoVaR_RunLength)),
              sim_replications_RevCoVaR = sum(!is.na(RevCoVaR_RunLength))) %>%
    mutate(sim_setting = df_name) %>% 
    arrange(K, Asset)
  
  eval_FirstDetection <- bind_rows(eval_FirstDetection, eval_FirstDetection_tmp)
}


saveRDS(eval_byAsset, "simulations/data/sim_eval_processed_20261026.rds")
saveRDS(eval_FirstDetection, "simulations/data/sim_eval_firstdetection_processed_20261026.rds")









