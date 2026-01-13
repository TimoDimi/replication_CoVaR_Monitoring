# ===========================================================
# Load packages and source files
# ===========================================================
library(dplyr)
library(tibble)
library(mvtnorm)
library(zoo)

library(R.utils)
library(doParallel)
library(foreach)

library(rmgarch)


# Set WD here!
setwd("/Users/timodimitriadis/Dropbox/Research/CoVaR Monitoring/code_UDE")



source("CriticalValues.R", echo=FALSE)
source("mu.R", echo=FALSE)
source("ViolSeq_tDist.R", echo=FALSE)
source("Detectors.R", echo=FALSE)
source("SysRisk_Monitoring.R", echo=FALSE)

source("DGP.R", echo=FALSE)
source("sim_monitoring_function.R", echo=FALSE)



df_CritVal <- readRDS("df_CritVal_full_20250805.rds") %>%
  mutate(SysRisk = recode(SysRisk, "CoVaR_Exposure" = "CoVaR_Reverse"))


# NEW September 2025 Run time Macbook: 1 minute for K=c(1,2,5,10), n=1000, m=250 for 15 parallel execusions,


### Global settings: 
# adapt for the specific Cluster at hand!
core_max <- 100
M_joint <- 5000

K_joint_set <- c(1,2,5,10)

iota_sim <- 0.1

prob_level_list_sim <- list(c(alpha=0.9, beta=0.9),
                            c(alpha=0.95, beta=0.95))



################################################################################
# Sim 1: Vary break point t.ast

t_ast_sim_set <- c(0, 200, 400, 600, 700, 800, 850, 900, 950, 1000)

sim_BreakPoint <- sim_monitoring_function(name = "Break_Points",
                                          M = M_joint,
                                          t.ast_set = t_ast_sim_set,
                                          DCC_coef_post_set = c(0.85),
                                          break_in_X_set = c(TRUE, FALSE),
                                          prob_level_list = prob_level_list_sim,
                                          E_set = c(5001),
                                          n_set = c(1000),
                                          m_set = c(250),
                                          K_set = K_joint_set,
                                          iota = iota_sim,
                                          a = 0.5,
                                          core.max = core_max,
                                          df_CritVal=df_CritVal)


saveRDS(sim_BreakPoint$res_df_MC, file = "data/sim_BreakPoint_20251006.rds")





################################################################################
# Sim 2: Vary DCC parameters

sim_ParamMisspec <- sim_monitoring_function(name = "Parameter_Misspec",
                                            M = M_joint,
                                            t.ast_set = 0,
                                            DCC_coef_post_set = c(0.7, 0.75, 0.8, 0.85, 0.87, 0.89, 0.899),
                                            break_in_X_set = c(TRUE),
                                            prob_level_list = prob_level_list_sim,
                                            E_set = c(5001),
                                            n_set = c(1000),
                                            m_set = c(250),
                                            K_set = K_joint_set,
                                            iota = iota_sim,
                                            a = 0.5,
                                            core.max = core_max,
                                            df_CritVal=df_CritVal)

saveRDS(sim_ParamMisspec$res_df_MC, file = "data/sim_ParamMisspec_20251006.rds")



################################################################################
# Sim 3: Monitoring lengths

df_CritVal_mn <- readRDS("df_CritVal_reduced_20250805_mn.rds") %>%
  mutate(SysRisk = recode(SysRisk, "CoVaR_Exposure" = "CoVaR_Reverse"))

sim_MonitoringLengths <- sim_monitoring_function(name = "Monitoring_Lengths",
                                                 M = M_joint,
                                                 t.ast_set = c(0,500),
                                                 DCC_coef_post_set = c(0.85),
                                                 break_in_X_set = c(TRUE),
                                                 prob_level_list = prob_level_list_sim,
                                                 E_set = c(5001),
                                                 n_set = c(500, 1000, 1500),
                                                 m_set = c(50, 100, 150, 200, 250, 500, 750, 900, 999),
                                                 K_set = K_joint_set,
                                                 a = 0.5,
                                                 core.max = core_max,
                                                 df_CritVal=df_CritVal_mn)

saveRDS(sim_MonitoringLengths$res_df_MC, file = "data/sim_MonitoringLengths_20251006.rds")





################################################################################
# Sim 4: Vary Estimation Window

t_ast_sim_set <- c(0, 200, 400, 600, 700, 800, 850, 900, 950, 1000)


sim_EstWindow <- sim_monitoring_function(name = "Estimation_Window",
                                         M = M_joint,
                                         t.ast_set = t_ast_sim_set,
                                         DCC_coef_post_set = c(0.85),
                                         break_in_X_set = c(TRUE),
                                         prob_level_list = prob_level_list_sim,
                                         E_set = c(1000, 2000, 5000, 5001),
                                         n_set = c(1000),
                                         m_set = c(250),
                                         K_set = K_joint_set,
                                         iota = iota_sim,
                                         a = 0.5,
                                         core.max = core_max,
                                         max_runtime_secs = 86400, # Adapt runtime of each core here in seconds!
                                         df_CritVal=df_CritVal)

saveRDS(sim_EstWindow$res_df_MC, file = "data/sim_EstWindow_20251107.rds")

