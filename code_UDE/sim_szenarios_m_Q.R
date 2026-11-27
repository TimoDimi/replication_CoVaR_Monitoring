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
setwd("/Users/timodimitriadis/Documents/Code/replication_CoVaR_Monitoring/code_UDE")


source("DGP.R", echo=FALSE)
source("CriticalValues.R", echo=FALSE)
source("mu.R", echo=FALSE)
source("ViolSeq_tDist.R", echo=FALSE)
source("Detectors.R", echo=FALSE)
source("SysRisk_Monitoring.R", echo=FALSE)

source("sim_monitoring_function.R", echo=FALSE)


# Load critical values
df_CritVal <- readRDS("df_CritVal_full_20250805.rds") %>%
  mutate(SysRisk = recode(SysRisk, "CoVaR_Exposure" = "CoVaR_Reverse"))


### Global settings: 
# adapt for the specific Cluster at hand!
core_max <- 15
M_joint <- 15

iota_sim <- 0.1



################################################################################
# Sim RR_1: Vary break point t.ast and consider different choices for Q_bar

K_joint_set <- c(5)
prob_level_list_sim <- list(c(alpha=0.9, beta=0.9))
t_ast_sim_set <- c(0, 200, 400, 600, 700, 800, 850, 900, 950, 1000)

sim_BreakPoint_Q <- sim_monitoring_function(name = "Break_Points_Q",
                                          M = M_joint,
                                          t.ast_set = t_ast_sim_set,
                                          DCC_coef_post_set = c(0.85),
                                          break_in_X_set = c(TRUE),
                                          prob_level_list = prob_level_list_sim,
                                          E_set = c(5001),
                                          n_set = c(1000),
                                          m_set = c(250),
                                          K_set = K_joint_set,
                                          Q_bar_setting_set = c("low","medium","high","3factor"),
                                          iota = iota_sim,
                                          a = 0.5,
                                          core.max = core_max,
                                          df_CritVal=df_CritVal)

saveRDS(sim_BreakPoint_Q$res_df_MC, file = "data/sim_BreakPoint_Q_20260908.rds")




# 
################################################################################
# Sim RR_2: Monitoring lengths

K_joint_set <- c(1,2,5,10)

prob_level_list_sim <- list(c(alpha=0.9, beta=0.9),
                            c(alpha=0.95, beta=0.95))

df_CritVal_mChoices <- readRDS("df_CritVal_mChoices_20260904.rds") %>%
  mutate(SysRisk = recode(SysRisk, "CoVaR_Exposure" = "CoVaR_Reverse"))

sim_MonitoringLengths <- sim_monitoring_function(name = "Monitoring_Lengths",
                                                 M = M_joint,
                                                 t.ast_set = c(0,500),
                                                 DCC_coef_post_set = c(0.75,0.8,0.85),
                                                 break_in_X_set = c(TRUE),
                                                 prob_level_list = prob_level_list_sim,
                                                 E_set = c(5001),
                                                 n_set = c(1000),
                                                 m_set = c(50,100,150,250,350,500,750,1000),
                                                 K_set = K_joint_set,
                                                 Q_bar_setting_set = c("medium"),
                                                 a = 0.5,
                                                 core.max = core_max,
                                                 df_CritVal=df_CritVal_mChoices)

saveRDS(sim_MonitoringLengths$res_df_MC, file = "data/sim_MonitoringLengths_20260908.rds")


