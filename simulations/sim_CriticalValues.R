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


source("simulations/DGP.R", echo=TRUE)
source("R/CriticalValues.R", echo=TRUE)
source("R/mu.R", echo=TRUE)
source("R/PIT_tDist.R", echo=TRUE)
source("R/Detectors.R", echo=TRUE)
source("R/SysRisk_Monitoring.R", echo=TRUE)



# This file simulates the critical values (on my computer) for the following options:
# The dataframe can then be passed to simulations

B_CritVal <- 5000
core.max <- 15

prob_level_df <- data.frame(
  alpha = c(0.75, 0.9, 0.95),
  beta = c(0.75, 0.9, 0.95)
)

n_set = c(1000)
m_set = c(250)
K_set <- c(1,2,5,10)
iota_set <- c(0.1) 
a <- 0.5


### Differing options for the file "df_CritVal_reduced_20250805_mn.rds":
# B_CritVal <- 5000
# n_set = c(500, 1000, 1500)
# m_set = c(50, 100, 150, 200, 250, 500, 750, 900, 999)



# Create a df that contains all combinations of settings
param_grid <- expand.grid(n = n_set, m = m_set, K = K_set, iota = iota_set) %>%
  merge(prob_level_df, by = NULL) %>%
  filter(m <= n) %>%
  as_tibble()


start.time.CV <- Sys.time()

cl <- makeCluster(min(parallel::detectCores()-1, core.max))
registerDoParallel(cl)

df_CritVal <- foreach(i_MC = 1:nrow(param_grid), 
                      .combine = rbind, 
                      .packages = c("tidyverse", "tibble", "lubridate", "abind", "rmgarch", "copula", "foreach", "mvtnorm")
) %dopar% {
  params <- param_grid[i_MC, ]
  
  res_CV <- Critical_values(m=params$m, 
                            n=params$n, 
                            K=params$K, 
                            alpha=params$alpha, 
                            beta=params$beta, 
                            B=B_CritVal, 
                            iota=params$iota, 
                            a=a, 
                            parallel=FALSE)
  
  rownames(res_CV) <- NULL
  
  return(res_CV)

}
stopCluster(cl)
end.time.CV <- Sys.time()
(run.time.CV <- end.time.CV - start.time.CV)

# Save file
df_CritVal_original <- as_tibble(df_CritVal)
saveRDS(df_CritVal_original, file = "simulations/data/df_CritVal_full_20250805.rds")
