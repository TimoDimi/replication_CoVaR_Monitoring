# ===========================================================
# Load packages and source files
# ===========================================================
library(tidyverse)
library(tibble)
library(rmgarch)
library(copula)
library(doParallel)
library(foreach)
library(patchwork)

source("R/DGP.R", echo=TRUE)
source("R/CriticalValues.R", echo=TRUE)
source("R/mu.R", echo=TRUE)
source("R/ViolSeq_tDist.R", echo=FALSE)
source("R/Detectors.R", echo=TRUE)
source("R/SysRisk_Monitoring.R", echo=TRUE)




# ===========================================================
# Load data and transform
# ===========================================================

data_Assets_all <- readRDS(file = "applications/data/data_Assets.rds") 

# Display available assets
unique(data_Assets_all$Asset)



# ===========================================================
# Specify parameters and setting(s)
# ===========================================================
stock_names <- c("BAC", "C", "GS", "JPM", "WFC")
index_name <- "SPF"


# Filter Assets
data_Assets <- data_Assets_all %>% 
  dplyr::filter(Asset %in% c(index_name, stock_names))
K <- length(stock_names) 

iota <- 0.1
n <- 1000
m <- 250
core.max <- 15
# B_CritVal <- 1000


prob_level_list <- list(c(alpha=0.9, beta=0.9),
                        c(alpha=0.95, beta=0.95))

#### Start and end dates of these time periods:
end_dates <- as_date(c("2009-09-15", "2016-12-30", "2021-03-15", "2025-10-23"))
data_Assets_wide_full <- pivot_wider(data_Assets, names_from = Asset, values_from = NegReturn) %>% na.omit()
end_idx <- match(end_dates, data_Assets_wide_full$Date)
start_dates_raw <- data_Assets_wide_full %>% pull(Date) %>% .[end_idx-2500]
start_dates <- pmax(as_date("1999-05-05"), start_dates_raw) # Because GS starts trading at  "1999-05-05"


##### Time Periods
settings_tbl <- tibble(name = c("FinCrisis", "CalmTime", "COVID", "TrumpTariff"),
                       start_dates = start_dates,
                       end_dates = end_dates,
                       event_dates =  as_date(c("2008-09-15", NA, "2020-03-13", "2025-04-02")))



#####  Different DCC GARCH specifications 

garch11.spec.Gaussian = ugarchspec(mean.model = list(armaOrder = c(0,0), include.mean=FALSE), 
                                   variance.model = list(garchOrder = c(1,1), model = "sGARCH"), 
                                   distribution.model = "norm")

garch11.spec.std = ugarchspec(mean.model = list(armaOrder = c(0,0), include.mean=FALSE), 
                              variance.model = list(garchOrder = c(1,1), model = "sGARCH"), 
                              distribution.model = "std")

DCC.spec.Gaussian = dccspec(uspec = multispec(replicate(K+1, garch11.spec.Gaussian)), 
                            dccOrder = c(1,1), 
                            distribution = "mvnorm")

DCC.spec.std = dccspec(uspec = multispec(replicate(K+1, garch11.spec.std)), 
                       dccOrder = c(1,1), 
                       distribution = "mvt")

GARCH_specs <- c("DCC_norm", "DCC_std", "CCC_norm", "CCC_std")


df_CritVal <- readRDS("simulations/data/df_CritVal_full_20250805.rds") %>% 
  as_tibble() %>%
  mutate(SysRisk = recode(SysRisk, "CoVaR_Exposure" = "CoVaR_Reverse"))


start.time <- Sys.time()
df_Monitoring <- tibble()

for (i_setting in 1:nrow(settings_tbl)){
  # set.seed(1)
  
  setting_name <- settings_tbl[[i_setting, "name"]]
  start_date <- settings_tbl[[i_setting, "start_dates"]]
  end_date <- settings_tbl[[i_setting, "end_dates"]]
  
  # Transform data
  data_Assets_wide <- pivot_wider(data_Assets, names_from = Asset, values_from = NegReturn) %>%
    dplyr::filter(Date >= start_date, Date < end_date) 
  
  data_Assets_matrix <- data_Assets_wide %>% 
    dplyr::select(all_of(c(index_name, stock_names))) %>% 
    na.omit() %>% 
    as.matrix()
  
  nE <- dim(data_Assets_matrix)[1] 
  E <- nE - n
  
  
  for (GARCH_spec_name in GARCH_specs){
    if (GARCH_spec_name %in% c("DCC_norm", "DCC_std")){
      if (GARCH_spec_name == "DCC_std"){
        garch11.spec.std = ugarchspec(mean.model = list(armaOrder = c(0,0), include.mean=FALSE), 
                                      variance.model = list(garchOrder = c(1,1), model = "sGARCH"), 
                                      distribution.model = "std")
        DCC.spec = dccspec(uspec = multispec(replicate(K+1, garch11.spec.std)), 
                           dccOrder = c(1,1), 
                           distribution = "mvt")
      } else {
        garch11.spec.Gaussian = ugarchspec(mean.model = list(armaOrder = c(0,0), include.mean=FALSE), 
                                           variance.model = list(garchOrder = c(1,1), model = "sGARCH"), 
                                           distribution.model = "norm")
        DCC.spec = dccspec(uspec = multispec(replicate(K+1, garch11.spec.Gaussian)), 
                           dccOrder = c(1,1), 
                           distribution = "mvnorm")
      } 
      
      # DCC model fitting
      dcc.fit = dccfit(DCC.spec, data=data_Assets_matrix, out.sample=n, 
                       solver=c("hybrid", "solnp"), solver.control = list(tol=1e-12),
                       fit.control = list(eval.se = FALSE, stationarity = TRUE, scale = FALSE))
      dcc.forecast <- dccforecast(dcc.fit, n.ahead = 1, n.roll = n) 
      
      # Extract conditional correlation matrices and convert to array
      R.t.list          <- rcor(dcc.forecast, type = "R")               
      R.t <- array(as.numeric(unlist(R.t.list)), dim=c(K+1, K+1, n+1))
      cov.list <- rcov(dcc.forecast)
      cov.array <- array(as.numeric(unlist(cov.list)), dim=c(K+1, K+1, n+1))
      D.t <- sapply(1:dim(cov.array)[3], function(i) sqrt(diag(cov.array[,,i])))         # Get standard deviations (sqrt of diagonal elements) for each forecast step
      
      # Extract degree of freedoms
      if (DCC.spec@umodel$modeldesc$distribution[1] == "norm" ){nu <- rep.int(10000, times = K+2)}
      if (DCC.spec@umodel$modeldesc$distribution[1] == "std" ){nu <- round(dcc.fit@mfit$coef[grep("shape", names(dcc.fit@mfit$coef))])}  # extract all degrees of freedom parameters
      
      
      
      # Assign, rearrange and/or rename variables for the "ViolSeq_tDist" function below
      D.t <- D.t[, -(n+1)]
      R.t <- R.t[,,-(n+1)]
      
    } else if (GARCH_spec_name %in% c("CCC_norm", "CCC_std")) {
      if (GARCH_spec_name == "CCC_std"){
        resid_name <- "std"
      } else {
        resid_name <- "norm"
      }
      
      ### Fit CCC-GARCH models
      # First, fit univariate GARCH(1,1) models
      CCC_univGARCH_fits <- lapply(1:(K+1), function(i) {
        ugarchfit(spec = ugarchspec( # variance.model = list(garchOrder = c(1,0)),
          variance.model = list(garchOrder = c(1,1)),
          mean.model = list(armaOrder = c(0,0), include.mean=FALSE),
          distribution.model = resid_name),
          data = data_Assets_matrix[, i],
          out.sample=n)
      })
      
      # Extract standardized residuals and estimate constant correlation matrix (CCC)
      std_resid <- sapply(CCC_univGARCH_fits, function(f) residuals(f, standardize = TRUE))
      R_CCC <- array(rep(cor(std_resid), n), dim = c(K+1, K+1, n))
      
      # Extract DoF nu
      if (GARCH_spec_name == "CCC_std"){
        nu <- round(sapply(CCC_univGARCH_fits, function(f) coef(f)["shape"]))
      } else {
        nu <- rep.int(10000, times = K+1)
      }
      
      # Variance Forecasts
      D.t_CCC <- sapply(CCC_univGARCH_fits, function(fit) {
        fc <- ugarchforecast(fit, n.ahead = 1, n.roll = n)
        sigma <- sigma(fc)  # returns h x n matrix
        return(sigma)
      })
      
      
      # Assign, rearrange and/or rename variables for the "ViolSeq_tDist" function below
      R.t <- R_CCC
      D.t <- t(D.t_CCC[-(n+1),])
      
    }

    
    # Loop over MGARCH specifications
    res_list <- list()
    res_list_RevCoVaR <- list()
    
    for (index_prob_level in 1:length(prob_level_list)){
      alpha <- prob_level_list[[index_prob_level]][1]
      beta <- prob_level_list[[index_prob_level]][2]
      
      ViolSeq_values <- ViolSeq_tDist(data_OOS = data_Assets_matrix[(E+1):(E+n),],
                                      R.t = R.t,
                                      D.t = D.t,
                                      nu = nu,
                                      alpha = alpha, 
                                      beta = beta)
      
      I_VaR <- ViolSeq_values$I_VaR
      I_CoVaR <- ViolSeq_values$I_CoVaR
      H_CoES <- ViolSeq_values$H_CoES
      H_MES <- ViolSeq_values$H_MES
      I_VaR_Rev <- ViolSeq_values$I_VaR_Rev
      I_CoVaR_Rev <- ViolSeq_values$I_CoVaR_Rev
      
      
      # Select the respective critical values
      df_CritVal_select <- df_CritVal %>% 
        dplyr::filter(alpha %in% c(0,!!alpha), beta==!!beta, m==!!m, K==!!K, n==!!n)
      
      # Run SysRisk_Monitoring procedure
      res_Monitoring <- SysRisk_Monitoring(I_VaR=I_VaR, I_CoVaR=I_CoVaR, H_CoES=H_CoES, H_MES=H_MES,
                                           dates= tail(data_Assets_wide, n) %>% pull(Date), 
                                           asset_names=c(index_name, stock_names),
                                           iota=iota, m=m, alpha=alpha, beta=beta, risk_measure=c("CoVaR","CoES","MES"), a=0.5, 
                                           critical_values=df_CritVal_select)
      
      # Reverse CoVaR
      res_Monitoring_RevCoVaR <- SysRisk_Monitoring(I_VaR=I_VaR_Rev, I_CoVaR=I_CoVaR_Rev, 
                                                    dates= tail(data_Assets_wide, n) %>% pull(Date), 
                                                    asset_names=c(index_name, stock_names),
                                                    iota=iota, m=m, alpha=alpha, beta=beta, risk_measure=c("CoVaR"), a=0.5,
                                                    critical_values=df_CritVal_select)
      
      res_list[[as.character(index_prob_level)]] <- res_Monitoring
      res_list_RevCoVaR[[as.character(index_prob_level)]] <- res_Monitoring_RevCoVaR
      
    }
    
    
    # CoVaR Monitoring
    list_hlp_CoVaR <- lapply(names(res_list), function(name) res_list[[name]]$df_CoVaR_detector %>%
                               pivot_longer(cols=-Date, names_to="Asset") %>%
                               mutate(VaR_binary=!(startsWith(Asset,"CoVaR")),
                                      alpha = prob_level_list[[as.numeric(name)]][1],
                                      beta = prob_level_list[[as.numeric(name)]][2],
                                      VaR_binary = case_when((VaR_binary==TRUE) ~ "VaR",
                                                             (VaR_binary==FALSE) ~ "CoVaR"),
                                      Asset = case_when((Asset=="VaR") ~ "SPF",
                                                        (startsWith(as.character(Asset), "CoVaR")) ~ substr(as.character(Asset), 7, 100)),
                                      SysRiskMeasure="CoVaR") %>%
                               rename("Monitoring Sequence"="VaR_binary"))
    df_Monitoring_CoVaR_hlp <- as_tibble(do.call(rbind, list_hlp_CoVaR))
    
    # MES Monitoring
    list_hlp_MES <- lapply(names(res_list), function(name) res_list[[name]]$df_MES_detector %>%
                             pivot_longer(cols=-Date, names_to="Asset") %>%
                             mutate(VaR_binary=!(startsWith(Asset,"MES")),
                                    alpha = prob_level_list[[as.numeric(name)]][1],
                                    beta = prob_level_list[[as.numeric(name)]][2],
                                    VaR_binary = case_when((VaR_binary==TRUE) ~ "VaR",
                                                           (VaR_binary==FALSE) ~ "MES"),
                                    Asset = case_when((Asset=="VaR") ~ "SPF",
                                                      (startsWith(as.character(Asset), "MES")) ~ substr(as.character(Asset), 5, 100)),
                                    SysRiskMeasure="MES") %>%
                             rename("Monitoring Sequence"="VaR_binary"))
    df_Monitoring_MES_hlp <- as_tibble(do.call(rbind, list_hlp_MES)) 
    
    # CoES Monitoring
    list_hlp_CoES <- lapply(names(res_list), function(name) res_list[[name]]$df_CoES_detector %>%
                              pivot_longer(cols=-Date, names_to="Asset") %>%
                              mutate(VaR_binary=!(startsWith(Asset,"CoES")),
                                     alpha = prob_level_list[[as.numeric(name)]][1],
                                     beta = prob_level_list[[as.numeric(name)]][2],
                                     VaR_binary = case_when((VaR_binary==TRUE) ~ "VaR",
                                                            (VaR_binary==FALSE) ~ "CoES"),
                                     Asset = case_when((Asset=="VaR") ~ "SPF",
                                                       (startsWith(as.character(Asset), "CoES")) ~ substr(as.character(Asset), 6, 100)),
                                     SysRiskMeasure="CoES") %>%
                              rename("Monitoring Sequence"="VaR_binary"))
    df_Monitoring_CoES_hlp <- as_tibble(do.call(rbind, list_hlp_CoES)) 
    
    # Revserse CoVaR Monitoring
    list_hlp_RevCoVaR <- lapply(names(res_list_RevCoVaR), function(name) res_list_RevCoVaR[[name]]$df_CoVaR_detector %>%
                                  pivot_longer(cols=-Date, names_to="Asset") %>%
                                  mutate(VaR_binary=!(startsWith(Asset,"CoVaR")),
                                         alpha = prob_level_list[[as.numeric(name)]][1],
                                         beta = prob_level_list[[as.numeric(name)]][2],
                                         VaR_binary = case_when((VaR_binary==TRUE) ~ "VaR",
                                                                (VaR_binary==FALSE) ~ "CoVaR"),
                                         Asset = case_when((startsWith(as.character(Asset), "VaR")) ~ substr(as.character(Asset), 5, 100),
                                                           (startsWith(as.character(Asset), "CoVaR")) ~ substr(as.character(Asset), 7, 100)),
                                         SysRiskMeasure="RevCoVaR") %>%
                                  rename("Monitoring Sequence"="VaR_binary"))
    df_Monitoring_RevCoVaR_hlp <- as_tibble(do.call(rbind, list_hlp_RevCoVaR))
    
    
    # Join data frames!
    df_Monitoring <- bind_rows(df_Monitoring,
                               df_Monitoring_CoVaR_hlp %>% mutate(GARCH_spec=GARCH_spec_name, Setting=setting_name),
                               df_Monitoring_MES_hlp %>% mutate(GARCH_spec=GARCH_spec_name, Setting=setting_name),
                               df_Monitoring_CoES_hlp %>% mutate(GARCH_spec=GARCH_spec_name, Setting=setting_name),
                               df_Monitoring_RevCoVaR_hlp %>% mutate(GARCH_spec=GARCH_spec_name, Setting=setting_name))
    
  }
}
end.time <- Sys.time()
(run.time_appl <- end.time - start.time)


saveRDS(df_Monitoring, "applications/data/appl_res_20251024.rds")





df_Monitoring <- readRDS("applications/data/appl_res_20251024.rds")


# Cosmetic changes to data.frame for facet labels
df_Monitoring$Setting <- factor(df_Monitoring$Setting, 
                                levels = c("FinCrisis", "CalmTime",  "COVID", "Ukraine", "SVB-CS", "TrumpTariff"),
                                labels = c("Financial Crisis", "Calm Time", "COVID", "Ukraine War", "SVB-CS", "Trumps Tariffs"))



# Filter!!!
df_Monitoring_plot <- df_Monitoring %>%
  # filter(Setting %in% c("COVID", "Financial Crisis", "Calm Time")) %>%
  filter(alpha==0.95, beta==0.95,
         GARCH_spec %in% c("CCC_norm", "DCC_std") )

df_Monitoring_plot <- df_Monitoring_plot %>%
  mutate(GARCH_spec = recode(GARCH_spec,
                             "CCC_norm" = "CCC-GARCH Gaussian",
                             "DCC_std"  = "DCC-GARCH Student-t"),
         Asset = factor(Asset,
                        levels = c("SPF", sort(setdiff(unique(Asset), "SPF")))),
         `Monitoring Sequence` = factor(`Monitoring Sequence`,
                                        levels = c("VaR", "CoVaR", "MES", "CoES"))
         )



p_CoVaR <- ggplot(df_Monitoring_plot %>% filter(SysRiskMeasure=="CoVaR")) + 
  geom_line(aes(x=Date, y=value, col=Asset, linetype=`Monitoring Sequence`)) +
  geom_hline(yintercept = 1, colour="black", linewidth=0.75) +
  coord_cartesian(ylim=c(-1,NA)) +
  geom_vline(xintercept=as_date(c("2008-09-15", NA, "2020-03-13", "2023-03-10", "2025-04-02")), linetype="dashed", color="darkgrey") +
  ylab("Normalized Detector Value") +
  facet_grid(GARCH_spec~Setting, scales="free_x") +
  scale_linetype_manual(values = c("dashed", "solid")) + 
  theme_bw() +
  coord_cartesian(ylim=c(-0.5,2)) +
  # Place both legends below the plot
  theme(legend.position = "bottom",
        legend.box = "horizontal",
        legend.spacing.x = unit(2, "cm")
        ) +
    guides(
      linetype = guide_legend(order = 1),          # linetype legend first
      color    = guide_legend(order = 2, nrow = 1) # color legend second, in one row
    )

p_CoVaR
ggsave("applications/output/Detectors_GARCH_CoVaR.pdf", height=5, width=8.5)



p_MES <- ggplot(df_Monitoring_plot %>% filter(SysRiskMeasure=="MES")) + 
  geom_line(aes(x=Date, y=value, col=Asset, linetype=`Monitoring Sequence`)) +
  geom_hline(yintercept = 1, colour="black", linewidth=0.75) +
  coord_cartesian(ylim=c(-1,NA)) +
  geom_vline(xintercept=as_date(c("2008-09-15", NA, "2020-03-13", "2023-03-10", "2025-04-02")), linetype="dashed", color="darkgrey") +
  ylab("Normalized Detector Value") +
  facet_grid(GARCH_spec~Setting, scales="free_x") +
  scale_linetype_manual(values = c("dashed", "solid")) + 
  theme_bw() +
  coord_cartesian(ylim=c(-0.5,2)) +
  # Place both legends below the plot
  theme(legend.position = "bottom",
        legend.box = "horizontal",
        legend.spacing.x = unit(2, "cm")) +
  guides(
    linetype = guide_legend(order = 1),          # linetype legend first
    color    = guide_legend(order = 2, nrow = 1) # color legend second, in one row
  )

p_MES
ggsave("applications/output/Detectors_GARCH_MES.pdf", height=5, width=8.5)



p_CoES <- ggplot(df_Monitoring_plot %>% filter(SysRiskMeasure=="CoES")) + 
  geom_line(aes(x=Date, y=value, col=Asset, linetype=`Monitoring Sequence`)) +
  geom_hline(yintercept = 1, colour="black", linewidth=0.75) +
  coord_cartesian(ylim=c(-2,NA)) +
  geom_vline(xintercept=as_date(c("2008-09-15", NA, "2020-03-13", "2023-03-10", "2025-04-02")), linetype="dashed", color="darkgrey") +
  ylab("Normalized Detector Value") +
  facet_grid(GARCH_spec~Setting, scales="free_x") +
  scale_linetype_manual(values = c("dashed", "solid")) + 
  theme_bw() +
  coord_cartesian(ylim=c(-0.5,2)) +
  # Place both legends below the plot
  theme(legend.position = "bottom",
        legend.box = "horizontal",
        legend.spacing.x = unit(2, "cm")) +
  guides(
    linetype = guide_legend(order = 1),          # linetype legend first
    color    = guide_legend(order = 2, nrow = 1) # color legend second, in one row
  )

p_CoES
ggsave("applications/output/Detectors_GARCH_CoES.pdf", height=5, width=8.5)



## Change CoVaR to RCoVaR here!
df_Monitoring_plot <- df_Monitoring_plot %>%
  mutate(`Monitoring Sequence` = fct_recode(`Monitoring Sequence`, "RCoVaR" = "CoVaR"))


p_RevCoVaR <- ggplot(df_Monitoring_plot %>% filter(SysRiskMeasure=="RevCoVaR")) + 
  geom_line(aes(x=Date, y=value, col=Asset, linetype=`Monitoring Sequence`)) +
  geom_hline(yintercept = 1, colour="black", linewidth=0.75) +
  coord_cartesian(ylim=c(-2,NA)) +
  geom_vline(xintercept=as_date(c("2008-09-15", NA, "2020-03-13", "2023-03-10", "2025-04-02")), linetype="dashed", color="darkgrey") +
  ylab("Normalized Detector Value") +
  facet_grid(GARCH_spec~Setting, scales="free_x") +
  scale_linetype_manual(values = c("dashed", "solid")) + 
  scale_color_manual(values = scales::hue_pal()(6)[2:6]) +
  theme_bw() +
  coord_cartesian(ylim=c(-0.5,2)) +
  # Place both legends below the plot
  theme(legend.position = "bottom",
        legend.box = "horizontal",
        legend.spacing.x = unit(2, "cm")) +
  guides(
    linetype = guide_legend(order = 1),          # linetype legend first
    color    = guide_legend(order = 2, nrow = 1) # color legend second, in one row
  )


p_RevCoVaR
ggsave("applications/output/Detectors_GARCH_RevCoVaR.pdf", height=5, width=8.5)







# Manual output for "run time" table
df_Monitoring %>% 
  filter(SysRiskMeasure=="CoVaR", GARCH_spec %in% c("CCC_norm", "DCC_std")) %>%
  group_by(Asset, alpha, beta, SysRiskMeasure, GARCH_spec, Setting) %>%
  arrange(Date) %>%
  mutate(
    obs_no     = row_number(),             # numerical order of dates
    first_idx  = which(value >= 1)[1],      # position of first value > 1
    first_date = Date[first_idx],          # date of that observation
    is_first   = obs_no == first_idx       # TRUE only on that row
  ) %>%
  filter(is_first==1, alpha==0.95) %>%
  mutate(obs_no_plusm = obs_no+m) %>% 
  arrange(Setting, GARCH_spec, Asset)



