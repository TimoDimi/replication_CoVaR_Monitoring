library(tidyverse)
library(stringr)
library(scales)
library(patchwork)


eval_byAsset <- readRDS("simulations/data/sim_eval_processed_20261026.rds")


iota_sim <- 0.1


# reframe the POWER data frame in long format
eval_power <- eval_byAsset %>% 
  ungroup() %>%
  dplyr::select(sim_setting, sim_replications, Asset, Break_point, n,m,E,K,alpha, beta, DCC_coef_post, break_in_X, Q_bar, CoVaR_DetectionRate, RevCoVaR_DetectionRate, CoES_DetectionRate, MES_DetectionRate) %>%
  rename(CoVaR=CoVaR_DetectionRate, RevCoVaR=RevCoVaR_DetectionRate, CoES=CoES_DetectionRate, MES=MES_DetectionRate) %>%
  pivot_longer(cols = c("CoVaR", "RevCoVaR", "CoES", "MES"), names_to="Measure", values_to="Rate") %>%
  mutate(K=factor(K),
         Break_point=as.numeric(Break_point),
         E = factor(E),
         alpha=factor(alpha),
         beta=factor(beta),
         Measure=factor(Measure))

# reframe the ARL data frame in long format
eval_ARL <- eval_byAsset %>% 
  ungroup() %>%
  dplyr::select(sim_setting, sim_replications, Asset, Break_point,n,m,E,K,alpha, beta, DCC_coef_post, break_in_X, Q_bar, CoVaR_ARL, RevCoVaR_ARL, CoES_ARL, MES_ARL) %>%
  rename(CoVaR=CoVaR_ARL, RevCoVaR=RevCoVaR_ARL, CoES=CoES_ARL, MES=MES_ARL) %>%
  pivot_longer(cols = c("CoVaR", "RevCoVaR", "CoES", "MES"), names_to="Measure", values_to="ARL") %>%
  mutate(K=factor(K),
         Break_point=as.numeric(Break_point),
         E = factor(E),
         alpha=factor(alpha),
         beta=factor(beta),
         Measure=factor(Measure))

# merge data frames
eval_df <- full_join(eval_power, eval_ARL, 
                     by=c("sim_setting", "sim_replications", "Asset", "Break_point", "n", "m", "E", "K", "alpha", "beta", "DCC_coef_post", "break_in_X", "Q_bar", "Measure")) %>%
  mutate(ARL_power = case_when((Rate >= 0.9) ~ "unit power",
                               (Rate < 0.9) ~ "low power"),
         ARL_BreakPoint = case_when((Break_point >= as.numeric(m)) ~ "late break",
                                    (Break_point < as.numeric(m)) ~ "early break"))

# Cosmetic changes to data.frame
eval_df$Measure <- factor(eval_df$Measure, 
                          levels = c("CoVaR", "RevCoVaR", "CoES", "MES"),
                          labels = c("CoVaR", "Reverse CoVaR", "CoES", "MES"))

# Cosmetic changes to data.frame
eval_df$break_in_X <- factor(eval_df$break_in_X, 
                          levels = c(FALSE, TRUE),
                          labels = c("No Break in X", "Break in all series"))



################################################################################ 
###    Size  (in the sense of OVERALL NOT FIRST rejection rates)
################################################################################ 

# Size table for the joint rejection rate
eval_df %>% 
  filter( (sim_setting == "BreakPoint" & Break_point==1000)) %>%
  filter(Asset == "Joint", break_in_X == "No Break in X") %>%
  select(K, Measure, alpha, Rate) %>%
  mutate(Rate = 100*Rate) %>%
  tidyr::pivot_wider(# id_cols = c("K", "break_in_X", "Measure", "alpha"),
                     names_from = c("K", "alpha"),
                     values_from="Rate") %>%
  mutate(empty1=NA, empty2=NA, empty3=NA,  empty4=NA) %>%
  dplyr::select(c(1), empty1,
                2:3, empty2,
                4:5, empty3,
                6:7, empty4,
                8:9) %>%
  xtable::xtable(digits=rep(2,14)) %>%
  print(file="simulations/output/size_accum_rate.txt", include.rownames=FALSE, booktabs=TRUE)



# Size table disecting rejection rates per stocks
eval_individual_df <- eval_df %>% 
  filter( (sim_setting == "BreakPoint" & Break_point==1000)) %>%
  filter(K==5, alpha==0.9, break_in_X=="No Break in X") %>%
  select(Measure, Asset,  Rate) %>%
  mutate(Rate = 100*Rate) %>%
  tidyr::pivot_wider(names_from = c("Asset"),
                     values_from="Rate") 

eval_size_individual_print <- bind_rows(
  eval_individual_df %>% 
    filter(Measure!="Reversed CoVaR") %>%
    select("Measure", "Joint", "X", "1", "2", "3", "4", "5") %>%
    rename("CoVaR_1"=`1`,
           "CoVaR_2"=`2`,
           "CoVaR_3"=`3`,
           "CoVaR_4"=`4`,
           "CoVaR_5"=`5`,
           "VaR_1" = "X"),
  eval_individual_df %>% 
    filter(Measure=="Reversed CoVaR") %>%
    select(c("Measure", "Joint", starts_with("VaR"), starts_with("CoVaR")))
) %>%
  select(c("Measure", "Joint", starts_with("VaR"), starts_with("CoVaR"))) %>%
  mutate(Measure = factor(Measure, levels = c("CoVaR", "Reverse CoVaR", "CoES", "MES"))) %>%
  arrange(Measure)

eval_size_individual_print %>%
  mutate(empty1=NA, empty2=NA, empty3=NA) %>%
  dplyr::select(1, empty1,
                2, empty2,
                3:7, empty3,
                8:12) %>%
  xtable::xtable(digits=rep(2,16)) %>%
  print(file="simulations/output/size_accumrate_individual.txt", include.rownames=FALSE, booktabs=TRUE)



################################################################################ 
###    Power Plots
################################################################################ 

# Different probability levels:
p_break_CoVaR <- ggplot(eval_df %>% 
         dplyr::filter(sim_setting=="BreakPoint", Measure %in% c("CoVaR", "Reverse CoVaR"), Asset=="Joint", DCC_coef_post==0.85, n==1000, m==250, break_in_X=="Break in all series")) +
  geom_hline(yintercept = c(0,1), colour="black") +
  geom_hline(yintercept = iota_sim, colour="black", linetype="dashed") +
  geom_line(aes(x=Break_point, y=Rate, col=K)) +
  facet_grid(alpha ~ Measure) +
  theme_bw() +
  theme(legend.position="bottom",
        panel.spacing.x = unit(0.5, "lines"),
        panel.spacing.y = unit(0.5, "lines")) +
  xlab("Break point") + 
  ylab("Rejection rate")



p_misspec_CoVaR <- ggplot(eval_df %>% 
         dplyr::filter(sim_setting=="ParamMisspec", Measure %in% c("CoVaR", "Reverse CoVaR"), Asset=="Joint", n==1000, m==250, break_in_X=="Break in all series")) +
  geom_hline(yintercept = c(0,1), colour="black") +
  geom_hline(yintercept = iota_sim, colour="black", linetype="dashed") +
  geom_line(aes(x=DCC_coef_post, y=Rate, col=K)) +
  facet_grid(beta~Measure) +
  theme_bw() +
  theme(legend.position="bottom",
        panel.spacing.x = unit(0.5, "lines"),
        panel.spacing.y = unit(0.5, "lines")) +
  xlab("Post break DCC parameter") + 
  ylab("Rejection rate")

library(patchwork)
p_CoVaR_joint <- ((p_break_CoVaR + theme(plot.margin = margin(0, 10, 0, 0))) + 
  (p_misspec_CoVaR + theme(plot.margin = margin(0, 0, 0, 10)))) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave("simulations/output/power_CoVaR.pdf", p_CoVaR_joint, width = 9, height = 5, units = "in")





# And now for the CoES and MES
p_break_CoES <- ggplot(eval_df %>% 
                          dplyr::filter(sim_setting=="BreakPoint", Measure %in% c("CoES", "MES"), Asset=="Joint", DCC_coef_post==0.85, n==1000, m==250, break_in_X=="Break in all series")) +
  geom_hline(yintercept = c(0,1), colour="black") +
  geom_hline(yintercept = iota_sim, colour="black", linetype="dashed") +
  geom_line(aes(x=Break_point, y=Rate, col=K)) +
  facet_grid(alpha ~ Measure) +
  theme_bw() +
  theme(legend.position="bottom",
        panel.spacing.x = unit(0.5, "lines"),
        panel.spacing.y = unit(0.5, "lines")) +
  xlab("Break point") + 
  ylab("Rejection rate")



p_misspec_CoES <- ggplot(eval_df %>% 
                            dplyr::filter(sim_setting=="ParamMisspec", Measure %in% c("CoES", "MES"), Asset=="Joint", n==1000, m==250, break_in_X=="Break in all series")) +
  geom_hline(yintercept = c(0,1), colour="black") +
  geom_hline(yintercept = iota_sim, colour="black", linetype="dashed") +
  geom_line(aes(x=DCC_coef_post, y=Rate, col=K)) +
  facet_grid(beta~Measure) +
  theme_bw() +
  theme(legend.position="bottom",
        panel.spacing.x = unit(0.5, "lines"),
        panel.spacing.y = unit(0.5, "lines")) +
  xlab("Post break DCC parameter") + 
  ylab("Rejection rate")

library(patchwork)
p_CoES_joint <- ((p_break_CoES + theme(plot.margin = margin(0, 10, 0, 0))) + 
                    (p_misspec_CoES + theme(plot.margin = margin(0, 0, 0, 10)))) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave("simulations/output/power_CoES.pdf", p_CoES_joint, width = 9, height = 5, units = "in")









################################################################################
# Power plot analyzing estimation effect
K_facetnames <- c("1"="K = 1", 
                  "2"="K = 2", 
                  "5"="K = 5",
                  "10"="K = 10")


eval_df_est_effect_CoVaR <- eval_df %>% 
  dplyr::filter(sim_setting=="EstWindow", Measure %in% c("CoVaR", "Reverse CoVaR"), Asset=="Joint", alpha==0.9, break_in_X=="Break in all series")

levels(eval_df_est_effect_CoVaR$E)[levels(eval_df_est_effect_CoVaR$E) == "5001"] <- "True parameter value"

ggplot(eval_df_est_effect_CoVaR) +
  geom_hline(yintercept = c(0,1), colour="black") +
  geom_hline(yintercept = 0.1, colour="black", linetype="dashed") +
  geom_line(aes(x=Break_point, y=Rate, col=E)) +
  facet_grid(Measure~K, labeller=labeller(K = K_facetnames)) +
  theme_bw() +
  theme(legend.position="bottom") +
  xlab("Break point") + 
  ylab("Rejection rate")

ggsave("simulations/output/power_by_EstimationEffect_CoVaR.pdf", width = 8, height = 5, units = "in")


# And for the CoES:
eval_df_est_effect_CoES <- eval_df %>% 
  dplyr::filter(sim_setting=="EstWindow", Measure %in% c("CoES", "MES"), Asset=="Joint", alpha==0.9, break_in_X=="Break in all series")

levels(eval_df_est_effect_CoES$E)[levels(eval_df_est_effect_CoES$E) == "5001"] <- "True parameter value"

ggplot(eval_df_est_effect_CoES) +
  geom_hline(yintercept = c(0,1), colour="black") +
  geom_hline(yintercept = 0.1, colour="black", linetype="dashed") +
  geom_line(aes(x=Break_point, y=Rate, col=E)) +
  facet_grid(Measure~K, labeller=labeller(K = K_facetnames)) +
  theme_bw() +
  theme(legend.position="bottom") +
  xlab("Break point") + 
  ylab("Rejection rate")

ggsave("simulations/output/power_by_EstimationEffect_CoES.pdf", width = 8, height = 5, units = "in")



################################################################################
# Power plot with break point on x-axis
ggplot(eval_df %>% 
         dplyr::filter(sim_setting=="BreakPoint", Asset=="Joint", DCC_coef_post==0.85, n==1000, m==250, alpha==0.9, beta==0.9)) +
  geom_hline(yintercept = c(0,1), colour="black") +
  geom_hline(yintercept = iota_sim, colour="black", linetype="dashed") +
  geom_line(aes(x=Break_point, y=Rate, col=K)) +
  facet_grid(break_in_X~Measure) +
  theme_bw() +
  theme(legend.position="bottom") +
  xlab("Break point") + 
  ylab("Rejection rate")

ggsave("simulations/output/power_by_breakpoint.pdf", width = 8, height = 5, units = "in")


# Corresponding presentation plot with CoVaRs only and break point on x-axis
ggplot(eval_df %>% 
         dplyr::filter(sim_setting=="BreakPoint", Measure %in% c("CoVaR", "Reversed CoVaR"), Asset=="Joint", 
                       DCC_coef_post==0.85, n==1000, m==250, alpha==0.9, beta==0.9)) +
  geom_hline(yintercept = c(0,1), colour="black") +
  geom_hline(yintercept = iota_sim, colour="black", linetype="dashed") +
  geom_line(aes(x=Break_point, y=Rate, col=K)) +
  facet_grid(break_in_X~Measure) +
  theme_bw() +
  theme(legend.position="bottom") +
  xlab("Break point") + 
  ylab("Rejection rate")

ggsave("simulations/output/power_by_breakpoint_CoVaRonly.pdf", width = 6, height = 4, units = "in")


# Different probability levels:
ggplot(eval_df %>% 
         dplyr::filter(sim_setting=="BreakPoint", Asset=="Joint", DCC_coef_post==0.85, n==1000, m==250, break_in_X=="Break in all series")) +
  geom_hline(yintercept = c(0,1), colour="black") +
  geom_hline(yintercept = iota_sim, colour="black", linetype="dashed") +
  geom_line(aes(x=Break_point, y=Rate, col=K)) +
  facet_grid(alpha ~ Measure) +
  theme_bw() +
  theme(legend.position="bottom") +
  xlab("Break point") + 
  ylab("Rejection rate")

ggsave("simulations/output/power_by_breakpoint_problevel.pdf", width = 8, height = 5, units = "in")




################################################################################
# Power plot with misspecified parameter on x-axis

ggplot(eval_df %>% 
         dplyr::filter(sim_setting=="ParamMisspec", Asset=="Joint", n==1000, m==250)) +
# geom_vline(xintercept = 0.7, colour="grey") +
  geom_hline(yintercept = c(0,1), colour="black") +
  geom_hline(yintercept = iota_sim, colour="black", linetype="dashed") +
  geom_line(aes(x=DCC_coef_post, y=Rate, col=K)) +
  facet_grid(beta~Measure) +
  theme_bw() +
  theme(legend.position="bottom") +
  xlab("Post break DCC parameter") + 
  ylab("Rejection rate")

ggsave("simulations/output/power_by_misspecification.pdf", width = 8, height = 5, units = "in")


# Corresponding presentation plot with CoVaRs only and misspecified parameter on x-axis
ggplot(eval_df %>% 
         dplyr::filter(sim_setting=="ParamMisspec", Measure %in% c("CoVaR", "Reversed CoVaR"), Asset=="Joint", n==1000, m==250, alpha==0.9, beta==0.9)) +
#  geom_vline(xintercept = 0.7, colour="grey") +
  geom_hline(yintercept = c(0,1), colour="black") +
  geom_hline(yintercept = iota_sim, colour="black", linetype="dashed") +
  geom_line(aes(x=DCC_coef_post, y=Rate, col=K)) +
  facet_grid(break_in_X~Measure) +
  theme_bw() +
  theme(legend.position="bottom") +
  xlab("DCC parameter after break") + 
  ylab("Rejection rate")

ggsave("simulations/output/power_by_misspecification_CoVaRonly.pdf", width = 6, height = 4, units = "in")






################################################################################ 
###    Power Plots with Analyzing Window Lengths
################################################################################ 

eval_df_windows <- eval_df %>% 
  dplyr::filter(sim_setting=="MonitoringLengths", 
                alpha == 0.9,
                Asset=="Joint", 
                Break_point==0,
                n==1000,
                K==5, 
                break_in_X=="Break in all series") %>%
  mutate(m=as.numeric(m),
         ARL = (ARL + m - 1)/n) %>%
  rename("Relative ARL" = "ARL",
         "Rejection rate" = "Rate") %>%
  pivot_longer(
    cols = c("Relative ARL", "Rejection rate"),
    names_to = "Displayed rate",
    values_to = "rate"
  )


# Different probability levels:
p_break_CoVaR_m <- ggplot(eval_df_windows %>% filter(Measure %in% c("CoVaR"))) +
  geom_hline(yintercept = c(0,1), colour="black") +
  geom_line(aes(x=m, y=rate, col=`Displayed rate`)) +
  facet_wrap(
    ~ DCC_coef_post,
    labeller = as_labeller(
      c(
        "0.75" = "beta[post] == 0.75",
        "0.8"  = "beta[post] == 0.8",
        "0.85" = "beta[post] == 0.85"
      ),
      default = label_parsed
    )
  ) +
  theme_bw() +
  theme(legend.position="bottom",
        panel.spacing.x = unit(0.5, "lines"),
        panel.spacing.y = unit(0.5, "lines")) +
  scale_x_log10()+
  xlab("m") + 
  ylab("Rejection rate / relative ARL")

p_break_CoVaR_m

ggsave("simulations/output/power_by_MonitoringLength_CoVaR.pdf", width = 8, height = 3.5, units = "in")


