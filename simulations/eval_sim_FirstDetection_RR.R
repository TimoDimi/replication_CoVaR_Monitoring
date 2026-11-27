library(tidyverse)
library(stringr)
library(scales)
library(patchwork)


eval_byAsset <- readRDS("simulations/data/sim_eval_firstdetection_processed_20261026.rds")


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
         # n=factor(n),
         # m=factor(m),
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
         # n=factor(n),
         # m=factor(m),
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
###    Size combined for CoVaR, CoES, MES, RCoVaR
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
  xtable::xtable(digits=rep(2,14))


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
    filter(Measure!="Reverse CoVaR") %>%
    select("Measure", "Joint", "X", "1", "2", "3", "4", "5") %>%
    rename("CoVaR_1"=`1`,
           "CoVaR_2"=`2`,
           "CoVaR_3"=`3`,
           "CoVaR_4"=`4`,
           "CoVaR_5"=`5`,
           "VaR_1" = "X"),
  eval_individual_df %>% 
    filter(Measure=="Reverse CoVaR") %>%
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
  print(file="simulations/output/size_first_individual.txt", include.rownames=FALSE, booktabs=TRUE)







################################################################################ 
###    Size individually for CoVaR, CoES, MES, RCoVaR
################################################################################ 

eval_size_individual_print <- tibble()

for (Measure_loop in c("CoVaR", "CoES", "MES")){
  for (alpha_loop in c(0.9, 0.95)){
    
    # Size table disecting rejection rates per stocks
    eval_individual_df_10 <- eval_df %>% 
      filter( (sim_setting == "BreakPoint" & Break_point==1000)) %>%
      filter(K==10, alpha==alpha_loop, break_in_X=="No Break in X") %>%
      select(Measure, K, alpha, Asset,  Rate) %>%
      mutate(Rate = 100*Rate) %>%
      tidyr::pivot_wider(names_from = c("Asset"),
                         values_from="Rate") 
    
    eval_size_individual_print_10 <- eval_individual_df_10 %>% 
      filter(Measure==Measure_loop) %>%
      select("Measure", "K", "alpha", "Joint", "X", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10") %>%
      rename("CoVaR_1"=`1`,
             "CoVaR_2"=`2`,
             "CoVaR_3"=`3`,
             "CoVaR_4"=`4`,
             "CoVaR_5"=`5`,
             "CoVaR_6"=`6`,
             "CoVaR_7"=`7`,
             "CoVaR_8"=`8`,
             "CoVaR_9"=`9`,
             "CoVaR_10"=`10`,
             "VaR_1" = "X")
    
    
    # Size table disecting rejection rates per stocks
    eval_individual_df_5 <- eval_df %>% 
      filter( (sim_setting == "BreakPoint" & Break_point==1000)) %>%
      filter(K==5, alpha==alpha_loop, break_in_X=="No Break in X") %>%
      select(Measure, K, alpha, Asset,  Rate) %>%
      mutate(Rate = 100*Rate) %>%
      tidyr::pivot_wider(names_from = c("Asset"),
                         values_from="Rate") 
    
    eval_size_individual_print_5 <- eval_individual_df_5 %>% 
      filter(Measure==Measure_loop) %>%
      select("Measure", "K", "alpha", "Joint", "X", "1", "2", "3", "4", "5") %>%
      rename("CoVaR_1"=`1`,
             "CoVaR_2"=`2`,
             "CoVaR_3"=`3`,
             "CoVaR_4"=`4`,
             "CoVaR_5"=`5`,
             "VaR_1" = "X")
    
    # Size table disecting rejection rates per stocks
    eval_individual_df_2 <- eval_df %>% 
      filter( (sim_setting == "BreakPoint" & Break_point==1000)) %>%
      filter(K==2, alpha==alpha_loop, break_in_X=="No Break in X") %>%
      select(Measure, K, alpha, Asset,  Rate) %>%
      mutate(Rate = 100*Rate) %>%
      tidyr::pivot_wider(names_from = c("Asset"),
                         values_from="Rate") 
    
    eval_size_individual_print_2 <- eval_individual_df_2 %>% 
      filter(Measure==Measure_loop) %>%
      select("Measure", "K", "alpha", "Joint", "X", "1", "2") %>%
      rename("CoVaR_1"=`1`,
             "CoVaR_2"=`2`,
             "VaR_1" = "X")
    
    # Size table disecting rejection rates per stocks
    eval_individual_df_1 <- eval_df %>% 
      filter( (sim_setting == "BreakPoint" & Break_point==1000)) %>%
      filter(K==1, alpha==alpha_loop, break_in_X=="No Break in X") %>%
      select(Measure, K, alpha, Asset,  Rate) %>%
      mutate(Rate = 100*Rate) %>%
      tidyr::pivot_wider(names_from = c("Asset"),
                         values_from="Rate") 
    
    eval_size_individual_print_1 <- eval_individual_df_1 %>% 
      filter(Measure==Measure_loop) %>%
      select("Measure", "K", "alpha", "Joint", "X", "1") %>%
      rename("CoVaR_1"=`1`,
             "VaR_1" = "X")
    
    
    eval_size_individual_print <- 
      bind_rows(eval_size_individual_print,
                eval_size_individual_print_10,
                eval_size_individual_print_5, 
                eval_size_individual_print_2,
                eval_size_individual_print_1)
    
  }
}


eval_size_individual_print


for (Measure_loop in c("CoVaR", "CoES", "MES")){
  eval_size_individual_print %>%
    filter(Measure == Measure_loop) %>%
    arrange(alpha, K) %>%
    mutate(empty1=NA, empty2=NA, empty3=NA, empty4=NA) %>%
    dplyr::select(3, empty2,
                  2, empty3,
                  4, empty4,
                  5:15) %>%
    xtable::xtable(digits=rep(2,18)) %>%
    print(file=paste0("simulations/output/size_first_individual_",Measure_loop,".txt"), include.rownames=FALSE, booktabs=TRUE)
}







# Reverse CoVaR
eval_size_individual_print_RCoVaR <- tibble()
for (alpha_loop in c(0.9, 0.95)){
  
  # Size table disecting rejection rates per stocks
  eval_size_individual_print_RCoVaR_10 <- eval_df %>% 
    filter((Measure=="Reverse CoVaR" & sim_setting == "BreakPoint" & Break_point==1000)) %>%
    filter(K==10, alpha==alpha_loop, break_in_X=="No Break in X") %>%
    select(Measure, K, alpha, Asset,  Rate) %>%
    mutate(Rate = 100*Rate) %>%
    tidyr::pivot_wider(names_from = c("Asset"),
                       values_from="Rate") %>%
    select("Measure", "K", "alpha", "Joint", 
           "VaR_1", "VaR_2", "VaR_3", "VaR_4", "VaR_5", "VaR_6", "VaR_7", "VaR_8", "VaR_9", "VaR_10",
           "CoVaR_1", "CoVaR_2", "CoVaR_3", "CoVaR_4", "CoVaR_5", "CoVaR_6", "CoVaR_7", "CoVaR_8", "CoVaR_9", "CoVaR_10")  %>%
    pivot_longer(
      cols = matches("^(VaR|CoVaR)_"),
      names_to = c("Type", "Index"),
      names_pattern = "(VaR|CoVaR)_(\\d+)",
      values_to = "Value"
    ) %>%
    pivot_wider(
      names_from  = Index,
      values_from = Value
    )
  
  
  eval_size_individual_print_RCoVaR_5 <- eval_df %>% 
    filter((Measure=="Reverse CoVaR" & sim_setting == "BreakPoint" & Break_point==1000)) %>%
    filter(K==5, alpha==alpha_loop, break_in_X=="No Break in X") %>%
    select(Measure, K, alpha, Asset,  Rate) %>%
    mutate(Rate = 100*Rate) %>%
    tidyr::pivot_wider(names_from = c("Asset"),
                       values_from="Rate") %>%
    select("Measure", "K", "alpha", "Joint", 
           "VaR_1", "VaR_2", "VaR_3", "VaR_4", "VaR_5",
           "CoVaR_1", "CoVaR_2", "CoVaR_3", "CoVaR_4", "CoVaR_5")  %>%
    pivot_longer(
      cols = matches("^(VaR|CoVaR)_"),
      names_to = c("Type", "Index"),
      names_pattern = "(VaR|CoVaR)_(\\d+)",
      values_to = "Value"
    ) %>%
    pivot_wider(
      names_from  = Index,
      values_from = Value
    )
  
  
  eval_size_individual_print_RCoVaR_2 <- eval_df %>% 
    filter((Measure=="Reverse CoVaR" & sim_setting == "BreakPoint" & Break_point==1000)) %>%
    filter(K==2, alpha==alpha_loop, break_in_X=="No Break in X") %>%
    select(Measure, K, alpha, Asset,  Rate) %>%
    mutate(Rate = 100*Rate) %>%
    tidyr::pivot_wider(names_from = c("Asset"),
                       values_from="Rate") %>%
    select("Measure", "K", "alpha", "Joint", 
           "VaR_1", "VaR_2", 
           "CoVaR_1", "CoVaR_2")  %>%
    pivot_longer(
      cols = matches("^(VaR|CoVaR)_"),
      names_to = c("Type", "Index"),
      names_pattern = "(VaR|CoVaR)_(\\d+)",
      values_to = "Value"
    ) %>%
    pivot_wider(
      names_from  = Index,
      values_from = Value
    )
  
  
  eval_size_individual_print_RCoVaR <- 
    bind_rows(eval_size_individual_print_RCoVaR,
              eval_size_individual_print_RCoVaR_10,
              eval_size_individual_print_RCoVaR_5, 
              eval_size_individual_print_RCoVaR_2)
  
}


eval_size_individual_print_RCoVaR %>%
  arrange(alpha, K) %>%
  mutate(empty1=NA, empty2=NA, empty3=NA, empty4=NA, empty5=NA) %>%
  dplyr::select(3, empty2,
                2, empty3,
                4, empty4,
                5, empty5,
                6:15) %>%
  xtable::xtable(digits=rep(2,19)) %>%
  print(file="simulations/output/size_first_individual_RevCoVaR.txt", include.rownames=FALSE, booktabs=TRUE)













################################################################################ 
###    Evaluate power of the individual detectors
################################################################################ 

eval_IndDet_SystemicRisk <- eval_df %>% 
  filter(sim_setting=="BreakPoint", 
         K==5, 
         alpha == 0.9, beta==0.9, 
         Measure!="Reverse CoVaR",
         break_in_X=="Break in all series") %>%
  filter(Asset %in% c("1","2","3","4","5","X","Joint")) %>%
  rowwise() %>%
  mutate(Series = Asset,
         Detector = case_when((!is.na(as.numeric(Asset)) ~ "CoVaR"),
                              (Asset=="Joint") ~ "Joint",
                              (Asset=="X") ~ "VaR"))

eval_IndDet_RevCoVaR <- eval_df %>% 
  filter(sim_setting=="BreakPoint", 
         K==5, 
         alpha == 0.9, beta==0.9, 
         Measure=="Reverse CoVaR",
         break_in_X=="Break in all series") %>%
  filter(!(Asset %in% c("1","2","3","4","5","X"))) %>%
  rowwise() %>%
  mutate(Series = str_split(Asset, "_")[[1]][2],
         Detector = str_split(Asset, "_")[[1]][1]) %>%
  mutate(Series = ifelse(is.na(Series), "Joint", Series))


eval_IndDet <- bind_rows(eval_IndDet_SystemicRisk, eval_IndDet_RevCoVaR)


eval_IndDet <- eval_IndDet %>%
  mutate(
    Detector = recode(Detector,
                      "CoVaR" = "Systemic Risk",
                      "Joint" = "Joint",
                      "VaR"   = "VaR") |> 
      factor(levels = c("Joint", "VaR", "Systemic Risk"))
  )

linetypes_manual <- c("Joint"="solid", "VaR"="longdash", "Systemic Risk"="dotdash")



eval_IndDet$Series <- factor(eval_IndDet$Series, 
                             levels = c("Joint", "X", "1","2","3","4","5"))

colors_manual <- c("black", "blue", hue_pal()(5))
names(colors_manual) <- levels(eval_IndDet$Series)

# Plot
ggplot(eval_IndDet %>% filter(Measure %in% c("CoVaR", "Reverse CoVaR"))) +
  geom_vline(xintercept = 0.7, colour = "grey") +
  geom_hline(yintercept = 0.1, colour = "black", linetype = "dashed") +
  geom_line(aes(x = Break_point, y = Rate,
                col = Series, linetype = Detector),
            linewidth = 1) +
  facet_grid(~Measure) +
  scale_linetype_manual(values = linetypes_manual) +
  scale_color_manual(values = colors_manual) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(-4, "pt"),   # tighten rows
    legend.margin = margin(t = 2, b = 2) # tighten outer margin
  ) +
  guides(
    color    = guide_legend(title = "Series",   nrow = 1, keywidth = unit(1.5, 'cm')),
    linetype = guide_legend(title = "Detector", nrow = 1, keywidth = unit(1.8, 'cm'))
  ) +
  xlab("Break point") + 
  ylab("Rejection rate")


ggsave("simulations/output/power_first_detectors_CoVaR.pdf", width = 8, height = 4, units = "in")



# Plot
ggplot(eval_IndDet %>% filter(Measure %in% c("CoES", "MES"))) +
  geom_vline(xintercept = 0.7, colour = "grey") +
  geom_hline(yintercept = 0.1, colour = "black", linetype = "dashed") +
  geom_line(aes(x = Break_point, y = Rate,
                col = Series, linetype = Detector),
            linewidth = 1) +
  facet_grid(~Measure) +
  scale_linetype_manual(values = linetypes_manual) +
  scale_color_manual(values = colors_manual) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(-4, "pt"),   # tighten rows
    legend.margin = margin(t = 2, b = 2) # tighten outer margin
  ) +
  guides(
    color    = guide_legend(title = "Series",   nrow = 1, keywidth = unit(1.5, 'cm')),
    linetype = guide_legend(title = "Detector", nrow = 1, keywidth = unit(1.8, 'cm'))
  ) +
  xlab("Break point") + 
  ylab("Rejection rate")


ggsave("simulations/output/power_first_detectors_CoES.pdf", width = 8, height = 4, units = "in")






################################################################################ 
###    Evaluate power of the individual detectors with different Q matrices!
################################################################################ 

eval_IndDet_Q_SystemicRisk <- eval_df %>% 
  filter(sim_setting=="CorrelationQ", 
         K==5, 
         alpha == 0.9, beta==0.9, 
         Measure!="Reverse CoVaR",
         break_in_X=="Break in all series") %>%
  filter(Asset %in% c("1","2","3","4","5","X","Joint")) %>%
  rowwise() %>%
  mutate(Series = Asset,
         Detector = case_when((!is.na(as.numeric(Asset)) ~ "CoVaR"),
                              (Asset=="Joint") ~ "Joint",
                              (Asset=="X") ~ "VaR"))


eval_IndDet_Q_RevCoVaR <- eval_df %>% 
  filter(sim_setting=="CorrelationQ", 
         K==5, 
         alpha == 0.9, beta==0.9, 
         Measure=="Reverse CoVaR",
         break_in_X=="Break in all series") %>%
  filter(!(Asset %in% c("1","2","3","4","5","X"))) %>%
  rowwise() %>%
  mutate(Series = str_split(Asset, "_")[[1]][2],
         Detector = str_split(Asset, "_")[[1]][1]) %>%
  mutate(Series = ifelse(is.na(Series), "Joint", Series))


eval_IndDet_Q <- bind_rows(eval_IndDet_Q_SystemicRisk, eval_IndDet_Q_RevCoVaR)


eval_IndDet_Q <- eval_IndDet_Q %>%
  mutate(
    Detector = recode(Detector,
                      "CoVaR" = "Systemic Risk",
                      "Joint" = "Joint",
                      "VaR"   = "VaR") |> 
      factor(levels = c("Joint", "VaR", "Systemic Risk"))
  )

linetypes_manual <- c("Joint"="solid", "VaR"="longdash", "Systemic Risk"="dotdash")



eval_IndDet_Q$Series <- factor(eval_IndDet_Q$Series, 
                             levels = c("Joint", "X", "1","2","3","4","5"))

colors_manual <- c("black", "blue", hue_pal()(5))
names(colors_manual) <- levels(eval_IndDet_Q$Series)


# Plot for CoVaR and RevCoVaR
ggplot(eval_IndDet_Q) +
  geom_vline(xintercept = 0.7, colour = "grey") +
  geom_hline(yintercept = 0.1, colour = "black", linetype = "dashed") +
  geom_line(aes(x = Break_point, y = Rate,
                col = Series, linetype = Detector),
            linewidth = 1) +
  facet_grid(Q_bar~Measure) +
  scale_linetype_manual(values = linetypes_manual) +
  scale_color_manual(values = colors_manual) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(-4, "pt"),   # tighten rows
    legend.margin = margin(t = 2, b = 2) # tighten outer margin
  ) +
  guides(
    color    = guide_legend(title = "Series",   nrow = 1, keywidth = unit(1.5, 'cm')),
    linetype = guide_legend(title = "Detector", nrow = 1, keywidth = unit(1.8, 'cm'))
  ) +
  xlab("Break point") + 
  ylab("Rejection rate")


ggsave("simulations/output/power_first_detectors_AllMeasures_Qchoices.pdf", width = 10, height = 10, units = "in")












