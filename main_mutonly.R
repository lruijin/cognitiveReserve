#install.packages("lavaan")
library(lavaan)
rm(list = ls())
setwd("/Projects/Jorge/code")

data <- read.csv("../data/longitudinal_D2525.csv", na.strings = c(""))
data <- data %>%
  group_by(newid18) %>%
  tidyr::fill(HISPANIC, RACE, FAMILYID, .direction = "downup") %>%
  ungroup()
data$race01 = ifelse(data$RACE=="White",0,1)
data <- data %>%
  mutate(CSF_pT217_AB24 = pT217/CSF_xMAP_AB42)
#### -------- Clean the new D2525 dataset to match the D1821 dataset -----
D_var = c("visitage","EDUC","race01","gender","SES","VBS")
B_var = c("CSF_pT217_AB24", "CSF_xMAP_ptau","CSF_xMAP_tau","PIB_fSUVR_rsf_TOT_CORTMEAN", 
          "MR_TOTV_HIPPOCAMPUS","MR_TOTV_CORTEX", "MR_TOTV_INTRACRANIAL",
          "FDG_fSUVR_rsf_TOT_CORTMEAN")


data_v0 <- data %>%
  group_by(newid18) %>%
  mutate(
    n_missing = rowSums(is.na(across(all_of(c(B_var,D_var))))),
    all_missing = all(n_missing > 0)
  ) %>%
  arrange(newid18, visitage) %>%  # ensure chronological order
  filter(
    if (all(all_missing)) row_number() == 1              # case 1: all rows have missing ??? pick earliest
    else if (any(n_missing > 0)) row_number() == 1       # case 2: some missing ??? pick earliest
    else n_missing == min(n_missing) & row_number() == 1 # case 3: complete ??? pick row with most complete data
  ) %>%
  ungroup() %>%
  select(-n_missing, -all_missing)

apply(data_v0[,c(D_var,B_var)], 2, function(x) sum(!is.na(x))/length(x))
apply(data_v0[,c(D_var,B_var)], 2, function(x) sum(!is.na(x)))


# update the longitudinal dataset with the new baseline, defined as the first visit with complete data if any.

long_updated <- data %>% 
  mutate(visit_date = as.Date(visit_date)) %>%
  left_join(data_v0 %>% select(newid18, visit_date) %>% 
              mutate(baseline_date = as.Date(visit_date)) %>% 
              select(-visit_date), by = "newid18") %>%
    filter(visit_date >= baseline_date) # 1067

data_v0 = data_v0 %>% filter(Mutation == 1) # 439


apply(data_v0[,c(D_var,B_var)], 2, function(x) sum(!is.na(x))/length(x))
apply(data_v0[,c(D_var,B_var)], 2, function(x) sum(!is.na(x)))
# Normalize hippo campus volume
hippo_lm = lm(MR_TOTV_HIPPOCAMPUS ~ MR_TOTV_INTRACRANIAL, data = data_v0)
summary(hippo_lm)
data_v0$MR_TOTV_HIPPOCAMPUS_NORM = data_v0$MR_TOTV_HIPPOCAMPUS - (hippo_lm$coefficients[2] * (
    data_v0$MR_TOTV_INTRACRANIAL - mean(data_v0$MR_TOTV_INTRACRANIAL, na.rm = T)
))

cortex_lm = lm(MR_TOTV_CORTEX ~ MR_TOTV_INTRACRANIAL, data = data_v0)
data_v0$MR_TOTV_CORTEX_NORM = data_v0$MR_TOTV_CORTEX - (cortex_lm$coefficients[2] * (
    data_v0$MR_TOTV_INTRACRANIAL - mean(data_v0$MR_TOTV_INTRACRANIAL, na.rm = T)
))

# Use the entire longitudinal data (Mutation not filtered)
long_pred <- long_updated 
# Apply intracranial volume normalization using fitted coefficients
long_pred$MR_TOTV_HIPPOCAMPUS_NORM <- long_pred$MR_TOTV_HIPPOCAMPUS - (hippo_lm$coefficients[2] * (
  long_pred$MR_TOTV_INTRACRANIAL - mean(data_v0$MR_TOTV_INTRACRANIAL, na.rm = TRUE)
))

long_pred$MR_TOTV_CORTEX_NORM <- long_pred$MR_TOTV_CORTEX - (cortex_lm$coefficients[2] * (
  long_pred$MR_TOTV_INTRACRANIAL - mean(data_v0$MR_TOTV_INTRACRANIAL, na.rm = TRUE)
))

B_var = c(B_var[-(5:7)], "MR_TOTV_HIPPOCAMPUS_NORM", "MR_TOTV_CORTEX_NORM")

data_v0_z = apply(data_v0[,c(D_var[-(3:4)],B_var)], 2, scale)
data_v0_z = cbind(data_v0_z,data_v0[,D_var[3:4]])

# Variables that were scaled
vars_to_scale <- c(D_var[-(3:4)], B_var)  # drop race and gender from scaling

# Means and SDs from training data
means <- sapply(data_v0[, vars_to_scale], mean, na.rm = TRUE)
sds   <- sapply(data_v0[, vars_to_scale], sd, na.rm = TRUE)

# Apply scaling to longitudinal data
long_pred_scaled <- long_pred
long_pred_scaled[, vars_to_scale] <- scale(
  long_pred[, vars_to_scale],
  center = means,
  scale = sds
)

# Add back unscaled race and gender, rename RACE
long_pred_scaled$RACE <- long_pred$race01
long_pred_scaled$gender <- long_pred$gender
long_pred_scaled$Cognition <- long_pred_scaled$CognitiveComposite
# write.csv(long_pred_scaled, file = "../data/predict_dataset.csv")
data_v0_z = data.frame(data_v0_z, Cognition = data_v0[,"CognitiveComposite"])
names(data_v0_z)[c(12,14)] = c("RACE", "Cognition")
D_var[3] = "RACE"

library(psych)
corr.test(data_v0_z[,c(D_var, B_var)])
#### ------------------ Model 1: MRI biomarkers only ----------------- #####
## In this section, we use MRI biomarkers only to account for current available
## biomarkers. 
model_Cognition <- '
  # Decompose Cognition
    memd ~ a0*visitage + a*RACE + b*gender + c0*EDUC + c*PA_cat + d*SES + e*VBS 
  # One fixed regression coefficient for model identification
  # Coefficient selected to fix memd variance at 1.0
    memb ~ b0*MR_TOTV_HIPPOCAMPUS_NORM + k*MR_TOTV_CORTEX_NORM
  # One fixed regression coefficient for model identification
  # Coefficient selected to fix memb variance at 1.0
    memr =~ start(1)*Cognition
    memd =~ start(1)*Cognition
    memb =~ start(1)*Cognition
    Cognition ~~ 1*Cognition
  # Measurement error ????" reliability =.85
    memd ~~ 0*memd
    memb ~~ 0*memb
    memr ~~ 1*memr
  # Residual correlations of memory components constrained to 0.0
    memd ~~ 0*memb + 0*memr 
    memb ~~ 0*memr
  # Residual correlations of memory components with MRI and demographic variables 
  # constrained to 0.0
    memr ~  0*visitage + 0*RACE + 0*gender + 0*PA_cat + 0*EDUC+ 0*SES + 0*VBS +
    0*MR_TOTV_HIPPOCAMPUS_NORM + 0*MR_TOTV_CORTEX_NORM
    memd ~  0*MR_TOTV_HIPPOCAMPUS_NORM + 0*MR_TOTV_CORTEX_NORM
    memb ~ 0*visitage + 0*RACE + 0*gender + 0*PA_cat + 0*EDUC + 0*SES + 0*VBS  
'

model_cog.fit <- sem(model_Cognition, data = data_v0_z)

summary(model_cog.fit, standardized = T)

## summarize correlation matrices
lavInspect(model_cog.fit, 'cor.lv')

## corrlations between random variables and observed variables.
lav.Lvs = lavPredict(model_cog.fit, data_v0_z)
comp.idx = apply(data_v0[,c(D_var,B_var[6:7],"CognitiveComposite")],
                 1,function(x) all(!is.na(x)))
round(cor(cbind(lav.Lvs,data_v0[comp.idx,c(D_var,B_var[6:7],"CognitiveComposite")])),3)
memr_cog = memd_cog = memb_cog = rep(NA,nrow(data_v0_z))
memr_cog[comp.idx] = lav.Lvs[,1]
memd_cog[comp.idx] = lav.Lvs[,2]
memb_cog[comp.idx] = lav.Lvs[,3]
data_v0$memr_cog = memr_cog
data_v0$memd_cog = memd_cog
data_v0$memb_cog = memb_cog
names(data_v0)
write.csv(data_v0,file = "../workingdata_v0_MRI.csv",row.names = F)
save('model_cog.fit', 'model_Cognition', file = "LVM_MRI.Rdata")

model_cog.fit@Fit
lavModel = model_cog.fit@Model
lav_model_get_parameters(lavModel)

#### ------------------- Baseline CDR-SB ------------------------ ####
rm(list= ls())
data <- read.csv("../data/D1821_work.csv")
data_v0 = read.csv("../data/workingdata_v0_MRI.csv")
data_v0$memr_cog_z = scale(data_v0$memr_cog)
data_v0$memb_cog_z = scale(data_v0$memb_cog)
data_v0$memd_cog_z = scale(data_v0$memd_cog)
library(dplyr)
library(ggplot2)
library(parameters)
library(emmeans)
library(multcomp)
data <- data %>% dplyr::select(newid13, FAMILYID, DIAN_EYO, CDRSUM, cdrglob, visit)
names(data)[1] <- "ID"
names(data_v0)[1] <- "ID"
data <- data %>% dplyr::inner_join(data_v0 %>% dplyr::select(memr_cog, memd_cog, memb_cog,
                                                             memr_cog_z,memd_cog_z,memb_cog_z,
                                                             ID))

data_id <- data %>% dplyr::select(ID, FAMILYID)
data_id <- na.omit(data_id)
data <- data[,-2]
data <- data %>% dplyr::inner_join(data_id)
# data$logCDRSUM = log(1+data$CDRSUM)
# data$CDRSUM01 = ifelse(data$CDRSUM == 0, 0,1)
# baseline CDR-SB
library(GLMMadaptive)
baseCDRSB_ziLognormal <- 
    mixed_model(fixed = CDRSUM ~ DIAN_EYO * (memr_cog_z + memd_cog_z + memb_cog_z), 
                random = ~1|FAMILYID,
                data = data[data$visit == "v00",], 
                zi_fixed = ~ DIAN_EYO * (memr_cog_z + memd_cog_z + memb_cog_z),
                zi_random = ~1|FAMILYID,
                family = hurdle.lognormal())
summary(baseCDRSB_ziLognormal)
# library(glmmTMB)
# baseCDRSB_ziGamma <- glmmTMB(CDRSUM ~ DIAN_EYO * (memr_cog_z + memd_cog_z +
#                                                   memb_cog_z) + (1|FAMILYID),
#                            family = ziGamma(link = "log"), REML = F,
#                            ziformula = ~ .,
#                            data = subset(data, visit == "v00"))
# summary(baseCDRSB_ziGamma)
expit = function(x){
    exp(x) / (1+exp(x))
}
expit_1d = function(x){
    return(exp(x)/(1+exp(x))^2)
}
model_parameters(baseCDRSB_ziLognormal, exponentiate = T)
emm <- emmeans(baseCDRSB_ziLognormal,   ~ DIAN_EYO|memr_cog_z, type="response", component="cond",
               at = list(memr_cog_z = seq(-4,2.7,0.5)))
newdata = expand.grid(seq(-15,5,4), quantile(data_v0$memr_cog_z, c(0.25,0.5,0.75), na.rm = T))
names(newdata) = c("DIAN_EYO", "memr_cog_z")
newdata = data.frame(newdata, memb_cog_z = 0, memd_cog_z = 0)
# boot.res = bootstrap_parameters(data =  data[data$visit == "v00",], iterations = 50)
out = predict(baseCDRSB_ziLognormal, 
              newdata, type_pred = "link", type = "zero_part", se.fit =T)
out$se.fit = expit_1d(out$pred) * out$se.fit
out$pred = expit(out$pred)

plot_data = data.frame(newdata, pred = out$pred, lwr = out$pred - 1.96*out$se.fit,
                       upr = out$pred + 1.96 * out$se.fit)
plot_data$memr_cog_z = factor(plot_data$memr_cog_z, 
                              labels = c("Low", "Medium", "High"))
plot_p <- ggplot(plot_data, aes(x = DIAN_EYO, y = pred, group = memr_cog_z))+
    geom_pointrange(aes(ymin = lwr, ymax = upr, col = memr_cog_z),
                    position = position_dodge(width = 1))+
    geom_line(aes(col = memr_cog_z), position = position_dodge(width = 1)) +
    #geom_hline(yintercept = 0, linetype = 2) +
    labs(y = "P(CDR-SB =0)", x = "Estimated Year of Onset (EYO)", col = "Cognitive reserve") +
    theme_classic()

out = as.matrix(cbind(1,newdata, newdata[,1] * newdata[,-1])) %*% 
    matrix(fixef(baseCDRSB_ziLognormal),ncol = 1) * 
    (1-predict(baseCDRSB_ziLognormal, newdata, type_pred = "response", type = "zero_part"))
plot_data1 = data.frame(newdata, pred = out)
plot_data1$memr_cog_z = factor(plot_data1$memr_cog_z, 
                               labels = c("Low", "Medium", "High"))
ggplot(plot_data1, aes(x = DIAN_EYO, y = exp(pred), col = memr_cog_z)) + 
    geom_line()

#### ------------------ Longitudinal model ------------------------- ####
# only random intercept
CDRSB_ziLognormal <- 
    mixed_model(fixed = CDRSUM ~ DIAN_EYO * (memr_cog_z + memd_cog_z + memb_cog_z), 
                random = ~1|ID,
                data = data, 
                zi_fixed = ~ DIAN_EYO* (memr_cog_z + memd_cog_z + memb_cog_z),
                zi_random = ~1|ID,
                family = hurdle.lognormal())
summary(CDRSB_ziLognormal)
model_parameters(CDRSB_ziLognormal, exponentiate = T)

#### ---------------- Model 2: Other biomarkers in ------------------ ####
model_Cognition <- '
  # Decompose Cognition
    memd ~ -0.081*visitage + a*RACE + b*gender + c*EDUC + d*SES + e*VBS 
  # One fixed regression coefficient for model identification
  # Coefficient selected to fix memd variance at 1.0
    memb ~  0.147*MR_TOTV_HIPPOCAMPUS_NORM + MR_TOTV_CORTEX_NORM + b3 * CSF_pT217_AB24 +
    b4 * CSF_xMAP_ptau + b5 * CSF_xMAP_tau +
    b6 * PIB_fSUVR_rsf_TOT_CORTMEAN + 
    b7 * FDG_fSUVR_rsf_TOT_CORTMEAN
  # One fixed regression coefficient for model identification
  # Coefficient selected to fix memb variance at 1.0
    memr =~ NA*Cognition
    memd =~ NA*Cognition
    memb =~ NA*Cognition
    Cognition ~~ .12*Cognition
  # Measurement error ????" reliability =.85
    memd ~~ 0*memd
    memb ~~ 0*memb
    memr ~~ 1*memr
  # Residual correlations of memory components constrained to 0.0
    memd ~~ 0*memb+0*memr
    memb ~~ 0*memr
  # Residual correlations of memory components with MRI and demographic variables 
  # constrained to 0.0
    memr ~  0*visitage + 0*RACE + 0*gender + 0*EDUC+ 0*SES + 0*VBS +
    0*MR_TOTV_HIPPOCAMPUS_NORM + 0*MR_TOTV_CORTEX_NORM + 0 * CSF_pT217_AB24 +
    0 * CSF_xMAP_ptau + 0 * CSF_xMAP_tau +
    0 * PIB_fSUVR_rsf_TOT_CORTMEAN + 
    0 * FDG_fSUVR_rsf_TOT_CORTMEAN
    memd ~  0*MR_TOTV_HIPPOCAMPUS_NORM + 0*MR_TOTV_CORTEX_NORM + 0 * CSF_pT217_AB24 +
    0 * CSF_xMAP_ptau + 0 * CSF_xMAP_tau +
    0 * PIB_fSUVR_rsf_TOT_CORTMEAN + 
    0 * FDG_fSUVR_rsf_TOT_CORTMEAN
    memb ~ 0*visitage + 0*RACE + 0*gender +  0*EDUC + 0*SES + 0*VBS
    
  # Correlations empirically identified as not statistically significant constrained to 0.0
  # to facilitate model convergence
    # visitage ~~ 0*EDUC + 0*RACE +0*gender + 0*SES + 0*VBS
    # EDUC ~~ 0* visitage + 0*RACE + 0*gender + 0*SES + 0*VBS + 0*CSF_pTau_AB42 + 0*FDG_fSUVR_rsf_TOT_CORTMEAN+0*MR_TOTV_CORTEX_NORM+0*RACE+0*gender
    # SES ~~  + 0*VBS + 0* CSF_xMAP_AB42+ 0* PIB_fSUVR_rsf_TOT_CORTMEAN + 0*FDG_fSUVR_rsf_TOT_CORTMEAN+0*MR_TOTV_CORTEX_NORM+0*gender
    # VBS~~0*CSF_xMAP_tau+0*CSF_xMAP_ptau+0*MR_TOTV_HIPPOCAMPUS_NORM++0*gender+0*RACE
    # CSF_xMAP_AB42~~ 0* RACE + 0*gender
    # CSF_xMAP_tau~~ 0* RACE + 0*gender
    # CSF_xMAP_ptau~~ 0* RACE + 0*gender
    # PIB_fSUVR_rsf_TOT_CORTMEAN~~ 0* RACE + 0*gender
    # FDG_fSUVR_rsf_TOT_CORTMEAN~~0*gender + 0*PA_cat
    # MR_TOTV_HIPPOCAMPUS_NORM~~0*gender + 0*RACE
    # MR_TOTV_CORTEX_NORM~~0*gender + 0*RACE
    # gender~~0*PA_cat
    
    
'  
model_cog.fit <- sem(model_Cognition,  
                     data = data_v0_z, 
                     # mimic = "mplus",
                     fixed.x = F,
                     missing = "ml")

summary(model_cog.fit, fit.measures = T)


## summarize correlation matrices
lavInspect(model_cog.fit, 'cor.lv')
lavInspect(model_cog.fit, "sampstat")
lavInspect(model_cog.fit, 'nobs')
lavNames(model_cog.fit, type = "ov.x")

## corrlations between random variables and observed variables.
lav.Lvs = lavPredict(model_cog.fit, type = "lv")

# If only use the complete data for model fitting
# comp.idx = apply(data_v0[,c(D_var,B_var,"CognitiveComposite")],
#                  1,function(x) all(!is.na(x)))
# round(cor(cbind(lav.Lvs,data_v0[comp.idx,c(D_var,B_var,"CognitiveComposite")])),3)
# memr_cog = memd_cog = memb_cog = rep(NA,nrow(data_v0_z))
# memr_cog = lav.Lvs[,1]
# memd_cog = lav.Lvs[,2]
# memb_cog = lav.Lvs[,3]
data_v0$memr_cog = lav.Lvs[,1]
data_v0$memd_cog = lav.Lvs[,2]
data_v0$memb_cog = lav.Lvs[,3]
names(data_v0)
cor(data_v0%>%select(CognitiveComposite,memr_cog,memd_cog,memb_cog), use = "complete")
write.csv(data_v0,file = "../workingdata_v0_allBM_mut.csv",row.names = F)
save('model_cog.fit', 'model_Cognition', "B_var", "D_var",
     file = "LVM_allBM_mut.Rdata")
write.csv(long_pred_scaled, file = "../data/predict_dataset.csv", row.names = F)
#### ------------------- Baseline CDR-SB ------------------------ ####
rm(list= ls())
library(parameters)
library(dplyr)
library(ggplot2)
library(GLMMadaptive)
library(emmeans)
library(semPlot)
load("LVM_allBM_mut.Rdata")
# Step 1: Get the default labels
sem_model <- semPlotModel(model_cog.fit)
default_labels <- sem_model@Vars$name

my_labels <- c(
 "Cognitive\nComposite", "Age", "Race", "Sex", "Educ", "SES", "VBS",
 "MRI \nHPV", "MRI \n Cortex Vol", expression(frac("pTau217", A * beta * 42)), 
 "CSF \npTau181","CSF \ntTau",
 "PiB PET", "FDG PET", "CogR", "CogD", "CogB"
)
# Step 3: Use in semPaths

semPaths(model_cog.fit,
         what = "std",
         layout = "tree",
         nodeLabels = my_labels,
         label.cex = c(1.2, rep(0.9, length(my_labels) - 4), 
                       rep(1.2, 3)),       # make the response label larger
         node.width = c(3, rep(1.5, length(my_labels) - 4), 
                        rep(1, 3)),        # widen the box for response
         residuals = FALSE,
         intercepts = FALSE,
         curve = 0,
         curvePivot = TRUE,
         exoCov = F,
         mar = c(4, 4, 4, 4))       # margins)


data <- read.csv("../data/longitudinal_D2525.csv")
data_v0 = read.csv("../workingdata_v0_allBM_mut.csv")

### ----------- Summary statistics for the baseline data ---------------
data_v0_all <- data %>%
  filter(visit == "v00" & !is.na(Mutation))
data_v0_all <- data_v0_all %>%
  mutate(Group = if_else(Mutation == 0, 0,
                         if_else(cdrglob == 0, 1, 2)))
# female proportion
aggregate(gender~ Group, data = data_v0_all,
          function(x) c(table(x), prop.table(table(x))))
# education
aggregate(EDUC~Group, data = data_v0_all,
          function(x) c(mean(x), sd(x)))

# age
aggregate(visitage~Group, data = data_v0_all,
          function(x) c(mean(x), sd(x)))
# Race
aggregate(RACE~ Group, data = data_v0_all,
          function(x) c(table(ifelse(x == "White", 0, 
                                     ifelse(x == "Black or African American", 
                                            1, 2))), 
                        prop.table(table(ifelse(x == "White", 
                                                0, 
                                                ifelse(x == "Black or African American", 1, 2))))))

# follow-up time calculation
follow_up = data %>% group_by(newid18) %>%
  mutate(visit_date = as.Date(visit_date)) %>%
  arrange(visit_date, .by_group = T) %>%
  mutate(followupT = as.numeric(visit_date - lag(visit_date))/365.25) %>% 
  select(newid18, followupT) %>%
  summarise(followupT = mean(followupT, na.rm = T))
data_v0_all <- data_v0_all %>% left_join(follow_up, by = "newid18")
# follow-up times
aggregate(followupT~Group, data = data_v0_all,
          function(x) c(mean(x), sd(x)))
mean(data_v0_all$followupT, na.rm = T); sd(data_v0_all$followupT, na.rm = T)
# number of evaluations
aggregate(n~Group, 
          data = data %>% 
            left_join(data_v0_all %>% select(newid18, Group), by = "newid18") %>%
            group_by(Group, newid18) %>%
            tally() %>%
            rowwise() %>%
            mutate(n = ifelse(n > 4, ">4", as.character(n))),
          function(x) c(round(table(x)), round(prop.table(table(x))*100,2)))
# conversion to MCI
aggregate(coverter~Group, 
          data = data %>% 
            left_join(data_v0_all %>% select(newid18, Group), by = "newid18") %>%
            group_by(Group, newid18) %>%
            arrange(visit_date = as.Date(visit_date), .by_group = T) %>%
            filter(first(cdrglob) == 0) %>%
            summarise(coverter = any(cdrglob == 0.5), .groups = "keep") %>%
            ungroup(),
          function(x) c(round(table(x)), round(prop.table(table(x))*100,2)))

# conversion to dementia
aggregate(coverter~Group, 
          data = data %>% 
            left_join(data_v0_all %>% select(newid18, Group), by = "newid18") %>%
            group_by(Group, newid18) %>%
            arrange(visit_date = as.Date(visit_date), .by_group = T) %>%
            filter(first(cdrglob) > 0) %>%
            summarise(coverter = any(cdrglob >= 1), .groups = "keep") %>%
            ungroup(),
          function(x) c(round(table(x)), round(prop.table(table(x))*100,2)))

data_v0$memr_cog_z = scale(data_v0$memr_cog)
data_v0$memb_cog_z = scale(data_v0$memb_cog)
data_v0$memd_cog_z = scale(data_v0$memd_cog)
data <- data %>% dplyr::select(newid18, FAMILYID, DIAN_EYO, CDRSUM, cdrglob, visit, MUTATIONTYPE)
names(data)[1] <- "ID"
names(data_v0)[1] <- "ID"
data <- data %>% inner_join(data_v0 %>% dplyr::select(memr_cog, memd_cog, memb_cog,
                                                      memr_cog_z,memd_cog_z,memb_cog_z,
                                                      ID))

data_id <- data %>% dplyr::select(ID, FAMILYID)
data_id <- na.omit(data_id)
data <- data[,-2]
data <- data %>% inner_join(data_id)
data$logCDRSUM = log(1+data$CDRSUM)
data$CDRSUM01 = ifelse(data$CDRSUM == 0, 0,1)
## plot high low 
ggplot(na.omit(data %>% filter(visit == "v00" & DIAN_EYO <= 10 & DIAN_EYO >= -20) %>%
                   dplyr::select(DIAN_EYO, CDRSUM, memr_cog_z)) %>%
           mutate(memr_cat = factor(ifelse(memr_cog_z < quantile(memr_cog_z,1/2), 0,1),
                                    levels = c(0,1),
                                    labels = c(paste0("Low: <", round(quantile(memr_cog_z,1/2),2)), 
                                               paste0("High: >", round(quantile(memr_cog_z,1/2),2))))), 
       aes(x = DIAN_EYO, y = CDRSUM, group = memr_cat, color = memr_cat)) +
    geom_point()+
    geom_smooth(aes(fill = memr_cat),method = 'loess', span = 1) +
    labs(x = "Estimated Year of Onset",
         y = "CDR Sum of Boxes", col = "Cognitive reserve", fill = "Cognitive reserve") +
    theme(legend.position = "top") +
    theme_classic()
# baseline CDR-SB
baseCDRSB_ziLognormal <- 
    mixed_model(fixed = CDRSUM ~ DIAN_EYO * (memr_cog_z + memd_cog_z + memb_cog_z), 
                random = ~1|FAMILYID,
                data = data[data$visit == "v00",], 
                zi_fixed = ~ DIAN_EYO* (memr_cog_z + memd_cog_z + memb_cog_z),
                zi_random = ~1|FAMILYID,
                family = hurdle.lognormal())

summary(baseCDRSB_ziLognormal)

model_parameters(baseCDRSB_ziLognormal, exponentiate = T)

expit = function(x){
    return(exp(x) / (1+exp(x)))
}

expit_1d = function(x){
    return(exp(x)/(1+exp(x))^2)
}

#### ----Baseline CogR vs. Mutation types
cogr_mutype <- lmer(memr_cog ~ MUTATIONTYPE + DIAN_EYO + (1|FAMILYID),
                    data= data_v0 %>% 
                      mutate(MUTATIONTYPE = 
                               factor(MUTATIONTYPE,levels = c(3,1,2), 
                                      labels = c("APP", "PSEN1", "PSEN2"))))
summary(cogr_mutype)

#### -----Baseline CDR-SB vs. Cognitive components within each mutation type

data_tmp <- data[data$visit == "v00",] %>% filter(MUTATIONTYPE == 1)
cat("Mutation type", type, "with n = ", nrow(data_tmp), "\n")
n = nrow(data_tmp)
baseCDRSB_ziLognormal_sub <- 
  mixed_model(fixed = CDRSUM ~ DIAN_EYO * (memr_cog_z + memd_cog_z + memb_cog_z), 
              random = ~1|FAMILYID,
              data = data_tmp, 
              zi_fixed = ~ DIAN_EYO* (memr_cog_z + memd_cog_z + memb_cog_z),
              zi_random = ~1|FAMILYID,
              family = hurdle.lognormal(),
              control  = list(
                optimizer     = "nlminb"   # sometimes more robust
              ))
coef_mean <- fixef(baseCDRSB_ziLognormal_sub)
coef_zi   <- fixef(baseCDRSB_ziLognormal_sub, component = "zi")

param_names_mean <- names(coef_mean)
param_names_zi   <- names(coef_zi)
# summary(baseCDRSB_ziLognormal_sub)
    
print(model_parameters(baseCDRSB_ziLognormal_sub, exponentiate = T))
#### Figure 2 -------------------

newdata = expand.grid(seq(-15,5,4), quantile(data_v0$memr_cog_z, c(0.25,0.5,0.75), na.rm = T))
names(newdata) = c("DIAN_EYO", "memr_cog_z")
newdata = data.frame(newdata, memd_cog_z = 0, memb_cog_z = 0)
newdata.beta = cbind(1,newdata, newdata[,1] * newdata[,-1])
## Non-zero part
betaN = ncol(newdata.beta)
var_beta = vcov(baseCDRSB_ziLognormal)[1:betaN, 1:betaN]
var_gamma = confint(baseCDRSB_ziLognormal, "var-cov")[1,2]
sd_epsilon = exp(baseCDRSB_ziLognormal$phis)

# pred.err = sqrt(diag(as.matrix(newdata.beta) %*% var_beta %*% as.matrix(t(newdata.beta)))+ 
#   var_gamma + sd_epsilon^2)

est.err = sqrt(diag(as.matrix(newdata.beta) %*% var_beta %*% as.matrix(t(newdata.beta))))
est. = as.matrix(newdata.beta) %*% matrix(fixef(baseCDRSB_ziLognormal),ncol = 1)
expest.err = exp(est.) * est.err
exp.est = exp(est.)
emm <- emmeans(baseCDRSB_ziLognormal,   ~ DIAN_EYO|memr_cog_z, type="response", component="cond",
               at = list(memr_cog_z = seq(-0.55,0.65,0.3)))
nz = data.frame(expectation = exp.est,
                est.err = expest.err,
                lwr = exp.est -1.96*expest.err,
                upr = exp.est + 1.96*expest.err,
                newdata)
nz$memr_cog_z = factor(nz$memr_cog_z,
                       labels = c(paste0("Low: = 1st Quartile (",round(quantile(data_v0$memr_cog_z, 0.25, na.rm = T),2),")"), 
                                  paste0("Medium: = Median (", round(median(data_v0$memr_cog_z, na.rm = T),2),")"), 
                                  paste0("High: = 3rd Quartile (", round(quantile(data_v0$memr_cog_z, 0.75, na.rm = T),2),")")))

p_nz <- ggplot(nz, aes(x = DIAN_EYO, y = expectation, group = memr_cog_z)) +
    geom_pointrange(aes(ymin = lwr, ymax = upr, col = memr_cog_z),
                    position = position_dodge(width = 1))+
    geom_line(aes(col = memr_cog_z), position = position_dodge(width = 1))+
    labs(x = "Estimated Year of Onset (EYO)",
         y = "E(CDR-SB | CDR-SB > 0)",
         col = "Cognitive Reserve") +
    theme_classic() +
    theme(legend.position = "top")

out = predict(baseCDRSB_ziLognormal, 
              newdata, type_pred = "link", type = "zero_part", se.fit =T)
out$se.fit = expit_1d(out$pred) * out$se.fit
out$pred = expit(out$pred)

plot_data = data.frame(newdata, pred = out$pred, lwr = out$pred - 1.96*out$se.fit,
                       upr = out$pred + 1.96 * out$se.fit)
plot_data$memr_cog_z = factor(plot_data$memr_cog_z,
                              labels = c(paste0("Low: = 1st Quartile (",round(quantile(data_v0$memr_cog_z, 0.25, na.rm = T),2),")"), 
                                         paste0("Medium: = Median (", round(median(data_v0$memr_cog_z, na.rm = T),2),")"), 
                                         paste0("High: = 3rd Quartile (", round(quantile(data_v0$memr_cog_z, 0.75, na.rm = T),2),")")))

p_z = ggplot(plot_data, aes(x = DIAN_EYO, y = pred, group = memr_cog_z))+
    geom_pointrange(aes(ymin = lwr, ymax = upr, col = memr_cog_z),
                    position = position_dodge(width = 1))+
    geom_line(aes(col = memr_cog_z), position = position_dodge(width = 1)) +
    #geom_hline(yintercept = 0, linetype = 2) +
    labs(y = "P(CDR-SB =0)", x = "Estimated Year of Onset (EYO)", col = "Cognitive reserve") +
    theme_classic() +
    theme(legend.position = "top")
library(cowplot)
plot_grid(p_z + theme(axis.title.x = element_blank()), 
          p_nz + theme(legend.position = "none"), align = "v", ncol = 1)
predict(baseCDRSB_ziLognormal, 
        newdata, type_pred = "response", type = "subject_specific", se.fit =T)
fixef(baseCDRSB_ziLognormal, sub_model = "main")
confint(baseCDRSB_ziLognormal, parm = "extra")

### Same plot for CogB and CogD ---------------------------------
# CogB first --------------------------
newdata = expand.grid(seq(-15,5,4), quantile(data_v0$memb_cog_z, c(0.25,0.5,0.75), na.rm = T))
names(newdata) = c("DIAN_EYO", "memb_cog_z")
newdata = data.frame(newdata, memd_cog_z = 0, memr_cog_z = 0)
newdata.beta = cbind(1,newdata, newdata[,1] * newdata[,-1])
## Non-zero part
betaN = ncol(newdata.beta)
var_beta = vcov(baseCDRSB_ziLognormal)[1:betaN, 1:betaN]
var_gamma = confint(baseCDRSB_ziLognormal, "var-cov")[1,2]
sd_epsilon = exp(baseCDRSB_ziLognormal$phis)

# pred.err = sqrt(diag(as.matrix(newdata.beta) %*% var_beta %*% as.matrix(t(newdata.beta)))+ 
#   var_gamma + sd_epsilon^2)

est.err = sqrt(diag(as.matrix(newdata.beta) %*% var_beta %*% as.matrix(t(newdata.beta))))
est. = as.matrix(newdata.beta) %*% matrix(fixef(baseCDRSB_ziLognormal),ncol = 1)
expest.err = exp(est.) * est.err
exp.est = exp(est.)
emm <- emmeans(baseCDRSB_ziLognormal,   ~ DIAN_EYO|memb_cog_z, type="response", component="cond",
               at = list(memb_cog_z = seq(-0.55,0.65,0.3)))
nz = data.frame(expectation = exp.est,
                est.err = expest.err,
                lwr = exp.est -1.96*expest.err,
                upr = exp.est + 1.96*expest.err,
                newdata)
nz$memb_cog_z = factor(nz$memb_cog_z,
                       labels = c(paste0("Low: = 1st Quartile (",round(quantile(data_v0$memb_cog_z, 0.25, na.rm = T),2),")"), 
                                  paste0("Medium: = Median (", round(median(data_v0$memb_cog_z, na.rm = T),2),")"), 
                                  paste0("High: = 3rd Quartile (", round(quantile(data_v0$memb_cog_z, 0.75, na.rm = T),2),")")))

p_nz <- ggplot(nz, aes(x = DIAN_EYO, y = expectation, group = memb_cog_z)) +
  geom_pointrange(aes(ymin = lwr, ymax = upr, col = memb_cog_z),
                  position = position_dodge(width = 1))+
  geom_line(aes(col = memb_cog_z), position = position_dodge(width = 1))+
  labs(x = "Estimated Year of Onset (EYO)",
       y = "E(CDR-SB | CDR-SB > 0)",
       col = "CogB") +
  theme_classic() +
  theme(legend.position = "top")

out = predict(baseCDRSB_ziLognormal, 
              newdata, type_pred = "link", type = "zero_part", se.fit =T)
out$se.fit = expit_1d(out$pred) * out$se.fit
out$pred = expit(out$pred)

plot_data = data.frame(newdata, pred = out$pred, lwr = out$pred - 1.96*out$se.fit,
                       upr = out$pred + 1.96 * out$se.fit)
plot_data$memb_cog_z = factor(plot_data$memb_cog_z,
                              labels = c(paste0("Low: = 1st Quartile (",round(quantile(data_v0$memb_cog_z, 0.25, na.rm = T),2),")"), 
                                         paste0("Medium: = Median (", round(median(data_v0$memb_cog_z, na.rm = T),2),")"), 
                                         paste0("High: = 3rd Quartile (", round(quantile(data_v0$memb_cog_z, 0.75, na.rm = T),2),")")))

p_z = ggplot(plot_data, aes(x = DIAN_EYO, y = pred, group = memb_cog_z))+
  geom_pointrange(aes(ymin = lwr, ymax = upr, col = memb_cog_z),
                  position = position_dodge(width = 1))+
  geom_line(aes(col = memb_cog_z), position = position_dodge(width = 1)) +
  #geom_hline(yintercept = 0, linetype = 2) +
  labs(y = "P(CDR-SB =0)", x = "Estimated Year of Onset (EYO)", col = "CogB") +
  theme_classic() +
  theme(legend.position = "top")
library(cowplot)
plot_grid(p_z + theme(axis.title.x = element_blank()), 
          p_nz + theme(legend.position = "none"), align = "v", ncol = 1)

# CogD second -------------------------
newdata = expand.grid(seq(-15,5,4), quantile(data_v0$memd_cog_z, c(0.25,0.5,0.75), na.rm = T))
names(newdata) = c("DIAN_EYO", "memd_cog_z")
newdata = data.frame(newdata, memb_cog_z = 0, memr_cog_z = 0)
newdata.beta = cbind(1,newdata, newdata[,1] * newdata[,-1])
## Non-zero part
betaN = ncol(newdata.beta)
var_beta = vcov(baseCDRSB_ziLognormal)[1:betaN, 1:betaN]
var_gamma = confint(baseCDRSB_ziLognormal, "var-cov")[1,2]
sd_epsilon = exp(baseCDRSB_ziLognormal$phis)

# pred.err = sqrt(diag(as.matrix(newdata.beta) %*% var_beta %*% as.matrix(t(newdata.beta)))+ 
#   var_gamma + sd_epsilon^2)

est.err = sqrt(diag(as.matrix(newdata.beta) %*% var_beta %*% as.matrix(t(newdata.beta))))
est. = as.matrix(newdata.beta) %*% matrix(fixef(baseCDRSB_ziLognormal),ncol = 1)
expest.err = exp(est.) * est.err
exp.est = exp(est.)
emm <- emmeans(baseCDRSB_ziLognormal,   ~ DIAN_EYO|memd_cog_z, type="response", component="cond",
               at = list(memb_cog_z = seq(-0.55,0.65,0.3)))
nz = data.frame(expectation = exp.est,
                est.err = expest.err,
                lwr = exp.est -1.96*expest.err,
                upr = exp.est + 1.96*expest.err,
                newdata)
nz$memd_cog_z = factor(nz$memd_cog_z,
                       labels = c(paste0("Low: = 1st Quartile (",round(quantile(data_v0$memd_cog_z, 0.25, na.rm = T),2),")"), 
                                  paste0("Medium: = Median (", round(median(data_v0$memd_cog_z, na.rm = T),2),")"), 
                                  paste0("High: = 3rd Quartile (", round(quantile(data_v0$memd_cog_z, 0.75, na.rm = T),2),")")))

p_nz <- ggplot(nz, aes(x = DIAN_EYO, y = expectation, group = memd_cog_z)) +
  geom_pointrange(aes(ymin = lwr, ymax = upr, col = memd_cog_z),
                  position = position_dodge(width = 1))+
  geom_line(aes(col = memd_cog_z), position = position_dodge(width = 1))+
  labs(x = "Estimated Year of Onset (EYO)",
       y = "E(CDR-SB | CDR-SB > 0)",
       col = "CogD") +
  theme_classic() +
  theme(legend.position = "top")

out = predict(baseCDRSB_ziLognormal, 
              newdata, type_pred = "link", type = "zero_part", se.fit =T)
out$se.fit = expit_1d(out$pred) * out$se.fit
out$pred = expit(out$pred)

plot_data = data.frame(newdata, pred = out$pred, lwr = out$pred - 1.96*out$se.fit,
                       upr = out$pred + 1.96 * out$se.fit)
plot_data$memd_cog_z = factor(plot_data$memd_cog_z,
                              labels = c(paste0("Low: = 1st Quartile (",round(quantile(data_v0$memd_cog_z, 0.25, na.rm = T),2),")"), 
                                         paste0("Medium: = Median (", round(median(data_v0$memd_cog_z, na.rm = T),2),")"), 
                                         paste0("High: = 3rd Quartile (", round(quantile(data_v0$memd_cog_z, 0.75, na.rm = T),2),")")))

p_z = ggplot(plot_data, aes(x = DIAN_EYO, y = pred, group = memd_cog_z))+
  geom_pointrange(aes(ymin = lwr, ymax = upr, col = memd_cog_z),
                  position = position_dodge(width = 1))+
  geom_line(aes(col = memd_cog_z), position = position_dodge(width = 1)) +
  #geom_hline(yintercept = 0, linetype = 2) +
  labs(y = "P(CDR-SB =0)", x = "Estimated Year of Onset (EYO)", col = "CogD") +
  theme_classic() +
  theme(legend.position = "top")
library(cowplot)
plot_grid(p_z + theme(axis.title.x = element_blank()), 
          p_nz + theme(legend.position = "none"), align = "v", ncol = 1)

# library(glmmTMB)
# baseCDRSB_ziGamma <- glmmTMB(CDRSUM ~ DIAN_EYO * (memr_cog_z + memd_cog_z +
#                                                   memb_cog_z) + (1|FAMILYID),
#                            family = ziGamma(link = "log"), REML = F,
#                            ziformula = ~ .,
#                            data = subset(data, visit == "v00"))
# summary(baseCDRSB_ziGamma)

qqplot(baseCDRSB$residuals)
#### ----------------- Longitudinal model for CR --------------------
library(lme4)
library(lavaan)
long_pred_scaled <- read.csv("../data/predict_dataset.csv")
load("LVM_allBM_mut.Rdata")

hist(long_pred_scaled[,B_var])
pred_scores <- lavPredict(model_cog.fit, newdata = long_pred_scaled)
pred_scores <- data.frame(pred_scores)
head(pred_scores)
# Combine with ID and date info if needed
long_pred_with_scores <- cbind(
  long_pred_scaled %>% select(newid18, DIAN_EYO, Mutation, MUTATIONTYPE),
  pred_scores
)
long_pred_with_scores <- long_pred_with_scores %>% 
  group_by(newid18) %>%
  mutate(Time = DIAN_EYO - first(DIAN_EYO),
         baseline = first(DIAN_EYO))

library(lme4)
library(lmerTest)
ggplot(long_pred_with_scores %>% filter(!is.na(Mutation)),  
       aes(x = DIAN_EYO, y = memr)) +
  geom_line(aes(col = as.factor(Mutation), group = newid18), alpha = 0.1) +  # <-- fixed
  geom_point(aes(col = as.factor(Mutation), group = newid18), alpha = 0.1) +
  geom_smooth(aes(col = as.factor(Mutation))) +
  theme_bw() +
  theme(legend.position = "bottom") +
  scale_color_manual(
    name = "Group ",
    values = c("0" = "blue", "1" = "red"),
    labels = c("0" = "Non-Carrier", "1" = "Mutation Carrier")
  )+
  labs(x= "Estimated Year of Onset (EYO)",
       y = "CogR")

long_pred_with_scores <- long_pred_with_scores %>%
  mutate(
    EYO = DIAN_EYO,
    EYO_neg = pmin(EYO, 0),
    EYO_pos = pmax(EYO, 0)
  )

model_cp <- lmer(memr ~ Mutation * EYO_neg + Mutation * EYO_pos + (1 | newid18),
                 data = long_pred_with_scores)
model_cp <- lmer(memr~1 + MUTATIONTYPE * EYO_neg + MUTATIONTYPE*EYO_pos + (1|newid18),
                 data = long_pred_with_scores %>% filter(Mutation == 1) %>%
                   mutate(MUTATIONTYPE = factor(MUTATIONTYPE, levels = 1:3,
                                                labels = c("PSEN1", "PSEN2", "APP"))))
summary(model_cp)
#### ------------------ Longitudinal model ------------------------- ####
# only random intercept
CDRSB_ziLognormal <- 
    mixed_model(fixed = CDRSUM ~ DIAN_EYO * (memr_cog_z + memd_cog_z + memb_cog_z), 
                random = ~1|ID,
                data = data, 
                zi_fixed = ~ DIAN_EYO* (memr_cog_z + memd_cog_z + memb_cog_z),
                zi_random = ~1|ID,
                family = hurdle.lognormal())
summary(CDRSB_ziLognormal)
model_parameters(CDRSB_ziLognormal, exponentiate = T)

#### -----Longitudinal CDR-SB vs. Cognitive components within PSEN1

data_tmp <- data %>% filter(MUTATIONTYPE == 2)
cat("Mutation type", type, "with n = ", nrow(data_tmp), "\n")
n = nrow(data_tmp)
CDRSB_ziLognormal_sub <- 
  mixed_model(fixed = CDRSUM ~ DIAN_EYO * (memr_cog_z + memd_cog_z + memb_cog_z), 
              random = ~1|ID,
              data = data_tmp, 
              zi_fixed = ~ DIAN_EYO* (memr_cog_z + memd_cog_z + memb_cog_z),
              zi_random = ~1|ID,
              family = hurdle.lognormal())
summary(CDRSB_ziLognormal_sub)
model_parameters(CDRSB_ziLognormal_sub, exponentiate = T)

newdata = expand.grid(seq(-15,5,4), quantile(data_v0$memr_cog_z, c(0.25,0.5,0.75), na.rm = T))
names(newdata) = c("DIAN_EYO", "memr_cog_z")
newdata = data.frame(newdata, memd_cog_z = 0, memb_cog_z = 0)
newdata.beta = cbind(1,newdata, newdata[,1] * newdata[,-1])
## Non-zero part
betaN = ncol(newdata.beta)
var_beta = vcov(CDRSB_ziLognormal)[1:betaN, 1:betaN]
# var_gamma = confint(CDRSB_ziLognormal, "var-cov")[1,2]
# sd_epsilon = exp(CDRSB_ziLognormal$phis)
# pred.err = sqrt(diag(as.matrix(newdata.beta) %*% var_beta %*% as.matrix(t(newdata.beta)))+ 
#   var_gamma + sd_epsilon^2)

est.err = sqrt(diag(as.matrix(newdata.beta) %*% var_beta %*% as.matrix(t(newdata.beta))))
est. = as.matrix(newdata.beta) %*% matrix(fixef(CDRSB_ziLognormal),ncol = 1)
expest.err = exp(est.) * est.err
exp.est = exp(est.)
# emm <- emmeans(CDRSB_ziLognormal,   ~ DIAN_EYO|memr_cog_z, type="response", component="cond",
#                at = list(memr_cog_z = seq(-0.55,0.65,0.3)))
nz = data.frame(expectation = exp.est,
                est.err = expest.err,
                lwr = exp.est -1.96*expest.err,
                upr = exp.est + 1.96*expest.err,
                newdata)
nz$memr_cog_z = factor(nz$memr_cog_z,
                       labels = c(paste0("Low: = 1st Quartile (",round(quantile(data_v0$memr_cog_z, 0.25, na.rm = T),2),")"), 
                                  paste0("Medium: = Median (", round(median(data_v0$memr_cog_z, na.rm = T),2),")"), 
                                  paste0("High: = 3rd Quartile (", round(quantile(data_v0$memr_cog_z, 0.75, na.rm = T),2),")")))

p_nz <- ggplot(nz, aes(x = DIAN_EYO, y = expectation, group = memr_cog_z)) +
    geom_pointrange(aes(ymin = lwr, ymax = upr, col = memr_cog_z),
                    position = position_dodge(width = 1))+
    geom_line(aes(col = memr_cog_z), position = position_dodge(width = 1))+
    labs(x = "Estimated Year of Onset (EYO)",
         y = "E(CDR-SB | CDR-SB > 0)",
         col = "Cognitive Reserve") +
    theme_classic() +
    theme(legend.position = "top")

out = predict(CDRSB_ziLognormal, 
              newdata, type_pred = "link", type = "zero_part", se.fit =T)
out$se.fit = expit_1d(out$pred) * out$se.fit
out$pred = expit(out$pred)

plot_data = data.frame(newdata, pred = out$pred, lwr = out$pred - 1.96*out$se.fit,
                       upr = out$pred + 1.96 * out$se.fit)
plot_data$memr_cog_z = factor(plot_data$memr_cog_z,
                              labels = c(paste0("Low: = 1st Quartile (",round(quantile(data_v0$memr_cog_z, 0.25, na.rm = T),2),")"), 
                                         paste0("Medium: = Median (", round(median(data_v0$memr_cog_z, na.rm = T),2),")"), 
                                         paste0("High: = 3rd Quartile (", round(quantile(data_v0$memr_cog_z, 0.75, na.rm = T),2),")")))

p_z = ggplot(plot_data, aes(x = DIAN_EYO, y = pred, group = memr_cog_z))+
    geom_pointrange(aes(ymin = lwr, ymax = upr, col = memr_cog_z),
                    position = position_dodge(width = 1))+
    geom_line(aes(col = memr_cog_z), position = position_dodge(width = 1)) +
    #geom_hline(yintercept = 0, linetype = 2) +
    labs(y = "P(CDR-SB =0)", x = "Estimated Year of Onset (EYO)", col = "Cognitive reserve") +
    theme_classic() +
    theme(legend.position = "top")
library(cowplot)
plot_grid(p_z + theme(axis.title.x = element_blank()), 
          p_nz + theme(legend.position = "none"), align = "v", ncol = 1)


#### ------------------- Baseline CDR-SB - subgroup analysis by memb ------------------------ ####
rm(list= ls())
library(parameters)
library(dplyr)
library(ggplot2)
library(GLMMadaptive)
library(emmeans)
data <- read.csv("../data/longitudinal_D2525.csv")
data_v0 = read.csv("../workingdata_v0_allBM_mut.csv")
data_v0$memr_cog_z = scale(data_v0$memr_cog)
data_v0$memb_cog_z = scale(data_v0$memb_cog)
data_v0$memd_cog_z = scale(data_v0$memd_cog)
memb_cog_z.med = median(data_v0$memb_cog_z, na.rm = T)
data <- data %>% dplyr::select(newid18, FAMILYID, DIAN_EYO, CDRSUM, cdrglob, visit)
names(data)[1] <- "ID"
names(data_v0)[1] <- "ID"
data <- data %>% inner_join(data_v0 %>% dplyr::select(memr_cog, memd_cog, memb_cog,
                                                      memr_cog_z,memd_cog_z,memb_cog_z,
                                                      ID))

data_id <- data %>% dplyr::select(ID, FAMILYID)
data_id <- na.omit(data_id)
data <- data[,-2]
data <- data %>% inner_join(data_id)
data$logCDRSUM = log(1+data$CDRSUM)
data$CDRSUM01 = ifelse(data$CDRSUM == 0, 0, 1)

## plot high low 
ggplot(na.omit(data %>% filter(visit == "v00" & DIAN_EYO <= 10 & DIAN_EYO >= -20) %>%
                   dplyr::select(DIAN_EYO, CDRSUM, memr_cog_z, memb_cog_z)) %>%
           mutate(memr_cat = factor(ifelse(memr_cog_z < quantile(memr_cog_z,1/2), 0,1),
                                    levels = c(0,1),
                                    labels = c(paste0("Low: <", round(quantile(memr_cog_z,1/2),2)), 
                                               paste0("High: >", round(quantile(memr_cog_z,1/2),2)))),
                  memb_cat = factor(ifelse(memb_cog_z < quantile(memb_cog_z,1/2), 0,1),
                                    levels = c(0,1),
                                    labels = c(paste0("Low biomarker composite: <", round(memb_cog_z.med,2),
                                                      " (N = ",na.omit(data %>% filter(visit == "v00" & DIAN_EYO <= 10 & DIAN_EYO >= -20) %>%
                                                                           dplyr::select(DIAN_EYO, CDRSUM, memr_cog_z, memb_cog_z)) %>%
                                                          filter(memb_cog_z < memb_cog_z.med) %>% nrow(),")"), 
                                               paste0("High biomarker composite: >", round(memb_cog_z.med,2),
                                                      " (N = ",na.omit(data %>% filter(visit == "v00" & DIAN_EYO <= 10 & DIAN_EYO >= -20) %>%
                                                                           dplyr::select(DIAN_EYO, CDRSUM, memr_cog_z, memb_cog_z)) %>%
                                                          filter(memb_cog_z >= memb_cog_z.med) %>% nrow(),")")))),
       aes(x = DIAN_EYO, y = CDRSUM, group = memr_cat, color = memr_cat)) +
    geom_point()+
    geom_smooth(aes(fill = memr_cat),method = 'loess', span = 2) +
    labs(x = "Estimated Year of Onset",
         y = "CDR Sum of Boxes", col = "Cognitive reserve", fill = "Cognitive reserve") +
    theme(legend.position = "top") +
    facet_grid(~memb_cat)+
    theme_classic()
# baseline CDR-SB
baseCDRSB_ziLognormal_l <- 
    mixed_model(fixed = CDRSUM ~ DIAN_EYO * (memr_cog_z + memd_cog_z + memb_cog_z), 
                random = ~1|FAMILYID,
                data = data[data$visit == "v00",] %>% filter(memb_cog_z < memb_cog_z.med), 
                zi_fixed = ~ DIAN_EYO* (memr_cog_z + memd_cog_z + memb_cog_z),
                zi_random = ~1|FAMILYID,
                family = hurdle.lognormal())
baseCDRSB_ziLognormal_h <- 
  mixed_model(fixed = CDRSUM ~ DIAN_EYO * (memr_cog_z + memd_cog_z + memb_cog_z), 
              random = ~1|FAMILYID,
              data = data[data$visit == "v00",] %>% filter(memb_cog_z >= memb_cog_z.med), 
              zi_fixed = ~ DIAN_EYO* (memr_cog_z + memd_cog_z + memb_cog_z),
              zi_random = ~1|FAMILYID,
              family = hurdle.lognormal())
summary(baseCDRSB_ziLognormal_l)

model_parameters(baseCDRSB_ziLognormal_l, exponentiate = T)

expit = function(x){
    return(exp(x) / (1+exp(x)))
}

expit_1d = function(x){
    return(exp(x)/(1+exp(x))^2)
}

newdata = expand.grid(seq(-15,5,4), quantile(data_v0$memr_cog_z, c(0.25,0.5,0.75), na.rm = T))
names(newdata) = c("DIAN_EYO", "memr_cog_z")
newdata = data.frame(newdata, memd_cog_z = 0, memb_cog_z = 0)
newdata.beta = cbind(1,newdata, newdata[,1] * newdata[,-1])
## Non-zero part
betaN = ncol(newdata.beta)
var_beta = vcov(baseCDRSB_ziLognormal)[1:betaN, 1:betaN]
var_gamma = confint(baseCDRSB_ziLognormal, "var-cov")[1,2]
sd_epsilon = exp(baseCDRSB_ziLognormal$phis)

# pred.err = sqrt(diag(as.matrix(newdata.beta) %*% var_beta %*% as.matrix(t(newdata.beta)))+ 
#   var_gamma + sd_epsilon^2)

est.err = sqrt(diag(as.matrix(newdata.beta) %*% var_beta %*% as.matrix(t(newdata.beta))))
est. = as.matrix(newdata.beta) %*% matrix(fixef(baseCDRSB_ziLognormal),ncol = 1)
expest.err = exp(est.) * est.err
exp.est = exp(est.)
emm <- emmeans(baseCDRSB_ziLognormal,   ~ DIAN_EYO|memr_cog_z, type="response", component="cond",
               at = list(memr_cog_z = seq(-0.55,0.65,0.3)))
nz = data.frame(expectation = exp.est,
                est.err = expest.err,
                lwr = exp.est -1.96*expest.err,
                upr = exp.est + 1.96*expest.err,
                newdata)
nz$memr_cog_z = factor(nz$memr_cog_z,
                       labels = c(paste0("Low: = 1st Quartile (",round(quantile(data_v0$memr_cog_z, 0.25, na.rm = T),2),")"), 
                                  paste0("Medium: = Median (", round(median(data_v0$memr_cog_z, na.rm = T),2),")"), 
                                  paste0("High: = 3rd Quartile (", round(quantile(data_v0$memr_cog_z, 0.75, na.rm = T),2),")")))

p_nz <- ggplot(nz, aes(x = DIAN_EYO, y = expectation, group = memr_cog_z)) +
    geom_pointrange(aes(ymin = lwr, ymax = upr, col = memr_cog_z),
                    position = position_dodge(width = 1))+
    geom_line(aes(col = memr_cog_z), position = position_dodge(width = 1))+
    labs(x = "Estimated Year of Onset (EYO)",
         y = "E(CDR-SB | CDR-SB > 0)",
         col = "Cognitive Reserve") +
    theme_classic() +
    theme(legend.position = "top")

out = predict(baseCDRSB_ziLognormal, 
              newdata, type_pred = "link", type = "zero_part", se.fit =T)
out$se.fit = expit_1d(out$pred) * out$se.fit
out$pred = expit(out$pred)

plot_data = data.frame(newdata, pred = out$pred, lwr = out$pred - 1.96*out$se.fit,
                       upr = out$pred + 1.96 * out$se.fit)
plot_data$memr_cog_z = factor(plot_data$memr_cog_z,
                              labels = c(paste0("Low: = 1st Quartile (",round(quantile(data_v0$memr_cog_z, 0.25, na.rm = T),2),")"), 
                                         paste0("Medium: = Median (", round(median(data_v0$memr_cog_z, na.rm = T),2),")"), 
                                         paste0("High: = 3rd Quartile (", round(quantile(data_v0$memr_cog_z, 0.75, na.rm = T),2),")")))

p_z = ggplot(plot_data, aes(x = DIAN_EYO, y = pred, group = memr_cog_z))+
    geom_pointrange(aes(ymin = lwr, ymax = upr, col = memr_cog_z),
                    position = position_dodge(width = 1))+
    geom_line(aes(col = memr_cog_z), position = position_dodge(width = 1)) +
    #geom_hline(yintercept = 0, linetype = 2) +
    labs(y = "P(CDR-SB =0)", x = "Estimated Year of Onset (EYO)", col = "Cognitive reserve") +
    theme_classic() +
    theme(legend.position = "top")
library(cowplot)
plot_grid(p_z + theme(axis.title.x = element_blank()), 
          p_nz + theme(legend.position = "none"), align = "v", ncol = 1)
predict(baseCDRSB_ziLognormal, 
        newdata, type_pred = "response", type = "subject_specific", se.fit =T)
fixef(baseCDRSB_ziLognormal, sub_model = "main")
confint(baseCDRSB_ziLognormal, parm = "extra")

# library(glmmTMB)
# baseCDRSB_ziGamma <- glmmTMB(CDRSUM ~ DIAN_EYO * (memr_cog_z + memd_cog_z +
#                                                   memb_cog_z) + (1|FAMILYID),
#                            family = ziGamma(link = "log"), REML = F,
#                            ziformula = ~ .,
#                            data = subset(data, visit == "v00"))
# summary(baseCDRSB_ziGamma)

qqplot(baseCDRSB$residuals)

#### ------------------ Longitudinal model ------------------------- ####
# only random intercept
CDRSB_ziLognormal <- 
    mixed_model(fixed = CDRSUM ~ DIAN_EYO * (memr_cog_z + memd_cog_z + memb_cog_z), 
                random = ~1|ID,
                data = data, 
                zi_fixed = ~ DIAN_EYO* (memr_cog_z + memd_cog_z + memb_cog_z),
                zi_random = ~1|ID,
                family = hurdle.lognormal())
summary(CDRSB_ziLognormal)
model_parameters(CDRSB_ziLognormal, exponentiate = T)

newdata = expand.grid(seq(-15,5,4), quantile(data_v0$memr_cog_z, c(0.25,0.5,0.75), na.rm = T))
names(newdata) = c("DIAN_EYO", "memr_cog_z")
newdata = data.frame(newdata, memd_cog_z = 0, memb_cog_z = 0)
newdata.beta = cbind(1,newdata, newdata[,1] * newdata[,-1])
## Non-zero part
betaN = ncol(newdata.beta)
var_beta = vcov(CDRSB_ziLognormal)[1:betaN, 1:betaN]
# var_gamma = confint(CDRSB_ziLognormal, "var-cov")[1,2]
# sd_epsilon = exp(CDRSB_ziLognormal$phis)
# pred.err = sqrt(diag(as.matrix(newdata.beta) %*% var_beta %*% as.matrix(t(newdata.beta)))+ 
#   var_gamma + sd_epsilon^2)

est.err = sqrt(diag(as.matrix(newdata.beta) %*% var_beta %*% as.matrix(t(newdata.beta))))
est. = as.matrix(newdata.beta) %*% matrix(fixef(CDRSB_ziLognormal),ncol = 1)
expest.err = exp(est.) * est.err
exp.est = exp(est.)
# emm <- emmeans(CDRSB_ziLognormal,   ~ DIAN_EYO|memr_cog_z, type="response", component="cond",
#                at = list(memr_cog_z = seq(-0.55,0.65,0.3)))
nz = data.frame(expectation = exp.est,
                est.err = expest.err,
                lwr = exp.est -1.96*expest.err,
                upr = exp.est + 1.96*expest.err,
                newdata)
nz$memr_cog_z = factor(nz$memr_cog_z,
                       labels = c(paste0("Low: = 1st Quartile (",round(quantile(data_v0$memr_cog_z, 0.25, na.rm = T),2),")"), 
                                  paste0("Medium: = Median (", round(median(data_v0$memr_cog_z, na.rm = T),2),")"), 
                                  paste0("High: = 3rd Quartile (", round(quantile(data_v0$memr_cog_z, 0.75, na.rm = T),2),")")))

p_nz <- ggplot(nz, aes(x = DIAN_EYO, y = expectation, group = memr_cog_z)) +
    geom_pointrange(aes(ymin = lwr, ymax = upr, col = memr_cog_z),
                    position = position_dodge(width = 1))+
    geom_line(aes(col = memr_cog_z), position = position_dodge(width = 1))+
    labs(x = "Estimated Year of Onset (EYO)",
         y = "E(CDR-SB | CDR-SB > 0)",
         col = "Cognitive Reserve") +
    theme_classic() +
    theme(legend.position = "top")

out = predict(CDRSB_ziLognormal, 
              newdata, type_pred = "link", type = "zero_part", se.fit =T)
out$se.fit = expit_1d(out$pred) * out$se.fit
out$pred = expit(out$pred)

plot_data = data.frame(newdata, pred = out$pred, lwr = out$pred - 1.96*out$se.fit,
                       upr = out$pred + 1.96 * out$se.fit)
plot_data$memr_cog_z = factor(plot_data$memr_cog_z,
                              labels = c(paste0("Low: = 1st Quartile (",round(quantile(data_v0$memr_cog_z, 0.25, na.rm = T),2),")"), 
                                         paste0("Medium: = Median (", round(median(data_v0$memr_cog_z, na.rm = T),2),")"), 
                                         paste0("High: = 3rd Quartile (", round(quantile(data_v0$memr_cog_z, 0.75, na.rm = T),2),")")))

p_z = ggplot(plot_data, aes(x = DIAN_EYO, y = pred, group = memr_cog_z))+
    geom_pointrange(aes(ymin = lwr, ymax = upr, col = memr_cog_z),
                    position = position_dodge(width = 1))+
    geom_line(aes(col = memr_cog_z), position = position_dodge(width = 1)) +
    #geom_hline(yintercept = 0, linetype = 2) +
    labs(y = "P(CDR-SB =0)", x = "Estimated Year of Onset (EYO)", col = "Cognitive reserve") +
    theme_classic() +
    theme(legend.position = "top")
library(cowplot)
plot_grid(p_z + theme(axis.title.x = element_blank()), 
          p_nz + theme(legend.position = "none"), align = "v", ncol = 1)


#### ------------------ Longitudinal model for CogD------------------------- ####
rm(list = ls())
long_pred_scaled <- read.csv("../data/predict_dataset.csv")
load("LVM_allBM_mut.Rdata")
# data_v0 = read.csv("../workingdata_v0_allBM_mut.csv")
hist(long_pred_scaled[,B_var])
pred_scores <- lavPredict(model_cog.fit, newdata = long_pred_scaled)
pred_scores <- data.frame(pred_scores)

# Combine with ID and date info if needed
long_pred_with_scores <- cbind(
  long_pred_scaled %>% select(newid18, DIAN_EYO, Mutation),
  pred_scores
)

long_pred_with_scores <- long_pred_with_scores %>% 
  group_by(newid18) %>%
  arrange(DIAN_EYO, .by_group = T) %>%
  mutate(Time = DIAN_EYO - first(DIAN_EYO),
         baseline = first(DIAN_EYO),
         baseline_memr = first(memr))
library(lme4)
library(lmerTest)

long_pred_with_scores <- long_pred_with_scores %>%
  mutate(
    EYO = DIAN_EYO,
    EYO_neg = pmin(EYO, 0),
    EYO_pos = pmax(EYO, 0)
  )

model_cp <- lmer(memr ~ Mutation * EYO_neg + Mutation * EYO_pos + (1 | newid18),
                 data = long_pred_with_scores)

summary(model_cp)


#### ---------------Longitudinal CogR vs. Baseline CogB ---------------
long_pred_with_scores <- long_pred_with_scores %>%
  group_by(newid18) %>%
  arrange(EYO, .by_group = T) %>%
  mutate(baseline_memd = first(memd),
         baseline_memb = first(memb))
baseline_values <- long_pred_with_scores %>% 
  select(newid18, baseline_memb, baseline_memd) %>%
  distinct() %>%
  ungroup() %>%
  mutate(baseline_memb_cat = factor(ntile(baseline_memb, 3), levels = 1:3,
                                    labels = c("Low", "Mid", "High")),
         baseline_memd_cat = factor(ntile(baseline_memd, 3),
                                    levels = 1:3,
                                    labels = c("Low", "Mid", "High"))) %>%
  select(newid18, baseline_memb_cat, baseline_memd_cat)
long_pred_with_scores <- long_pred_with_scores %>%
  left_join(baseline_values, by = "newid18")

model_cogr_cogb <- lmer(memr~ 0 + baseline_memd * Time + (1 + Time|newid18),
                        data=long_pred_with_scores %>% filter(Mutation == 1))
summary(model_cogr_cogb)
Time_grid <- seq(0, 15, by = 1)
baselineEYO <- seq(-20,15,by = 5)
newdat <- tidyr::expand_grid(
  baselineEYO = baselineEYO,
  baseline_memb_cat = levels(long_pred_with_scores$baseline_memb_cat),
  Time = Time_grid
)
newdat <- newdat %>% mutate(EYO_neg = pmin(baselineEYO,0),
                            EYO_pos = pmax(baselineEYO,0))
# 2. Fixed-effect design matrix
X <- model.matrix(
  ~EYO_neg + EYO_pos+baseline_memb_cat * Time,
  data = newdat
)

beta <- fixef(model_cogr_cogb)
V    <- vcov(model_cogr_cogb)

# 3. Predictions with 95% CI
newdat <- newdat %>%
  mutate(
    pred  = as.vector(X %*% beta),
    se    = sqrt(diag(X %*% V %*% t(X))),
    lower = pred + qnorm(0.025) * se,
    upper = pred + qnorm(0.975) * se,
    EYO = baselineEYO+Time
  )

ggplot(
  newdat,
  aes(
    x = EYO,
    y = pred,
    color = baseline_memb_cat,
    fill  = baseline_memb_cat,
    group = baseline_memb_cat
  )
) +
  geom_line() +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
  facet_wrap(~ baselineEYO) +
  labs(
    y     = "Expected memr",
    x     = "EYO",
    color = "Baseline MemB category",
    fill  = "Baseline MemB category"
  ) +
  theme_minimal()
newdata = expand.grid(seq(-15,5,4), quantile(data_v0$memr_cog_z, c(0.25,0.5,0.75), na.rm = T))
names(newdata) = c("DIAN_EYO", "memr_cog_z")
newdata = data.frame(newdata, memd_cog_z = 0, memb_cog_z = 0)
newdata.beta = cbind(1,newdata, newdata[,1] * newdata[,-1])
## Non-zero part
betaN = ncol(newdata.beta)
var_beta = vcov(CDRSB_ziLognormal)[1:betaN, 1:betaN]
# var_gamma = confint(CDRSB_ziLognormal, "var-cov")[1,2]
# sd_epsilon = exp(CDRSB_ziLognormal$phis)
# pred.err = sqrt(diag(as.matrix(newdata.beta) %*% var_beta %*% as.matrix(t(newdata.beta)))+ 
#   var_gamma + sd_epsilon^2)

est.err = sqrt(diag(as.matrix(newdata.beta) %*% var_beta %*% as.matrix(t(newdata.beta))))
est. = as.matrix(newdata.beta) %*% matrix(fixef(CDRSB_ziLognormal),ncol = 1)
expest.err = exp(est.) * est.err
exp.est = exp(est.)
# emm <- emmeans(CDRSB_ziLognormal,   ~ DIAN_EYO|memr_cog_z, type="response", component="cond",
#                at = list(memr_cog_z = seq(-0.55,0.65,0.3)))
nz = data.frame(expectation = exp.est,
                est.err = expest.err,
                lwr = exp.est -1.96*expest.err,
                upr = exp.est + 1.96*expest.err,
                newdata)
nz$memr_cog_z = factor(nz$memr_cog_z,
                       labels = c(paste0("Low: = 1st Quartile (",round(quantile(data_v0$memr_cog_z, 0.25, na.rm = T),2),")"), 
                                  paste0("Medium: = Median (", round(median(data_v0$memr_cog_z, na.rm = T),2),")"), 
                                  paste0("High: = 3rd Quartile (", round(quantile(data_v0$memr_cog_z, 0.75, na.rm = T),2),")")))

p_nz <- ggplot(nz, aes(x = DIAN_EYO, y = expectation, group = memr_cog_z)) +
  geom_pointrange(aes(ymin = lwr, ymax = upr, col = memr_cog_z),
                  position = position_dodge(width = 1))+
  geom_line(aes(col = memr_cog_z), position = position_dodge(width = 1))+
  labs(x = "Estimated Year of Onset (EYO)",
       y = "E(CDR-SB | CDR-SB > 0)",
       col = "Cognitive Reserve") +
  theme_classic() +
  theme(legend.position = "top")

out = predict(CDRSB_ziLognormal, 
              newdata, type_pred = "link", type = "zero_part", se.fit =T)
out$se.fit = expit_1d(out$pred) * out$se.fit
out$pred = expit(out$pred)

plot_data = data.frame(newdata, pred = out$pred, lwr = out$pred - 1.96*out$se.fit,
                       upr = out$pred + 1.96 * out$se.fit)
plot_data$memr_cog_z = factor(plot_data$memr_cog_z,
                              labels = c(paste0("Low: = 1st Quartile (",round(quantile(data_v0$memr_cog_z, 0.25, na.rm = T),2),")"), 
                                         paste0("Medium: = Median (", round(median(data_v0$memr_cog_z, na.rm = T),2),")"), 
                                         paste0("High: = 3rd Quartile (", round(quantile(data_v0$memr_cog_z, 0.75, na.rm = T),2),")")))

p_z = ggplot(plot_data, aes(x = DIAN_EYO, y = pred, group = memr_cog_z))+
  geom_pointrange(aes(ymin = lwr, ymax = upr, col = memr_cog_z),
                  position = position_dodge(width = 1))+
  geom_line(aes(col = memr_cog_z), position = position_dodge(width = 1)) +
  #geom_hline(yintercept = 0, linetype = 2) +
  labs(y = "P(CDR-SB =0)", x = "Estimated Year of Onset (EYO)", col = "Cognitive reserve") +
  theme_classic() +
  theme(legend.position = "top")
library(cowplot)
plot_grid(p_z + theme(axis.title.x = element_blank()), 
          p_nz + theme(legend.position = "none"), align = "v", ncol = 1)
