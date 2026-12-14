## ------------------------- POST HOC ANALYSES : ADJUSTING FOR ORAL HEALTH  ------------------------- ##
# OUTCOME: IHD
# EXPOSURE: S. mutans, L. fermentum


library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)

# note that when rerunning analysis, the script up to creating dental3 dataset needs to be rerun

# load annotation table 
anno <- import("data/scapis_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("data/scapis_prevalence_species.tsv")

# load dataset with missing values (non-imputed) 
b <- import("data/scapis_mi_ihd_age_set.tsv")


# because oral health variables are not in the multiple-imputed dataset we need to include those
# load dental dataset
dental <- import("data/scapis_dhr_260827.rds")
key_dental <- import("data/key_dental_to_maindata.tsv")

# data covariate 
# load dataset with formatted variables 
cov <- import("data/scapis_covar_set.tsv")
cov = filter(cov, prevcase == 0)
id <- cov$scapis_id
  
# merge with oral health measures
dental1 <- merge(dental, key_dental, by = "id", all.y = TRUE)
dput(names(dental1))
# prepare the variables necessary 
dental2 <- dental1[c("scapis_id", "dhr_perio", "dhr_caries", "dhr_missingteeth")]
dental3 <- dental2[match(id, dental2$scapis_id), ]


# the oral health variables have missings
dental3$dhr_perio_miss <- ifelse(is.na(dental3$dhr_perio), 1, 0)
table(dental3$dhr_perio_miss, useNA = "ifany")

dental3$dhr_caries_miss <- ifelse(is.na(dental3$dhr_caries), 1, 0)
table(dental3$dhr_caries_miss, useNA = "ifany")

dental3$dhr_missingteeth_miss <- ifelse(is.na(dental3$dhr_missingteeth), 1, 0)
table(dental3$dhr_missingteeth_miss, useNA = "ifany")

# only use a subset where no missing data in all three measures 
dental3$dhr_nomiss <- with(dental3, ifelse(dhr_perio_miss == 0 & dhr_caries_miss == 0 & dhr_missingteeth_miss == 0, 1, 0))
table(dental3$dhr_nomiss, useNA = "ifany") 
# 0    1 
# 341 9205 

# dataset dental3 will be used to remove individuals with missing dental health data 

# merge oral health variables to b
b1 <- merge(b, dental3, by = "scapis_id", all.x = TRUE)


# some setup before running MI step as previously done
# create indicator variable for non-missing values in ibd
b1$ibd_nomiss <- ifelse(is.na(b1$ibd), 0, 1)
# table(b1$ibd_nomiss, b1$ibd, useNA = "ifany")
# str(b1)
b1$richness <- as.numeric(b1$richness)
b1$status <- as.numeric(b1$status)

# set the cat var as factors 
cols <- c("sex", "site", "birthloc", "pa", "smoke", "edu", "abx_use6",  "ppi_use_combined", 
          "ibd", "prev_dm_comb", "cvdmed", "plate", "diab_med", 
          "dhr_perio", "dhr_caries")
b1[cols] <- lapply(b1[cols], as.factor)
b1 <- b1[, -1]


# ----------------- multiple imputation: set up ----------------- #

# set up predictor matrix for MI
ym <- mice(b1, maxit = 0)
predym <- ym$predictorMatrix
predym

meth <- ym$method
meth

# set some variables not to be used as predictors
predym[, c("plate", "haz_ihd", "ageend", "ibd_nomiss", "dhr_perio", "dhr_caries", "dhr_missingteeth", "dhr_perio_miss", "dhr_caries_miss", "dhr_missingteeth_miss", "dhr_nomiss")] <- 0
predym
# set missing oral health measure not to be imputed
meth["dhr_perio"] <- ""
meth["dhr_caries"] <- ""
meth["dhr_missingteeth"] <- ""
meth["birthloc"] <- "pmm"
meth["edu"] <- "pmm"
meth["smoke"] <- "pmm"
meth["pa"] <- "pmm"
meth["prev_dm_comb"] <- "pmm"
meth["ibd"] <- "pmm"
meth["ppi_use_combined"] <- "pmm"
meth


# MI step
data <- mice(b1, m = 10, predictorMatrix = predym, method = meth, maxit = 5, seed = 37965)

# test the MI dataset using alpha diversity
# save the multiply imputed dataset 
saveRDS(data, "data/scapis_ihd_mi_oral_health_variables.rds")



############################## ADJUSTING FOR PERIODONTITIS ################################
## exposure: 30% prevalence species 

# load the multiply-imputed dataset
data <- readRDS("data/scapis_ihd_mi_oral_health_variables.rds")

# retain only those with non-missing periodontitis
data1 = filter(data, dhr_nomiss == 1)

dent0 = filter(dental3, dhr_nomiss == 1)
dentid <- dent0$scapis_id


# load species datasets 
# all species dataset (>= 30% prevalence)
sp <- import("data/scapis_species_30p_allcohorts_log2.tsv")
sp <- sp[match(dentid, sp$scapis_id), ]
# 9205

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# Model 2: fully adjusted model + periodontitis
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data1, coxph(Surv(agebase, ageend, status) ~ species + birthloc + 
                             strata(sex, plate) + smoke + edu + pa + energi_kcal + 
                             alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + 
                             cvdmed + prev_dm_comb + ppi_use_combined + dhr_perio))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)


# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

smutans <- asv1[which(asv1$species == "Streptococcus mutans"), ]
smutans

# mgs_id   estimate  std.error statistic       df      p.value    q_value       hr ci_lower ci_upper              maintax   level              species         genus
# 154 hMGS.00504 0.07888307 0.02337853  3.374167 191.5384 0.0008961118 0.08382517 1.082078 1.033614 1.132814 Streptococcus mutans species Streptococcus mutans Streptococcus
# family           order   class    phylum superkingdom prevalence_scapis
# 154 Streptococcaceae Lactobacillales Bacilli Bacillota     Bacteria          42.87897

export(asv1, "resuöt/scapis_result_ihd_30p_species_m2_adj_periodontitis_20261001.tsv")



# Model 1 + periodontitis
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data1, coxph(Surv(agebase, ageend, status) ~ species + birthloc + 
                             strata(sex, plate) + dhr_perio))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)


# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_ihd_30p_species_m1_adj_periodontitis_20261001.tsv")



## exposure: cacs species ##
rm(sp)
rm(sp0)

# load species datasets 
# cacs species 
sp <- rio::import("data/scapis_species_cacs_log2.tsv")
sp <- sp[match(dentid, sp$scapis_id), ]

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# Model 2: fully adjusted model + periodontitis
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data1, coxph(Surv(agebase, ageend, status) ~ species + birthloc + 
                             strata(sex, plate) + smoke + edu + pa + energi_kcal + 
                             alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + 
                             cvdmed + prev_dm_comb + ppi_use_combined + dhr_perio))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)


# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_ihd_cacs_species_m2_adj_periodontitis_20261001.tsv")



# Model 1 + periodontitis
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data1, coxph(Surv(agebase, ageend, status) ~ species + birthloc + 
                             strata(sex, plate) + dhr_perio))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_ihd_cacs_species_m1_adj_periodontitis_20261001.tsv")









############################## ADJUSTING FOR CARIES ################################

## exposure: 30% prevalence species 

# load the multiply-imputed dataset
data <- readRDS("data/scapis_ihd_mi_oral_health_variables.rds")

# retain only those with non-missing caries
data2 = filter(data, dhr_nomiss == 1)

dent0 = filter(dental3, dhr_nomiss == 1)
dentid <- dent0$scapis_id

# load species datasets 
# all species dataset (>= 30% prevalence)
sp <- import("data/scapis_species_30p_allcohorts_log2.tsv")
sp <- sp[match(dentid, sp$scapis_id), ]

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# Model 2: fully adjusted model + caries
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data2, coxph(Surv(agebase, ageend, status) ~ species + birthloc + 
                             strata(sex, plate) + smoke + edu + pa + energi_kcal + 
                             alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + 
                             cvdmed + prev_dm_comb + ppi_use_combined + dhr_caries))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_ihd_30p_species_m2_adj_caries_20261001.tsv")


# Model 1 + caries
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data2, coxph(Surv(agebase, ageend, status) ~ species + birthloc + 
                             strata(sex, plate) + dhr_caries))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)


export(asv1, "result/scapis_result_ihd_30p_species_m1_adj_caries_20261001.tsv")





## exposure: cacs species ##
rm(sp)
rm(sp0)

# load species datasets 
# cacs species 
sp <- rio::import("data/scapis_species_cacs_log2.tsv")
sp <- sp[match(dentid, sp$scapis_id), ]

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# Model 2: fully adjusted model + caries
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data2, coxph(Surv(agebase, ageend, status) ~ species + birthloc + 
                             strata(sex, plate) + smoke + edu + pa + energi_kcal + 
                             alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + 
                             cvdmed + prev_dm_comb + ppi_use_combined + dhr_caries))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_ihd_cacs_species_m2_adj_caries_20261001.tsv")


# Model 1 + caries
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data2, coxph(Surv(agebase, ageend, status) ~ species + birthloc + 
                             strata(sex, plate) + dhr_caries))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_ihd_cacs_species_m1_adj_caries_20261001.tsv")



############################## ADJUSTING FOR NUMBER OF MISSING TEETH ################################

## exposure: 30% prevalence species 

# load the multiply-imputed dataset
data <- readRDS("data/scapis_ihd_mi_oral_health_variables.rds")

# retain only those with non-missing missing teeth data
data3 = filter(data, dhr_nomiss == 1)

dent0 = filter(dental3, dhr_nomiss == 1)
dentid <- dent0$scapis_id

# load species datasets 
# all species dataset (>= 30% prevalence)
sp <- import("data/scapis_species_30p_allcohorts_log2.tsv")
sp <- sp[match(dentid, sp$scapis_id), ]

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# Model 2: fully adjusted model + missing teeth
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data3, coxph(Surv(agebase, ageend, status) ~ species + birthloc + 
                             strata(sex, plate) + smoke + edu + pa + energi_kcal + 
                             alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + 
                             cvdmed + prev_dm_comb + ppi_use_combined + dhr_missingteeth))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_ihd_30p_species_m2_adj_missingteeth_20261001.tsv")


# Model 1 + missing teeth
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data3, coxph(Surv(agebase, ageend, status) ~ species + birthloc + 
                             strata(sex, plate) + dhr_missingteeth))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_ihd_30p_species_m1_adj_missingteeth_20261001.tsv")


## exposure: cacs species ##
rm(sp)
rm(sp0)

# load species datasets 
# cacs species 
sp <- rio::import("data/scapis_species_cacs_log2.tsv")
sp <- sp[match(dentid, sp$scapis_id), ]

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# Model 2: fully adjusted model + n missing teeth
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data3, coxph(Surv(agebase, ageend, status) ~ species + birthloc + 
                             strata(sex, plate) + smoke + edu + pa + energi_kcal + 
                             alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + 
                             cvdmed + prev_dm_comb + ppi_use_combined + dhr_missingteeth))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_ihd_cacs_species_m2_adj_missingteeth_20261001.tsv")


# Model 1 + missing teeth
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data3, coxph(Surv(agebase, ageend, status) ~ species + birthloc + 
                             strata(sex, plate) + dhr_missingteeth))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_ihd_cacs_species_m1_adj_missingteeth_20261001.tsv")
