## ------------------------- SENSITIVITY ANALYSES FOR SPECIES: RESTRICT FOLLOW-UP TO THE FIRST 3 Y AFTER BASELINE  ------------------------- ##
# OUTCOME: IHD
# EXPOSURE: ALPHA DIVERSITY, 30% PREVALENCE SPECIES, CACS SPECIES 


library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)


# load annotation table 
anno <- import("data/scapis_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("data/scapis_prevalence_species.tsv")



# load data 
b <- import("data/scapis_mi_ihd_age_set.tsv")

# prepare the variables necessary for the sensitivity analysis 
# create a variable to indicate event within 3 y (=36 months, since time variable is in months)
b$status_36m <- ifelse((b$status == 1 & (b$time > 0 &  (b$time < 36 | b$time == 36))), "events in 36m", 
                          ifelse((b$status == 1 & (b$time > 36)), "non-events in 36m", "non-events")) 

table(b$status_36m, useNA = "ifany")
table(b$status, b$status_36m, useNA = "ifany")

# create a new follow-up time
# for everyone who did not experience event, their follow-up time is truncated at 36 months
# for those with event, event only counts when they occur within the first 36 months
# if they have event after 36 months, they were non-cases within the first 36 months 

b$time36 <- ifelse(b$status_36m == "events in 36m", b$time, 
                      ifelse(b$status_36m == "non-events in 36m", 36, 
                             ifelse(b$status_36m == "non-events" & (b$time < 36 | b$time == 36), b$time, 
                                    36)))

# check range of new fuptime variable 
aggregate(time36 ~ status_36m, b, range)

# create variables for Cox: event indicator and age at end of follow-up or event 
# create a variable with 1 or 0 as event indicator for Cox model
b$status3 <- ifelse((b$status == 1 & (b$time > 0 &  (b$time < 36 | b$time == 36))), 1, 0)
table(b$status3, b$status_36m, useNA = "ifany")                       
table(b$status3, useNA = "ifany")
# 0    1 
# 9417  129 

# calculate their age at end of follow-up
# add 3 only for the non-events within the 3 y
b$ageend3 <- ifelse(b$status3 == 0, as.numeric(b$agebase + 3), b$ageend)

# aggregate(ageend3 ~ status3, b, range)

# check if all participants in this set have age at end of follow-up/event > age at start 
b1 <- b
b1$age3_ok <- ifelse(b1$ageend3 > b1$agebase, 1, 0)
table(b1$age3_ok, useNA = "ifany") # only 1s; all age at end is > age at start
# summary(b1$time36)
b1$time36_in_y <- as.numeric(b1$time36/12)
# summary(b1$time36_in_y)

# keep id 
id <- b$scapis_id

# some setup before running MI step as previously done
# create indicator variable for non-missing values in ibd
b$ibd_nomiss <- ifelse(is.na(b$ibd), 0, 1)
table(b$ibd_nomiss, b$ibd, useNA = "ifany")
# str(b1)
b$richness <- as.numeric(b$richness)
b$status <- as.numeric(b$status)
b$status3 <- as.numeric(b$status3)

# set the cat var as factors 
cols <- c("sex", "site", "birthloc", "pa", "smoke", "edu", "abx_use6",  "ppi_use_combined", 
          "ibd", "prev_dm_comb", "cvdmed", "plate", "diab_med")
b[cols] <- lapply(b[cols], as.factor)
b <- b[, -1]


# ----------------- multiple imputation: set up ----------------- #

# set up predictor matrix for MI
ym <- mice(b, maxit = 0)
predym <- ym$predictorMatrix
predym

# set some variables not to be used as predictors
predym[, c("plate", "haz_ihd", "ageend", "ibd_nomiss", "time36", "status_36m", "status3", "ageend3")] <- 0

# MI step
data <- mice(b, m = 10, predictorMatrix = predym, method = "pmm", maxit = 5, seed = 37965)

# save the multiply imputed dataset 
saveRDS(data, "data/scapis_ihd_mi_first3y.rds")



################################ Exposure: 30% prevalence species ################################

# load all species dataset (>= 30% prevalence)
sp <- import("data/scapis_species_30p_allcohorts_log2.tsv")

# match id to keep only data of those remained after excluding first 2 y follow-up
sp <- sp[match(id, sp$scapis_id), ]

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# run 
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend3, status3) ~ species + birthloc + strata(sex, plate) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi_use_combined))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)
head(res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound


## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_ihd_30p_species_sens_first3yfup_202560513.tsv")



################################ Exposure: CACS species ################################
# CACS species not included in the 30% prevalent list

# load species datasets 
sp <- import("data/scapis_species_cacs_log2.tsv")

# match id 
sp <- sp[match(id, sp$scapis_id), ]

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# run 
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend3, status3) ~ species + birthloc + strata(sex, plate) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi_use_combined))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)

head(res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)


export(asv1, "result/scapis_result_ihd_cacs_species_sens_first3yfup_202560513.tsv")

