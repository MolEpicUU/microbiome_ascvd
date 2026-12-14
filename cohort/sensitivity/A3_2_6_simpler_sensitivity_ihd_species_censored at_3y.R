## ------------------------- SENSITIVITY ANALYSES : CENSORING AT 3 Y AFTER BASELINE  ------------------------- ##
# OUTCOME: IHD
# COHORT: SIMPLER

library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)


# load annotation table 
anno <- import("data/simpler_metagenomics_mgs_annotations_v2.0.tsv") 
# load prevalence table
prev <- import("data/simpler_prevalence_table_4677_species.tsv")


################################ for exposure alpha diversity ################################# 

# load data where alpha diversity variables are
b <- import("/home/kamalita/ds/simpler_mi_ihd_age_set.tsv")
dput(names(b))

summary(b$time) # also in months
# Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
# 0.8525  50.3607  73.3770  72.5203  93.4754 135.0820
aggregate(time ~ status, b, range)

# check the events within different follow-up time
table(b$status, useNA = "ifany") # 263
#    0    1 
# 5222  263 


# --- checks n events for each additional year of follow-up --- #

ihd2 <- b
ihd2$timecat_1y <- ifelse((ihd2$time > 0 &  (ihd2$time < 12 | ihd2$time == 12)), "12m", 
                          ifelse((ihd2$time > 12 &  (ihd2$time < 24 | ihd2$time == 24)), "24m", 
                                 ifelse((ihd2$time > 24 &  (ihd2$time < 36 | ihd2$time == 36)), "36m", 
                                        ifelse((ihd2$time > 36 &  (ihd2$time < 48 | ihd2$time == 48)), "48m", 
                                               ifelse((ihd2$time > 48 &  (ihd2$time < 60 | ihd2$time == 60)), "60m", 
                                                      ifelse((ihd2$time > 60 &  (ihd2$time < 72 | ihd2$time == 72)), "72m", 
                                                             ifelse((ihd2$time > 72 &  (ihd2$time < 84 | ihd2$time == 84)), "84m", 
                                                                    ifelse((ihd2$time > 84 &  (ihd2$time < 96 | ihd2$time == 96)), "96m", 
                                                                           ifelse((ihd2$time > 96 &  (ihd2$time < 108 | ihd2$time == 108)), "108m", ">108m")))))))))

ihd2$timecat_1y <- factor(ihd2$timecat_1y, levels = c("12m", "24m", "36m", "48m", "60m", "72m", "84m", "96m", "108m", ">108m"))
table(ihd2$status, ihd2$timecat_1y, useNA = "ifany")
#   12m 24m 36m 48m 60m 72m 84m 96m 108m >108m
# 0  31  52 199 676 875 567 943 675  634   570
# 1  40  31  41  44  40  19  19  15    9     5

# prepare the variables necessary for the sensitivity analysis 
# create a variable to indicate event within 3 y (=36 months, since time variable is in months)
b$status_36m <- ifelse((b$status == 1 & (b$time > 0 &  (b$time < 36 | b$time == 36))), "events in 36m", 
                       ifelse((b$status == 1 & (b$time > 36)), "non-events in 36m", "non-events")) 

table(b$status_36m, useNA = "ifany")
# events in 36m        non-events non-events in 36m 
#           112              5222               151 
table(b$status, b$status_36m, useNA = "ifany")
#   events in 36m non-events non-events in 36m
# 0             0       5222                 0
# 1           112          0               151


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
#          status_36m  time36.1  time36.2
# 1     events in 36m  1.245902 35.868852
# 2        non-events  0.852459 36.000000
# 3 non-events in 36m 36.000000 36.000000

# create variables for Cox: event indicator and age at end of follow-up or event 
# create a variable with 1 or 0 as event indicator for Cox model
b$status3 <- ifelse((b$status == 1 & (b$time > 0 &  (b$time < 36 | b$time == 36))), 1, 0)
table(b$status3, b$status_36m, useNA = "ifany")                       
table(b$status3, useNA = "ifany")
#    0    1 
# 5373  112

# calculate their age at end of follow-up
# add 3 only for the non-events within the 3 y
b$ageend3 <- ifelse(b$status3 == 0, as.numeric(b$agebase + 3), b$ageend)

aggregate(ageend3 ~ status3, b, range)
#   status3 ageend3.1 ageend3.2
# 1       0  65.58179 100.75496
# 2       1  63.93155  96.06571

# check original var 
aggregate(ageend ~ status, b, range)
# status  ageend.1  ageend.2
# 1      0  65.62902 106.55441
# 2      1  63.93155 102.22313

# check if all participants in this set have age at end of follow-up/event > age at start 
b1 <- b
b1$age3_ok <- ifelse(b1$ageend3 > b1$agebase, 1, 0)
table(b1$age3_ok, useNA = "ifany") # only 1s; all age at end is > age at start
summary(b1$time36)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.8525 36.0000 36.0000 35.1484 36.0000 36.0000 

b1$time36_in_y <- as.numeric(b1$time36/12)
summary(b1$time36_in_y)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.07104 3.00000 3.00000 2.92903 3.00000 3.00000 


# keep id 
id <- b$SIMPKEY

# some setup before running MI step as previously done
b$bmi_nomiss <- ifelse(is.na(b$bmi), 0, 1)
# table(b$bmi_nomiss, useNA = "ifany")
b$richness <- as.numeric(b$richness)
b$status <- as.numeric(b$status)

# dput(names(b))
cols <- c("sex", "cycle", "birthloc", "walk", "smoke", "edu", "abx6",  "ppi_use18", 
          "diag_ibd", "prev_dm_comb", "cvdmed", "plate")
b[cols] <- lapply(b[cols], as.factor)
b <- b[, -1]


# ----------------- multiple imputation: set up ----------------- #

# set up predictor matrix for MI
ym <- mice(b, maxit = 0)
predym <- ym$predictorMatrix
predym

# set some variables not to be used as predictors
# including the time2 and the indicator for those who will be excluded in the first 2 y of follow-up
predym[, c("plate", "time", "ageend", "bmi_nomiss", "time36", "status_36m", "status3", "ageend3")] <- 0

# MI step
data <- mice(b, m = 10, predictorMatrix = predym, method = "pmm", maxit = 5, seed = 98761)

# save the multiply imputed dataset 
saveRDS(data, "/home/kamalita/ds/simpler_ihd_mi_first3y.rds")





################################ Exposure: 30% prevalence species ################################

# load all species dataset (>= 30% prevalence)
sp <- import("data/simpler_species_30p_allcohorts_log2.tsv")

# match id to keep only data of those remained after excluding first 2 y follow-up
sp <- sp[match(id, sp$SIMPKEY), ]

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# run 
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend3, status3) ~ species + birthloc + strata(sex, plate) + smoke + edu + walk + energytot + alc_gr + carb_en + pufa_en + safa_en + fiber_en + cvdmed + prev_dm_comb + ppi_use18))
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

# prepare results for output table 
colnames(res)[1] <- "mgs_id"
## merge with annotation table 
asv <- merge(res, anno, by = "mgs_id")
## merge with prevalence table
prev1 <- prev[c("mgs_id", "prevalence")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/simpler_result_ihd_30p_species_sens_first3yfup_20260518.tsv")


################################ Exposure: CACS species ################################

# CACS species not included in the 30% prevalent list

# load species datasets 
sp <- import("data/simpler_species_cacs_log2.tsv")

# match id to keep only data of those remained after excluding first 2 y follow-up
sp <- sp[match(id, sp$SIMPKEY), ]

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# run 
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend3, status3) ~ species + birthloc + strata(sex, plate) + smoke + edu + walk + energytot + alc_gr + carb_en + pufa_en + safa_en + fiber_en + cvdmed + prev_dm_comb + ppi_use18))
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

# prepare results for output table 
colnames(res)[1] <- "mgs_id"
## merge with annotation table 
asv <- merge(res, anno, by = "mgs_id")
## merge with prevalence table
prev1 <- prev[c("mgs_id", "prevalence")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/simpler_result_ihd_cacs_species_sens_first3yfup_20260518.tsv")

