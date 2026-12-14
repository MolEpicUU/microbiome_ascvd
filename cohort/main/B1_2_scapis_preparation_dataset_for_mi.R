############ PREPARATION FOR MI ############

## output from this step: 
### dataset with missing covariates for each outcome
### with standard variable names time and status 
### and all variables in imputation and analytic model

library(rio)
library(mice)
library(survival)
library(dplyr)


##################################################################################
########## PREPARE DATASETS FOR MI USING AGE AS TIME SCALE MODEL #################
##################################################################################


## step for merging and cleaning are already done in script: 
# scapis_covariate_setup.R

# load the dataset 
an <- import("data/scapis_analytic_covar_set.tsv")
# table(an$prevcase)
an1 = filter(an, prevcase == 0)
# 9546

dput(names(an1))

# ------------------- variable transformation --------------------------#

# for model which uses age as time scale, we need to calculate age at the end of follow-up
# step 1) calculate follow-up time for total ASCVD

# for follow-up time for total ASCVD depends on whether CHDrev or IS occurred first
# because in SCAPIS total ASCVD was defined differently
# smaller number of fuptime should indicate which event occurred earlier

## first, indicate the individuals with both CHDrev and IS 
an1$inc_ihd_and_is <- ifelse(an1$CHDrev_IC_Censor == "YES" & an1$Ischemic_Stroke_IC_Censor == "YES", 1, 0)
# table(an1$inc_ihd_and_is) 

## second, find out whether IHD or IS occurred earlier
an1$diff_ihd_is <- an1$CHDrev_IC_Time - an1$Ischemic_Stroke_IC_Time
# sum(is.na(an1$diff_ihd_is)) # no missing

an1$ihd_first <- NA
an1$ihd_first[an1$inc_ihd_and_is == 1 & an1$diff_ihd_is < 0] <- 1
# negative value means IHD is earlier (a small number of days for an earlier event) 
an1$ihd_first[an1$inc_ihd_and_is == 1 & an1$diff_ihd_is > 0] <- 0
# table(an1$ihd_first, useNA = "ifany")

# create variable for follow-up time in days for ASCVD
an1$fuptimed_ascvd <- with(an1, ifelse(
  inc_ihd_and_is == 0 & CHDrev_IC_Censor == "YES", CHDrev_IC_Time,
  ifelse(inc_ihd_and_is == 0 & Ischemic_Stroke_IC_Censor == "YES", Ischemic_Stroke_IC_Time,
         ifelse(inc_ihd_and_is == 1 & ihd_first == 1, CHDrev_IC_Time,
                ifelse(inc_ihd_and_is == 1 & ihd_first == 0, Ischemic_Stroke_IC_Time,
                       ifelse(inc_ascvd == 0, CHDrev_IC_Time,
                              NA))))))

# calculate follow-up time in years
an1$fuptimey_ascvd <- an1$fuptimed_ascvd/365.25
quantile(an1$fuptimey_ascvd, c(0.25, 0.50, 0.75))
#      25%      50%      75% 
# 6.899384 7.624914 8.459959

## IHD
an1$CHDrev_IC_Timey <- an1$CHDrev_IC_Time/365.25
quantile(an1$CHDrev_IC_Timey, c(0.25, 0.50, 0.75))
# 25%      50%      75% 
# 6.913073 7.638604 8.464750

## IS
an1$Ischemic_Stroke_IC_Timey <- an1$Ischemic_Stroke_IC_Time/365.25
quantile(an1$Ischemic_Stroke_IC_Timey, c(0.25, 0.50, 0.75))
# 25%      50%      75% 
# 6.934976 7.656400 8.470910


# step 2) calculate age at the end of follow-up or at event
an1$ageend_ascvd <- an1$agebase + an1$fuptimey_ascvd
an1$ageend_ihd <- an1$agebase + an1$CHDrev_IC_Timey
an1$ageend_is <- an1$agebase + an1$Ischemic_Stroke_IC_Timey

summary(an1$ageend_ascvd)
summary(an1$ageend_ihd)
summary(an1$ageend_is)

# calculate time in months
an1$fuptimem_ascvd <- an1$fuptimed_ascvd/30.5
an1$fuptimem_ihd <- an1$CHDrev_IC_Time/30.5
an1$fuptimem_is <- an1$Ischemic_Stroke_IC_Time/30.5


# load the dataset for plate
plate <- import("data/scapis_metagenomics_technical_variables_v1.0.tsv")
plate <- plate[c("scapis_id", "extraction_plate")]
# rename so that we have similar name as with simpler 
colnames(plate)[2] <- "plate"

# merge to the main dataset
an2 <- merge(an1, plate, by = "scapis_id")
# dput(names(an2))

# keep variable used for imputation model 
an3 <- an2[c("scapis_id", "shannon", "invsimpson", "richness", 
             "agebase", "birthloc", "sex", "site", "edu", "smoke", "pa", "energi_kcal", 
             "adj_carb", "adj_fiber", "adj_safa", "adj_pufa", "alcohol_g", 
             "prev_dm_comb", "ibd", "diab_med", "cvdmed", "ppi_use_combined", 
             "abx_use6", "inc_ascvd", "inc_ihd", "inc_is", "bmi",  
             "ageend_ascvd", "ageend_ihd", "ageend_is", "fuptimem_ascvd", 
             "fuptimem_ihd", "fuptimem_is", "plate")]


# sort by scapis_id
an3 <- with(an3, an3[order(scapis_id),])
# head(an3)

# add the species predictors for imputation model  
# load species dataset that has been transformed
species <- import("data/scapis_species_30p_allcohorts_log2.tsv")
species <- with(species, species[order(scapis_id),])
rownames(species) <- species$scapis_id

# load the list of species predictors
mispec <- import("data/scapis_species_for_mi_279.tsv")
# mispec$mgs_id

# create an ordered list of species that will enter mi
ordmispec <- with(mispec,mispec[order(mgs_id),])
ordmispec
# extract these predictor species from the transformed rel ab table
ab_mispec <- subset(species, select = names(species) %in% ordmispec)

mispec1 <- data.frame(names = row.names(ab_mispec), ab_mispec)
colnames(mispec1)[1] <- "scapis_id"
rownames(mispec1) <- NULL

# merge
total <- merge(an3, mispec1, by = "scapis_id")

# then calculate Nelson-Aalen estimator

# ASCVD
totalascvd <- total
dput(names(totalascvd))
# calculate Nelson-Aalen estimator
totalascvd$haz_ascvd <- nelsonaalen(totalascvd, fuptimem_ascvd, inc_ascvd)
# summary(totalascvd$haz_ascvd)
totalascvd = select(totalascvd, -c("inc_ihd", "fuptimem_ihd", "inc_is", "fuptimem_is", "ageend_ihd", "ageend_is"))
totalascvd <- rename(totalascvd, 
                     status = inc_ascvd,
                     time = fuptimem_ascvd, 
                     ageend = ageend_ascvd)
dput(names(totalascvd))
# save 
export(totalascvd, "data/scapis_mi_ascvd_age_set.tsv")

### step finishes here for preparation for MI dataset for ASCVD


##################################################################################

# IHD 
totalihd <- total
# calculate Nelson-Aalen estimator
totalihd$haz_ihd <- nelsonaalen(totalihd, fuptimem_ihd, inc_ihd)
# summary(totalihd$haz_ihd)
totalihd = select(totalihd, -c("inc_ascvd", "fuptimem_ascvd", "inc_is", "fuptimem_is", "ageend_ascvd", "ageend_is"))
totalihd <- rename(totalihd, 
                     status = inc_ihd,
                     time = fuptimem_ihd, 
                     ageend = ageend_ihd)
dput(names(totalihd))
## save dataset
export(totalihd, "data/scapis_mi_ihd_age_set.tsv")

### step finishes here for IHD

##################################################################################

# IS
totalis <- total
# calculate Nelson-Aalen estimator
totalis$haz_is <- nelsonaalen(totalis, fuptimem_is, inc_is)
summary(totalis$haz_is)

totalis = select(totalis, -c("inc_ascvd", "fuptimem_ascvd", "inc_ihd", "fuptimem_ihd", "ageend_ascvd", "ageend_ihd"))
totalis <- rename(totalis, 
                   status = inc_is,
                   time = fuptimem_is, 
                   ageend = ageend_is)
dput(names(totalis))
## save dataset
export(totalis, "data/scapis_mi_is_age_set.tsv")


# end 

