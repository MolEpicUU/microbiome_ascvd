############ MULTIPLE IMPUTATION AND COX REGRESSIONS ############

################## PREPARATION STEP ##################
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
# mos_covariate_setup.R

# load the dataset 
an <- import("data/mos_analytic_covar_set.tsv")

dput(names(an))

# ------------------- variable transformation --------------------------#

# for model which uses age as time scale, we need to calculate age at the end of follow-up
# step 1) calculate follow-up time for total ASCVD

# create variable for follow-up time in days

an$date_start_fup <- as.Date(an$date_start_fup, format = "%Y%b%d")
an$date_end_fup_ascvd <- as.Date(an$date_end_fup_ascvd, format = "%Y%b%d")
an$date_end_fup_ihd <- as.Date(an$date_end_fup_ihd, format = "%Y%b%d")
an$date_end_fup_is <- as.Date(an$date_end_fup_is, format = "%Y%b%d")

# calculate follow-up time in days and years 
an$fuptimed_ascvd <- as.numeric(an$date_end_fup_ascvd - an$date_start_fup)
an$fuptimey_ascvd <- an$fuptimed_ascvd/365.25
an$fuptimem_ascvd <- an$fuptimey_ascvd*12

## IHD
an$fuptimed_ihd <- as.numeric(an$date_end_fup_ihd - an$date_start_fup)
an$fuptimey_ihd <- an$fuptimed_ihd/365.25
an$fuptimem_ihd <- an$fuptimey_ihd*12

## IS
an$fuptimed_is <- as.numeric(an$date_end_fup_is - an$date_start_fup)
an$fuptimey_is <- an$fuptimed_is/365.25
an$fuptimem_is <- an$fuptimey_is*12


# step 2) calculate age at the end of follow-up or at event
an$birth <- as.Date(an$birth, format = "%Y%b%d")

an$ageend_ascvd <- an$agebase + an$fuptimey_ascvd

an$ageend_ihd <- an$agebase + an$fuptimey_ihd
summary(an$ageend_ihd)
an$ageend_is <- an$agebase + an$fuptimey_is
summary(an$ageend_is)


# load the dataset for plate
plate <- import("data/mos_metagenomics_technical_variables_v1.0.tsv")
plate <- plate[c("lopnrMOS", "extraction_plate")]
# rename
colnames(plate)[2] <- "plate"

# merge to the main dataset
an1 <- merge(an, plate, by = "lopnrMOS", all.x = TRUE)


an1$inc_ascvd01[which(an1$censored_ascvd == 1)] <- 0
an1$inc_ascvd01[which(an1$inc_ascvd == 1)] <- 1
table(an1$inc_ascvd01)

table(an1$censored_ihd, useNA = "ifany")
an1$inc_ihd01[which(an1$censored_ihd == 1)] <- 0
an1$inc_ihd01[which(an1$incihd_tot == 1)] <- 1
table(an1$inc_ihd01)

table(an1$censored_is, useNA = "ifany")
an1$inc_is01[which(an1$censored_is == 1)] <- 0
an1$inc_is01[which(an1$incis_tot == 1)] <- 1
table(an1$inc_is01)


# drop variables that we do not need for imputation model 
an2 <- an1[c("lopnrMOS", "shannon", "invsimpson", "richness", "B", "family", 
             "agebase", "sex", "birthloc", "pa", "edu", "smoke", "alcohol_g", 
             "energi_kcal", "cvdmed", "ppi", "abx6", "ibd", "diab_med", "prev_dm_comb", 
             "bmi", "inc_ascvd01", "fuptimem_ascvd", "inc_ihd01", "fuptimem_ihd", 
             "inc_is01", "fuptimem_is",
             "ageend_ascvd", "ageend_ihd", "ageend_is", 
             "adj_carb", "adj_fiber", "adj_safa", "adj_pufa", 
             "plate")]

an2 <- with(an2, an2[order(an2$lopnrMOS),])


# add the species predictors for imputation model  
# load species dataset that has been transformed
species <- import("data/mos_species_30p_allcohorts_log2.tsv")
species <- with(species, species[order(species$lopnrMOS),])
rownames(species) <- species$lopnrMOS
# 428 var

# load the list of species predictors
mispec <- import("data/mos_species_for_mi_134.tsv")
# create a list of species that will enter mi
ordmispec <- with(mispec,mispec[order(mispec$mgs_id),])
ordmispec

ab_mispec <- subset(species, select = names(species) %in% ordmispec)

mispec1 <- data.frame(lopnrMOS = row.names(ab_mispec), ab_mispec)
rownames(mispec1) <- NULL

## merge all above datasets
total <- merge(an2, mispec1, by = "lopnrMOS")
# checked and correct

# ASCVD
# calculate Nelson-Aalen estimator
totalascvd <- total
totalascvd$haz_ascvd <- nelsonaalen(totalascvd, fuptimem_ascvd, inc_ascvd01)

totalascvd = select(totalascvd, -c("inc_ihd01", "fuptimem_ihd", "inc_is01", "fuptimem_is", "ageend_ihd", "ageend_is"))
totalascvd <- rename(totalascvd, 
                     status = inc_ascvd01,
                     time = fuptimem_ascvd, 
                     ageend = ageend_ascvd)
dput(names(totalascvd))
# save 
export(totalascvd, "data/mos_mi_ascvd_age_set.tsv")

### step finishes here for preparation for MI dataset for ASCVD


##################################################################################

# IHD 
# calculate Nelson-Aalen estimator
totalihd <- total
totalihd$haz_ihd <- nelsonaalen(totalihd, fuptimem_ihd, inc_ihd01)

totalihd = select(totalihd, -c("inc_ascvd01", "fuptimem_ascvd", "inc_is01", "fuptimem_is", "ageend_ascvd", "ageend_is"))
totalihd <- rename(totalihd, 
                     status = inc_ihd01,
                     time = fuptimem_ihd, 
                     ageend = ageend_ihd)

dput(names(totalihd))

## save dataset
export(totalihd, "data/mos_mi_ihd_age_set.tsv")

### step finishes here for IHD

##################################################################################

# IS
# calculate Nelson-Aalen estimator
totalis <- total
totalis$haz_is <- nelsonaalen(totalis, fuptimem_is, inc_is01)


totalis = select(totalis, -c("inc_ascvd01", "fuptimem_ascvd", "inc_ihd01", "fuptimem_ihd", "ageend_ascvd", "ageend_ihd"))
totalis <- rename(totalis, 
                   status = inc_is01,
                   time = fuptimem_is, 
                   ageend = ageend_is)

dput(names(totalis))
## save dataset
export(totalis, "data/mos_mi_is_age_set.tsv")


# end 

