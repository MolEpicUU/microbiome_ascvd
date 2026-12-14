################## PREPARATION FOR MI ##################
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


# load the list of SIMPKEYs that are in the analytic sample 
an <- import("data/covariates_in_analytic_sample_b_aug2025.tsv")
id <- an[c("SIMPKEY")]

# load dataset containing alpha diversity metrics, and full adjustment set
# (alphadiv, covariates)
adiv <- import("data/simpler_metagenomics_alpha_diversity_v2.0.tsv")
adiv <- adiv[match(id$SIMPKEY, adiv$SIMPKEY), ]


# load the species downsampled relative abundance table to calculate richness 
mgsd <- import("data/simpler_metagenomics_mgs_ds_relative_abundances_v2.0.tsv")

# merge with ansampl indicator 
mgsd1 <- mgsd[match(id$SIMPKEY, mgsd$SIMPKEY), ]
rownames(mgsd1) <- mgsd1$SIMPKEY
mgsd1$SIMPKEY <- NULL
mgsd1$richness <- rowSums(mgsd1 > 0)
mgsd2 <- data.frame(SIMPKEY = row.names(mgsd1), mgsd1)
mgsd2 <- mgsd2[c("SIMPKEY", "richness")]

# merge all alpha-diversity metrics
alpha <- merge(adiv, mgsd2, by = "SIMPKEY")

# add bmi 
q <- import("data/questionnaires.csv")
q <- q[match(id$SIMPKEY, q$SIMPKEY), ]
q$bmi <- as.numeric(q$C_weight1/((q$C_height1/100)^2))

# some values of bmi are implausible
lower_bound <- 15
upper_bound <- 70
q$extreme_bmi <- ifelse(q$bmi < lower_bound | q$bmi > upper_bound, 1, 0)
table(q$extreme_bmi, useNA = "always")
q$bmic <- ifelse(q$extreme_bmi == 1, NA, q$bmi)
q <- q[c("SIMPKEY", "bmic")]
colnames(q)[2] <- "bmi"

# transform sex and cycle into numeric 
table(an$sex, useNA = "always")
an$sexFM <- an$sex
an$sex[which(an$sexFM == "F")] <- 0
an$sex[which(an$sexFM == "M")] <- 1
table(an$sex, useNA = "always")

table(an$cycle, useNA = "always")
an$cycleUV <- an$cycle
an$cycle[which(an$cycleUV == "V1")] <- 0
an$cycle[which(an$cycleUV == "U2")] <- 1
an$cycle[which(an$cycleUV == "UH")] <- 2
table(an$cycle, useNA = "always")

# for age as time scale, birth date is needed to calculate age at the end of follow-up
# variables needed: birth date and age at baseline, and outcome

# load the outcome datasets
ascvd <- import("data/inc_ascvd_total2022_b.tsv")
ascvd <- ascvd[c("SIMPKEY", "date_end_fup_ascvd", "inc_ascvd_1", "fuptimem_ascvd")]
ihd <- import("data/inc_ihd_total2022_b.tsv")
ihd <- ihd[c("SIMPKEY", "date_end_followup_ihd", "incihd_tot_1", "fuptimem_ihd")]
is <- import("data/inc_is_total2022_b.tsv")
is <- is[c("SIMPKEY", "date_end_followup_is", "incis_tot", "fuptimem_is")]

# merge 
an1 <- merge(an, ascvd, by = "SIMPKEY")
an2 <- merge(an1, ihd, by = "SIMPKEY")
an3 <- merge(an2, is, by = "SIMPKEY")

# format variables to date
an3$datebirth <- as.Date(an3$dateofbirth, format = "%d%b%Y")
an3$dateend_ascvd <- as.Date(an3$date_end_fup_ascvd, format = "%d%b%Y")
an3$dateend_ihd <- as.Date(an3$date_end_followup_ihd, format = "%d%b%Y")
an3$dateend_is <- as.Date(an3$date_end_followup_is, format = "%d%b%Y")

# calculate age at the end of follow-up or at event
# ascvd 
an3$ageend_ascvd <- as.numeric((an3$dateend_ascvd - an3$datebirth)/365.25)
# ihd
an3$ageend_ihd <- as.numeric((an3$dateend_ihd - an3$datebirth)/365.25)
# is
an3$ageend_is <- as.numeric((an3$dateend_is - an3$datebirth)/365.25)

summary(an3$ageend_ascvd)
summary(an3$ageend_ihd)
summary(an3$ageend_is)

# load species dataset that has been transformed
species <- import("data/simpler_species_30p_allcohorts_log2.tsv") 
rownames(species) <- species$SIMPKEY
# 428 var

# select the species to enter in MI from the relative abundance table
# load the list 
mispec <- import("data/simpler_species_for_mi_47.tsv")
mispec$mgs_id # 47 
# create a list of species that will enter mi
ordmispec <- with(mispec, mispec[order(mgs_id),])
ordmispec
# extract relative abundance data from the full data
ab_mispec <- subset(species, select = names(species) %in% ordmispec)
dput(names(ab_mispec))
mispec1 <- data.frame(SIMPKEY = row.names(ab_mispec), ab_mispec)
rownames(mispec1) <- NULL


# select only variables which will be in the imputation model from the data
# include variables in outcome model and sensitivity analysis 
dput(names(an3))
an4 <- an3[c("SIMPKEY", "sex", "carb_en", "fiber_en", 
  "abx6", "ppi_use18", "diag_ibd", "cycle", 
  "birthloc", "agebase", "prev_dm_comb", "walk", 
  "smoke", "edu", "cvdmed", "energytot", "alc_gr", "pufa_en", "safa_en", 
  "fiber_g", "plate", "inc_ascvd_1", 
  "fuptimem_ascvd", "incihd_tot_1", "fuptimem_ihd", 
  "incis_tot", "fuptimem_is", 
  "ageend_ascvd", "ageend_ihd", "ageend_is")]


# merge all above datasets
an5 <- merge(an4, q, by = "SIMPKEY")
an6 <- merge(alpha, an5, by = "SIMPKEY")
total <- merge(an6, mispec1, by = "SIMPKEY")


# create outcome-specific datasets
## ASCVD
totalascvd <- total
dput(names(totalascvd))
# calculate Nelson-Aalen estimator
totalascvd$haz_ascvd <- nelsonaalen(totalascvd, fuptimem_ascvd, inc_ascvd_1)
# summary(totalascvd$haz_ascvd)
totalascvd = select(totalascvd, -c("incihd_tot_1", "fuptimem_ihd", "incis_tot", "fuptimem_is", "ageend_ihd", "ageend_is"))
totalascvd <- rename(totalascvd, 
                     status = inc_ascvd_1,
                     time = fuptimem_ascvd, 
                     ageend = ageend_ascvd)

# save 
export(totalascvd, "data/simpler_mi_ascvd_age_set.tsv")

### step finishes here for preparation for MI dataset for ASCVD


##################################################################################

# IHD 

totalihd <- total
dput(names(totalihd))
# calculate Nelson-Aalen estimator
totalihd$haz_ihd <- nelsonaalen(totalihd, fuptimem_ihd, incihd_tot_1)
# summary(totalihd$haz_ihd)
totalihd = select(totalihd, -c("inc_ascvd_1", "fuptimem_ascvd", "ageend_ascvd", "incis_tot", "fuptimem_is",  "ageend_is"))
totalihd <- rename(totalihd, 
                     status = incihd_tot_1,
                     time = fuptimem_ihd, 
                     ageend = ageend_ihd)

# table(totalihd$status)

## save dataset
export(totalihd, "data/simpler_mi_ihd_age_set.tsv")

### step finishes here for IHD

##################################################################################

# IS

totalis <- total

# calculate Nelson-Aalen estimator
totalis$haz_is <- nelsonaalen(totalis, fuptimem_is, incis_tot)
# summary(totalis$haz_is)
totalis = select(totalis, -c("inc_ascvd_1", "fuptimem_ascvd", "ageend_ascvd", "incihd_tot_1", "fuptimem_ihd",  "ageend_ihd"))
totalis <- rename(totalis, 
                   status = incis_tot,
                   time = fuptimem_is, 
                   ageend = ageend_is)

dput(names(totalis))
table(totalis$status)

## save dataset
export(totalis, "data/simpler_mi_is_age_set.tsv")


# end 

