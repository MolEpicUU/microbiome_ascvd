######### MOS: COVARIATE SETUP #########

# setting up a working dataset to:
# prepare the dataset for pre-MI steps

library(rio)
library(dplyr)
library(lubridate)


# MOS sample without overlap with SCAPIS
a <- import("data/mos_start_set_and_family_with_prevalent_case_indicator.tsv")
# downsampled relative abundance of species
mgsd <- rio::import("data/mos_metagenomics_mgs_ds_relative_abundances_v1.0.tsv")
# 2262 obs, 3547 var

# phenotypes 
pheno1 <- rio::import("data/data_MOS.xlsx") # phenotypes
# 2223 obs, 2143 var 
pheno2 <- rio::import("data/data39only_MOS.xlsx") # phenotypes of those without 16S data
# 39 obs, 2023 var

# the following step merge data for people from pheno1 and pheno2 based on column names they have in common
colnames <- colnames(pheno1)[which(colnames(pheno1) %in% colnames(pheno2))]
pheno <- rbind(pheno1[, match(colnames, colnames(pheno1))], pheno2[, match(colnames, colnames(pheno2))])
# 2262 obs, 30 var 

# additional phenotypes: dates and medical history (self-reported)
pheno3 <- rio::import("data/MOS Half-time n2644 Questionnaire F29_TO_F42.sav")
pheno3 <- pheno3[c("lopnrMOS", "F37", "F38")]

# load dataset with PPI and abx use (combined information from questionnaire and register)

# other variables that do not have the same names in pheno1 and pheno2 
pheno1x <- pheno1[c("lopnrMOS", "ltpa", "PPI_A02BC", "PPI_Omeprazol_A02BC01", 
                    # antihypertensives 
                    "Calcium_channel_blockers_C08", "Amlodipine_C08CA01", 
                    "Agents_RAS_system_C09", "ARBs_ALL", "ARBs_C09CA", "Losartan_C09CA01", 
                    "ACEi_ALL", 
                    "Diuretics_C03", "Thiazides_ALL", 
                    "Betablockers_C07", "Beta_blockers_selective_C07AB", "Metoprolol_ALL", 
                    # lipid-lowering drugs
                    "Lipid_lowerers_C10A", "Statins_C10AA", "Simvastatin_C10AA01", "Atorvastatin_C10AA05", 
                    # antithrombotic
                    "ASA_ALL", 
                    "Platelet_aggregation_inhibitors_B01AC", "ASA_anticoag_B01AC06", # aspirin
                    # antidiabetes
                    "Antidiabetics_A10", "Antidiabetics_not_Insulins_A10B", "Metformin_ALL", "Insulins_and_analouges_A10A", 
                    # antibiotics
                    "Antibiotics_ALL", 
                    # others 
                    "Laxatives_A06A", 
                    "Antidepressants_N06A", "Antidepressants_SSRI_N06AB", "Sertraline_N06AB06")]

pheno2x <- pheno2[c("lopnrMOS", "physical_activity", "metformin", "PPI")]

# antibiotics use from register (cleaned)
abx <- import("data/mos_antibiotic_use_past_6_months.tsv")
abx <- abx[c("lopnrMOS", "abx_past6m")]

# birth date 
birthd <- rio::import("data/MOS_endpoints 2022_CVD240813.sav")
birthd <- birthd[c("lopnrMOS", "birth")]

# date start
date <- rio::import("data/mos_visit_dates_clean.tsv")
date <- date[c("lopnrMOS", "date_start_followup")]

# diet
diet <- rio::import("data/MOShela_Riksmaten_n3821_241021SH_till Kamalita.sav")
diet$sex <- NULL


# outcome dataset
ascvd <- import("data/mos_inc_ascvd_total2023.tsv")
ascvd <- ascvd[c("lopnrMOS", "inc_ascvd", "censored", "date_end_followup")]
colnames(ascvd)[3] <- "censored_ascvd"
colnames(ascvd)[4] <- "date_end_fup_ascvd"
ihd <- import("data/mos_inc_ihd_total2023.tsv")
ihd <- ihd[c("lopnrMOS", "incihd_tot", "censored", "date_end_followup")]
colnames(ihd)[3] <- "censored_ihd"
colnames(ihd)[4] <- "date_end_fup_ihd"
is <- import("data/mos_inc_is_total2023.tsv")
is <- is[c("lopnrMOS", "incis_tot", "censored", "date_end_followup")]
colnames(is)[3] <- "censored_is"
colnames(is)[4] <- "date_end_fup_is"

# alpha diversity
adiv <- rio::import("data/mos_metagenomics_alpha_diversity_v1.0.tsv")

## filter some source datasets to exclude overlap with SCAPIS participants  
# pheno
id <- pheno$lopnrMOS[which(pheno$lopnrMOS %in% a$lopnrMOS)]
pheno <- pheno[match(id, pheno$lopnrMOS), ]
pheno3 <- pheno3[match(id, pheno3$lopnrMOS), ]
birthd <- birthd[match(id, birthd$lopnrMOS), ]

# merging
pheno$`Data sample code` <- NULL
b <- merge(a, pheno, by = "lopnrMOS")
c <- merge(b, pheno3, by = "lopnrMOS", all.x = TRUE)
d <- merge(c, abx, by = "lopnrMOS", all.x = TRUE)
e <- merge(d, birthd, by = "lopnrMOS", all.x = TRUE)
f <- merge(e, diet, by = "lopnrMOS", all.x = TRUE)
g <- merge(f, date, by = "lopnrMOS", all.x = TRUE)
h <- merge(g, pheno1x, by = "lopnrMOS", all.x = TRUE)
i <- merge(h, pheno2x, by = "lopnrMOS", all.x = TRUE)
j <- merge(i, ascvd, by = "lopnrMOS", all.x = TRUE)
k <- merge(j, ihd, by = "lopnrMOS", all.x = TRUE)
l <- merge(k, is, by = "lopnrMOS", all.x = TRUE)
m <- merge(l, adiv, by = "lopnrMOS", all.x = TRUE)

# calculate richness
# match the id with the id in the set 
id <- m$lopnrMOS
mgsd <- mgsd[match(id, mgsd$lopnrMOS), ]
rownames(mgsd) <- mgsd$lopnrMOS
mgsd1 <- mgsd[, -1]
rich <- as.data.frame(rowSums(mgsd1 > 0))
colnames(rich)[1] <- "richness"
rich1 <- data.frame(lopnrMOS = row.names(rich), rich)

# merge to the other dataset
data <- merge(m, rich1, by = "lopnrMOS", all.x = TRUE)



#--------------------------- variable cleaning and recoding ---------------------------#

# calculate age at start of follow-up/stool sampling 
data$birth <- ymd(data$birth)
data$date_start_fup <- ymd(data$date_start_followup)
data$agebase <- as.numeric((data$date_start_fup - data$birth)/365.25)

# the variable to use for generation in MOS: B

# sex 
table(data$sex)
data$sex12 <- data$sex
data$sex[which(data$sex12 == 1)] <- 1
data$sex[which(data$sex12 == 2)] <- 0

# birth country
table(data$country_birth, useNA = "ifany")
data$birthloc <- data$country_birth
table(data$birthloc)

# leisure time physical activity from 2 variables, in pheno1 = ltpa, in pheno2 = physical_activity -> rename to leipa
data$leipa <- ifelse((!is.na(data$ltpa)), data$ltpa, 
                     ifelse(!is.na(data$physical_activity), data$physical_activity, NA))
table(data$leipa, useNA = "ifany") # NAs: 278
# recode
data$pa <- data$leipa
data$pa[which(data$leipa == 1)] <- 0
data$pa[which(data$leipa == 2)] <- 1
data$pa[which(data$leipa == 3)] <- 2
data$pa[which(data$leipa == 4)] <- 3
data$pa[which(is.na(data$leipa))] <- NA
table(data$pa, useNA = "ifany")

# education
table(data$education, useNA = "ifany")
data$edu <- data$education
data$edu[which(data$education == 1 | data$education == 2)] <- 0
data$edu[which(data$education == 3)] <- 1
data$edu[which(data$education == 4)] <- 2
data$edu[which(is.na(data$education))] <- NA
table(data$edu, useNA = "ifany")

# smoking status 
table(data$smoking, useNA = "ifany")
# 2 (regular) and 3 (sometimes) are combined into current
data$smoke <- data$smoking
data$smoke[which(data$smoking == 1)] <- 0 # never
data$smoke[which(data$smoking == 2 | data$smoking == 3)] <- 2 # current
data$smoke[which(data$smoking == 4)] <- 1 # former
data$smoke[which(is.na(data$smoking))] <- NA
table(data$smoke, useNA = "ifany")

# dietary variable
# indicate extreme energy intakes (using cut-offs <500 or >5000 for women, and <550 or >6000 for men)
data$extreme_en[data$sex == 1 & (data$ENER <550 | data$ENER > 6000)] <- 1
data$extreme_en[data$sex == 0 & (data$ENER <500 | data$ENER > 5000)] <- 1
table(data$extreme_en, data$sex, useNA = "ifany")
# no extreme energy intake 

data$carb <- data$CARB_nonfibe
data$fiber <- data$FIBE
data$safa <- data$SFA
data$pufa <- data$PUFA
data$alcohol_g <- data$ALCO_Riksmaten
data$energi_kcal <- data$ENER


# dietary variables need to be energy-adjusted 
# prepare energy-adjusted variables 

listnut <- c("carb", "fiber", "safa", "pufa")

# Constant (i.e., mean energy intake on log scale)
energy_constant <- log(mean(data$energi_kcal, na.rm = TRUE))

# Loop through each nutrient
for (nutrient in listnut) {
  # Step 1: Create log-transformed variables
  log_nutrient <- log(data[[nutrient]])
  log_energy <- log(data$energi_kcal)
  
  # Step 2: Fit linear model: log(nutrient) ~ log(energy)
  model <- lm(log_nutrient ~ log_energy)
  
  # Step 3: Extract coefficients
  intercept <- coef(model)[1]
  slope <- coef(model)[2]
  
  # Step 4: Compute residuals manually
  residuals <- as.numeric(log_nutrient - (intercept + slope * log_energy))
  
  # Step 5: Compute mean value at constant energy level
  mean_at_constant <- as.numeric(intercept + slope * energy_constant)
  
  # Step 6: Adjusted nutrient (on original scale)
  adj_values <- exp(residuals + mean_at_constant)
  
  # Step 7: Save to new column in x1
  new_col <- paste0("adj_", nutrient)
  data[[new_col]] <- adj_values
}



# medication use 
dput(names(data))
## antidiabetes drug use (variables Antidiabetics_A10, metformin)
table(data$Antidiabetics_A10, useNA = "ifany")
table(data$metformin, useNA = "ifany")

# combine information from the 2 variables
data$diab_med <- ifelse((!is.na(data$Antidiabetics_A10)), data$Antidiabetics_A10, 
                        ifelse(!is.na(data$metformin), data$metformin, NA))
table(data$diab_med, useNA = "ifany")

# lipid-lowering drugs ("Lipid_lowerers_C10A", "Statins_C10AA", "Simvastatin_C10AA01", "Atorvastatin_C10AA05")
table(data$Lipid_lowerers_C10A, useNA = "ifany")
table(data$Statins_C10AA, useNA = "ifany")

data$lipid_med <- data$Lipid_lowerers_C10A
data$lipid_med[which(data$Lipid_lowerers_C10A == 0)] <- 0
data$lipid_med[which(data$Lipid_lowerers_C10A == 1)] <- 1
data$lipid_med[which(is.na(data$Lipid_lowerers_C10A))] <- NA

table(data$lipid_med, useNA = "ifany")

# antihypertensives 
table(data$Calcium_channel_blockers_C08, useNA = "ifany")
table(data$Agents_RAS_system_C09, useNA = "ifany")
table(data$ACEi_ALL, useNA = "ifany")
table(data$ARBs_ALL, useNA = "ifany")
table(data$Diuretics_C03, useNA = "ifany")
table(data$Thiazides_ALL, useNA = "ifany") # also in C03 
table(data$Betablockers_C07, useNA = "ifany")

# indicate use of any antihypertensives 
data$bp_med <- ifelse(data$Calcium_channel_blockers_C08 == 1 | data$Betablockers_C07 == 1 | 
                        data$Agents_RAS_system_C09 == 1 | data$Diuretics_C03 == 1, 1, 
                      ifelse(data$Calcium_channel_blockers_C08 == 0 & data$Betablockers_C07 == 0 & 
                               data$Agents_RAS_system_C09 == 0 & data$Diuretics_C03 == 0, 0, NA))
table(data$bp_med, useNA = "ifany")

# antithrombotic
table(data$ASA_ALL, useNA = "ifany")
table(data$Platelet_aggregation_inhibitors_B01AC, useNA = "ifany")
table(data$ASA_anticoag_B01AC06, useNA = "ifany")

data$thrombo_med <- data$Platelet_aggregation_inhibitors_B01AC
data$thrombo_med[which(data$Platelet_aggregation_inhibitors_B01AC == 1)] <- 1
data$thrombo_med[which(data$Platelet_aggregation_inhibitors_B01AC == 0)] <- 0
data$thrombo_med[which(is.na(data$Platelet_aggregation_inhibitors_B01AC))] <- NA
table(data$thrombo_med, useNA = "ifany")

# create a variable to indicate any use of CVD medications
data$cvdmed <- ifelse((data$Lipid_lowerers_C10A == 1 | data$bp_med == 1 | data$thrombo_med == 1), 1, 
                        ifelse((data$Lipid_lowerers_C10A == 0 & data$bp_med == 0 & data$thrombo_med == 0), 0, NA))
table(data$cvdmed, useNA = "ifany")


# PPI 
# there are 3 available variables: PPI_A02BC, PPI_Omeprazol_A02BC01 (from pheno1), PPI (from the pheno2 dataset (n=39)), PPI_All
table(data$PPI_A02BC, useNA = "ifany")
table(data$PPI_Omeprazol_A02BC01, useNA = "ifany")
table(data$PPI, useNA = "ifany")

# create an indicator that combine the two
data$ppi <- ifelse((!is.na(data$PPI_A02BC)), data$PPI_A02BC, 
                   ifelse(!is.na(data$PPI), data$PPI, NA))
table(data$ppi, useNA = "ifany")
# variable PPI_All is the same as newly created variable ppi which combined information from 2 datasets with non-overlapping ids

# antibiotics
# abx_past6m
# make NAs into 0 in the indicator variable antibiotics use 
data$abx6 <- ifelse(is.na(data$abx_past6m), 0, 1)
table(data$abx6, useNA = "ifany")

# for this analysis we will take only past 6 months based on register (var: abx6)

# prevalent IBD: self-reported IBD  
table(data$F37, useNA = "ifany")
table(data$F38, useNA = "ifany")
table(data$F37, data$F38, useNA = "ifany")

data$ibd <- ifelse(data$F37 == 1 | data$F38 == 1, 1, 
                        ifelse(data$F37 == 0 & data$F38 == 0, 0, NA))
table(data$ibd, useNA = "ifany")

# prevalent diabetes: self-reported diagnosis of diabetes + use of medication, any 
table(data$diab_diag, useNA = "ifany")
table(data$diab_diag, data$diab_med, useNA = "ifany")

# combined information from diagnosis and drug use 
data$prev_dm_comb <- NA
data$prev_dm_comb[data$diab_diag == 1 | data$diab_med == 1] <- 1
data$prev_dm_comb[data$diab_diag == 0 & data$diab_med == 0] <- 0
table(data$prev_dm_comb, useNA = "ifany")

data$bmi <- data$BMI

dput(names(data))

data1 <- data[c("lopnrMOS", "shannon", "invsimpson", "richness", "B", "BB", "B_BB", "family", 
           "prev_case", "agebase", "sex", "birthloc", "pa", "edu", "smoke",  
           "alcohol_g", "energi_kcal", "adj_carb", "adj_fiber", "adj_safa", "adj_pufa",
           "waist", "hip", "cholesterol", "TG", "ldl", "hdl", "BP_sys", "BP_dia", "glucose", "HbA1c",  
           "diab_med", "lipid_med", "bp_med", "thrombo_med", "cvdmed", "ppi", 
           "abx6", "ibd", "prev_dm_comb", "bmi",
           "birth", "date_start_fup", "inc_ascvd", "censored_ascvd", "date_end_fup_ascvd", "incihd_tot", 
           "censored_ihd", "date_end_fup_ihd", "incis_tot", "censored_is", "date_end_fup_is"
           )]

export(data1, "data/mos_covar_set.tsv")

data2 = filter(data1, prev_case == 0)
data2$prev_case <- NULL
export(data2, "data/mos_analytic_covar_set.tsv")



