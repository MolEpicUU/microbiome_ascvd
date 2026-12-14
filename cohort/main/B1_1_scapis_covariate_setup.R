# Covariate setup in SCAPIS
# preparation step for MI and descriptive table

library(rio)
library(dplyr)

# load data 
a <- import("data/SCAPIS-DATA-PETITION-774-20250626.csv") # 11249
key <- import("data/MB_ID_SCAPIS_ID_key_Site2_5.csv") # 11287
adiv <- import("data/scapis_metagenomics_shannon_diversity_v1.0.tsv") # 9816
med <- import("data/scapis_register_ppi_abx.tsv")
med <- med[c("scapis_id", "ppi_use18", "abx_use6")]
mgsd <- import("data/scapis_metagenomics_mgs_ds_relative_abundances_v1.0.tsv")

mgsd <- mgsd[order(mgsd$scapis_id, decreasing = FALSE), ]
colnames(a)[1] <- "mb_id"

# merge gut diversity and the key file for gut mb
b <- merge(key, adiv, by = "scapis_id")
# 9816 obs
# merge a and b by mb_id
c <- merge(b, a, by = "mb_id")
# merge e with extract from register
d <- merge(c, med, by = "scapis_id", all.x = TRUE)
d <- d[order(d$scapis_id, decreasing = FALSE), ]

# calculate richness
# match the id with the id in the set d
id <- d$scapis_id
# head(id)
mgsd <- mgsd[match(id, mgsd$scapis_id), ]
mgsd1 <- mgsd[, -1]
richness <- rowSums(mgsd1 > 0)

# merge d with richness data
e <- cbind(d, as.data.frame(richness))




#-------------------- clean --------------------#

# birth country
table(e$cqli011, useNA = "ifany")
# NA is coded as blank, n = 373

matches <- import("data/country_freqs.xlsx")
matches <- matches[c("birth_country", "corrected", "obsolete_country", "Subregion", "Region")]

e <- e %>%
  left_join(matches, by = c("cqli011" = "birth_country")) %>%
  mutate(country_corrected = coalesce(corrected, cqli011)) %>%
  select(-corrected)

# Recategorize into study_region: Nordics include SWEDEN, DENMARK, FINLAND, ICELAND, NORWAY  
# Non-Nordic Europe: Other European except Nordics, plus obsolete countries that have been checked
# Others: Asia, Americas, Africa, Oceania 
# several remaining entries not caught by the matches file need to be manually fixed 
## Variations of Kurdistan -> Region: Asia (study_region: Others), kongo -> Africa (study_region: Others) 

# Ensure character encoding is clean and consistent
e$country_corrected <- toupper(trimws(e$country_corrected))
e$obsolete_country <- toupper(trimws(e$obsolete_country))
e$Region <- trimws(e$Region)  # assuming proper case here

######## if birth country is categorized into Sweden, Europe except Sweden, and Others 
table(e$country_corrected, useNA = "ifany")

# if Sweden is alone, and others in Europe are grouped into 1
obsolete_countries <- c("CZECHOSLOVAKIA", "SOVIET UNION", "YUGOSLAVIA")
manual_others <- c("Kurdistan", "Kurdistan (Södre)", "´Kurdistan", "Ira", "kongo")
manual_others

e$birth_country <- NA_character_ # except for the criteria below, values are NA
# Assign based on cleaned and grouped conditions
e$birth_country[e$country_corrected == "SWEDEN"] <- "Sweden"
e$birth_country[
  is.na(e$birth_country) &
    e$Region == "Europe" &
    !(e$country_corrected == "SWEDEN")
] <- "Europe except Sweden"

e$birth_country[
  is.na(e$birth_country) &
    e$Region %in% c("Africa", "Asia", "Americas", "Oceania")
] <- "Others"

e$birth_country[
  is.na(e$birth_country) &
    e$obsolete_country %in% obsolete_countries
] <- "Europe except Sweden"

e$birth_country[
  is.na(e$birth_country) &
    e$cqli011 %in% manual_others
] <- "Others"

# check
table(e$birth_country, useNA = "ifany")

# convert to numbers
e$birthloc <- e$birth_country
e$birthloc[which(e$birth_country == "Sweden")] <- 0
e$birthloc[which(e$birth_country == "Europe except Sweden")] <- 1
e$birthloc[which(e$birth_country == "Others")] <- 2
table(e$birthloc, useNA = "ifany")


# age, sex, site 
e <- rename(e, agebase = AgeAtVisitOne)

e$sex <- e$Sex
e$sex[which(e$sex == "FEMALE")] <- 0
e$sex[which(e$Sex == "MALE")] <- 1
table(e$sex, useNA = "ifany")

e$site <- e$Site
e$site[which(e$Site == "Uppsala")] <- 1
e$site[which(e$Site == "Malmö")] <- 0
table(e$site, useNA = "ifany")

# physical activity  
table(e$cqpa012, useNA = "ifany")
e$pa <- e$cqpa012
e$pa[which(e$cqpa012 == -99)] <- NA
table(e$pa, useNA = "ifany")

# education level
table(e$cqed001, useNA = "ifany")
e$edu <- e$cqed001
e$edu[which(e$cqed001 == -99)] <- NA
e$edu[which(e$cqed001 == 0 | e$cqed001 == 1)] <- 0
e$edu[which(e$cqed001 == 2)] <- 1
e$edu[which(e$cqed001 == 3)] <- 2
table(e$edu, useNA = "ifany")


# smoking status
table(e$derived_smoke_status, useNA = "ifany")
e$smoke <- e$derived_smoke_status
e$smoke[which(e$derived_smoke_status == "CURRENT")] <- 2
e$smoke[which(e$derived_smoke_status == "EX_SMOKER")] <- 1
e$smoke[which(e$derived_smoke_status == "NEVER")] <- 0
e$smoke[which(e$derived_smoke_status == "UNKNOWN")] <- NA
table(e$smoke, useNA = "ifany")

# dietary variables
# create indicator vars to mark the observations which fail QC: diet_qc_fail 1 or 0, with diet_qc_note
# by definition unavailable diet data is not failing QC
e$diet_qc_fail <- 0
e$diet_qc_fail[e$DQ_status == "NOT_AVAILABLE"] <- NA
e$diet_qc_fail[e$Energy_Intake_flag %in% c("HIGH", "LOW")] <- 1
e$diet_qc_fail[e$Energi_kcal == 0 & !(e$DQ_status == "NOT_AVAILABLE")] <- 1
e$diet_qc_fail[e$DQ_status == "INTERRUPTED" & e$DQ_last_item %in% c("q5", "q3")] <- 1
table(e$diet_qc_fail, useNA = "ifany")

# diet_qc_note
e$diet_qc_note <- NA_character_
e$diet_qc_note[e$DQ_status == "NOT_AVAILABLE"] <- "no_DQ"
e$diet_qc_note[e$Energy_Intake_flag %in% c("HIGH", "LOW")] <- "implausible_energy"
e$diet_qc_note[e$Energi_kcal == 0 & !(e$DQ_status == "NOT_AVAILABLE")] <- "unreliable_DQ"
e$diet_qc_note[e$DQ_status == "INTERRUPTED" & e$DQ_last_item %in% c("q5", "q3")] <- "unreliable_DQ"
table(e$diet_qc_note, useNA = "ifany")

# calculate percentage of energy 
e$carb_pcten <- as.numeric(((e$Kolhydrater*17)/e$Energi_kj)*100)
e$prot_pcten <- as.numeric(((e$Protein*17)/e$Energi_kj)*100)
e$fat_pcten <- as.numeric(((e$Fett*37)/e$Energi_kj)*100)
e$fiber_g <- as.numeric(e$Fibrer/(e$Energi_kcal/1000))
e$safa_pcten <- as.numeric(((e$Summa_mattade_fettsyror*37)/e$Energi_kj)*100)
e$mufa_pcten <- as.numeric(((e$Summa_enkelomattade_fettsyror*37)/e$Energi_kj)*100)
e$pufa_pcten <- as.numeric(((e$Summa_fleromattade_fettsyror*37)/e$Energi_kj)*100)
e$tfa_pcten <- as.numeric(((e$Summa_transfettsyror*37)/e$Energi_kj)*100)
e$linoleic_pcten <- as.numeric(((e$Fettsyra_182*37)/e$Energi_kj)*100)
e$n3_dha_mg <- as.numeric(e$DHA_Fettsyra_226*1000)
e$n3_epa_mg <- as.numeric(e$EPA_Fettsyra_205*1000)
e$n3_marine_mg <- rowSums(e[, c("n3_dha_mg", "n3_epa_mg")])


# for the observations indicated as failing QC or FFQ not available, change values into NA
e$alcohol_g <- ifelse(e$diet_qc_fail == 1 | e$DQ_status == "NOT_AVAILABLE", NA, e$Alkohol)
e$energi_kj <- ifelse(e$diet_qc_fail == 1 | e$DQ_status == "NOT_AVAILABLE", NA, e$Energi_kj)
e$energi_kcal <- ifelse(e$diet_qc_fail == 1 | e$DQ_status == "NOT_AVAILABLE", NA, e$Energi_kcal)

suffix <- "_pcten|_mg|_g"  
col_to_replace <- grep(paste0(suffix,"$"), names(e), value = TRUE)
col_to_replace
# Replace values in rows where fail == 1 with NA in those columns
e[e$diet_qc_fail == 1 | is.na(e$diet_qc_fail), col_to_replace] <- NA
summary(e$energi_kcal) # 150 NAs

# set values as missing for rows where diet data failed qc or unavailable ffq 
e$carb <- ifelse(e$diet_qc_fail == 1 | e$DQ_status == "NOT_AVAILABLE", NA, e$Kolhydrater)
e$fiber <- ifelse(e$diet_qc_fail == 1 | e$DQ_status == "NOT_AVAILABLE", NA, e$Fibrer)
e$safa <- ifelse(e$diet_qc_fail == 1 | e$DQ_status == "NOT_AVAILABLE", NA, e$Summa_mattade_fettsyror)
e$pufa <- ifelse(e$diet_qc_fail == 1 | e$DQ_status == "NOT_AVAILABLE", NA, e$Summa_fleromattade_fettsyror)


# create enery adjusted values
listnut <- c("carb", "fiber", "safa", "pufa") 

# Constant (i.e., mean energy intake on log scale)
energy_constant <- log(mean(e$energi_kcal, na.rm = TRUE))

# Loop through each nutrient
for (nutrient in listnut) {
  # Step 1: Create log-transformed variables
  log_nutrient <- log(e[[nutrient]])
  log_energy <- log(e$energi_kcal)
  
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
  e[[new_col]] <- adj_values
}


# prevalent diabetes / glycemic status at baseline
e$prev_dm_comb <- NA
e$prev_dm_comb[e$Diabetes %in% c("KNOWN_DM", "NEW_DM") | e$DM2_IC_Baseline == "YES" | e$DM1_IC_Baseline == "YES" | e$Treat_DM == "YES"] <- 1
e$prev_dm_comb[e$Diabetes %in% c("NORMOGLYCEMIA", "IFG", "ELEV_HBA1C") & e$DM2_IC_Baseline == "NO" &  e$DM1_IC_Baseline == "NO" & e$Treat_DM == "NO"] <- 0
table(e$prev_dm_comb, useNA = "ifany")

# prevalent IBD
table(e$cqhe066, useNA = "ifany")
e$ibd <- e$cqhe066
e$ibd[which(e$cqhe066 == "NO")] <- 0
e$ibd[which(e$cqhe066 == "YES")] <- 1
e$ibd[which(e$cqhe066 == "NO_ANSWER")] <- NA
e$ibd[which(e$cqhe066 == "")] <- NA
table(e$ibd, useNA = "ifany")

# medications
# diabetes medications 
# table(e$Treat_DM, useNA = "ifany")
e$diab_med <- e$Treat_DM
e$diab_med[which(e$Treat_DM == "NO")] <- 0
e$diab_med[which(e$Treat_DM == "YES")] <- 1
table(e$diab_med, useNA = "ifany")

# CVD medications
# lipid-lowering medication
table(e$Treat_lip, useNA = "ifany")
e$lipid_med <- e$Treat_lip
e$lipid_med[which(e$Treat_lip == "NO")] <- 0
e$lipid_med[which(e$Treat_lip == "YES")] <- 1
table(e$lipid_med)

# table(e$Treat_hypert, useNA = "ifany")
e$bp_med <- e$Treat_hypert
e$bp_med[which(e$Treat_hypert == "NO")] <- 0
e$bp_med[which(e$Treat_hypert == "YES")] <- 1

e$thrombo_med <- ifelse(e$Treat_anticoagul == "YES" | e$Treat_platelet == "YES", 1, 0)
table(e$thrombo_med, useNA = "ifany")

# create a variable to indicate any use of CVD medications
e$cvdmed <- ifelse((e$Treat_lip == "YES" | e$Treat_hypert == "YES" | e$thrombo_med == 1), 1, 0)
table(e$cvdmed, useNA = "ifany")

# antibiotics
# all missing is due to non-use (recode NA to 0)
e$abx_use6[(is.na(e$abx_use6))] <- 0
table(e$abx_use6, useNA = "ifany")

# PPI use is based on metabolites and register data 
## metabolite is detected when the value in row is larger than the min non-zero value for the specific metabolite
e$ppi_use_met <- ifelse((e$mt_omeprazole_LS47 > (min(e$mt_omeprazole_LS47, na.rm = TRUE))) | 
                          (e$mt_pantoprazole_LS47 > (min(e$mt_pantoprazole_LS47, na.rm = TRUE))), 1, 0)
table(e$ppi_use_met, useNA = "ifany")
# NA = 1180 
## ppi use from register data, all missing is non-use (no register)
e$ppi_use18[(is.na(e$ppi_use18))] <- 0

# create a new variable indicating PPI use based on combination of information from register and the detected metabolite in plasma
e$ppi_use_combined <- NA
# if both register and metabolite is 0 then no ppi use
e$ppi_use_combined[e$ppi_use18 == 0 & e$ppi_use_met == 0] <- 0
# if any use based on register or metabolite then ppi use is yes
e$ppi_use_combined[e$ppi_use18 == 1 | e$ppi_use_met == 1] <- 1
table(e$ppi_use_combined, useNA = "ifany")
table(e$ppi_use_met, e$ppi_use18)

e$prevcase <- ifelse(e$CHDrev_IC_Baseline == "YES" | e$Ischemic_Stroke_IC_Baseline == "YES", 1, 0)
e$inc_ascvd <- ifelse(e$CHDrev_IC_Censor == "YES" | e$Ischemic_Stroke_IC_Censor == "YES", 1, 0)
table(e$inc_ascvd)
table(e$prevcase)

table(e$CHDrev_IC_Censor, useNA = "ifany")
e$inc_ihd <- e$CHDrev_IC_Censor
e$inc_ihd[which(e$CHDrev_IC_Censor == "YES")] <- 1
e$inc_ihd[which(e$CHDrev_IC_Censor == "NO")] <- 0

table(e$Ischemic_Stroke_IC_Censor, useNA = "ifany")
e$inc_is <- e$Ischemic_Stroke_IC_Censor
e$inc_is[which(e$Ischemic_Stroke_IC_Censor == "YES")] <- 1
e$inc_is[which(e$Ischemic_Stroke_IC_Censor == "NO")] <- 0

e$bmi <- e$BMI

export(e, "data/scapis_covar_set.tsv")


# for analytic Cox models keep selected variables
f <- e[c("scapis_id", "shannon", "invsimpson", "richness", "prevcase", 
       "agebase", "birthloc", "sex", "site", "edu", "smoke", "pa", "energi_kcal",
       "adj_carb", "adj_fiber", "adj_safa", "adj_pufa", 
       "alcohol_g",  "prev_dm_comb", "ibd", "diab_med", "cvdmed", "ppi_use_combined", "abx_use6",
       "inc_ascvd", "inc_ihd", "inc_is", "bmi", 
       "CHDrev_IC_Time", "Ischemic_Stroke_IC_Time", "CHDrev_IC_Censor", "Ischemic_Stroke_IC_Censor"
       )]

export(f, "data/scapis_analytic_covar_set.tsv")

# this set does not include yet the age at the censoring or event which is needed for age as time scale model
# continues to scapis_preparation_dataset_for_mi




