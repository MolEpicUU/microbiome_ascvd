
######### SETTING UP COVARIATES SET #########
# SIMPLER

library(rio)
library(dplyr)


## cleaning, recoding ## 

# load source files 
## indicator for prevalent or analytic sample 
an <- import("data/analytic_sample_b.tsv")
an1 <- an[c("SIMPKEY", "dateofsampling", "ansampl")]
table(an1$ansampl)

## birth_country_group
bc <- import("//proj/simp2023022/Dataleverans/birth_country_group.csv")
table(bc$fodelselandgrupp)

z <- merge(an1, bc, by = "SIMPKEY", all.x = TRUE)

## birthdate, sex, education, smoking status
## self-report diabetes treatment, diabetes diagnosis, hypertension, high cholesterol
# questionnaire year: C is 2008, E is 2019

qu <- import("data/questionnaires.csv")
qu <- qu[c("SIMPKEY", "dateofbirth", "SEX", "D_smok01_u", "B_der_educ1", 
            "C_diag02_x", "C_diag03_x", "C_diag08_x", "C_med09_x", "E_diag02_x", 
            "E_diag03_x", "E_diag08_x", "E_med09_x")]

z1 <- merge(z, qu, by = "SIMPKEY", all.x = TRUE)

# aliquoting plate
aq <- import("data/simpler_metagenomics_technical_variables_v2.0.tsv")
aq <- aq[c("SIMPKEY", "aliquoting_plate")]

z2 <- merge(z1, aq, by = "SIMPKEY", all.x = TRUE)

# exercise, diet variables, aspirin
qc <- import("data/questionnaires_clinical.csv")
dput(names(qc))
qc1 <- qc[c("SIMPKEY", "qdate", "act08_m", "act20_m", "nut01", "nut28", 
            "enut02", "enut08", "enut09", "enut06", "enut20", "enut23", "enut25", 
            "enut12", "enut11", 
            "nut02", "nut08", "nut09", "nut06", "fq_bev15", "fq_bev16", "med01_m")]

z3 <- merge(z2, qc1, by = "SIMPKEY", all.x = TRUE)

# drug use from drug register
drug <- import("data/all_drugs_register_clean.tsv")
drug <- drug[c(1:20)]
drug$ansampl <- NULL

z4 <- merge(z3, drug, by = "SIMPKEY", all.x = TRUE)

# diagnosis of diseases from patient register
# IBD 
ibd <- import("data/ibd_patreg_all.tsv")
ibd1 <- ibd[c("SIMPKEY", "diag_ibd")]

z5 <- merge(z4, ibd1, by = "SIMPKEY", all.x = TRUE)

# diabetes 
dm <- import("data/diabetes_patreg_all.tsv")
dm1 <- dm[c("SIMPKEY", "E10E14ps")]

z6 <- merge(z5, dm1, by = "SIMPKEY", all.x = TRUE)

# hypertension
bp <- import("data/hypertension_patreg_all.tsv")
# only the ICD code I10 (primary hypertension) is included
bp1 <- bp[c("SIMPKEY","I10ps")]

z7 <- merge(z6, bp1, by = "SIMPKEY", all.x = TRUE)

# family history and dental variables from a subset (only Västerås)
vs <- import("data/HQvasteras.csv")
vs1 <- vs[c("SIMPKEY", "fhx05_fm", "fhx05_ff", "fhx05_fs", 
              "dental5", "dental6")]

z8 <- merge(z7, vs1, by = "SIMPKEY", all.x = TRUE)

# information about cycle
cy <- import("data/cycle.csv")
# no missing cycle information in this dataset

# merge to the big set
z9 <- merge(z8, cy, by = "SIMPKEY", all.x = TRUE)



##### create new variables, reformat variables #####

# birthcountry var
table(z9$fodelselandgrupp)
z9$birthloc[z9$fodelselandgrupp == "Sverige" ] <- 1
z9$birthloc[z9$fodelselandgrupp == "Norden utom Sverige" | z9$fodelselandgrupp == "EU28 utom Norden" | z9$fodelselandgrupp == "Europa utom EU28 och Norden" | z9$fodelselandgrupp == "Sovjetunionen" ] <- 2
z9$birthloc[z9$fodelselandgrupp == "Afrika" | z9$fodelselandgrupp == "Sydamerika" | z9$fodelselandgrupp == "Asien"] <- 3
table(z9$birthloc, useNA = "ifany")

# measurement cycle 
# merge the Stockholm participants to the Våsteräs
# originally V cycle
z9$cycle[z9$cycle == "S"] <- "V1"
table(z9$cycle)

# questionnaire 
z9$dateofbirth[z9$dateofbirth==""]<- NA
sum(is.na(z9$dateofbirth))
z9$SEX[z9$SEX==""]<- NA

# questionnaire_clinical
# reformat as date
z9$datesampl <- as.Date(z9$dateofsampling, format = "%d%b%Y")
z9$datebirth <- as.Date(z9$dateofbirth, format = "%d%b%Y")
z9$dateq_mo <- as.Date(z9$qdate, format = "%d%b%Y")

# calculate age at baseline 
z9$diff <- as.numeric(z9$datesampl - z9$datebirth)
z9$agebase <- z9$diff/365.25

# reformat IBD, diabetes, hypertension diagnosis (patient reg) to 0,1
z9$diag_ibd[is.na(z9$diag_ibd)] <- 0
table(z9$diag_ibd)

z9$E10E14ps[is.na(z9$E10E14ps)] <- 0
table(z9$E10E14ps)

z9$I10ps[is.na(z9$I10ps)] <- 0
table(z9$I10ps)


# diabetes prevalent, combined all information 
# diabetes treatment, self report: med09x, diabetes diagnosis, self report: diag08_x

## create a new variable prevalent diabetes from combined information
# diagnosis diabetes from register, self-reported diagnosis, and diabetes drug use based on drug register
z9$prev_dm_comb[z9$E10E14ps == 1 | z9$C_diag08_x == 2 | z9$dmdrug_tot18 == 1] <- 1
z9$prev_dm_comb <- ifelse(is.na(z9$prev_dm_comb), 0, z9$prev_dm_comb)
table(z9$prev_dm_comb) # n= 561

# recode physical activity: walk/cycling
z9$walk[z9$act08_m == 1] <- 1 # never/seldom
z9$walk[z9$act08_m == 2] <- 2 # <20 mins/d
z9$walk[z9$act08_m == 3] <- 3 # 20-40 mins/d
z9$walk[z9$act08_m == 4] <- 4 # 40-60 mins/d
z9$walk[z9$act08_m == 5 | z9$act08_m == 6] <- 5 # >1 hrs/d
table(z9$act08_m)
table(z9$walk)

# smoking status, recode into
# 1= never, 2= former, 3=current
table(z9$D_smok01_u)
z9$smoke[z9$D_smok01_u == 1] <- 1
z9$smoke[z9$D_smok01_u == 3] <- 2
z9$smoke[z9$D_smok01_u == 2] <- 3
table(z9$smoke)

# education, rename 
z9$edu <- z9$B_der_educ1
# 1=Primary school <=9 years, 2=High school 10-12 years, 3=University >12 years
table(z9$edu)

# CVD medication use from register 
z9$cvdmed[z9$antihypertens_tot18 == 1 | z9$lipidmod_tot18 == 1] <- 1
z9$cvdmed <- ifelse(is.na(z9$cvdmed), 0, z9$cvdmed)
table(z9$cvdmed) # n1= 3844


## clean and rename dietary variables
# set total energy variable and alcohol variable missing when macronutrient (carb_en) is also missing 
z9$energytot <- ifelse((is.na(z9$enut02)), NA, z9$nut01)
sum(is.na(z9$energytot)) # 50
z9$alc_gr <- ifelse((is.na(z9$enut02)), NA, z9$nut28)
sum(is.na(z9$alc_gr)) # 50
z9$pufa_en <- ifelse((is.na(z9$enut02)), NA, z9$enut11)
sum(is.na(z9$pufa_en))
z9$safa_en <- ifelse((is.na(z9$enut02)), NA, z9$enut12)
sum(is.na(z9$safa_en))
z9$fiber_g <- ifelse((is.na(z9$enut02)), NA, z9$nut06)
sum(is.na(z9$fiber_g))

# rename some variables 
z9 <- rename(z9, 
  sex = SEX, 
  carb_en = enut02, 
  prot_en = enut08, 
  fat_en = enut09, 
  fiber_en = enut06,
  plate = aliquoting_plate, 
  abx6 = abx_use6
)

# keep the datasets 
export(z9, "data/covariates_in_all_participants_b_aug2025.tsv")

# filter the dataset to include only analytic sample 
z10 = filter(z9, ansampl == 1)
export(z10, "data/covariates_in_analytic_sample_b_aug2025.tsv")

# drop variables that we do not need for imputation model
# and rearrange 
z11 <- z10[c("SIMPKEY", "agebase", "sex", "cycle", "birthloc", "walk", "smoke", "edu", 
               "energytot", "alc_gr", "carb_en", "prot_en", "fat_en", "fiber_en", "pufa_en", "safa_en", 
               "abx6", "ssri_use18", "antidep_tot18", "metformin_use18", "dmdrug_tot18", 
               "statins_use18", "lipidmod_tot18", "ppi_use18", "diag_ibd", "prev_dm_comb", 
               "cvdmed", "plate")]

# save this
export(z11, "data/covariates_set_for_mi_b_aug2025.tsv")


