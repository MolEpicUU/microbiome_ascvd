# transformation of species using log base 2 
# with addition of pseudocount of half of the minimum value of each species
# MOS

library(rio)
library(dplyr)

sp <- import("data/mos_metagenomics_mgs_relative_abundances_v1.0.tsv")
# merge with analytic sample indicator
an <- import("data/mos_covar_set.tsv")
dput(names(an))
an1 = filter(an, prev_case == 0)
id <- an1$lopnrMOS

# select only those in analytic sample
a <- sp[match(id, sp$lopnrMOS), ]
rownames(a) <- a$lopnrMOS


######## apply species filtering ########
# species filtering has been performed according to prevalence criteria 
# and has to be met in all cohorts

### species based on prevalence cut-off in all cohorts
sprev <- import("data/species_in_all_cohorts_prev30.tsv")
slist <- sprev$mgs_id
selected <- subset(a, select = names(a) %in% slist)
# rename to dat
dat <- selected

# apply the transformation (log2 with pseudocount)
c <- as.data.frame(
  apply(dat, 2, function(x) {
    min_pos <- min(x[x > 0], na.rm = TRUE) # find smallest positive value
    x[x == 0] <- min_pos / 2 # replace zeros with half that value
    log2(x) # apply log2 transformation
  })
)


d <- data.frame(lopnrMOS = row.names(c), c)
rownames(d) <- NULL # delete row names (was ids)


export(d, "data/mos_species_30p_allcohorts_log2.tsv")




### CACS species
# keep only selected species based on species from CACS that are not covered by the 30p set
# load the list of species
spec <- import("data/cacs_species_mos_non30p.tsv")
speclist <- spec$mgs_id
selectspec <- subset(a, select = names(a) %in% speclist)
# 106 species were selected

# find columns with all zero values
zero_cols <- names(selectspec)[sapply(selectspec, function(col) all(col == 0, na.rm = TRUE))]
zero_cols
# "hMGS.06557" "hMGS.07307"

# remove these columns because there will be no smallest positive value 
selectspec$hMGS.06557 <- NULL 
selectspec$hMGS.07307 <- NULL

# rename to dat
dat <- selectspec

# apply the transformation (log2 with pseudocount)
c <- as.data.frame(
  apply(dat, 2, function(x) {
    min_pos <- min(x[x > 0], na.rm = TRUE) 
    x[x == 0] <- min_pos / 2 
    log2(x) 
  })
)

d <- data.frame(lopnrMOS = row.names(c), c)
rownames(d) <- NULL # delete row names (was ids)


export(d, "data/mos_species_cacs_log2.tsv")


