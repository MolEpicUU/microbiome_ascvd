
# LOG2 TRANSFORMATION OF RELATIVE ABUNDANCE

library(rio)
library(dplyr)

sp <- import("data/scapis_metagenomics_mgs_relative_abundances_v1.0.tsv")
# merge with analytic sample indicator
an <- import("data/scapis_analytic_covar_set.tsv")
an = filter(an, prevcase == 0)
an1 <- an[c("scapis_id")] 

a <- merge(sp, an1, by = "scapis_id", all.y = TRUE)
rownames(a) <- a$scapis_id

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
    min_pos <- min(x[x > 0], na.rm = TRUE) 
    x[x == 0] <- min_pos / 2 # replace zeros with half that value
    log2(x) # apply log2 transformation
  })
)


d <- data.frame(names = row.names(c), c)
rownames(d) <- NULL # delete row names (was ids)
colnames(d)[1] <- "scapis_id"

export(d, "data/scapis_species_30p_allcohorts_log2.tsv")




### CACS species
# keep only selected species based on species from CACS that are not covered by the 30p set
# load the list of species
spec <- import("data/cacs_species_scapis_non30p.tsv")
speclist <- spec$mgs_id
selectspec <- subset(a, select = names(a) %in% speclist)
# 114 species were selected

# rename to dat
dat <- selectspec

# apply the transformation (log2 with pseudocount)
c <- as.data.frame(
  apply(dat, 2, function(x) {
    min_pos <- min(x[x > 0], na.rm = TRUE) # find smallest positive value
    x[x == 0] <- min_pos / 2 # replace zeros with half that value
    log2(x) # apply log2 transformation
  })
)

head(c)

d <- data.frame(scapis_id = row.names(c), c)
rownames(d) <- NULL # delete row names (was ids)


export(d, "data/scapis_species_cacs_log2.tsv")
