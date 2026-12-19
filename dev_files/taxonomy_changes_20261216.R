# Data patches
# Created: December 16, 2026
# By: P. Pata
#
#
# Corrections for taxonomy table with AphiaID updates.
# Edits are applied to the level 1 data and rebuilding of the level 2 data will carry over the changes.

require(tidyverse)
library(readxl)
library(worrms)
`%notin%` <- Negate(`%in%`)

taxonomy <- readxl::read_excel("dev_files/taxonomy_table_20261109.xlsx",
                               range = cell_cols(2:20)) 

# **** Updating the taxonomy table ****
new.taxonomy <- taxonomy %>% 
  filter(!is.na(isUpdated2026)) 

# Search WoRMS for the rest of the taxonomic details especially updated: acceptedName Usage, valid_authority, parentNameUsageID, acceptedNameUsageID
new.worms <- worrms::wm_record(id = unique(new.taxonomy$aphiaID)) %>% 
  distinct(AphiaID, valid_name, valid_authority, scientificname,
           taxonRankID, rank, parentNameUsageID, 
           kingdom, phylum, class, order, family, genus, lsid) %>% 
  mutate(acceptedNameUsage = paste(valid_name, valid_authority)) %>% 
  rename(aphiaID = AphiaID, species = scientificname,
         scientificName = valid_name,
         taxonRank = rank, acceptedNameUsageID = lsid) 

# Update the taxonomy file
updated.taxonomy.sub <- new.taxonomy %>% 
  select(taxonID, aphiaID, verbatimScientificName, majorgroup) %>% 
  left_join(new.worms, by = join_by(aphiaID))

updated.taxonomy <- taxonomy %>% 
  filter(is.na(isUpdated2026)) %>% 
  select(-isUpdated2026) %>% 
  bind_rows(updated.taxonomy.sub) %>% 
  # change duplicated taxonIDs
  mutate(taxonID = case_when(
    taxonID == 6185 ~ 6184,
    taxonID == 6193 ~ 6192,
    taxonID == 6195 ~ 6194,
    .default = taxonID)) %>% 
  arrange(taxonID)

# # export just the updated taxonomy df
# save(updated.taxonomy.sub, file = "dev_files/updated_taxonomy_20261218.RData")


# # export new taxonomy file... move updates working document to deprecated
# write.csv(updated.taxonomy,
#           file = "data_input/taxonomy_table_20261216.csv",
#           row.names = F, na = "")


# ****** Generalized updates for all the input data files *******

# Open the updated taxonomy table
load("dev_files/updated_taxonomy_20261218.RData")

# Open a data file
data.fname <- "Trait_dataset_level2/trait_dataset_level2_excluded-2023-08-15.csv"
out.fname <- paste0("data_input/", str_remove(data.fname, "-.*"),
                    "-", lubridate::ymd(Sys.Date()), "-temporary.csv" )
og.data <- read.csv(paste0("data_input/", data.fname))
col.order <- colnames(og.data)

# # For level0 data
# data.fname <- "C:/Sync/R Workspace/UBC_zoop_traits_paper/data_raw/Trait_dataset_level0/trait_dataset_level0-2023-08-15.RData"
# out.fname <- paste0("C:/Sync/R Workspace/UBC_zoop_traits_paper/data_raw/Trait_dataset_level0/trait_dataset_level0-",
#                     lubridate::ymd(Sys.Date()), ".RData")
# load(data.fname)
# og.data <- traits.lvl0 %>% 
#   mutate(catalogNumber = traitTaxonID)
# col.order <- colnames(og.data)


# **** Updating the taxonomy information in level 1 data ****

#  Update the relevant rows in the curated trait data tables
df.taxonomy.to.change <- og.data %>% 
  filter(taxonID %in% updated.taxonomy.sub$taxonID) %>%   
  # change taxonIDs that are actually duplicates, 6185 -> 6184; 6193 -> 6192; 6195 -> 6194
  mutate(taxonID = case_when(
    taxonID == 6185 ~ 6184,
    taxonID == 6193 ~ 6192,
    taxonID == 6195 ~ 6194,
    .default = taxonID)) %>% 
  # remove columns that are in the taxonomy dataframe, and replace these by taxonID
  select(-c(scientificName, acceptedNameUsageID, acceptedNameUsage,
            taxonRank, kingdom, phylum, class, order, family, genus)) %>% 
  left_join(updated.taxonomy.sub %>% 
              select(taxonID,
                     scientificName, acceptedNameUsageID, acceptedNameUsage,
                     taxonRank, kingdom, phylum, class, order, family, genus),
            by = join_by(taxonID)) %>% 
  relocate(col.order)

# Change the rest of the database details to match the edits
updated.data <- og.data %>% 
  filter(catalogNumber %notin% df.taxonomy.to.change$catalogNumber) %>% 
  bind_rows(df.taxonomy.to.change)

write.csv(updated.data, file = out.fname,
          row.names = F, na = "")
