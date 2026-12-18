# Data patches
# Created: November 16, 2026
# By: P. Pata
#
#
# Corrections for reference list updates.
# TODO These edits need to be applied to the level0 data because some referenceIDs are combinations of multiple references.

# TODO check sizeAssocReference

require(tidyverse)
library(readxl)
`%notin%` <- Negate(`%in%`)

# The updated reference_list table
ref.table <- readxl::read_xlsx("dev_files/reference_list_20261217.xlsx")
# The table of 2023 reference codes updated to 2026 reference codes
ref.code.change <- read.csv("dev_files/refCode_change_20261217.csv")

lvl1 <- read.csv("data_input/Trait_dataset_level1/trait_dataset_level1-2023-08-15.csv")
col.order <- colnames(lvl1)


# Subset the file to update
df.to.update <- lvl1 %>% 
  select(catalogNumber, primaryReference, secondaryReference,
         primaryReferenceDOI, secondaryReferenceDOI)


# Step 1. Change the primary and secondary reference IDs
# Step 2. Recreate the DOIs of the primary and secondary references based on the updated reference_list table
# Step 3. Switch the reference codes and DOIs based on the catalogueNumber

# secondaryReference is easy to update because only single references are listed and there are only 2 referenceCodes modified

# view(df.to.update %>% distinct(secondaryReference, .keep_all = T) %>% 
#        filter(secondaryReference %in% ref.code.change$referenceCode))

df.to.update <- df.to.update %>% 
  mutate(secondaryReference = if_else(secondaryReference == "Brun2016",
                                      "Brun2017", secondaryReference),
         secondaryReference = if_else(secondaryReference == "Kiorboe2013d",
                                      "Kiorboe2013", secondaryReference)) %>% 
  # update the secondaryReferenceDOI 
  mutate(secondaryReferenceDOI = if_else(secondaryReference == "Brun2017", 
                                         "10.5194/essd-9-99-2017",
                                         secondaryReferenceDOI),
         secondaryReferenceDOI = if_else(secondaryReference == "Brun2017", 
                                         "10.4319/lo.2013.58.5.1843",
                                         secondaryReferenceDOI))

# Updates for the primaryReference needs to parse out any instances of multiple references in a list.
df.to.update <- df.to.update %>% 
  mutate(ID_to_check = str_split(primaryReference, pattern = ";")) %>%
  unnest_longer(ID_to_check) %>% 
  mutate(ID_to_check = str_trim(ID_to_check)) %>% 
  # Merge with the ref.code.change table
  left_join(ref.code.change, join_by(ID_to_check == referenceCode)) %>% 
  # If no update, retain the original ID
  mutate(newReferenceCode = if_else(is.na(newReferenceCode), ID_to_check,
                                    newReferenceCode)) %>% 
  
  # Add the DOI of the updated primaryReference IDs
  left_join(ref.table %>% 
              select(referenceCode, referenceDOI), 
            join_by(newReferenceCode == referenceCode)) %>% 
  
  # remove temporary columns
  select(-c(primaryReference, primaryReferenceDOI, ID_to_check)) %>% 

  # recreate the primaryReference and primaryReferenceDOI columns with the updated lists
  group_by(catalogNumber, secondaryReference, secondaryReferenceDOI) %>% 
  
  summarise(primaryReference = paste(na.omit(newReferenceCode), collapse = "; "),
            primaryReferenceDOI = paste(na.omit(referenceDOI), collapse = "; "),
            .groups = "drop")

# Replace the reference columns of the original data frame
lvl1.updated <- lvl1 %>% 
  select(-c(primaryReference, primaryReferenceDOI,
            secondaryReference, secondaryReferenceDOI)) %>%
  left_join(df.to.update, join_by(catalogNumber)) %>% 
  relocate(col.order)


# ------- Outdated scripts below (December 17, 2026) ----------

# **** Are there referenceIDs not used in the database at all? (before refCode updates)****
# ref.table <- readxl::read_xlsx("dev_files/reference_list_20261117.xlsx")

# # List the referenceIDs used in the original compilation [same list if based on level 0]
# lvl1.excluded <- read.csv("data_input/Trait_dataset_level1/trait_dataset_level1_excluded-2023-08-15.csv")
# lvl1 <- read.csv("data_input/Trait_dataset_level1/trait_dataset_level1-2023-08-15.csv")

refID_list <- tibble(
  IDs = c( unique(lvl1.updated$primaryReference), unique(lvl1.updated$secondaryReference)
           # unique(lvl1.excluded$primaryReference), 
           # unique(lvl1.excluded$secondaryReference)
           )) %>% 
  mutate(IDs = str_split(IDs, pattern = ";")) %>%
  unnest_longer(IDs) %>% 
  mutate(IDs = str_trim(IDs)) %>% 
  distinct(IDs) %>% 
  filter(IDs != c("")) %>% 
  filter(!is.na(IDs))

# Which refIDs have no citation records?
refIDs_not_in_table <- refID_list %>% 
  filter(IDs %notin% ref.table$referenceCode)


# **** Updating the reference IDs (primaryReference, secondaryReference) and DOIs ****

# Load the taxonomy-updated level 1 data, including the updated taxonomy table
load("dev_files/temporary_level1_updated_taxonomy_20261216.RData")

# The temporary updated files. Check the modify dates!
new.refs <- readxl::read_xlsx("dev_files/reference_list_20261117.xlsx") %>% 
  # include newly changed reference IDs
  filter(!is.na(`newReferenceDOI`))

# Apply any changes in referenceDOI first

# For dataframe lvl1.updated, get the rows with refIDs found in the new.refs column, then switch the referenceDOIs
AA.prim <- lvl1.updated %>% 
  mutate(referenceCode = primaryReference) %>% 
  left_join(new.refs %>% 
              select(referenceCode, newReferenceDOI), 
            by = join_by(referenceCode)) %>% 
  # # To simply check and verify
  # filter(primaryReference %in% new.refs$referenceCode) %>%
  # relocate(primaryReference, referenceCode, primaryReferenceDOI, newReferenceDOI)
  
  mutate(primaryReferenceDOI = if_else(!is.na(newReferenceDOI),
                                       newReferenceDOI, primaryReferenceDOI)) %>% 
  select(-c(newReferenceDOI,referenceCode))

AA.seco <- AA.prim %>% 
  mutate(referenceCode = secondaryReference) %>% 
  left_join(new.refs %>% 
              select(referenceCode, newReferenceDOI), 
            by = join_by(referenceCode)) %>% 
  # # To simply check and verify
  # filter(secondaryReference %in% new.refs$referenceCode) %>%
  # relocate(secondaryReference, referenceCode, secondaryReferenceDOI, newReferenceDOI)  
  
  mutate(secondaryReferenceDOI = if_else(!is.na(newReferenceDOI),
                                         newReferenceDOI, secondaryReferenceDOI)) %>% 
  select(-c(newReferenceDOI,referenceCode)) 


# **************** NOT YET IMPLEMENTED ******************

# TODO For later updates with new trait literature... 
# Change the Lucas2011 primaryReferences to secondaryReference now that the original paper is available to be integrated. Lucas2011 was originally the primaryReference for Kiorboe2013.
AA <- lvl1.updated %>% 
  filter(primaryReference == "Lucas2011") %>% 
  group_by(traitName, majorgroup) %>% 
  count()

# manually prepare data file. This file has an unusual formatting and not really comma delimited ASCII as reported in data paper. 
df.lucas2011 <- read.table("C:/Sync/Dissertation_Study_2/Functional traits lit and data/New_Trait_Data_For_Database/Lucas 2011 What's in a jellyfish/body_composition.txt",
                           sep = "\t", header = T, na.strings = c("-999","nd"))