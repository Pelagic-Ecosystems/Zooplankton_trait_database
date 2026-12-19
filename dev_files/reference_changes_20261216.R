# Data patches
# Created: November 16, 2026
# By: P. Pata
#
#
# Corrections for reference list updates.
# TODO These edits need to be applied to the level0, level2, and the excluded list

require(tidyverse)
library(readxl)
library(lubridate)
`%notin%` <- Negate(`%in%`)

# The updated reference_list table
ref.table <- readxl::read_xlsx("dev_files/reference_list_20261217.xlsx")
# The table of 2023 reference codes updated to 2026 reference codes
ref.code.change <- read.csv("dev_files/refCode_change_20261217.csv")


data.fname <- "Trait_dataset_level1/trait_dataset_level1-2026-12-19-temporary.csv"
out.fname <- paste0("data_input/",str_remove(data.fname, "-.*"),
                    "-", lubridate::ymd(Sys.Date()),".csv" )
og.data <- read.csv(paste0("data_input/", data.fname))
col.order <- colnames(og.data)

# # For level 0 data, continue after running taxonomy_changes_20261216.R
# og.data <- updated.data

# Subset the file to update
df.to.update <- og.data %>% 
  select(catalogNumber, primaryReference, secondaryReference,
         primaryReferenceDOI, secondaryReferenceDOI, sizeAssocReference)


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
         secondaryReferenceDOI = if_else(secondaryReference == "Kiorboe2013", 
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
  group_by(catalogNumber, secondaryReference, secondaryReferenceDOI, 
           sizeAssocReference) %>% 
  
  summarise(primaryReference = paste(na.omit(newReferenceCode), collapse = "; "),
            primaryReferenceDOI = paste(na.omit(referenceDOI), collapse = "; "),
            .groups = "drop")

# For sizeAssocReference
df.to.update <- df.to.update %>% 
  mutate(ID_to_check = str_split(sizeAssocReference, pattern = ";")) %>%
  unnest_longer(ID_to_check) %>% 
  mutate(ID_to_check = str_trim(ID_to_check)) %>% 
  # Merge with the ref.code.change table
  left_join(ref.code.change, join_by(ID_to_check == referenceCode)) %>% 
  # If no update, retain the original ID
  mutate(newReferenceCode = if_else(is.na(newReferenceCode), ID_to_check,
                                    newReferenceCode)) %>% 
  
  # Add the DOI of the updated sizeAssocReference IDs
  left_join(ref.table %>% 
              select(referenceCode, referenceDOI), 
            join_by(newReferenceCode == referenceCode)) %>% 
  
  # remove temporary columns
  select(-c(sizeAssocReference, ID_to_check)) %>% 
  
  # recreate the primaryReference and primaryReferenceDOI columns with the updated lists
  group_by(catalogNumber, secondaryReference, secondaryReferenceDOI,
           primaryReference, primaryReferenceDOI) %>% 
  
  summarise(sizeAssocReference = paste(na.omit(newReferenceCode), collapse = "; "),
            .groups = "drop")



# Replace the reference columns of the original data frame
updated.data <- og.data %>% 
  select(-c(primaryReference, primaryReferenceDOI,
            secondaryReference, secondaryReferenceDOI,
            sizeAssocReference)) %>%
  left_join(df.to.update, join_by(catalogNumber)) %>% 
  relocate(col.order)

# # Check the updated rows
# view(AA <-  og.data %>% 
#   left_join(df.to.update, join_by(catalogNumber)) %>% 
#   filter(primaryReference.x != primaryReference.y) %>% 
#   relocate(primaryReference.x, primaryReference.y,
#            primaryReferenceDOI.x, primaryReferenceDOI.y) )
  
# Export the updated dataset
write.csv(updated.data, file = out.fname,
          row.names = F, na = "")

# # For level 0 data
# save(updated.data, file = out.fname)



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