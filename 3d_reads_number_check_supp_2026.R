###########################################################################
####  6 - Reads numbers check                                          ####
####  (1) RRA per phylum per marker (Figure S2)                       ####
####  (2) Taxonomic overview: MOTUs/genus/family per phylum            ####
####  (3) Accumulation curves: richness ~ reads per marker             ####
####  Julie Guenat                                                     ####
###########################################################################

# 1. Set directory ####
setwd("C:/Users/jguenat/OneDrive - Université de Lausanne/PhD_Analyses/Cleaning_data/Output_metabar_data")

# 2. Load packages ####
library(tidyverse)
library(patchwork)
library(viridis)

# 3. Load required functions ####
## 3.1 Merge reads + taxonomy across plates for one marker ####
# Combines all plates into one data.frame: rows = MOTUs (taxo_path), cols = samples
merge_plates_by_marker <- function(plate_list, samp_ranges) {
  # plate_list: named list of data.frames from load_reads_motus()
  # samp_ranges: named list of character vectors of sample IDs per plate
  
  # Collect all unique taxonomic paths
  all_taxo <- unique(unlist(lapply(plate_list, function(x) x$taxonomic_path)))
  
  # Initialize result with taxo_path
  result <- data.frame(taxo_path = all_taxo, stringsAsFactors = FALSE)
  
  for (plate_name in names(plate_list)) {
    df   <- plate_list[[plate_name]]
    samp <- samp_ranges[[plate_name]]
    
    # Keep only sample columns that exist in df
    samp_present <- samp[samp %in% colnames(df)]
    
    # For each sample, get reads per taxo_path
    for (s in samp_present) {
      col_vals <- setNames(as.numeric(df[[s]]), df$taxonomic_path)
      result[[s]] <- col_vals[result$taxo_path]
      result[[s]][is.na(result[[s]])] <- 0
    }
  }
  
  return(result)
}


####### P1 ######################################
## P1 DNA Euka01 ####
P1.DNA.euka01.reads <- read.table("P1_euka01_DNA/files/P1_euka01_DNA_reads_mean_final.csv", header = T, sep = ",")
P1.DNA.euka01.motus <- read.table("P1_euka01_DNA/files/P1_euka01_DNA_motus_final.csv", header = T, sep = ",")

rownames(P1.DNA.euka01.reads) <- P1.DNA.euka01.reads$X
P1.DNA.euka01.reads = subset(P1.DNA.euka01.reads, select = -c(1))
P1.DNA.euka01.reads <- as.data.frame(t(P1.DNA.euka01.reads))
P1.DNA.euka01.reads$id <- row.names(P1.DNA.euka01.reads)
P1.DNA.euka01.reads$id[1] <- gsub(".*(MN00722.*)", "\\1", P1.DNA.euka01.reads$id[1])

P1.DNA.euka01.motus <- P1.DNA.euka01.motus %>%
  mutate(id = X %>% 
           gsub(":", ".", .) %>% 
           gsub("-", ".", .) %>% 
           gsub("\\[", ".", .) %>% 
           gsub("\\]", ".", .))
P1.DNA.euka01.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P1.DNA.euka01.motus$id[1])
P1_euka01_DNA_reads_motus = left_join(P1.DNA.euka01.motus, P1.DNA.euka01.reads, by="id")

rm(P1.DNA.euka01.reads, P1.DNA.euka01.motus)


## P1 DNA euka03 ####
P1.DNA.euka03.reads <- read.table("P1_euka03_DNA/files/P1_euka03_DNA_reads_mean_final.csv", header = T, sep = ",")
P1.DNA.euka03.motus <- read.table("P1_euka03_DNA/files/P1_euka03_DNA_motus_final.csv", header = T, sep = ",")

rownames(P1.DNA.euka03.reads) <- P1.DNA.euka03.reads$X
P1.DNA.euka03.reads = subset(P1.DNA.euka03.reads, select = -c(1))
P1.DNA.euka03.reads <- as.data.frame(t(P1.DNA.euka03.reads))
P1.DNA.euka03.reads$id <- row.names(P1.DNA.euka03.reads)
P1.DNA.euka03.reads$id[1] <- gsub(".*(MN00722.*)", "\\1", P1.DNA.euka03.reads$id[1])

P1.DNA.euka03.motus <- P1.DNA.euka03.motus %>%
  mutate(id = X %>% 
           gsub(":", ".", .) %>% 
           gsub("-", ".", .) %>% 
           gsub("\\[", ".", .) %>% 
           gsub("\\]", ".", .))
P1.DNA.euka03.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P1.DNA.euka03.motus$id[1])
P1_euka03_DNA_reads_motus = left_join(P1.DNA.euka03.motus, P1.DNA.euka03.reads, by="id")

rm(P1_DNA.euka03.reads, P1.DNA.euka03.motus)

####### P2 ######################################
## P2 DNA Euka01 ####
P2.DNA.euka01.reads <- read.table("P2_euka01_DNA/files/P2_euka01_DNA_reads_mean_final.csv", header = T, sep = ",")
P2.DNA.euka01.motus <- read.table("P2_euka01_DNA/files/P2_euka01_DNA_motus_final.csv", header = T, sep = ",")

rownames(P2.DNA.euka01.reads) <- P2.DNA.euka01.reads$X
P2.DNA.euka01.reads = subset(P2.DNA.euka01.reads, select = -c(1))
P2.DNA.euka01.reads <- as.data.frame(t(P2.DNA.euka01.reads))
P2.DNA.euka01.reads$id <- row.names(P2.DNA.euka01.reads)
P2.DNA.euka01.reads$id[1] <- gsub(".*(MN00722.*)", "\\1", P2.DNA.euka01.reads$id[1])

P2.DNA.euka01.motus <- P2.DNA.euka01.motus %>%
  mutate(id = X %>% 
           gsub(":", ".", .) %>% 
           gsub("-", ".", .) %>% 
           gsub("\\[", ".", .) %>% 
           gsub("\\]", ".", .))
P2.DNA.euka01.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P2.DNA.euka01.motus$id[1])
P2_euka01_DNA_reads_motus = left_join(P2.DNA.euka01.motus, P2.DNA.euka01.reads, by="id")

rm(P2.DNA.euka01.reads, P2.DNA.euka01.motus)


## P2 DNA euka03 ####
P2.DNA.euka03.reads <- read.table("P2_euka03_DNA/files/P2_euka03_DNA_reads_mean_final.csv", header = T, sep = ",")
P2.DNA.euka03.motus <- read.table("P2_euka03_DNA/files/P2_euka03_DNA_motus_final.csv", header = T, sep = ",")

rownames(P2.DNA.euka03.reads) <- P2.DNA.euka03.reads$X
P2.DNA.euka03.reads = subset(P2.DNA.euka03.reads, select = -c(1))
P2.DNA.euka03.reads <- as.data.frame(t(P2.DNA.euka03.reads))
P2.DNA.euka03.reads$id <- row.names(P2.DNA.euka03.reads)
P2.DNA.euka03.reads$id[1] <- gsub(".*(MN00722.*)", "\\1", P2.DNA.euka03.reads$id[1])

P2.DNA.euka03.motus <- P2.DNA.euka03.motus %>%
  mutate(id = X %>% 
           gsub(":", ".", .) %>% 
           gsub("-", ".", .) %>% 
           gsub("\\[", ".", .) %>% 
           gsub("\\]", ".", .))
P2.DNA.euka03.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P2.DNA.euka03.motus$id[1])
P2_euka03_DNA_reads_motus = left_join(P2.DNA.euka03.motus, P2.DNA.euka03.reads, by="id")

rm(P2.DNA.euka03.reads, P2.DNA.euka03.motus)

####### P3 ######################################
## P3 DNA Euka01 ####
P3.DNA.euka01.reads <- read.table("P3_euka01_DNA/files/P3_euka01_DNA_reads_mean_final.csv", header = T, sep = ",")
P3.DNA.euka01.motus <- read.table("P3_euka01_DNA/files/P3_euka01_DNA_motus_final.csv", header = T, sep = ",")

rownames(P3.DNA.euka01.reads) <- P3.DNA.euka01.reads$X
P3.DNA.euka01.reads = subset(P3.DNA.euka01.reads, select = -c(1))
P3.DNA.euka01.reads <- as.data.frame(t(P3.DNA.euka01.reads))
P3.DNA.euka01.reads$id <- row.names(P3.DNA.euka01.reads)
P3.DNA.euka01.reads$id[1] <- gsub(".*(MN00722.*)", "\\1", P3.DNA.euka01.reads$id[1])

P3.DNA.euka01.motus <- P3.DNA.euka01.motus %>%
  mutate(id = X %>% 
           gsub(":", ".", .) %>% 
           gsub("-", ".", .) %>% 
           gsub("\\[", ".", .) %>% 
           gsub("\\]", ".", .))
P3.DNA.euka01.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P3.DNA.euka01.motus$id[1])
P3_euka01_DNA_reads_motus = left_join(P3.DNA.euka01.motus, P3.DNA.euka01.reads, by="id")

rm(P3.DNA.euka01.reads, P3.DNA.euka01.motus)


## P3 DNA euka03 ####
P3.DNA.euka03.reads <- read.table("P3_euka03_DNA/files/P3_euka03_DNA_reads_mean_final.csv", header = T, sep = ",")
P3.DNA.euka03.motus <- read.table("P3_euka03_DNA/files/P3_euka03_DNA_motus_final.csv", header = T, sep = ",")

rownames(P3.DNA.euka03.reads) <- P3.DNA.euka03.reads$X
P3.DNA.euka03.reads = subset(P3.DNA.euka03.reads, select = -c(1))
P3.DNA.euka03.reads <- as.data.frame(t(P3.DNA.euka03.reads))
P3.DNA.euka03.reads$id <- row.names(P3.DNA.euka03.reads)
P3.DNA.euka03.reads$id[1] <- gsub(".*(MN00722.*)", "\\1", P3.DNA.euka03.reads$id[1])

P3.DNA.euka03.motus <- P3.DNA.euka03.motus %>%
  mutate(id = X %>% 
           gsub(":", ".", .) %>% 
           gsub("-", ".", .) %>% 
           gsub("\\[", ".", .) %>% 
           gsub("\\]", ".", .))
P3.DNA.euka03.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P3.DNA.euka03.motus$id[1])
P3_euka03_DNA_reads_motus = left_join(P3.DNA.euka03.motus, P3.DNA.euka03.reads, by="id")

rm(P3.DNA.euka03.reads, P3.DNA.euka03.motus)

####### P4 ######################################
## P4 DNA Euka01 ####
P4.DNA.euka01.reads <- read.table("P4_euka01_DNA/files/P4_euka01_DNA_reads_mean_final.csv", header = T, sep = ",")
P4.DNA.euka01.motus <- read.table("P4_euka01_DNA/files/P4_euka01_DNA_motus_final.csv", header = T, sep = ",")

rownames(P4.DNA.euka01.reads) <- P4.DNA.euka01.reads$X
P4.DNA.euka01.reads = subset(P4.DNA.euka01.reads, select = -c(1))
P4.DNA.euka01.reads <- as.data.frame(t(P4.DNA.euka01.reads))
P4.DNA.euka01.reads$id <- row.names(P4.DNA.euka01.reads)
P4.DNA.euka01.reads$id[1] <- gsub(".*(MN00722.*)", "\\1", P4.DNA.euka01.reads$id[1])

P4.DNA.euka01.motus <- P4.DNA.euka01.motus %>%
  mutate(id = X %>% 
           gsub(":", ".", .) %>% 
           gsub("-", ".", .) %>% 
           gsub("\\[", ".", .) %>% 
           gsub("\\]", ".", .))
P4.DNA.euka01.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P4.DNA.euka01.motus$id[1])
P4_euka01_DNA_reads_motus = left_join(P4.DNA.euka01.motus, P4.DNA.euka01.reads, by="id")

rm(P4.DNA.euka01.reads, P4.DNA.euka01.motus)


## P4 DNA euka03 ####
P4.DNA.euka03.reads <- read.table("P4_euka03_DNA/files/P4_euka03_DNA_reads_mean_final.csv", header = T, sep = ",")
P4.DNA.euka03.motus <- read.table("P4_euka03_DNA/files/P4_euka03_DNA_motus_final.csv", header = T, sep = ",")

rownames(P4.DNA.euka03.reads) <- P4.DNA.euka03.reads$X
P4.DNA.euka03.reads = subset(P4.DNA.euka03.reads, select = -c(1))
P4.DNA.euka03.reads <- as.data.frame(t(P4.DNA.euka03.reads))
P4.DNA.euka03.reads$id <- row.names(P4.DNA.euka03.reads)
P4.DNA.euka03.reads$id[1] <- gsub(".*(MN00722.*)", "\\1", P4.DNA.euka03.reads$id[1])

P4.DNA.euka03.motus <- P4.DNA.euka03.motus %>%
  mutate(id = X %>% 
           gsub(":", ".", .) %>% 
           gsub("-", ".", .) %>% 
           gsub("\\[", ".", .) %>% 
           gsub("\\]", ".", .))
P4.DNA.euka03.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P4.DNA.euka03.motus$id[1])
P4_euka03_DNA_reads_motus = left_join(P4.DNA.euka03.motus, P4.DNA.euka03.reads, by="id")

rm(P4.DNA.euka03.reads, P4.DNA.euka03.motus)


# 4. Combine plates per marker ####

## Sample ID ranges per plate (neg ctrl excluded via colsum = 0 filter downstream)
samp_ranges <- list(
  P1 = as.character(1:58),
  P2 = as.character(59:115),
  P3 = as.character(117:174),
  P4 = as.character(175:232)
)

## euka01 ####
euka01_plates <- list(P1 = P1_euka01_DNA_reads_motus, P2 = P2_euka01_DNA_reads_motus, 
                      P3 = P3_euka01_DNA_reads_motus,P4 = P4_euka01_DNA_reads_motus)

euka01_all <- merge_plates_by_marker(euka01_plates, samp_ranges)

# Remove negative controls (colsum = 0)
sample_cols_01 <- colnames(euka01_all)[grepl("^[0-9]", colnames(euka01_all))]
euka01_all <- euka01_all %>%
  mutate(across(all_of(sample_cols_01), as.numeric)) %>%
  select(taxo_path, where(~ !is.numeric(.) || sum(., na.rm = TRUE) > 0))

rm(P1_euka01_DNA_reads_motus, P2_euka01_DNA_reads_motus, 
   P3_euka01_DNA_reads_motus, P4_euka01_DNA_reads_motus)

## euka03 ####
euka03_plates <- list(P1 = P1_euka03_DNA_reads_motus, P2 = P2_euka03_DNA_reads_motus, 
                      P3 = P3_euka03_DNA_reads_motus,P4 = P4_euka03_DNA_reads_motus)
euka03_all <- merge_plates_by_marker(euka03_plates, samp_ranges)

sample_cols_03 <- colnames(euka03_all)[grepl("^[0-9]", colnames(euka03_all))]
euka03_all <- euka03_all %>%
  mutate(across(all_of(sample_cols_03), as.numeric)) %>%
  select(taxo_path, where(~ !is.numeric(.) || sum(., na.rm = TRUE) > 0))

rm(P1_euka03_DNA_reads_motus, P2_euka03_DNA_reads_motus, 
   P3_euka03_DNA_reads_motus, P4_euka03_DNA_reads_motus)

# 5. Join verified taxonomy + filter aquatic + select Monthly sampling ####

## Load verified taxonomy and sample metadata
taxo_list    <- read.csv("../final_datasets/FINAL_TAXONOMIC_LIST_GIBIF_WoRMs_aqua_verified.csv",
                         header = TRUE, sep = ";")
samples_info <- read.csv("../Samples_info_Planaqua.csv", header = TRUE, sep = ";",
                         encoding = "latin1")

sample_names <- read.csv("../sample_names.csv", header = TRUE, sep = ";")

monthly_ids <- sample_names %>%
  filter(grepl("^L", Samples_names)) %>%
  pull(X) %>%
  as.character()

## on a 182 samples + 13 neg controls 

## Join taxonomy and filter for each marker
euka01_final <- euka01_all %>%
  inner_join(taxo_list %>% 
               select(taxo_path, phylum, class, order, family, genus, species, aquatic),
             by = "taxo_path") %>%
  filter(aquatic == 1) %>%
  select(taxo_path, phylum, class, order, family, genus, species, any_of(monthly_ids))

euka03_final <- euka03_all %>%
  inner_join(taxo_list %>% 
               select(taxo_path, phylum, class, order, family, genus, species, aquatic),
             by = "taxo_path") %>%
  filter(aquatic == 1) %>%
  select(taxo_path, phylum, class, order, family, genus, species, any_of(monthly_ids))

rm(euka01_all, euka03_all)

# 6. Figure S2 — RRA per phylum, per marker ####

# Figure S2 — RRA per phylum per marker ####
sample_cols_01 <- colnames(euka01_final)[grepl("^[0-9]", colnames(euka01_final))]
sample_cols_03 <- colnames(euka03_final)[grepl("^[0-9]", colnames(euka03_final))]

# euka01
rra_euka01 <- euka01_final %>%
  mutate(motu_total = rowSums(across(all_of(sample_cols_01)), na.rm = TRUE)) %>%
  group_by(phylum) %>%
  summarise(phylum_total = sum(motu_total)) %>%
  filter(!is.na(phylum) & phylum != "NA") %>%
  mutate(RRA = phylum_total / sum(phylum_total) * 100) %>%
  arrange(desc(RRA)) %>%
  mutate(marker = "EUKA01")

rra_euka03 <- euka03_final %>%
  mutate(motu_total = rowSums(across(all_of(sample_cols_03)), na.rm = TRUE)) %>%
  group_by(phylum) %>%
  summarise(phylum_total = sum(motu_total)) %>%
  filter(!is.na(phylum) & phylum != "NA") %>%
  mutate(RRA = phylum_total / sum(phylum_total) * 100) %>%
  arrange(desc(RRA)) %>%
  mutate(marker = "EUKA03")

rra_all <- bind_rows(rra_euka01, rra_euka03)

ggplot(rra_all, aes(x = reorder(phylum, RRA), y = RRA, fill = phylum)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = sprintf("%.1f%%", RRA)), hjust = -0.1, size = 3) +
  coord_flip() +
  facet_wrap(~marker) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "", y = "Relative Read Abundance (%)") +
  theme_minimal() +
  theme(legend.position = "none")

# Phyla to keep = RRA >= 0.1 in at least one marker
phyla_to_keep <- rra_all %>%
  group_by(phylum) %>%
  summarise(max_RRA = max(RRA)) %>%
  filter(max_RRA >= 0.1) %>%
  pull(phylum)

rra_all_grouped <- rra_all %>%
  mutate(phylum_group = if_else(phylum %in% phyla_to_keep, phylum, "Other")) %>%
  group_by(phylum_group, marker) %>%
  summarise(RRA = sum(RRA)) %>%
  arrange(desc(RRA))

fig_s2<-ggplot(rra_all_grouped, aes(x = reorder(phylum_group, RRA), y = RRA, fill = phylum_group)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = sprintf("%.1f%%", RRA)), hjust = -0.1, size = 3) +
  coord_flip() +
  facet_wrap(~marker) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "", y = "Relative Read Abundance (%)") +
  theme_minimal() +
  theme(legend.position = "none")
fig_s2

# 7. Taxonomic overview — MOTUs per phylum + marker complementarity ####

## Heatmap: n MOTUs per phylum per marker
tax_rich <- bind_rows(
  euka01_final %>%
    filter(!is.na(phylum) & phylum != "NA") %>%
    group_by(phylum) %>%
    summarise(n_MOTUs = n_distinct(taxo_path)) %>%
    mutate(marker = "EUKA01"),
  euka03_final %>%
    filter(!is.na(phylum) & phylum != "NA") %>%
    group_by(phylum) %>%
    summarise(n_MOTUs = n_distinct(taxo_path)) %>%
    mutate(marker = "EUKA03")
)

fig_tax_heat <- ggplot(tax_rich, aes(x = marker, y = reorder(phylum, n_MOTUs), fill = n_MOTUs)) +
  geom_tile(color = "white") +
  geom_text(aes(label = n_MOTUs), size = 3) +
  scale_fill_viridis_c(option = "viridis", direction = -1) +
  labs(x = "", y = "", fill = "n MOTUs") +
  theme_minimal()

fig_tax_heat


## Marker complementarity at order, family and genus level
order_01 <- unique(euka01_final$order[!is.na(euka01_final$order) & euka01_final$order != "NA"])
order_03 <- unique(euka03_final$order[!is.na(euka03_final$order) & euka03_final$order != "NA"])

family_01 <- unique(euka01_final$family[!is.na(euka01_final$family) & euka01_final$family != "NA"])
family_03 <- unique(euka03_final$family[!is.na(euka03_final$family) & euka03_final$family != "NA"])

genus_01 <- unique(euka01_final$genus[!is.na(euka01_final$genus) & euka01_final$genus != "NA"])
genus_03 <- unique(euka03_final$genus[!is.na(euka03_final$genus) & euka03_final$genus != "NA"])

overlap_df <- data.frame(
  level    = rep(c("Order", "Family", "Genus"), each = 3),
  category = rep(c("EUKA01 only", "Both", "EUKA03 only"), 3),
  n = c(length(setdiff(order_01, order_03)),   length(intersect(order_01, order_03)),   length(setdiff(order_03, order_01)),
        length(setdiff(family_01, family_03)),  length(intersect(family_01, family_03)), length(setdiff(family_03, family_01)),
        length(setdiff(genus_01, genus_03)),    length(intersect(genus_01, genus_03)),   length(setdiff(genus_03, genus_01)))
) %>%
  mutate(level = factor(level, levels = c("Order", "Family", "Genus")))

fig_overlap <- ggplot(overlap_df, aes(x = category, y = n, fill = category)) +
  geom_bar(stat = "identity", width = 0.6) +
  geom_text(aes(label = n), vjust = -0.5, size = 4) +
  facet_wrap(~level) +
  scale_fill_manual(values = c("EUKA01 only" = "#E69F00",
                               "Both"        = "#999999",
                               "EUKA03 only" = "#56B4E9")) +
  labs(x = "", y = "Number of taxa") +
  theme_minimal() +
  theme(legend.position = "none")

fig_overlap


# 8. Accumulation curves ####
library(vegan)

## euka01
sample_cols_01 <- colnames(euka01_final)[grepl("^[0-9]", colnames(euka01_final))]

n_reads_01  <- colSums(euka01_final[, sample_cols_01], na.rm = TRUE)
richness_01 <- colSums(euka01_final[, sample_cols_01] > 0, na.rm = TRUE)

accum_01 <- data.frame(
  sample   = sample_cols_01,
  n_reads  = n_reads_01,
  richness = richness_01,
  marker   = "EUKA01"
)

## euka03
sample_cols_03 <- colnames(euka03_final)[grepl("^[0-9]", colnames(euka03_final))]

n_reads_03  <- colSums(euka03_final[, sample_cols_03], na.rm = TRUE)
richness_03 <- colSums(euka03_final[, sample_cols_03] > 0, na.rm = TRUE)

accum_03 <- data.frame(
  sample   = sample_cols_03,
  n_reads  = n_reads_03,
  richness = richness_03,
  marker   = "EUKA03"
)

## Scatter richness ~ reads
accum_df <- bind_rows(accum_01, accum_03)

fig_scatter_01 <- ggplot(accum_01, aes(x = n_reads, y = richness)) +
  geom_point(alpha = 0.6, color = "#2D7D8E", size = 2) +
  geom_smooth(method = "loess", color = "#E85D04", se = TRUE, linewidth = 1) +
  labs(title = "EUKA01",
       x = "Mean reads per sample",
       y = "MOTU richness per sample") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

fig_scatter_03 <- ggplot(accum_03, aes(x = n_reads, y = richness)) +
  geom_point(alpha = 0.6, color = "#2D7D8E", size = 2) +
  geom_smooth(method = "loess", color = "#E85D04", se = TRUE, linewidth = 1) +
  labs(title = "EUKA03",
       x = "Mean reads per sample",
       y = "MOTU richness per sample") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

fig_scatter<- fig_scatter_01 + fig_scatter_03 +
  plot_annotation(title = "MOTU richness vs. mean read depth per sample",
                  theme = theme(plot.title = element_text(hjust = 0.5)))

fig_scatter


## Correlation test
# Spearman: MOTU richness vs read depth
cor.test(accum_01$n_reads, accum_01$richness, method = "spearman")
cor.test(accum_03$n_reads, accum_03$richness, method = "spearman")


# Are read depths evenly distributed across treatments?
treat_map <- sample_names %>%
  mutate(sample = as.character(X)) %>%
  left_join(samples_info %>% dplyr::select(Samples_ID, Treatment) %>% distinct(),
            by = c("Samples_names" = "Samples_ID")) %>%
  dplyr::select(sample, Treatment)

reads_treat <- bind_rows(accum_01, accum_03) %>%
  left_join(treat_map, by = "sample")
sum(is.na(reads_treat$Treatment))   # must be 0

reads_treat %>%
  group_by(marker, Treatment) %>%
  summarise(n = n(), mean_reads = mean(n_reads), sd_reads = sd(n_reads), .groups = "drop")

kruskal.test(n_reads ~ Treatment, data = filter(reads_treat, marker == "EUKA01"))
kruskal.test(n_reads ~ Treatment, data = filter(reads_treat, marker == "EUKA03"))


## Rarefaction curves with vegan
# Matrix: rows = samples, cols = MOTUs, values = read counts (integers)
mat_01 <- t(euka01_final[, sample_cols_01])
mat_01 <- round(mat_01)  # vegan needs integers
colnames(mat_01) <- euka01_final$taxo_path

mat_03 <- t(euka03_final[, sample_cols_03])
mat_03 <- round(mat_03)
colnames(mat_03) <- euka03_final$taxo_path

colnames(mat_01) <- paste0("MOTU", 1:ncol(mat_01))
colnames(mat_03) <- paste0("MOTU", 1:ncol(mat_03))

par(mfrow = c(1, 2))
rarecurve(mat_01, step = 100, main = "EUKA01",
          xlab = "Number of reads", ylab = "MOTU richness", 
          col = "#2D7D8E", label = FALSE)
rarecurve(mat_03, step = 100, main = "EUKA03",
          xlab = "Number of reads", ylab = "MOTU richness", 
          col = "#2D7D8E", label = FALSE)
par(mfrow = c(1, 1))

# 9. Amout of L filtered vs reads ####
sample_meta <- sample_names %>%
  left_join(samples_info %>% select(Samples_ID, L_tot_filtered),
            by = c("Samples_names" = "Samples_ID")) %>%
  mutate(X = as.character(X),
         L_tot_filtered = as.numeric(gsub(",", ".", L_tot_filtered)))

accum_01_meta <- accum_01 %>%
  left_join(sample_meta %>% select(X, L_tot_filtered),
            by = c("sample" = "X"))

accum_03_meta <- accum_03 %>%
  left_join(sample_meta %>% select(X, L_tot_filtered),
            by = c("sample" = "X"))

fig_reads_vol_01 <- ggplot(accum_01_meta, aes(x = L_tot_filtered, y = n_reads)) +
  geom_point(alpha = 0.6, color = "#2D7D8E", size = 2) +
  geom_smooth(method = "lm", color = "#E85D04", se = TRUE, linewidth = 1) +
  labs(title = "EUKA01",
       x = "Volume filtered (L)",
       y = "Mean reads per sample") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

fig_reads_vol_03 <- ggplot(accum_03_meta, aes(x = L_tot_filtered, y = n_reads)) +
  geom_point(alpha = 0.6, color = "#2D7D8E", size = 2) +
  geom_smooth(method = "lm", color = "#E85D04", se = TRUE, linewidth = 1) +
  labs(title = "EUKA03",
       x = "Volume filtered (L)",
       y = "Mean reads per sample") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

fig_Liters<-fig_reads_vol_01 + fig_reads_vol_03

cor.test(accum_01_meta$n_reads, accum_01_meta$L_tot_filtered, method = "spearman")
cor.test(accum_03_meta$n_reads, accum_03_meta$L_tot_filtered, method = "spearman")


# 10. arthropods check ####
# Arthropoda subset
arthro_01 <- euka01_final %>% filter(phylum == "Arthropoda")
arthro_03 <- euka03_final %>% filter(phylum == "Arthropoda")

# RRA par ordre - euka01
sample_cols_01 <- colnames(arthro_01)[grepl("^[0-9]", colnames(arthro_01))]
sample_cols_03 <- colnames(arthro_03)[grepl("^[0-9]", colnames(arthro_03))]

rra_arthro_01 <- arthro_01 %>%
  mutate(motu_total = rowSums(across(all_of(sample_cols_01)), na.rm = TRUE)) %>%
  group_by(order) %>%
  summarise(order_total = sum(motu_total)) %>%
  filter(!is.na(order) & order != "NA") %>%
  mutate(RRA = order_total / sum(order_total) * 100) %>%
  arrange(desc(RRA)) %>%
  mutate(marker = "EUKA01")

rra_arthro_03 <- arthro_03 %>%
  mutate(motu_total = rowSums(across(all_of(sample_cols_03)), na.rm = TRUE)) %>%
  group_by(order) %>%
  summarise(order_total = sum(motu_total)) %>%
  filter(!is.na(order) & order != "NA") %>%
  mutate(RRA = order_total / sum(order_total) * 100) %>%
  arrange(desc(RRA)) %>%
  mutate(marker = "EUKA03")

rra_arthro <- bind_rows(rra_arthro_01, rra_arthro_03)

fig_arthro_rra <- ggplot(rra_arthro, aes(x = reorder(order, RRA), y = RRA, fill = marker)) +
  geom_bar(stat = "identity", position = "dodge") +
  coord_flip() +
  scale_fill_manual(values = c("EUKA01" = "#E69F00", "EUKA03" = "#56B4E9")) +
  labs(x = "", y = "Relative Read Abundance (%)", fill = "") +
  theme_minimal() +
  theme(legend.position = "bottom")

fig_arthro_rra

arthro_tax <- bind_rows(
  euka01_final %>%
    filter(phylum == "Arthropoda" & !is.na(order) & order != "NA") %>%
    group_by(order) %>%
    summarise(
      n_MOTUs   = n_distinct(taxo_path),
      n_families = n_distinct(family[!is.na(family) & family != "NA"]),
      n_genera   = n_distinct(genus[!is.na(genus) & genus != "NA"])
    ) %>%
    mutate(marker = "EUKA01"),
  euka03_final %>%
    filter(phylum == "Arthropoda" & !is.na(order) & order != "NA") %>%
    group_by(order) %>%
    summarise(
      n_MOTUs   = n_distinct(taxo_path),
      n_families = n_distinct(family[!is.na(family) & family != "NA"]),
      n_genera   = n_distinct(genus[!is.na(genus) & genus != "NA"])
    ) %>%
    mutate(marker = "EUKA03")
)

fig_arthro_tax <- ggplot(arthro_tax, aes(x = reorder(order, n_MOTUs), y = n_MOTUs, fill = marker)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = n_MOTUs), position = position_dodge(0.9), hjust = -0.1, size = 3) +
  coord_flip() +
  scale_fill_manual(values = c("EUKA01" = "#E69F00", "EUKA03" = "#56B4E9")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "", y = "Number of MOTUs", fill = "") +
  theme_minimal() +
  theme(legend.position = "bottom")

fig_arthro_rra / fig_arthro_tax


# 11. Export all supplementary figures ####

fig_dir <- "../figure_reads_check/"

## Figure S2 — RRA per phylum per marker
ggsave(paste0(fig_dir, "FigS2_RRA_phylum_by_marker.png"),
       fig_s2, width = 14, height = 8, dpi = 300)

## Figure S3 — n MOTUs per phylum per marker (heatmap)
ggsave(paste0(fig_dir, "FigS3_heatmap_MOTUs_per_phylum.png"),
       fig_tax_heat, width = 8, height = 12, dpi = 300)

## Figure S4 — Marker complementarity (order, family, genus)
ggsave(paste0(fig_dir, "FigS4_marker_complementarity.png"),
       fig_overlap, width = 10, height = 5, dpi = 300)

## Figure S5 — Rarefaction curves (base R)
png(paste0(fig_dir, "FigS5_rarefaction_curves.png"), width = 2400, height = 1200, res = 300)
par(mfrow = c(1, 2))
rarecurve(mat_01, step = 100, main = "EUKA01",
          xlab = "Number of reads", ylab = "MOTU richness",
          col = "#2D7D8E", label = FALSE)
rarecurve(mat_03, step = 100, main = "EUKA03",
          xlab = "Number of reads", ylab = "MOTU richness",
          col = "#2D7D8E", label = FALSE)
par(mfrow = c(1, 1))
dev.off()

## Figure S6 — MOTU richness vs mean reads per sample
ggsave(paste0(fig_dir, "FigS6_richness_vs_reads.png"),
       fig_scatter, width = 12, height = 5, dpi = 300)

## Figure S7 — Mean reads vs volume filtered
ggsave(paste0(fig_dir, "FigS7_reads_vs_liters.png"),
       fig_Liters, width = 12, height = 5, dpi = 300)

## Figure S8 — Arthropod community
fig_S8 <- fig_arthro_rra / fig_arthro_tax +
  plot_annotation(tag_levels = "A")

ggsave(paste0(fig_dir, "FigS8_arthropod_community.png"),
       fig_S8, width = 10, height = 12, dpi = 300)

