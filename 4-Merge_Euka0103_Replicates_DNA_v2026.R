###########################################################################
####  7 - Merging plates by marker + presence/absence datasets         ####
####  Two criteria: (A) prob >= 2/3 PCR replicates                    ####
####               (B) mean reads > 0                                  ####
####  Julie Guenat                                                     ####
###########################################################################

# 1. Set directory ####
setwd("C:/Users/jguenat/OneDrive - Université de Lausanne/PhD_Analyses/Cleaning_data/Output_metabar_data")

# 2. Load packages ####
library(tidyverse)

# 3. Load required functions ####

## 3.1 Merge euka01 and euka03 — criterion A: prob >= 2/3 ####
align_and_merge_prob <- function(dataset1, dataset2, samp, sample_start_col = 19) {
  sample_cols1 <- colnames(dataset1)[sample_start_col:ncol(dataset1)]
  sample_cols2 <- colnames(dataset2)[sample_start_col:ncol(dataset2)]
  
  missing_in_dataset1 <- setdiff(samp, sample_cols1)
  missing_in_dataset2 <- setdiff(samp, sample_cols2)
  
  for (sample in missing_in_dataset1) dataset1[[sample]] <- 0
  for (sample in missing_in_dataset2) dataset2[[sample]] <- 0
  
  dataset1 <- dataset1[, c(colnames(dataset1)[1:(sample_start_col - 1)], samp)]
  dataset2 <- dataset2[, c(colnames(dataset2)[1:(sample_start_col - 1)], samp)]
  
  taxa_X <- unique(c(dataset1$taxonomic_path, dataset2$taxonomic_path))
  combined_matrix <- matrix(0, nrow = length(taxa_X), ncol = length(samp),
                            dimnames = list(taxa_X, samp))
  
  for (j in seq_along(samp)) {
    sample <- samp[j]
    taxa_present1 <- dataset1$taxonomic_path[dataset1[[sample]] >= 2/3]
    combined_matrix[rownames(combined_matrix) %in% taxa_present1, j] <- 1
    taxa_present2 <- dataset2$taxonomic_path[dataset2[[sample]] >= 2/3]
    combined_matrix[rownames(combined_matrix) %in% taxa_present2, j] <- 1
  }
  
  return(list(matrix = combined_matrix, taxa = taxa_X))
}

## 3.2 Merge euka01 and euka03 — criterion B: mean reads > 0 ####
align_and_merge_mean <- function(dataset1, dataset2, samp, sample_start_col = 19) {
  sample_cols1 <- colnames(dataset1)[sample_start_col:ncol(dataset1)]
  sample_cols2 <- colnames(dataset2)[sample_start_col:ncol(dataset2)]
  
  missing_in_dataset1 <- setdiff(samp, sample_cols1)
  missing_in_dataset2 <- setdiff(samp, sample_cols2)
  
  for (sample in missing_in_dataset1) dataset1[[sample]] <- 0
  for (sample in missing_in_dataset2) dataset2[[sample]] <- 0
  
  dataset1 <- dataset1[, c(colnames(dataset1)[1:(sample_start_col - 1)], samp)]
  dataset2 <- dataset2[, c(colnames(dataset2)[1:(sample_start_col - 1)], samp)]
  
  taxa_X <- unique(c(dataset1$taxonomic_path, dataset2$taxonomic_path))
  combined_matrix <- matrix(0, nrow = length(taxa_X), ncol = length(samp),
                            dimnames = list(taxa_X, samp))
  
  for (j in seq_along(samp)) {
    sample <- samp[j]
    taxa_present1 <- dataset1$taxonomic_path[dataset1[[sample]] > 0]
    combined_matrix[rownames(combined_matrix) %in% taxa_present1, j] <- 1
    taxa_present2 <- dataset2$taxonomic_path[dataset2[[sample]] > 0]
    combined_matrix[rownames(combined_matrix) %in% taxa_present2, j] <- 1
  }
  
  return(list(matrix = combined_matrix, taxa = taxa_X))
}

## 3.3 Extract taxonomic ranks from OBITools path ####
ranks <- c('clade', 'kingdom', 'phylum', 'class', 'order', 'family', 'genus', 'species')

process_taxonomic_path <- function(s) {
  taxonomic_elements <- strsplit(s, split = "|", fixed = TRUE)[[1]]
  element_splits <- lapply(taxonomic_elements, function(t) strsplit(t, split = "@", fixed = TRUE)[[1]])
  filtered_elements <- Filter(function(v) v[3] %in% ranks, element_splits)
  
  if (length(filtered_elements) == 0) {
    taxid <- element_splits[[length(element_splits)]][1]
    return(data.frame(taxid = taxid, taxo_path = s,
                      matrix(NA, nrow = 1, ncol = length(ranks), dimnames = list(NULL, ranks))))
  }
  
  rank_vector <- setNames(rep(NA, length(ranks)), ranks)
  for (element in filtered_elements) rank_vector[element[3]] <- element[2]
  
  taxid <- element_splits[[length(element_splits)]][1]
  result <- data.frame(t(c(taxid, rank_vector)), stringsAsFactors = FALSE)
  colnames(result) <- c("taxid", ranks)
  result$taxo_path <- s
  return(result)
}


# 4. merge Euka01 & 03 and create pres/abs dataset ####

# here what we are doing is that for:

# The mean dataset we define a MOTU as present if the mean number of reads 
# between the three PCR replicat is > 0

# with the proba dataset what we do is to say that a MOTU is present if it was 
# detected in at least 2 out of the 3 PCR replicates. 

####### P1 ######################################
## P1 euka01 — prob ####
P1.DNA.euka01.prob <- read.table("P1_euka01_DNA/files/P1_euka01_DNA_reads_prob_final.csv", header = T, sep = ",")
P1.DNA.euka01.motus <- read.table("P1_euka01_DNA/files/P1_euka01_DNA_motus_final.csv", header = T, sep = ",")

rownames(P1.DNA.euka01.prob) <- P1.DNA.euka01.prob$X
P1.DNA.euka01.prob <- subset(P1.DNA.euka01.prob, select = -c(1))
P1.DNA.euka01.prob <- as.data.frame(t(P1.DNA.euka01.prob))
P1.DNA.euka01.prob$id <- row.names(P1.DNA.euka01.prob)
P1.DNA.euka01.prob$id[1] <- gsub(".*(MN00722.*)", "\\1", P1.DNA.euka01.prob$id[1])

P1.DNA.euka01.motus <- P1.DNA.euka01.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P1.DNA.euka01.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P1.DNA.euka01.motus$id[1])

P1_euka01_DNA_prob_motus <- left_join(P1.DNA.euka01.motus, P1.DNA.euka01.prob, by = "id")
rm(P1.DNA.euka01.prob, P1.DNA.euka01.motus)

## P1 euka01 — mean ####
P1.DNA.euka01.mean <- read.table("P1_euka01_DNA/files/P1_euka01_DNA_reads_mean_final.csv", header = T, sep = ",")
P1.DNA.euka01.motus <- read.table("P1_euka01_DNA/files/P1_euka01_DNA_motus_final.csv", header = T, sep = ",")

rownames(P1.DNA.euka01.mean) <- P1.DNA.euka01.mean$X
P1.DNA.euka01.mean <- subset(P1.DNA.euka01.mean, select = -c(1))
P1.DNA.euka01.mean <- as.data.frame(t(P1.DNA.euka01.mean))
P1.DNA.euka01.mean$id <- row.names(P1.DNA.euka01.mean)
P1.DNA.euka01.mean$id[1] <- gsub(".*(MN00722.*)", "\\1", P1.DNA.euka01.mean$id[1])

P1.DNA.euka01.motus <- P1.DNA.euka01.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P1.DNA.euka01.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P1.DNA.euka01.motus$id[1])

P1_euka01_DNA_mean_motus <- left_join(P1.DNA.euka01.motus, P1.DNA.euka01.mean, by = "id")
rm(P1.DNA.euka01.mean, P1.DNA.euka01.motus)

## P1 euka03 — prob ####
P1.DNA.euka03.prob <- read.table("P1_euka03_DNA/files/P1_euka03_DNA_reads_prob_final.csv", header = T, sep = ",")
P1.DNA.euka03.motus <- read.table("P1_euka03_DNA/files/P1_euka03_DNA_motus_final.csv", header = T, sep = ",")

rownames(P1.DNA.euka03.prob) <- P1.DNA.euka03.prob$X
P1.DNA.euka03.prob <- subset(P1.DNA.euka03.prob, select = -c(1))
P1.DNA.euka03.prob <- as.data.frame(t(P1.DNA.euka03.prob))
P1.DNA.euka03.prob$id <- row.names(P1.DNA.euka03.prob)
P1.DNA.euka03.prob$id[1] <- gsub(".*(MN00722.*)", "\\1", P1.DNA.euka03.prob$id[1])

P1.DNA.euka03.motus <- P1.DNA.euka03.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P1.DNA.euka03.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P1.DNA.euka03.motus$id[1])

P1_euka03_DNA_prob_motus <- left_join(P1.DNA.euka03.motus, P1.DNA.euka03.prob, by = "id")
rm(P1.DNA.euka03.prob, P1.DNA.euka03.motus)

## P1 euka03 — mean ####
P1.DNA.euka03.mean <- read.table("P1_euka03_DNA/files/P1_euka03_DNA_reads_mean_final.csv", header = T, sep = ",")
P1.DNA.euka03.motus <- read.table("P1_euka03_DNA/files/P1_euka03_DNA_motus_final.csv", header = T, sep = ",")

rownames(P1.DNA.euka03.mean) <- P1.DNA.euka03.mean$X
P1.DNA.euka03.mean <- subset(P1.DNA.euka03.mean, select = -c(1))
P1.DNA.euka03.mean <- as.data.frame(t(P1.DNA.euka03.mean))
P1.DNA.euka03.mean$id <- row.names(P1.DNA.euka03.mean)
P1.DNA.euka03.mean$id[1] <- gsub(".*(MN00722.*)", "\\1", P1.DNA.euka03.mean$id[1])

P1.DNA.euka03.motus <- P1.DNA.euka03.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P1.DNA.euka03.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P1.DNA.euka03.motus$id[1])

P1_euka03_DNA_mean_motus <- left_join(P1.DNA.euka03.motus, P1.DNA.euka03.mean, by = "id")
rm(P1.DNA.euka03.mean, P1.DNA.euka03.motus)

## P1 — merge euka01 + euka03 ####
samp <- as.character(1:58)

P1_merge_prob <- align_and_merge_prob(P1_euka01_DNA_prob_motus, P1_euka03_DNA_prob_motus, samp)
P1_merge_mean <- align_and_merge_mean(P1_euka01_DNA_mean_motus, P1_euka03_DNA_mean_motus, samp)

## P1 — add taxonomy + remove neg ctrl ####
P1_prob <- as.data.frame(P1_merge_prob$matrix)
P1_prob$taxo_path <- rownames(P1_prob)
dff <- do.call(rbind, lapply(P1_prob$taxo_path, process_taxonomic_path))
P1_euka_prob_final <- merge(P1_prob, dff, by = "taxo_path", all.x = TRUE)
P1_euka_prob_final <- P1_euka_prob_final %>%
  mutate(across(2:59, as.numeric)) %>%
  select(c(1, where(~ is.numeric(.) && sum(.) > 0), 60:68))

P1_mean <- as.data.frame(P1_merge_mean$matrix)
P1_mean$taxo_path <- rownames(P1_mean)
dff <- do.call(rbind, lapply(P1_mean$taxo_path, process_taxonomic_path))
P1_euka_mean_final <- merge(P1_mean, dff, by = "taxo_path", all.x = TRUE)
P1_euka_mean_final <- P1_euka_mean_final %>%
  mutate(across(2:59, as.numeric)) %>%
  select(c(1, where(~ is.numeric(.) && sum(.) > 0), 60:68))

missing_prob <- setdiff(samp, colnames(P1_euka_prob_final))
missing_mean <- setdiff(samp, colnames(P1_euka_mean_final))
print(paste("P1 prob - missing (neg ctrl):", paste(missing_prob, collapse = ", ")))
print(paste("P1 mean - missing (neg ctrl):", paste(missing_mean, collapse = ", ")))

rm(P1_merge_prob, P1_merge_mean, P1_prob, P1_mean, dff, samp,
   P1_euka01_DNA_prob_motus, P1_euka01_DNA_mean_motus,
   P1_euka03_DNA_prob_motus, P1_euka03_DNA_mean_motus,
   missing_prob, missing_mean)

####### P2 ######################################
## P2 euka01 — prob ####
P2.DNA.euka01.prob <- read.table("P2_euka01_DNA/files/P2_euka01_DNA_reads_prob_final.csv", header = T, sep = ",")
P2.DNA.euka01.motus <- read.table("P2_euka01_DNA/files/P2_euka01_DNA_motus_final.csv", header = T, sep = ",")

rownames(P2.DNA.euka01.prob) <- P2.DNA.euka01.prob$X
P2.DNA.euka01.prob <- subset(P2.DNA.euka01.prob, select = -c(1))
P2.DNA.euka01.prob <- as.data.frame(t(P2.DNA.euka01.prob))
P2.DNA.euka01.prob$id <- row.names(P2.DNA.euka01.prob)
P2.DNA.euka01.prob$id[1] <- gsub(".*(MN00722.*)", "\\1", P2.DNA.euka01.prob$id[1])

P2.DNA.euka01.motus <- P2.DNA.euka01.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P2.DNA.euka01.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P2.DNA.euka01.motus$id[1])

P2_euka01_DNA_prob_motus <- left_join(P2.DNA.euka01.motus, P2.DNA.euka01.prob, by = "id")
rm(P2.DNA.euka01.prob, P2.DNA.euka01.motus)

## P2 euka01 — mean ####
P2.DNA.euka01.mean <- read.table("P2_euka01_DNA/files/P2_euka01_DNA_reads_mean_final.csv", header = T, sep = ",")
P2.DNA.euka01.motus <- read.table("P2_euka01_DNA/files/P2_euka01_DNA_motus_final.csv", header = T, sep = ",")

rownames(P2.DNA.euka01.mean) <- P2.DNA.euka01.mean$X
P2.DNA.euka01.mean <- subset(P2.DNA.euka01.mean, select = -c(1))
P2.DNA.euka01.mean <- as.data.frame(t(P2.DNA.euka01.mean))
P2.DNA.euka01.mean$id <- row.names(P2.DNA.euka01.mean)
P2.DNA.euka01.mean$id[1] <- gsub(".*(MN00722.*)", "\\1", P2.DNA.euka01.mean$id[1])

P2.DNA.euka01.motus <- P2.DNA.euka01.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P2.DNA.euka01.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P2.DNA.euka01.motus$id[1])

P2_euka01_DNA_mean_motus <- left_join(P2.DNA.euka01.motus, P2.DNA.euka01.mean, by = "id")
rm(P2.DNA.euka01.mean, P2.DNA.euka01.motus)

## P2 euka03 — prob ####
P2.DNA.euka03.prob <- read.table("P2_euka03_DNA/files/P2_euka03_DNA_reads_prob_final.csv", header = T, sep = ",")
P2.DNA.euka03.motus <- read.table("P2_euka03_DNA/files/P2_euka03_DNA_motus_final.csv", header = T, sep = ",")

rownames(P2.DNA.euka03.prob) <- P2.DNA.euka03.prob$X
P2.DNA.euka03.prob <- subset(P2.DNA.euka03.prob, select = -c(1))
P2.DNA.euka03.prob <- as.data.frame(t(P2.DNA.euka03.prob))
P2.DNA.euka03.prob$id <- row.names(P2.DNA.euka03.prob)
P2.DNA.euka03.prob$id[1] <- gsub(".*(MN00722.*)", "\\1", P2.DNA.euka03.prob$id[1])

P2.DNA.euka03.motus <- P2.DNA.euka03.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P2.DNA.euka03.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P2.DNA.euka03.motus$id[1])

P2_euka03_DNA_prob_motus <- left_join(P2.DNA.euka03.motus, P2.DNA.euka03.prob, by = "id")
rm(P2.DNA.euka03.prob, P2.DNA.euka03.motus)

## P2 euka03 — mean ####
P2.DNA.euka03.mean <- read.table("P2_euka03_DNA/files/P2_euka03_DNA_reads_mean_final.csv", header = T, sep = ",")
P2.DNA.euka03.motus <- read.table("P2_euka03_DNA/files/P2_euka03_DNA_motus_final.csv", header = T, sep = ",")

rownames(P2.DNA.euka03.mean) <- P2.DNA.euka03.mean$X
P2.DNA.euka03.mean <- subset(P2.DNA.euka03.mean, select = -c(1))
P2.DNA.euka03.mean <- as.data.frame(t(P2.DNA.euka03.mean))
P2.DNA.euka03.mean$id <- row.names(P2.DNA.euka03.mean)
P2.DNA.euka03.mean$id[1] <- gsub(".*(MN00722.*)", "\\1", P2.DNA.euka03.mean$id[1])

P2.DNA.euka03.motus <- P2.DNA.euka03.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P2.DNA.euka03.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P2.DNA.euka03.motus$id[1])

P2_euka03_DNA_mean_motus <- left_join(P2.DNA.euka03.motus, P2.DNA.euka03.mean, by = "id")
rm(P2.DNA.euka03.mean, P2.DNA.euka03.motus)

## P2 — merge euka01 + euka03 ####
samp <- as.character(59:115)

P2_merge_prob <- align_and_merge_prob(P2_euka01_DNA_prob_motus, P2_euka03_DNA_prob_motus, samp)
P2_merge_mean <- align_and_merge_mean(P2_euka01_DNA_mean_motus, P2_euka03_DNA_mean_motus, samp)

## P2 — add taxonomy + remove neg ctrl ####
P2_prob <- as.data.frame(P2_merge_prob$matrix)
P2_prob$taxo_path <- rownames(P2_prob)
dff <- do.call(rbind, lapply(P2_prob$taxo_path, process_taxonomic_path))
P2_euka_prob_final <- merge(P2_prob, dff, by = "taxo_path", all.x = TRUE)
P2_euka_prob_final <- P2_euka_prob_final %>%
  mutate(across(where(is.numeric), as.numeric)) %>%
  select(c(1, where(~ is.numeric(.) && sum(.) > 0), 
           all_of(c("taxid", "clade", "kingdom", "phylum", "class", "order", "family", "genus", "species"))))

P2_mean <- as.data.frame(P2_merge_mean$matrix)
P2_mean$taxo_path <- rownames(P2_mean)
dff <- do.call(rbind, lapply(P2_mean$taxo_path, process_taxonomic_path))
P2_euka_mean_final <- merge(P2_mean, dff, by = "taxo_path", all.x = TRUE)
P2_euka_mean_final <- P2_euka_mean_final %>%
  mutate(across(where(is.numeric), as.numeric)) %>%
  select(c(1, where(~ is.numeric(.) && sum(.) > 0), 
           all_of(c("taxid", "clade", "kingdom", "phylum", "class", "order", "family", "genus", "species"))))

missing_prob <- setdiff(samp, colnames(P2_euka_prob_final))
missing_mean <- setdiff(samp, colnames(P2_euka_mean_final))
print(paste("P2 prob - missing (neg ctrl):", paste(missing_prob, collapse = ", ")))
print(paste("P2 mean - missing (neg ctrl):", paste(missing_mean, collapse = ", ")))

rm(P2_merge_prob, P2_merge_mean, P2_prob, P2_mean, dff, samp,
   P2_euka01_DNA_prob_motus, P2_euka01_DNA_mean_motus,
   P2_euka03_DNA_prob_motus, P2_euka03_DNA_mean_motus,
   missing_prob, missing_mean)



####### P3 ######################################
## P3 euka01 — prob ####
P3.DNA.euka01.prob <- read.table("P3_euka01_DNA/files/P3_euka01_DNA_reads_prob_final.csv", header = T, sep = ",")
P3.DNA.euka01.motus <- read.table("P3_euka01_DNA/files/P3_euka01_DNA_motus_final.csv", header = T, sep = ",")

rownames(P3.DNA.euka01.prob) <- P3.DNA.euka01.prob$X
P3.DNA.euka01.prob <- subset(P3.DNA.euka01.prob, select = -c(1))
P3.DNA.euka01.prob <- as.data.frame(t(P3.DNA.euka01.prob))
P3.DNA.euka01.prob$id <- row.names(P3.DNA.euka01.prob)
P3.DNA.euka01.prob$id[1] <- gsub(".*(MN00722.*)", "\\1", P3.DNA.euka01.prob$id[1])

P3.DNA.euka01.motus <- P3.DNA.euka01.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P3.DNA.euka01.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P3.DNA.euka01.motus$id[1])

P3_euka01_DNA_prob_motus <- left_join(P3.DNA.euka01.motus, P3.DNA.euka01.prob, by = "id")
rm(P3.DNA.euka01.prob, P3.DNA.euka01.motus)

## P3 euka01 — mean ####
P3.DNA.euka01.mean <- read.table("P3_euka01_DNA/files/P3_euka01_DNA_reads_mean_final.csv", header = T, sep = ",")
P3.DNA.euka01.motus <- read.table("P3_euka01_DNA/files/P3_euka01_DNA_motus_final.csv", header = T, sep = ",")

rownames(P3.DNA.euka01.mean) <- P3.DNA.euka01.mean$X
P3.DNA.euka01.mean <- subset(P3.DNA.euka01.mean, select = -c(1))
P3.DNA.euka01.mean <- as.data.frame(t(P3.DNA.euka01.mean))
P3.DNA.euka01.mean$id <- row.names(P3.DNA.euka01.mean)
P3.DNA.euka01.mean$id[1] <- gsub(".*(MN00722.*)", "\\1", P3.DNA.euka01.mean$id[1])

P3.DNA.euka01.motus <- P3.DNA.euka01.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P3.DNA.euka01.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P3.DNA.euka01.motus$id[1])

P3_euka01_DNA_mean_motus <- left_join(P3.DNA.euka01.motus, P3.DNA.euka01.mean, by = "id")
rm(P3.DNA.euka01.mean, P3.DNA.euka01.motus)

## P3 euka03 — prob ####
P3.DNA.euka03.prob <- read.table("P3_euka03_DNA/files/P3_euka03_DNA_reads_prob_final.csv", header = T, sep = ",")
P3.DNA.euka03.motus <- read.table("P3_euka03_DNA/files/P3_euka03_DNA_motus_final.csv", header = T, sep = ",")

rownames(P3.DNA.euka03.prob) <- P3.DNA.euka03.prob$X
P3.DNA.euka03.prob <- subset(P3.DNA.euka03.prob, select = -c(1))
P3.DNA.euka03.prob <- as.data.frame(t(P3.DNA.euka03.prob))
P3.DNA.euka03.prob$id <- row.names(P3.DNA.euka03.prob)
P3.DNA.euka03.prob$id[1] <- gsub(".*(MN00722.*)", "\\1", P3.DNA.euka03.prob$id[1])

P3.DNA.euka03.motus <- P3.DNA.euka03.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P3.DNA.euka03.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P3.DNA.euka03.motus$id[1])

P3_euka03_DNA_prob_motus <- left_join(P3.DNA.euka03.motus, P3.DNA.euka03.prob, by = "id")
rm(P3.DNA.euka03.prob, P3.DNA.euka03.motus)

## P3 euka03 — mean ####
P3.DNA.euka03.mean <- read.table("P3_euka03_DNA/files/P3_euka03_DNA_reads_mean_final.csv", header = T, sep = ",")
P3.DNA.euka03.motus <- read.table("P3_euka03_DNA/files/P3_euka03_DNA_motus_final.csv", header = T, sep = ",")

rownames(P3.DNA.euka03.mean) <- P3.DNA.euka03.mean$X
P3.DNA.euka03.mean <- subset(P3.DNA.euka03.mean, select = -c(1))
P3.DNA.euka03.mean <- as.data.frame(t(P3.DNA.euka03.mean))
P3.DNA.euka03.mean$id <- row.names(P3.DNA.euka03.mean)
P3.DNA.euka03.mean$id[1] <- gsub(".*(MN00722.*)", "\\1", P3.DNA.euka03.mean$id[1])

P3.DNA.euka03.motus <- P3.DNA.euka03.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P3.DNA.euka03.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P3.DNA.euka03.motus$id[1])

P3_euka03_DNA_mean_motus <- left_join(P3.DNA.euka03.motus, P3.DNA.euka03.mean, by = "id")
rm(P3.DNA.euka03.mean, P3.DNA.euka03.motus)

## P3 — merge euka01 + euka03 ####
samp <- as.character(117:174)

P3_merge_prob <- align_and_merge_prob(P3_euka01_DNA_prob_motus, P3_euka03_DNA_prob_motus, samp)
P3_merge_mean <- align_and_merge_mean(P3_euka01_DNA_mean_motus, P3_euka03_DNA_mean_motus, samp)

## P3 — add taxonomy + remove neg ctrl ####
P3_prob <- as.data.frame(P3_merge_prob$matrix)
P3_prob$taxo_path <- rownames(P3_prob)
dff <- do.call(rbind, lapply(P3_prob$taxo_path, process_taxonomic_path))
P3_euka_prob_final <- merge(P3_prob, dff, by = "taxo_path", all.x = TRUE)
P3_euka_prob_final <- P3_euka_prob_final %>%
  mutate(across(where(is.numeric), as.numeric)) %>%
  select(c(1, where(~ is.numeric(.) && sum(.) > 0), 
           all_of(c("taxid", "clade", "kingdom", "phylum", "class", "order", "family", "genus", "species"))))

P3_mean <- as.data.frame(P3_merge_mean$matrix)
P3_mean$taxo_path <- rownames(P3_mean)
dff <- do.call(rbind, lapply(P3_mean$taxo_path, process_taxonomic_path))
P3_euka_mean_final <- merge(P3_mean, dff, by = "taxo_path", all.x = TRUE)
P3_euka_mean_final <- P3_euka_mean_final %>%
  mutate(across(where(is.numeric), as.numeric)) %>%
  select(c(1, where(~ is.numeric(.) && sum(.) > 0), 
           all_of(c("taxid", "clade", "kingdom", "phylum", "class", "order", "family", "genus", "species"))))

missing_prob <- setdiff(samp, colnames(P3_euka_prob_final))
missing_mean <- setdiff(samp, colnames(P3_euka_mean_final))
print(paste("P3 prob - missing (neg ctrl):", paste(missing_prob, collapse = ", ")))
print(paste("P3 mean - missing (neg ctrl):", paste(missing_mean, collapse = ", ")))

rm(P3_merge_prob, P3_merge_mean, P3_prob, P3_mean, dff, samp,
   P3_euka01_DNA_prob_motus, P3_euka01_DNA_mean_motus,
   P3_euka03_DNA_prob_motus, P3_euka03_DNA_mean_motus,
   missing_prob, missing_mean)
####### P4 ######################################
## P4 euka01 — prob ####
P4.DNA.euka01.prob <- read.table("P4_euka01_DNA/files/P4_euka01_DNA_reads_prob_final.csv", header = T, sep = ",")
P4.DNA.euka01.motus <- read.table("P4_euka01_DNA/files/P4_euka01_DNA_motus_final.csv", header = T, sep = ",")

rownames(P4.DNA.euka01.prob) <- P4.DNA.euka01.prob$X
P4.DNA.euka01.prob <- subset(P4.DNA.euka01.prob, select = -c(1))
P4.DNA.euka01.prob <- as.data.frame(t(P4.DNA.euka01.prob))
P4.DNA.euka01.prob$id <- row.names(P4.DNA.euka01.prob)
P4.DNA.euka01.prob$id[1] <- gsub(".*(MN00722.*)", "\\1", P4.DNA.euka01.prob$id[1])

P4.DNA.euka01.motus <- P4.DNA.euka01.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P4.DNA.euka01.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P4.DNA.euka01.motus$id[1])

P4_euka01_DNA_prob_motus <- left_join(P4.DNA.euka01.motus, P4.DNA.euka01.prob, by = "id")
rm(P4.DNA.euka01.prob, P4.DNA.euka01.motus)

## P4 euka01 — mean ####
P4.DNA.euka01.mean <- read.table("P4_euka01_DNA/files/P4_euka01_DNA_reads_mean_final.csv", header = T, sep = ",")
P4.DNA.euka01.motus <- read.table("P4_euka01_DNA/files/P4_euka01_DNA_motus_final.csv", header = T, sep = ",")

rownames(P4.DNA.euka01.mean) <- P4.DNA.euka01.mean$X
P4.DNA.euka01.mean <- subset(P4.DNA.euka01.mean, select = -c(1))
P4.DNA.euka01.mean <- as.data.frame(t(P4.DNA.euka01.mean))
P4.DNA.euka01.mean$id <- row.names(P4.DNA.euka01.mean)
P4.DNA.euka01.mean$id[1] <- gsub(".*(MN00722.*)", "\\1", P4.DNA.euka01.mean$id[1])

P4.DNA.euka01.motus <- P4.DNA.euka01.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P4.DNA.euka01.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P4.DNA.euka01.motus$id[1])

P4_euka01_DNA_mean_motus <- left_join(P4.DNA.euka01.motus, P4.DNA.euka01.mean, by = "id")
rm(P4.DNA.euka01.mean, P4.DNA.euka01.motus)

## P4 euka03 — prob ####
P4.DNA.euka03.prob <- read.table("P4_euka03_DNA/files/P4_euka03_DNA_reads_prob_final.csv", header = T, sep = ",")
P4.DNA.euka03.motus <- read.table("P4_euka03_DNA/files/P4_euka03_DNA_motus_final.csv", header = T, sep = ",")

rownames(P4.DNA.euka03.prob) <- P4.DNA.euka03.prob$X
P4.DNA.euka03.prob <- subset(P4.DNA.euka03.prob, select = -c(1))
P4.DNA.euka03.prob <- as.data.frame(t(P4.DNA.euka03.prob))
P4.DNA.euka03.prob$id <- row.names(P4.DNA.euka03.prob)
P4.DNA.euka03.prob$id[1] <- gsub(".*(MN00722.*)", "\\1", P4.DNA.euka03.prob$id[1])

P4.DNA.euka03.motus <- P4.DNA.euka03.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P4.DNA.euka03.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P4.DNA.euka03.motus$id[1])

P4_euka03_DNA_prob_motus <- left_join(P4.DNA.euka03.motus, P4.DNA.euka03.prob, by = "id")
rm(P4.DNA.euka03.prob, P4.DNA.euka03.motus)

## P4 euka03 — mean ####
P4.DNA.euka03.mean <- read.table("P4_euka03_DNA/files/P4_euka03_DNA_reads_mean_final.csv", header = T, sep = ",")
P4.DNA.euka03.motus <- read.table("P4_euka03_DNA/files/P4_euka03_DNA_motus_final.csv", header = T, sep = ",")

rownames(P4.DNA.euka03.mean) <- P4.DNA.euka03.mean$X
P4.DNA.euka03.mean <- subset(P4.DNA.euka03.mean, select = -c(1))
P4.DNA.euka03.mean <- as.data.frame(t(P4.DNA.euka03.mean))
P4.DNA.euka03.mean$id <- row.names(P4.DNA.euka03.mean)
P4.DNA.euka03.mean$id[1] <- gsub(".*(MN00722.*)", "\\1", P4.DNA.euka03.mean$id[1])

P4.DNA.euka03.motus <- P4.DNA.euka03.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P4.DNA.euka03.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P4.DNA.euka03.motus$id[1])

P4_euka03_DNA_mean_motus <- left_join(P4.DNA.euka03.motus, P4.DNA.euka03.mean, by = "id")
rm(P4.DNA.euka03.mean, P4.DNA.euka03.motus)

## P4 — merge euka01 + euka03 ####
samp <- as.character(175:232)

P4_merge_prob <- align_and_merge_prob(P4_euka01_DNA_prob_motus, P4_euka03_DNA_prob_motus, samp)
P4_merge_mean <- align_and_merge_mean(P4_euka01_DNA_mean_motus, P4_euka03_DNA_mean_motus, samp)

## P4 — add taxonomy + remove neg ctrl ####
P4_prob <- as.data.frame(P4_merge_prob$matrix)
P4_prob$taxo_path <- rownames(P4_prob)
dff <- do.call(rbind, lapply(P4_prob$taxo_path, process_taxonomic_path))
P4_euka_prob_final <- merge(P4_prob, dff, by = "taxo_path", all.x = TRUE)
P4_euka_prob_final <- P4_euka_prob_final %>%
  mutate(across(where(is.numeric), as.numeric)) %>%
  select(c(1, where(~ is.numeric(.) && sum(.) > 0), 
           all_of(c("taxid", "clade", "kingdom", "phylum", "class", "order", "family", "genus", "species"))))

P4_mean <- as.data.frame(P4_merge_mean$matrix)
P4_mean$taxo_path <- rownames(P4_mean)
dff <- do.call(rbind, lapply(P4_mean$taxo_path, process_taxonomic_path))
P4_euka_mean_final <- merge(P4_mean, dff, by = "taxo_path", all.x = TRUE)
P4_euka_mean_final <- P4_euka_mean_final %>%
  mutate(across(where(is.numeric), as.numeric)) %>%
  select(c(1, where(~ is.numeric(.) && sum(.) > 0), 
           all_of(c("taxid", "clade", "kingdom", "phylum", "class", "order", "family", "genus", "species"))))

missing_prob <- setdiff(samp, colnames(P4_euka_prob_final))
missing_mean <- setdiff(samp, colnames(P4_euka_mean_final))
print(paste("P4 prob - missing (neg ctrl):", paste(missing_prob, collapse = ", ")))
print(paste("P4 mean - missing (neg ctrl):", paste(missing_mean, collapse = ", ")))

rm(P4_merge_prob, P4_merge_mean, P4_prob, P4_mean, dff, samp,
   P4_euka01_DNA_prob_motus, P4_euka01_DNA_mean_motus,
   P4_euka03_DNA_prob_motus, P4_euka03_DNA_mean_motus,
   missing_prob, missing_mean)


####### P5 ######################################
## P5 euka01 — prob ####
P5.DNA.euka01.prob <- read.table("P5_euka01_DNA/files/P5_euka01_DNA_reads_prob_final.csv", header = T, sep = ",")
P5.DNA.euka01.motus <- read.table("P5_euka01_DNA/files/P5_euka01_DNA_motus_final.csv", header = T, sep = ",")

rownames(P5.DNA.euka01.prob) <- P5.DNA.euka01.prob$X
P5.DNA.euka01.prob <- subset(P5.DNA.euka01.prob, select = -c(1))
P5.DNA.euka01.prob <- as.data.frame(t(P5.DNA.euka01.prob))
P5.DNA.euka01.prob$id <- row.names(P5.DNA.euka01.prob)
P5.DNA.euka01.prob$id[1] <- gsub(".*(MN00722.*)", "\\1", P5.DNA.euka01.prob$id[1])

P5.DNA.euka01.motus <- P5.DNA.euka01.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P5.DNA.euka01.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P5.DNA.euka01.motus$id[1])

P5_euka01_DNA_prob_motus <- left_join(P5.DNA.euka01.motus, P5.DNA.euka01.prob, by = "id")
rm(P5.DNA.euka01.prob, P5.DNA.euka01.motus)

## P5 euka01 — mean ####
P5.DNA.euka01.mean <- read.table("P5_euka01_DNA/files/P5_euka01_DNA_reads_mean_final.csv", header = T, sep = ",")
P5.DNA.euka01.motus <- read.table("P5_euka01_DNA/files/P5_euka01_DNA_motus_final.csv", header = T, sep = ",")

rownames(P5.DNA.euka01.mean) <- P5.DNA.euka01.mean$X
P5.DNA.euka01.mean <- subset(P5.DNA.euka01.mean, select = -c(1))
P5.DNA.euka01.mean <- as.data.frame(t(P5.DNA.euka01.mean))
P5.DNA.euka01.mean$id <- row.names(P5.DNA.euka01.mean)
P5.DNA.euka01.mean$id[1] <- gsub(".*(MN00722.*)", "\\1", P5.DNA.euka01.mean$id[1])

P5.DNA.euka01.motus <- P5.DNA.euka01.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P5.DNA.euka01.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P5.DNA.euka01.motus$id[1])

P5_euka01_DNA_mean_motus <- left_join(P5.DNA.euka01.motus, P5.DNA.euka01.mean, by = "id")
rm(P5.DNA.euka01.mean, P5.DNA.euka01.motus)

## P5 euka03 — prob ####
P5.DNA.euka03.prob <- read.table("P5_euka03_DNA/files/P5_euka03_DNA_reads_prob_final.csv", header = T, sep = ",")
P5.DNA.euka03.motus <- read.table("P5_euka03_DNA/files/P5_euka03_DNA_motus_final.csv", header = T, sep = ",")

rownames(P5.DNA.euka03.prob) <- P5.DNA.euka03.prob$X
P5.DNA.euka03.prob <- subset(P5.DNA.euka03.prob, select = -c(1))
P5.DNA.euka03.prob <- as.data.frame(t(P5.DNA.euka03.prob))
P5.DNA.euka03.prob$id <- row.names(P5.DNA.euka03.prob)
P5.DNA.euka03.prob$id[1] <- gsub(".*(MN00722.*)", "\\1", P5.DNA.euka03.prob$id[1])

P5.DNA.euka03.motus <- P5.DNA.euka03.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P5.DNA.euka03.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P5.DNA.euka03.motus$id[1])

P5_euka03_DNA_prob_motus <- left_join(P5.DNA.euka03.motus, P5.DNA.euka03.prob, by = "id")
rm(P5.DNA.euka03.prob, P5.DNA.euka03.motus)

## P5 euka03 — mean ####
P5.DNA.euka03.mean <- read.table("P5_euka03_DNA/files/P5_euka03_DNA_reads_mean_final.csv", header = T, sep = ",")
P5.DNA.euka03.motus <- read.table("P5_euka03_DNA/files/P5_euka03_DNA_motus_final.csv", header = T, sep = ",")

rownames(P5.DNA.euka03.mean) <- P5.DNA.euka03.mean$X
P5.DNA.euka03.mean <- subset(P5.DNA.euka03.mean, select = -c(1))
P5.DNA.euka03.mean <- as.data.frame(t(P5.DNA.euka03.mean))
P5.DNA.euka03.mean$id <- row.names(P5.DNA.euka03.mean)
P5.DNA.euka03.mean$id[1] <- gsub(".*(MN00722.*)", "\\1", P5.DNA.euka03.mean$id[1])

P5.DNA.euka03.motus <- P5.DNA.euka03.motus %>%
  mutate(id = X %>%
           gsub(":", ".", .) %>%
           gsub("-", ".", .) %>%
           gsub("\\[", ".", .) %>%
           gsub("\\]", ".", .))
P5.DNA.euka03.motus$id[1] <- gsub(".*(MN00722.*)", "\\1", P5.DNA.euka03.motus$id[1])

P5_euka03_DNA_mean_motus <- left_join(P5.DNA.euka03.motus, P5.DNA.euka03.mean, by = "id")
rm(P5.DNA.euka03.mean, P5.DNA.euka03.motus)

## P5 — merge euka01 + euka03 ####
samp <- as.character(234:289)

P5_merge_prob <- align_and_merge_prob(P5_euka01_DNA_prob_motus, P5_euka03_DNA_prob_motus, samp)
P5_merge_mean <- align_and_merge_mean(P5_euka01_DNA_mean_motus, P5_euka03_DNA_mean_motus, samp)

## P5 — add taxonomy + remove neg ctrl ####
P5_prob <- as.data.frame(P5_merge_prob$matrix)
P5_prob$taxo_path <- rownames(P5_prob)
dff <- do.call(rbind, lapply(P5_prob$taxo_path, process_taxonomic_path))
P5_euka_prob_final <- merge(P5_prob, dff, by = "taxo_path", all.x = TRUE)
P5_euka_prob_final <- P5_euka_prob_final %>%
  mutate(across(where(is.numeric), as.numeric)) %>%
  select(c(1, where(~ is.numeric(.) && sum(.) > 0), 
           all_of(c("taxid", "clade", "kingdom", "phylum", "class", "order", "family", "genus", "species"))))

P5_mean <- as.data.frame(P5_merge_mean$matrix)
P5_mean$taxo_path <- rownames(P5_mean)
dff <- do.call(rbind, lapply(P5_mean$taxo_path, process_taxonomic_path))
P5_euka_mean_final <- merge(P5_mean, dff, by = "taxo_path", all.x = TRUE)
P5_euka_mean_final <- P5_euka_mean_final %>%
  mutate(across(where(is.numeric), as.numeric)) %>%
  select(c(1, where(~ is.numeric(.) && sum(.) > 0), 
           all_of(c("taxid", "clade", "kingdom", "phylum", "class", "order", "family", "genus", "species"))))

missing_prob <- setdiff(samp, colnames(P5_euka_prob_final))
missing_mean <- setdiff(samp, colnames(P5_euka_mean_final))
print(paste("P5 prob - missing (neg ctrl):", paste(missing_prob, collapse = ", ")))
print(paste("P5 mean - missing (neg ctrl):", paste(missing_mean, collapse = ", ")))

rm(P5_merge_prob, P5_merge_mean, P5_prob, P5_mean, dff, samp,
   P5_euka01_DNA_prob_motus, P5_euka01_DNA_mean_motus,
   P5_euka03_DNA_prob_motus, P5_euka03_DNA_mean_motus,
   missing_prob, missing_mean)

# 5. Merging P1-P5 ####

merge_with_zeros_and_combine <- function(x, y) {
  merged <- merge(x, y, by = "taxo_path", all = TRUE)
  
  for (rank in c("taxid", "clade", "kingdom", "phylum", "class", "order", "family", "genus", "species")) {
    merged[[rank]] <- ifelse(is.na(merged[[paste0(rank, ".x")]]),
                             merged[[paste0(rank, ".y")]],
                             merged[[paste0(rank, ".x")]])
  }
  
  merged <- merged[, !grepl("\\.x$|\\.y$", names(merged))]
  
  taxo_columns <- c("taxo_path", "taxid", "clade", "kingdom", "phylum", "class", "order", "family", "genus", "species")
  sample_columns <- setdiff(names(merged), taxo_columns)
  merged[sample_columns][is.na(merged[sample_columns])] <- 0
  
  return(merged)
}

## Merge prob dataset 

datasets_prob <- list(P1_euka_prob_final, P2_euka_prob_final, P3_euka_prob_final,
                      P4_euka_prob_final, P5_euka_prob_final)
merged_prob <- Reduce(merge_with_zeros_and_combine, datasets_prob)

## Merge mean dataset 

datasets_mean <- list(P1_euka_mean_final, P2_euka_mean_final, P3_euka_mean_final,
                      P4_euka_mean_final, P5_euka_mean_final)
merged_mean <- Reduce(merge_with_zeros_and_combine, datasets_mean)

## Quick check 
dim(merged_prob)
dim(merged_mean)

rm(datasets_prob, datasets_mean,
   P1_euka_prob_final, P2_euka_prob_final, P3_euka_prob_final, P4_euka_prob_final, P5_euka_prob_final,
   P1_euka_mean_final, P2_euka_mean_final, P3_euka_mean_final, P4_euka_mean_final, P5_euka_mean_final)

# 6. 
# 6. Biological replicates check ####
library(vegan)

samples_pla <- read.csv("../sample_names.csv", sep = ";", header = T)

# Identify biological replicates (samples with B/O/R suffix)
bio_reps <- samples_pla %>%
  filter(grepl("0\\.45[BOR]", Samples_names)) %>%
  mutate(Lake_Month = gsub("_0\\.45[BOR]_", "_", Samples_names) %>%
           gsub("L(\\d+)_(.*)", "L\\1_\\2", .))

# Get numeric IDs for B/O/R samples
bio_rep_ids <- as.character(bio_reps$X)

# Function to compute pairwise Jaccard between replicates
compute_jaccard_reps <- function(merged_df, bio_rep_ids, bio_reps) {
  # Extract only B/O/R sample columns
  sample_cols <- intersect(bio_rep_ids, colnames(merged_df))
  mat <- merged_df[, sample_cols]
  mat <- apply(mat, 2, as.numeric)
  rownames(mat) <- merged_df$taxo_path
  
  # Compute pairwise Jaccard per lake-month group
  results <- list()
  for (lm in unique(bio_reps$Lake_Month)) {
    ids <- as.character(bio_reps$X[bio_reps$Lake_Month == lm])
    ids <- intersect(ids, colnames(mat))
    if (length(ids) < 2) next
    
    sub_mat <- t(mat[, ids])
    d <- vegdist(sub_mat, method = "jaccard", binary = TRUE)
    
    pairs <- combn(ids, 2, simplify = FALSE)
    d_mat <- as.matrix(d)
    for (p in pairs) {
      results[[length(results) + 1]] <- data.frame(
        Lake_Month = lm,
        rep1 = p[1], rep2 = p[2],
        Jaccard = d_mat[p[1], p[2]]
      )
    }
  }
  do.call(rbind, results)
}

dissim_prob <- compute_jaccard_reps(merged_prob, bio_rep_ids, bio_reps)
dissim_mean <- compute_jaccard_reps(merged_mean, bio_rep_ids, bio_reps)

## 6.1 Summary stats ####
summary(dissim_prob$Jaccard)
summary(dissim_mean$Jaccard)


samples_info <- read.csv("../Samples_info_Planaqua.csv", sep = ";", header = T, encoding = "latin1")

bio_reps <- bio_reps %>%
  mutate(Lake_ID = gsub("_.*", "", Lake_Month))

bio_reps <- bio_reps %>%
  left_join(samples_info %>% select(Samples_ID, Treatment) %>% distinct(),
            by = c("Samples_names" = "Samples_ID")) %>%
  mutate(
    Predator  = if_else(Treatment %in% c("P", "NP"), 1, 0),
    Nutrients = if_else(Treatment %in% c("NP", "N"), 1, 0),
    Treatment_combo = case_when(
      Predator == 0 & Nutrients == 0 ~ "Pred-/Nutr-",
      Predator == 0 & Nutrients == 1 ~ "Pred-/Nutr+",
      Predator == 1 & Nutrients == 0 ~ "Pred+/Nutr-",
      Predator == 1 & Nutrients == 1 ~ "Pred+/Nutr+"
    )
  )


bio_reps <- bio_reps %>%
  mutate(Collection_month = case_when(
    Month == "April" & Year == 2022 ~ "April22",
    Month == "May"   & Year == 2022 ~ "May22",
    Month == "June"  & Year == 2022 ~ "June22",
    Month == "July"  & Year == 2022 ~ "July22",
    Month == "August"   & Year == 2022 ~ "Aug22",
    Month == "September"  & Year == 2022 ~ "Sept22",
    Month == "October"   & Year == 2022 ~ "Oct22",
    Month == "November"   & Year == 2022 ~ "Nov22",
    Month == "December"   & Year == 2022 ~ "Dec22",
    Month == "January"  & Year == 2023 ~ "Jan23",
    Month == "February"   & Year == 2023 ~ "Feb23",
    Month == "March" & Year == 2023 ~ "March23",
    Month == "April" & Year == 2023 ~ "Apr23"
  ))

head(bio_reps)

# Join metadata to dissimilarity results
lake_month_meta <- bio_reps %>%
  select(Lake_Month, Lake_ID, Collection_month, Treatment_combo) %>%
  distinct()

dissim_prob <- dissim_prob %>%
  left_join(lake_month_meta, by = "Lake_Month")

dissim_mean <- dissim_mean %>%
  left_join(lake_month_meta, by = "Lake_Month")

# Summary per lake-month
lm_summary_prob <- dissim_prob %>%
  group_by(Lake_Month, Lake_ID, Collection_month, Treatment_combo) %>%
  summarise(mean_jaccard = mean(Jaccard), .groups = "drop")

lm_summary_mean <- dissim_mean %>%
  group_by(Lake_Month, Lake_ID, Collection_month, Treatment_combo) %>%
  summarise(mean_jaccard = mean(Jaccard), .groups = "drop")


# Month order
month_order <- c("April22", "May22", "June22", "July22", "Aug22", "Sept22",
                 "Oct22", "Nov22", "Dec22", "Jan23", "Feb23", "March23", "Apr23")

lm_summary_prob$Collection_month <- factor(lm_summary_prob$Collection_month, levels = month_order)
lm_summary_mean$Collection_month <- factor(lm_summary_mean$Collection_month, levels = month_order)

## 6.2 Figure — by treatment ####
fig_biorep_treatment <- bind_rows(
  lm_summary_prob %>% mutate(criterion = "Prob >= 2/3"),
  lm_summary_mean %>% mutate(criterion = "Mean > 0")
) %>%
  ggplot(aes(x = Treatment_combo, y = mean_jaccard, fill = Treatment_combo)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 2) +
  facet_wrap(~criterion) +
  scale_fill_brewer(palette = "Set2") +
  labs(x = "", y = "Mean Jaccard Dissimilarity") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1))

## 6.3 Figure — by month ####
fig_biorep_month <- bind_rows(
  lm_summary_prob %>% mutate(criterion = "Prob >= 2/3"),
  lm_summary_mean %>% mutate(criterion = "Mean > 0")
) %>%
  ggplot(aes(x = Collection_month, y = mean_jaccard, fill = criterion)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 2) +
  scale_fill_manual(values = c("Prob >= 2/3" = "#E69F00", "Mean > 0" = "#56B4E9")) +
  labs(x = "", y = "Mean Jaccard Dissimilarity", fill = "") +
  theme_minimal() +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 45, hjust = 1))

fig_biorep_treatment
fig_biorep_month

# 7. Merging field replicates ####

samples_pla <- read.csv("../sample_names.csv", sep = ";", header = T)

simplify_name <- function(sample_name) {
  parts <- unlist(strsplit(sample_name, "_"))
  paste(parts[1], parts[length(parts)], sep = "_")
}

simplified_names <- sapply(samples_pla$Samples_names, simplify_name)
sample_mapping <- data.frame(Sample_ID = samples_pla$X, 
                             Simplified_Name = simplified_names)

## 7.1 Merge biological replicates — prob dataset ####
pa_prob <- merged_prob

for (simplified_name in unique(sample_mapping$Simplified_Name)) {
  sample_ids <- sample_mapping$Sample_ID[sample_mapping$Simplified_Name == simplified_name]
  replicate_cols <- as.character(sample_ids[sample_ids %in% colnames(pa_prob)])
  
  if (length(replicate_cols) > 1) {
    pa_prob[[simplified_name]] <- apply(pa_prob[, replicate_cols], 1, function(x) {
      if (sum(x > 0) >= 1) 1 else 0
    })
  } else if (length(replicate_cols) == 1) {
    pa_prob[[simplified_name]] <- pa_prob[[replicate_cols]]
  }
}

## 7.2 Merge biological replicates — mean dataset ####
pa_mean <- merged_mean

for (simplified_name in unique(sample_mapping$Simplified_Name)) {
  sample_ids <- sample_mapping$Sample_ID[sample_mapping$Simplified_Name == simplified_name]
  replicate_cols <- as.character(sample_ids[sample_ids %in% colnames(pa_mean)])
  
  if (length(replicate_cols) > 1) {
    pa_mean[[simplified_name]] <- apply(pa_mean[, replicate_cols], 1, function(x) {
      if (sum(x > 0) >= 1) 1 else 0
    })
  } else if (length(replicate_cols) == 1) {
    pa_mean[[simplified_name]] <- pa_mean[[replicate_cols]]
  }
}

## 7.3 Extract final columns (simplified names only) ####
simplified_cols <- unique(sample_mapping$Simplified_Name)
tax_cols <- c("taxo_path", "taxid", "clade", "kingdom", "phylum", 
              "class", "order", "family", "genus", "species")

pa_prob_final <- pa_prob[, c(tax_cols, simplified_cols[simplified_cols %in% colnames(pa_prob)])]
pa_mean_final <- pa_mean[, c(tax_cols, simplified_cols[simplified_cols %in% colnames(pa_mean)])]

## Quick check
dim(pa_prob_final)
dim(pa_mean_final)

rm(pa_prob, pa_mean, merged_prob, merged_mean)
# 8. Comparison between prob vs mean datasets ####

tax_cols <- c("taxo_path", "taxid", "clade", "kingdom", "phylum",
              "class", "order", "family", "genus", "species")
sample_cols <- colnames(pa_prob_final)[!colnames(pa_prob_final) %in% tax_cols]

# Total MOTUs detected in at least one sample
n_motus_prob <- sum(rowSums(pa_prob_final[, sample_cols]) > 0)
n_motus_mean <- sum(rowSums(pa_mean_final[, sample_cols]) > 0)

cat("MOTUs detected in at least 1 sample - prob:", n_motus_prob, "\n")
cat("MOTUs detected in at least 1 sample - mean:", n_motus_mean, "\n")

# Mean richness per sample
richness_prob <- colSums(pa_prob_final[, sample_cols])
richness_mean <- colSums(pa_mean_final[, sample_cols])

cat("Mean richness per sample - prob:", round(mean(richness_prob), 1), "\n")
cat("Mean richness per sample - mean:", round(mean(richness_mean), 1), "\n")

# MOTUs lost with prob criterion vs mean
motus_only_mean <- sum(rowSums(pa_mean_final[, sample_cols]) > 0 & 
                         rowSums(pa_prob_final[, sample_cols]) == 0)
cat("MOTUs present in mean but absent in prob:", motus_only_mean, "\n")


## Scatter plot richness prob vs mean ####
richness_df <- data.frame(
  sample = sample_cols,
  richness_prob = as.numeric(richness_prob),
  richness_mean = as.numeric(richness_mean)
)

fig_richness_comparison <- ggplot(richness_df, aes(x = richness_mean, y = richness_prob)) +
  geom_point(alpha = 0.6, color = "#2D7D8E", size = 2) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
  geom_smooth(method = "lm", color = "#E85D04", se = TRUE, linewidth = 1) +
  labs(x = "MOTU richness (mean > 0)",
       y = "MOTU richness (prob >= 2/3)",
       title = "Richness comparison between criteria") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

fig_richness_comparison

## MOTUs lost per phylum ####
lost_motus <- pa_mean_final %>%
  filter(rowSums(across(all_of(sample_cols))) > 0 &
           rowSums(pa_prob_final[, sample_cols]) == 0) %>%
  filter(!is.na(phylum) & phylum != "NA") %>%
  group_by(phylum) %>%
  summarise(n_lost = n()) %>%
  arrange(desc(n_lost))

fig_lost_phylum <- ggplot(lost_motus, 
                          aes(x = reorder(phylum, n_lost), y = n_lost)) +
  geom_bar(stat = "identity", fill = "#E85D04") +
  geom_text(aes(label = n_lost), hjust = -0.1, size = 3) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "", y = "Number of MOTUs lost",
       title = "MOTUs present in mean > 0 but absent in prob >= 2/3") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

fig_lost_phylum


###### EXPORT FINAL DATASETS ##############################

## Filter aquatic taxa using verified taxonomy ####
taxo_list <- read.csv("../final_datasets/FINAL_TAXONOMIC_LIST_GIBIF_WoRMs_aqua_verified.csv",
                      header = TRUE, sep = ";")

pa_prob_final <- pa_prob_final %>%
  inner_join(taxo_list %>% select(taxo_path, aquatic), by = "taxo_path") %>%
  filter(aquatic == 1) %>%
  select(-aquatic)

pa_mean_final <- pa_mean_final %>%
  inner_join(taxo_list %>% select(taxo_path, aquatic), by = "taxo_path") %>%
  filter(aquatic == 1) %>%
  select(-aquatic)

## Filter Monthly samples only ####
sample_names <- read.csv("../sample_names.csv", sep = ";", header = T)

monthly_samples <- sample_names %>%
  filter(grepl("^L", Samples_names)) %>%
  mutate(Simplified_Name = sapply(Samples_names, simplify_name)) %>%
  pull(Simplified_Name) %>%
  unique()

pa_prob_final <- pa_prob_final %>%
  select(all_of(tax_cols), any_of(monthly_samples))

pa_mean_final <- pa_mean_final %>%
  select(all_of(tax_cols), any_of(monthly_samples))

## Final check ####
cat("prob dataset:", nrow(pa_prob_final), "MOTUs x", 
    ncol(pa_prob_final) - length(tax_cols), "samples\n")
cat("mean dataset:", nrow(pa_mean_final), "MOTUs x",
    ncol(pa_mean_final) - length(tax_cols), "samples\n")

## Export ####
write.csv(pa_prob_final, 
          "../final_datasets/pres_abs_prob_mergedrep_euka_DNA.csv", 
          row.names = FALSE)

write.csv(pa_mean_final, 
          "../final_datasets/pres_abs_mean_mergedrep_euka_DNA.csv", 
          row.names = FALSE)
