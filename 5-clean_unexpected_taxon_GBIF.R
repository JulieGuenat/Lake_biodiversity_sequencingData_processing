############################################################
######## Taxonomic check in Nemours region #################
########         Julie Guenat              #################
###########################################################

#When we are using eDNA, it ifspossible that we retrieve some taxon that are not present 
# in the area. It is important to remove it to be able to analyse the biodiversity 
#expected in the area. 

# 1.  set directory path ####
setwd("C:/Users/jguenat/OneDrive - Université de Lausanne/PhD_Analyses/Cleaning_data/")


#2. load Packages ####

library(tidyverse)
library(rgbif)
library(dplyr)
library(httr)
library(jsonlite)
library(rnaturalearth)
library(sp)

# 3. Load your dataset of taxa ####

euka_dna<-read.csv("final_datasets/list_sp_euka_DNA.csv", header=T, sep=";")
euka_dna<-euka_dna[-2]
euka_cdna<-read.csv("final_datasets/list_sp_euka_cDNA.csv", header=T, sep=";")
euka_cdna<-euka_cdna[-2]

data <- full_join(euka_cdna, euka_dna, by = c("taxo_path", "clade", "kingdom", "phylum", "class", "order", "family", "genus", "species"))

#write.csv(data, "final_datasets/list_sp_euka_DNA&cDNA.csv", row.names = F)

#I extracted the whole list of taxa to be able to rename them according to the GIBIF 
#Nomenclature, so that I have a coherent nomenclature throughout the taxon. 

# 4. Load modified list of taxon based on GIBIF nomencalture #####
#I've tried to define the lowest taxonomic level for each of the lines so that I could
#look into the occurences dataset of GIBIF to exclude some of the taxon. 
#However, since the database of GIBIF is not complete, I cannot use that. 

data_gibif<-read.csv("final_datasets/list_sp_euka_DNA&cDNA_GIBIF_Nomenclature.csv", header=T, sep=";")

# 5. create phylum dataset ####
#So What I've done instead is to extract the phylum and then I've checked manually 
#if the phylum where only marin, or present in freshwater. 

phylum <- unique(data_gibif$phylum)
phylum<- as.data.frame(phylum)

#write.csv(phylum, "final_datasets/phylum_list.csv", row.names = F)

#6. Bigyra #####
#This is a phylum of microscopic eukaryota, we'll consider them as aquatic and terrestrial

a.bigyra <- data_gibif %>% filter(phylum == "Bigyra")
a.bigyra <- a.bigyra %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#7. Cercozoa #####
#Cercozoa (now synonymised with Filosa)[2] is a phylum of diverse single-celled eukaryotes

b.cercozoa<-data_gibif %>% filter(phylum == "Cercozoa")

#since there is missing taxo info, I'll export it and add manually the taxo path with WoRMs
#write.csv(b.cercozoa, "final_datasets/cercozoa_list.csv", row.names = F)

b.cercozoa<- read.csv("final_datasets/cercozoa_list.csv", sep=";")

#8. Choanozoa #####
#Choanozoa is a clade of opisthokont eukaryotes consisting of the choanoflagellates (Choanoflagellatea) and the animals (Animalia, Metazoa).

c.choanozoa <- data_gibif %>% filter(phylum=="Choanozoa")
c.choanozoa <- c.choanozoa %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#9. Ciliophora ####
#phylum regroupant les eucaryotes unicellulaires caractérisés par la présence de cils vibratiles.

d.ciliophora <- data_gibif %>% filter(phylum=="Ciliophora")
d.ciliophora <- d.ciliophora %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#10. Cryptophyta ####
#des organismes vivants unicellulaires, photosynthétiques pour la plupart.

e.cryptophyta <- data_gibif %>% filter(phylum=="Cryptophyta")
e.cryptophyta <- e.cryptophyta %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#11. Haptophyta ####
#algues unicellulaires

f.Haptophyta <- data_gibif %>% filter(phylum=="Haptophyta")
f.Haptophyta <- f.Haptophyta %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#12. Heliozoa ####
#des organismes vivants unicellulaires hétérotrophes nucléés

g.Heliozoa <- data_gibif %>% filter(phylum=="Heliozoa")
g.Heliozoa <- g.Heliozoa %>% mutate(aquatic="1") %>% mutate(terrestrial="0")

#13. Myzozoa
# protists 

h.Myzozoa <- data_gibif %>% filter(phylum == "Myzozoa")
h.Myzozoa <- h.Myzozoa %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#11. Ochrophyta ####
#this is the braun algae

i.ochrophyta<-data_gibif %>% filter(phylum=="Ochrophyta")
#write.csv(braunalg, "final_datasets/braunalgae.csv", row.names = F)

#I've checked the taxon manually in the data base, to check wether the taxon where marin 
#or not. 

i.ochrophyta <- read.csv("final_datasets/i.ochrophyta.csv", sep=";")

#I've removed no taxon. 

#12. Oomycota ####
#organismes eucaryotes unicellulaires ou pluricellulaires Hétérocontes non photosynthétiques, également connus sous les noms de Pseudofungi 

j.oomycota <- data_gibif %>% filter(phylum == "Oomycota")
j.oomycota <- j.oomycota %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#13. Fungi ####

k.fungi<-data_gibif %>% filter(kingdom=="Fungi")
#write.csv(fungi, "final_datasets/fungi_list.csv", row.names = F) 

#I've check on WoRMS and GIBIF if the taxon are terrestrial, or aquatic. 
k.fungi <- read.csv("final_datasets/Champi.csv", header = T, sep=";")
k.fungi<-k.fungi[,-12]

#14. Annelida ####

l.annelida<- data_gibif %>% filter(phylum == "Annelida")
l.annelida <- l.annelida %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#15. Arthropoda ####

#then I need to check within the arthropods what is supposed to be present in the area
#or not. Remove them and add if the are aquatic or terrestrials. 

m.arthropods<- data_gibif %>% filter(phylum == "Arthropoda")
#write.csv(arthropods, "final_datasets/arthropods_list.csv", row.names = F)

#Need to remove order = "Phasmatodea" because corrsponds to the ctrl + &
# remove species ="Austropallene cornigera"

m.arthropods <- read.csv("final_datasets/arthropods_list.csv", header = T, sep = ";")

which(m.arthropods$order=="Phasmatodea")

m.arthropods<-m.arthropods[-81,]

which(m.arthropods$species=="Austropallene cornigera")
m.arthropods<-m.arthropods[-91,]

#16. Bryozoa ####

n.bryozoa<- data_gibif %>% filter(phylum == "Bryozoa")
n.bryozoa$order<-"Plumatellida"

n.bryozoa <- n.bryozoa %>% mutate(aquatic="1") %>% mutate(terrestrial="0")

#17. Chordata taxon ####
#I need to have a look at the Chordata so that I can remove the Taxon that I know that are not
# present in the area.
o.chordata<-data_gibif %>% filter(phylum=="Chordata")

#write.csv(chordata, "final_datasets/chordata_list.csv", row.names = F)

#I have only Actinopteri, Mammalia and amphibia
#I'll remove all the fishes since we know that we have only rutilus rutilus in all the lakes and 
# perca fluviatilis in the lakes with predators. 
#I'll add their presences manually once all the data are combined. 

# Regarding the mammalia I remove them all since we know that none are aquatic in this area.

#I also remove the clades= "Archelosauria", "Euteleostomi", "Gnathostomata"

o.chordata <- o.chordata %>%
  filter(class=="Amphibia")
o.chordata <- o.chordata %>% mutate(aquatic="1") %>% mutate(terrestrial="1")


#18. Cnidaria ####
p.Cnidaria<-data_gibif %>% filter(phylum=="Cnidaria")
p.Cnidaria<-p.Cnidaria %>% mutate(aquatic="1") %>% mutate(terrestrial="0")


#19. Removing Ctenophora ####
#With that I determined that the phylum Ctnetophora is a only marine phylum. 
#I can now remove it from the dataset. 
data_ctenophora_rm<-data_gibif %>% filter(phylum == "Ctenophora")

#1. taxon removed.

#20. Gastrotricha ####

q.Gastrotricha <- data_gibif %>% filter(phylum == "Gastrotricha")
q.Gastrotricha <- q.Gastrotricha %>% mutate(aquatic="1") %>% mutate(terrestrial="0")

#21. Mollusca ####

r.mollusca <- data_gibif %>% filter(phylum == "Mollusca")

#marin taxon
which(r.mollusca$family=="Aplysiidae")
r.mollusca <- r.mollusca[-1,]

r.mollusca <- r.mollusca %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#22. Nematoda ####

s.Nematoda <- data_gibif %>% filter(phylum == "Nematoda")
s.Nematoda <- s.Nematoda %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#23. Platyhelminthes ####

t.Platyhelminthes <- data_gibif %>% filter(phylum == "Platyhelminthes")
t.Platyhelminthes <- t.Platyhelminthes %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#24. Porifera ####

u.Porifera <- data_gibif %>% filter(phylum == "Porifera")
u.Porifera <- u.Porifera %>% mutate(aquatic="1") %>% mutate(terrestrial="0")

#25. Rotifera ####

v.Rotifera <- data_gibif %>% filter(phylum == "Rotifera")
v.Rotifera <- v.Rotifera %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#26. Tardigrada ####

w.Tardigrada <- data_gibif %>% filter(phylum == "Tardigrada")
w.Tardigrada <- w.Tardigrada %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#27. Nebulidia ####
#don't even know what this is! 

x.Nebulidia <- data_gibif %>% filter(phylum == "Nebulidia")
x.Nebulidia <- x.Nebulidia %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#28. Amoebozoa ####

y.Amoebozoa <- data_gibif %>% filter(phylum == "Amoebozoa")

which(y.Amoebozoa$family == "Vannellidae")
y.Amoebozoa$order[c(3:8)]<- "Vannellida"

y.Amoebozoa <- y.Amoebozoa %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#29. Endomyxa ####

z.endomyxa <- data_gibif %>% filter(phylum == "Endomyxa")
z.endomyxa <- z.endomyxa %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#30. Euglenozoa ####

za.Euglenozoa<- data_gibif %>% filter(phylum =="Euglenozoa")
za.Euglenozoa <- za.Euglenozoa %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#31. Hemimastigophora ####
#don't know what it is. 

zb.Hemimastigophora <- data_gibif %>% filter(phylum == "Hemimastigophora")
zb.Hemimastigophora <- zb.Hemimastigophora %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#32. Heterolobosea ####

zc.Heterolobosea <- data_gibif %>% filter(phylum == "Heterolobosea")
zc.Heterolobosea <- zc.Heterolobosea %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#33. Loukozoa ####

zd.Loukozoa <- data_gibif %>% filter(phylum =="Loukozoa")
zd.Loukozoa <- zd.Loukozoa %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#34 Metamonada ####

ze.Metamonada <- data_gibif %>% filter(phylum =="Metamonada")
ze.Metamonada <- ze.Metamonada %>% mutate(aquatic="1") %>% mutate(terrestrial="0")

#35. Microsporidia ####

zf.Microsporidia <- data_gibif %>% filter(phylum == "Microsporidia")
zf.Microsporidia <- zf.Microsporidia %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#36. Mycetozoa ####

zg.Mycetozoa <- data_gibif %>% filter(phylum == "Mycetozoa")
zg.Mycetozoa <- zg.Mycetozoa %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#37. Nibbleridia ####

zh.Nibbleridia <- data_gibif %>% filter(phylum =="Nibbleridia")
zh.Nibbleridia <- zh.Nibbleridia %>% mutate(aquatic="1") %>% mutate(terrestrial="1") 

#38. Sarcomastigophora ####

zi.Sarcomastigophora <- data_gibif %>% filter(phylum == "Sarcomastigophora")
zi.Sarcomastigophora <- zi.Sarcomastigophora %>% mutate(aquatic="1") %>% mutate(terrestrial="1")

#39. Sulcozoa ####

zj.Sulcozoa <- data_gibif %>% filter(phylum =="Sulcozoa")
zj.Sulcozoa <- zj.Sulcozoa %>% mutate(aquatic="1") %>% mutate(terrestrial="0")

#40. Viridiplantae ####
#Viridiplantae == phylum = Chlorophyta, Rodophyta and Streptophyta. 

zk.plants <- data_gibif %>% filter(kingdom=="Viridiplantae")
#write.csv(plants, "final_datasets/viridiplantae_list.csv", row.names = F) 

#Regarding the plants: we need to remove the family == "Chloropicaceae", "Prasinococcus", 
#because it is a marine family of green algea. 

zk.plants <- read.csv("final_datasets/viridiplantae_list.csv", header=T, sep=";")
which(zk.plants$family=="Chloropicaceae")
which(zk.plants$genus=="Prasinococcus")

zk.plants<-zk.plants[-c(68, 69, 78),]

#41. Join all the info together ####

datasets<- list(a.bigyra, b.cercozoa, c.choanozoa, d.ciliophora, e.cryptophyta, f.Haptophyta,
          g.Heliozoa, h.Myzozoa, i.ochrophyta, j.oomycota, k.fungi, l.annelida, m.arthropods, 
          n.bryozoa, o.chordata, p.Cnidaria, q.Gastrotricha, r.mollusca, s.Nematoda, t.Platyhelminthes,
          u.Porifera, v.Rotifera, w.Tardigrada, x.Nebulidia, y.Amoebozoa, z.endomyxa, za.Euglenozoa, 
          zb.Hemimastigophora, zc.Heterolobosea, zd.Loukozoa, ze.Metamonada, zf.Microsporidia, 
          zg.Mycetozoa, zh.Nibbleridia, zi.Sarcomastigophora, zj.Sulcozoa, zk.plants)

final_taxo_list <- do.call(rbind, datasets)
write.csv(final_taxo_list, "final_datasets/FINAL_TAXONOMIC_LIST_GIBIF_WoRMs_aqua_verified.csv", row.names = F)

rm(a.bigyra, b.cercozoa, c.choanozoa, d.ciliophora, e.cryptophyta, f.Haptophyta,
   g.Heliozoa, h.Myzozoa, i.ochrophyta, j.oomycota, k.fungi, l.annelida, m.arthropods, 
   n.bryozoa, o.chordata, p.Cnidaria, q.Gastrotricha, r.mollusca, s.Nematoda, t.Platyhelminthes,
   u.Porifera, v.Rotifera, w.Tardigrada, x.Nebulidia, y.Amoebozoa, z.endomyxa, za.Euglenozoa, 
   zb.Hemimastigophora, zc.Heterolobosea, zd.Loukozoa, ze.Metamonada, zf.Microsporidia, 
   zg.Mycetozoa, zh.Nibbleridia, zi.Sarcomastigophora, zj.Sulcozoa, zk.plants)

# 42. Binding with DNA & cDNA datasets ####
taxo_list<- read.csv("final_datasets/FINAL_TAXONOMIC_LIST_GIBIF_WoRMs_aqua_verified.csv", header = T, sep=";")

#DNA 
euka_DNA<- read.csv("final_datasets/pres_abs_mergedrep_euka_DNA.csv", header=T)
euka_DNA2<-euka_DNA %>% select(-clade, -kingdom, -phylum, -class, -order, -family, -genus, -species)
euka_DNA_final<-inner_join(euka_DNA2, taxo_list, by="taxo_path")

#remove useless columns: 
euka_DNA_final<- euka_DNA_final[,-c(1:2,188)]

#reorder the columns:
euka_DNA_final <- euka_DNA_final %>% select(186:194, everything())

write.csv(euka_DNA_final, "final_datasets/1.0.Euka_DNA_Taxo_verified_pres_abs.csv", row.names = F)

# Adding Rutilus rutilus in all the lakes. 
# Identify all sample columns (those starting with "L")
sample_cols_monthly <- grep("^L", colnames(euka_DNA_final), value = TRUE)
sample_cols_daily <- grep("^T", colnames(euka_DNA_final), value = TRUE)

# Create the first species row
species1 <- euka_DNA_final[1, ] # Copy structure of an existing row
species1[,] <- NA                # Clear all values
species1$kingdom <- "Metazoa"
species1$phylum <- "Chordata"
species1$class <- "Actinopteri"
species1$order <- "Cypriniformes"
species1$family <- "Cyprinidae"
species1$genus <- "Rutilus"
species1$species <- "Rutilus rutilus"
species1$aquatic <- "1"
species1$terrestrial <- "0"
species1[sample_cols_monthly] <- 1       # Set all sample columns to 1
species1[sample_cols_daily] <- 1 

#Perca fluviatilis
#Identify samples column where perca fluviatilis is present
sample_cols_monthly_pres <- grep("^L(3|4|5|6|9|10)", colnames(euka_DNA_final), value = TRUE) # Columns L3, L4, ...
sample_cols_monthly_abs <- setdiff(sample_cols_monthly, sample_cols_monthly_pres)

species2 <- euka_DNA_final[1, ] # Copy structure of an existing row
species2[,] <- NA                # Clear all values
species2$kingdom <- "Metazoa"
species2$phylum <- "Chordata"
species2$class <- "Actinopteri"
species2$order <- "Perciformes"
species2$family <- "Percidae"
species2$genus <- "Perca"
species2$species <- "Perca fluviatilis"
species2$aquatic <- "1"
species2$terrestrial <- "0"
species2[sample_cols_monthly_pres] <- 1       # Set all sample columns to 1
species2[sample_cols_monthly_abs] <- 0
species2[sample_cols_daily] <- 1 

#merge everything 
euka_DNA_final <- rbind(euka_DNA_final, species1, species2)

write.csv(euka_DNA_final, "final_datasets/1.Euka_DNA_Taxo_verified_pres_abs.csv", row.names = F)

rm(euka_DNA, euka_DNA2, species1, species2)

#cDNA 
euka_cDNA<- read.csv("final_datasets/pres_abs_mergedrep_euka_cDNA.csv", header=T)
euka_cDNA2<-euka_cDNA %>% select(-clade, -kingdom, -phylum, -class, -order, -family, -genus, -species)
euka_cDNA_final<-inner_join(euka_cDNA2, taxo_list, by="taxo_path")
#remove useless columns: 
euka_cDNA_final<- euka_cDNA_final[,-c(1:2,184)]
#reorder the columns:
euka_cDNA_final <- euka_cDNA_final %>% select(182:190, everything())

# Adding Rutilus rutilus in all the lakes. 
# Identify all sample columns (those starting with "L")
sample_cols_monthly <- grep("^L", colnames(euka_cDNA_final), value = TRUE)
sample_cols_daily <- grep("^T", colnames(euka_cDNA_final), value = TRUE)

# Create the first species row
species1 <- euka_cDNA_final[1, ] # Copy structure of an existing row
species1[,] <- NA                # Clear all values
species1$kingdom <- "Metazoa"
species1$phylum <- "Chordata"
species1$class <- "Actinopteri"
species1$order <- "Cypriniformes"
species1$family <- "Cyprinidae"
species1$genus <- "Rutilus"
species1$species <- "Rutilus rutilus"
species1$aquatic <- "1"
species1$terrestrial <- "0"
species1[sample_cols_monthly] <- 1       # Set all sample columns to 1
species1[sample_cols_daily] <- 1 

#Perca fluviatilis
#Identify samples column where perca fluviatilis is present
sample_cols_monthly_pres <- grep("^L(3|4|5|6|9|10)", colnames(euka_cDNA_final), value = TRUE) # Columns L3, L4, ...
sample_cols_monthly_abs <- setdiff(sample_cols_monthly, sample_cols_monthly_pres)

species2 <- euka_cDNA_final[1, ] # Copy structure of an existing row
species2[,] <- NA                # Clear all values
species2$kingdom <- "Metazoa"
species2$phylum <- "Chordata"
species2$class <- "Actinopteri"
species2$order <- "Perciformes"
species2$family <- "Percidae"
species2$genus <- "Perca"
species2$species <- "Perca fluviatilis"
species2$aquatic <- "1"
species2$terrestrial <- "0"
species2[sample_cols_monthly_pres] <- 1       # Set all sample columns to 1
species2[sample_cols_monthly_abs] <- 0
species2[sample_cols_daily] <- 1 

#merge everything 
euka_cDNA_final <- rbind(euka_cDNA_final, species1, species2)

write.csv(euka_cDNA_final, "final_datasets/2.Euka_cDNA_Taxo_verified_pres_abs.csv", row.names = F)

rm(euka_cDNA, euka_cDNA2, species1, species2, sample_cols_daily, 
   sample_cols_monthly, sample_cols_monthly_abs, sample_cols_monthly_pres)

