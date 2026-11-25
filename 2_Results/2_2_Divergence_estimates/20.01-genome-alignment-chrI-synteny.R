.libPaths(c("/gpfs01/home/mbzcp2/R/x86_64-pc-linux-gnu-library/4.5.1", .libPaths()))
library(tidyverse)
library(patchwork)
# Set wd
setwd("/gpfs01/home/mbzcp2/data/sticklebacks/genomes/genome_comparison")
#Get synteny code
# install.packages("intervals")
source("~/apps/asynt/asynt.R")

# Chromsome info
chr <- as_tibble(read.table("/gpfs01/home/mbzcp2/data/sticklebacks/genomes/GCA_046562415.1_Duke_GAcu_1.0_genomic_sequence_report.tsv", sep = "\t", header = T))

########################
### MARINE_DUIN_hap1 ###
########################

#import alignments (note that there are also options import.blast and import.nucmer if you used those tools)
MARINE_DUIN_hap1 <- import.paf("MARINE_DUIN_hap1.paf.gz")
# Remove contigs below 5kbp
MARINE_DUIN_hap1.5k <- subset(MARINE_DUIN_hap1, Qlen >= 5e4)

#Next we import scaffold length data which is necessary for some functions of asynt
MARINE_data <- import.genome(fai_file="/gpfs01/home/mbzcp2/data/sticklebacks/genomes/GCA_046562415.1_Duke_GAcu_1.0_genomic.fna.fai")
DUIN_Hap1_data <- import.genome(fai_file="/gpfs01/home/mbzcp2/data/sticklebacks/genomes/DUIN_assemblies/Duin_resident.asm.bp.hap1.p_ctg.gfa.fasta.fai")
DUIN_Hap2_data <- import.genome(fai_file="/gpfs01/home/mbzcp2/data/sticklebacks/genomes/DUIN_assemblies/Duin_resident.asm.bp.hap2.p_ctg.gfa.fasta.fai")
SCAD_hap1_data <- import.genome(fai_file="/gpfs01/home/mbzcp2/data/sticklebacks/genomes/DUIN_assemblies/Scad_v1_ont_blobs.fa.fai")

# Rename reference contigs
MARINE_DUIN_hap1$ref.chr <- factor(
  gsub(x = chr$Sequence.name[match(MARINE_DUIN_hap1$reference,chr$GenBank.seq.accession)], 
       pattern = "chr", ""),
  levels = gsub(x = chr$Sequence.name, "chr", ""))

MARINE_DUIN_hap1_chrI_plot <- MARINE_DUIN_hap1 %>% filter(ref.chr == "I" & Qlen >= 5e4) %>%
  ggplot() +
  geom_vline(xintercept = c(26500000, 27130000)) +
  geom_segment(aes(x = Rstart, y = Qstart, xend = Rend, yend = Qend, col = query, group = query), linewidth = 2, show.legend = F) +
  theme_bw() +
  ggtitle("MARINE DUIN_Hap1 ChrI")

MARINE_DUIN_hap1_chrI_plot

# Which DUIN hap1 scontigs line up with chrI inversion
MARINE_DUIN_hap1_inv1 <- MARINE_DUIN_hap1 %>% filter(ref.chr == "I") %>%
  rowwise() %>% 
  filter(any(between(Rstart:Rend, 26500000, 27130000)))

# Plot region around inversion on chromosome I
MARINE_DUIN_hap1_inv1_plot <- ggplot(MARINE_DUIN_hap1_inv1) +
  geom_vline(xintercept = c(26500000, 27130000)) +
  geom_segment(aes(x = Rstart, y = Qstart, xend = Rend, yend = Qend, col = MQ, group = query), linewidth = 2) +
  theme_bw() +
  ggtitle("MARINE_DUIN_hap1")


# Plot region around inversion on chromosome I
MARINE_DUIN_hap1_inv1_plot <- ggplot(MARINE_DUIN_hap1_inv1) +
  geom_vline(xintercept = c(26500000, 27130000)) +
  geom_segment(aes(x = Rstart, y = Qstart, xend = Rend, yend = Qend, col = query, group = query), linewidth = 2) +
  theme_bw() +
  ggtitle("MARINE_DUIN_hap1")

MARINE_DUIN_hap1_inv1_plot

# Save names of contigs that line up with inversion 1
DUIN_hap1_chrI_inv_contigs <- MARINE_DUIN_hap1_inv1 %>% 
  select(query) %>% unique() %>% c()

writeLines(con = "DUIN_hap1_chrI_inv_contigs.txt", DUIN_hap1_chrI_inv_contigs$query)

########################
### MARINE_DUIN_hap2 ###
########################

MARINE_DUIN_hap2 <- import.paf("MARINE_DUIN_hap2.paf.gz")
# Remove contigs below 5kbp
MARINE_DUIN_hap2.5k <- subset(MARINE_DUIN_hap2, Qlen >= 5e4)

# Rename reference contigs
MARINE_DUIN_hap2$ref.chr <- factor(
  gsub(x = chr$Sequence.name[match(MARINE_DUIN_hap2$reference,chr$GenBank.seq.accession)], 
       pattern = "chr", ""),
  levels = gsub(x = chr$Sequence.name, "chr", ""))

MARINE_DUIN_hap2_chrI_plot <- MARINE_DUIN_hap2 %>% filter(ref.chr == "I" & Qlen >= 5e4) %>%
  ggplot() +
  geom_vline(xintercept = c(26500000, 27130000)) +
  geom_segment(aes(x = Rstart, y = Qstart, xend = Rend, yend = Qend, col = query, group = query), linewidth = 2, show.legend = F) +
  theme_bw() +
  ggtitle("MARINE DUIN_Hap2 ChrI")

# Remove regions outside of the inversion on chromosome I
MARINE_DUIN_hap2_inv1 <- MARINE_DUIN_hap2 %>% filter(ref.chr == "I") %>%
  rowwise() %>% 
  filter(any(between(Rstart:Rend, 26500000, 27130000)))

# Plot
MARINE_DUIN_hap2_inv1_plot <- ggplot(MARINE_DUIN_hap2_inv1) +
  geom_vline(xintercept = c(26500000, 27130000)) +
  geom_segment(aes(x = Rstart, y = Qstart, xend = Rend, yend = Qend, col = query, group = query), linewidth = 2) +
  ggtitle("MARINE_DUIN_hap2") +
  theme_bw()

# Extract contigs that overlap with inversion
DUIN_hap2_chrI_inv_contigs <- MARINE_DUIN_hap2_inv1 %>% 
  select(query) %>% unique() %>% c()

writeLines(con = "DUIN_hap2_chrI_inv_contigs.txt", DUIN_hap2_chrI_inv_contigs$query)

#######################
### MARINE_SCAD_hap1 ##
#######################

MARINE_SCAD_hap1 <- import.paf("MARINE_SCAD.paf.gz")

# Rename reference contigs
MARINE_SCAD_hap1$ref.chr <- factor(
  gsub(x = chr$Sequence.name[match(MARINE_SCAD_hap1$reference,chr$GenBank.seq.accession)], 
       pattern = "chr", ""),
  levels = gsub(x = chr$Sequence.name, "chr", ""))

# All of chromosome 1
MARINE_SCAD_hap1 %>% filter(ref.chr == "I") %>%
  ggplot() +
  geom_vline(xintercept = c(26500000, 27130000)) +
  geom_segment(aes(x = Rstart, y = Qstart, xend = Rend, yend = Qend, col = query, group = query),
               linewidth = 2, show.legend = F)

MARINE_SCAD_hap1_inv1 <- MARINE_SCAD_hap1 %>% filter(ref.chr == "I") %>%
  rowwise() %>% 
  filter(any(between(Rstart:Rend, 26500000, 27130000)))

MARINE_SCAD_hap1_inv1_plot <- MARINE_SCAD_hap1_inv1 %>%
  ggplot() +
  geom_vline(xintercept = c(26500000, 27130000)) +
  geom_segment(aes(x = Rstart, y = Qstart, xend = Rend, yend = Qend, col = query, group = query), linewidth = 2) +
  ggtitle("MARINE_SCAD") +
  theme_bw()

# Extract contigs that overlap with inversion
MARINE_SCAD_hap1_inv1_contigs <- MARINE_SCAD_hap1_inv1 %>% 
  select(query) %>% unique() %>% c()

writeLines(con = "MARINE_SCAD_hap1_inv1_contigs.txt", MARINE_SCAD_hap1_inv1_contigs$query)

#####################
### DUIN_SCAD_hap1 ##
#####################

# Import alignments
DUIN_SCAD_hap1 <- import.paf("DUIN_SCAD.paf.gz")

# Filter out small subsections
DUIN_SCAD_hap1_chrI <- DUIN_SCAD_hap1 %>% filter(reference %in% DUIN_hap1_chrI_inv_contigs$query)

DUIN_SCAD_hap1_inv1_plot <- DUIN_SCAD_hap1 %>% filter(reference %in% DUIN_hap1_chrI_inv_contigs$query) %>%
  ggplot() +
  geom_segment(aes(x = Rstart, y = Qstart, xend = Rend, yend = Qend, col = query, group = query),
               linewidth = 2, show.legend = F) +
  ggtitle("DUIN_hap1_SCAD") +
  theme_bw()


#####################
### MARINE_BC_Hap1 ##
#####################

MARINE_BC_Hap1 <- import.paf("MARINE_BC_Hap1.paf.gz")

# Filter out small subsections
MARINE_BC_Hap1$ref.chr <- factor(
  gsub(x = chr$Sequence.name[match(MARINE_BC_Hap1$reference,chr$GenBank.seq.accession)], 
       pattern = "chr", ""),
  levels = gsub(x = chr$Sequence.name, "chr", ""))

# Filter out small subsections
MARINE_BC_Hap1_chrI <- MARINE_BC_Hap1 %>% filter(ref.chr == "I") %>%
  rowwise() %>% 
  filter(any(between(Rstart:Rend, 26500000, 27130000)))

MARINE_BC_Hap1_chrI_plot <- MARINE_BC_Hap1_chrI %>%
  ggplot() +
  geom_vline(xintercept = c(26500000, 27130000)) +
  geom_segment(aes(x = Rstart, y = Qstart, xend = Rend, yend = Qend, col = query, group = query),
               linewidth = 2, show.legend = F) +
  ggtitle("Marine BC_Hap1") +
  theme_bw()
MARINE_BC_Hap1_chrI_plot

# Extract contigs that overlap with inversion
MARINE_BC_Hap1_chrI_contigs <- MARINE_BC_Hap1_chrI %>% 
  select(query) %>% unique() %>% c()

writeLines(con = "MARINE_BC_Hap1_chrI_contigs.txt", MARINE_BC_Hap1_chrI_contigs$query)

#####################
### MARINE_BC_Hap2 ##
#####################

MARINE_BC_Hap2 <- import.paf("MARINE_BC_Hap2.paf.gz")

# Filter out small subsections
MARINE_BC_Hap2$ref.chr <- factor(
  gsub(x = chr$Sequence.name[match(MARINE_BC_Hap2$reference,chr$GenBank.seq.accession)], 
       pattern = "chr", ""),
  levels = gsub(x = chr$Sequence.name, "chr", ""))

# Filter out small subsections
MARINE_BC_Hap2_chrI <- MARINE_BC_Hap2 %>% filter(ref.chr == "I") %>%
  rowwise() %>% 
  filter(any(between(Rstart:Rend, 26500000, 27130000)))

MARINE_BC_Hap2_chrI_plot <- MARINE_BC_Hap2_chrI %>%
  ggplot() +
  geom_vline(xintercept = c(26500000, 27130000)) +
  geom_segment(aes(x = Rstart, y = Qstart, xend = Rend, yend = Qend, col = query, group = query),
               linewidth = 2, show.legend = F) +
  ggtitle("Marine BC_Hap2") +
  theme_bw()
MARINE_BC_Hap2_chrI_plot

#####################
### MARINE_DUIN_ONT ##
#####################

MARINE_DUIN_ONT <- import.paf("MARINE_DUIN_ONT.paf.gz")

# Filter out small subsections
MARINE_DUIN_ONT$ref.chr <- factor(
  gsub(x = chr$Sequence.name[match(MARINE_DUIN_ONT$reference,chr$GenBank.seq.accession)], 
       pattern = "chr", ""),
  levels = gsub(x = chr$Sequence.name, "chr", ""))

# Filter out small subsections
MARINE_DUIN_ONT_chrI <- MARINE_DUIN_ONT %>% filter(ref.chr == "I") %>%
  rowwise() %>% 
  filter(any(between(Rstart:Rend, 26500000, 27130000)))

MARINE_DUIN_ONT_chrI_plot <- MARINE_DUIN_ONT_chrI %>%
  ggplot() +
  geom_vline(xintercept = c(26500000, 27130000)) +
  geom_segment(aes(x = Rstart, y = Qstart, xend = Rend, yend = Qend, col = query, group = query),
               linewidth = 2, show.legend = F) +
  ggtitle("Marine DUIN_ONT") +
  theme_bw()
MARINE_DUIN_ONT_chrI_plot

# Extract contigs that overlap with inversion
MARINE_DUIN_ONT_chrI_contigs <- MARINE_DUIN_ONT_chrI %>% 
  select(query) %>% unique() %>% c()
writeLines(con = "DUIN_ONT_chrI_inv_contigs.txt", MARINE_DUIN_ONT_chrI_contigs$query)

ggsave("ChrI Marine DUIN synteny for Inv.png", MARINE_DUIN_hap1_chrI_plot / MARINE_DUIN_hap2_chrI_plot, height = 10)
ggsave("Synteny_Inv1.png",
       MARINE_DUIN_hap1_inv1_plot + MARINE_DUIN_hap2_inv1_plot + MARINE_SCAD_hap1_inv1_plot + MARINE_BC_Hap1_chrI_plot + MARINE_BC_Hap2_chrI_plot + MARINE_DUIN_ONT_chrI_plot &
         theme(legend.position = "bottom"),
       height = 10, width = 10)

ggsave("/gpfs01/home/mbzcp2/code/Github/stickleback-Uist-species-pairs/test.png",
       MARINE_DUIN_hap1_inv1_plot + MARINE_DUIN_hap2_inv1_plot + MARINE_SCAD_hap1_inv1_plot + MARINE_BC_Hap1_chrI_plot + MARINE_BC_Hap2_chrI_plot + MARINE_DUIN_ONT_chrI_plot &
         theme(legend.position = "bottom"),
       height = 10, width = 10)
