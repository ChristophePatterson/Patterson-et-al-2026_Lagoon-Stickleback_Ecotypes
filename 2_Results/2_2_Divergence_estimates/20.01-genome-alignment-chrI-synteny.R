.libPaths(c("/gpfs01/home/mbzcp2/R/x86_64-pc-linux-gnu-library/4.5.1", .libPaths()))
library(tidyverse)
library(patchwork)
# Set wd
# install.packages("intervals")
source("~/apps/asynt/asynt.R")

# Chromsome info
chr <- as_tibble(read.table("/gpfs01/home/mbzcp2/data/sticklebacks/genomes/GCA_046562415.1_Duke_GAcu_1.0_genomic_sequence_report.tsv", sep = "\t", header = T))

## Get mapping file
# Get vcf file from arguments
args <- commandArgs(trailingOnly=T)
paf.file <- args[1]

setwd(dirname(paf.file))
paf.name <- gsub(".paf.gz", "", basename(paf.file))

#import alignments (note that there are also options import.blast and import.nucmer if you used those tools)
paf <- import.paf(paf.file)
# Remove contigs below 5kbp
paf.5k <- subset(paf, Qlen >= 5e4)

# Rename reference contigs
paf$ref.chr <- factor(
  gsub(x = chr$Sequence.name[match(paf$reference,chr$GenBank.seq.accession)], 
       pattern = "chr", ""),
  levels = gsub(x = chr$Sequence.name, "chr", ""))

paf_plot <- ggplot(paf) +
  geom_point(aes(x = Rstart, y = Qstart, col = query, group = query), show.legend = F, shape  = 1) +
  geom_point(aes(x = Rend, y = Qend, col = query, group = query), show.legend = F, shape  = 1) +
  geom_segment(aes(x = Rstart, y = Qstart, xend = Rend, yend = Qend, col = query, group = query), linewidth = 1,
               lineend = "round", show.legend = F) +
  # geom_vline(xintercept = c(26500000, 27130000)) +
  theme_bw() +
  facet_grid(.~ref.chr, scales = "free", space = "free") +
  ggtitle(paf.name)

ggsave(paste0(paf.name, "_alignment.png"), paf_plot, width = 20)

# Which contigs line up with chrI inversion
paf_inv1 <- paf %>% filter(ref.chr == "I") %>%
  rowwise() %>% 
  filter(any(between(Rstart:Rend, 26500000, 27130000)))

# Plot region around inversion on chromosome I
paf_chr1_plot <- ggplot(paf %>% filter(ref.chr == "I")) +
  geom_segment(aes(x = Rstart, y = Qstart, xend = Rend, yend = Qend, col = query, group = query), linewidth = 2,
               show.legend = F) +
  geom_vline(xintercept = c(26500000, 27130000)) +
  theme_bw() +
  ggtitle(paf.name)


# Plot region around inversion on chromosome I
paf_inv1_plot <- ggplot(paf_inv1) +
  geom_vline(xintercept = c(26500000, 27130000)) +
  geom_segment(aes(x = Rstart, y = Qstart, xend = Rend, yend = Qend, col = query, group = query), 
               linewidth = 1, lineend = "round") +
  # scale_x_continuous(limits = c(26500000, 27130000), oob = scales::oob_keep) +
  theme_bw() +
  ggtitle(paf.name)

ggsave(paste0(paf.name, "_chrI_inv_contigs.png"), paf_chr1_plot + paf_inv1_plot, width = 10)

# Where on the aligned strand does the inversion region start
paf_chrI_inv_contigs <- paf_inv1 %>% 
  mutate(strand.sum = case_when(strand == "+" ~ matches, strand == "-" ~ -matches)) %>%
  group_by(query) %>%
  summarise(Rstart.contig = min(Rstart, Rend), Rend.contig = max(Rstart, Rend), 
            Qstart.contig = min(Qstart, Qend), Qend.contig = max(Qstart, Qend),
            strand.sum = sum(strand.sum)) %>%
  mutate(strand.mode = sign(strand.sum)) %>%
  select(-strand.sum)

# Save names of contigs that line up with inversion 1
write.table(file = paste0(paf.name, "_chrI_inv_contigs.txt"), paf_chrI_inv_contigs, quote = F, row.names =F, col.names = F, sep = "\t")
