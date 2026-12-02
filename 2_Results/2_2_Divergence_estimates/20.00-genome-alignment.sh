#!/bin/bash
# Christophe Patterson
# 10/04/25
# for running on the UoN HPC Ada

#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=25g
#SBATCH --time=48:00:00
#SBATCH --job-name=genome-synteny
#SBATCH --output=/gpfs01/home/mbzcp2/slurm_outputs/slurm-%x-%j.out

# Install programs
### conda create -n synteny -c conda-forge -c bioconda \
###     minimap2 samtools syri plotsr

source "/gpfs01/home/${USER}/.bashrc"

### conda create -n synteny-env \
###     -c conda-forge \
###     -c bioconda \
###     minimap2 \
###     mummer4 \
###     syri \
###     plotsr \
###     samtools \
###     seqkit \
###     bioawk\
###     bcftools\
###     bcftools\
###     bedtools\
###     blast\
###     gnuplot

conda activate synteny-env

# Set output directory
wkdir=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/genome_comparison
# Location of genomes
MARINE=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/GCA_046562415.1_Duke_GAcu_1.0_genomic.fna
FRESHWATER=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/GCF_016920845.1_GAculeatus_UGA_version5_genomic.fna
DUIN_hap1=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/DUIN_assemblies/Duin_resident.asm.bp.hap1.p_ctg.gfa.fasta
DUIN_hap2=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/DUIN_assemblies/Duin_resident.asm.bp.hap2.p_ctg.gfa.fasta
DTOL=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/GCF_964276395.1/GCF_964276395.1_fGasAcu3.hap1.1_genomic.fna
NID=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/GCA_006229165.1/GCA_006229165.1_NID_genomic.fna
SYL=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/GCA_006232285.1/GCA_006232285.1_SYL_genomic.fna

SCAD=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/DUIN_assemblies/Scad_v1_ont_blobs.fa
DUIN_ONT=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/DUIN_assemblies/Duin_v1_ont_blobs.fa

# Map each genome to the MARINE GENOME
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $FRESHWATER | gzip > $wkdir/MARINE_FRESHWATER.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $DUIN_hap1 | gzip > $wkdir/MARINE_DUIN_hap1.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $DUIN_hap2 | gzip > $wkdir/MARINE_DUIN_hap2.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $SCAD | gzip > $wkdir/MARINE_SCAD.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $DUIN_ONT | gzip > $wkdir/MARINE_DUIN_ONT.paf.gz

minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $DTOL | gzip > $wkdir/MARINE_DTOL.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $NID | gzip > $wkdir/MARINE_NID.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $SYL | gzip > $wkdir/MARINE_SYL.paf.gz

minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $DUIN_hap1 $SCAD | gzip > $wkdir/DUIN_SCAD.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $DUIN_hap1 $DUIN_ONT | gzip > $wkdir/DUIN_hap1_DUIN_ONT.paf.gz


conda deactivate
# Extract atp1a1a from each of the genomes

### Plot results
module load R-uoneasy/4.5.1-gfbf-2025a
module load R-bundle-CRAN/2025.10-foss-2025a

# Code that 
# 1) Plots alignement for each of the assemblies
# 2) Create file that contains the contig(s) that align up with chromosome I, and what the strand direction of that contig is

for paf in MARINE_FRESHWATER MARINE_DUIN_hap1 MARINE_DUIN_hap2 MARINE_SCAD MARINE_DUIN_ONT MARINE_DTOL MARINE_NID MARINE_SYL
do
echo ${paf}
Rscript /gpfs01/home/mbzcp2/code/Github/stickleback-Uist-species-pairs/2_Results/2_2_Divergence_estimates/20.01-genome-alignment-chrI-synteny.R \
    $wkdir/${paf}.paf.gz
done

module purge

conda activate synteny-env

# Extract contigs that matched with the inversion
# If the (whole) contig was reversed then revcomp the alignment
for asm in FRESHWATER DUIN_hap1 DUIN_hap2 SCAD DUIN_ONT DTOL NID SYL
do
  bioawk -v dir="$wkdir" -v ASM="$asm" -c fastx '
  BEGIN {
      while ((getline line < (dir "/MARINE_" ASM "_chrI_inv_contigs.txt")) > 0) {
          split(line, f, "\t")
          strand[f[1]] = f[6]
          start[f[1]]  = f[4]
          end[f[1]]    = f[5]
      }
  }

  ($name in strand) {

      s = start[$name]
      e = end[$name]

      # handle coordinates in either orientation
      if (s > e) {
          tmp = s
          s = e
          e = tmp
      }

      len = e - s + 1

      if (len >= 10000) {
          subseq = substr($seq, s, len)

          print ">" $name

          if (strand[$name] == "-1")
              print revcomp(subseq)
          else
              print subseq
      }
  }' "${!asm}" > "$wkdir/${asm}_ChrI_Inv.fa"
  # Print how many contigs and how long they are and how much missing data is within them
done

# Calculate how many missing sites are within the extracted region
for asm in FRESHWATER DUIN_hap1 DUIN_hap2 SCAD DUIN_ONT DTOL NID SYL
do
  bioawk -v ASM="$asm" -c fastx '{print ASM, $name, length($seq), gsub(/[Nn]/, "", $seq)}' "$wkdir/${asm}_ChrI_Inv.fa"
done

# Extract just chromsome I from
# Approx position of inversion CM102076.1 26500000, 27130000
# We can swap out all regions outside of the region of interest by replacing them with N's
# You could subset just to that region but that would not preserve the position of variates relative to the MARINE genome
bioawk -c fastx '
BEGIN {
    start = 26500000;
    end = 27200000;
}
{
    if ($name == "CM102076.1") {
        left = substr($seq, 1, start - 1);
        mid  = substr($seq, start, end - start + 1);
        right = substr($seq, end + 1);
        gsub(/./, "N", left);
        gsub(/./, "N", right);
        print ">" $name "\n" left mid right
    }
}' "$MARINE" > "$wkdir/MARINE_ChrI_Inv_wN.fa"

# Create fasta of Marine which is just the inversion region
bioawk -c fastx '
BEGIN {
    start = 26500000;
    end = 27200000;
}
{
    if ($name == "CM102076.1") {
        mid  = substr($seq, start, end - start + 1);
        print ">" $name "\n" mid
    }
}' "$MARINE" > "$wkdir/MARINE_ChrI_Inv.fa"


# bioawk -c fastx '$name == "CM102076.1" {print ">"$name"\n"$seq}' $MARINE > $wkdir/MARINE_ChrI_Inv_wN.fa

# Make folder
mkdir -p "$wkdir/syri"

#######################################
# Alignment + SyRI function
#######################################

run_syri() {
    local prefix=$1
    local query=$2
    # Run nucmer fot aligning assemblies
    nucmer \
        -t $SLURM_CPUS_PER_TASK \
        --maxmatch \
        -l 20 \
        -c 65 \
        -b 500 \
        "$wkdir/MARINE_ChrI_Inv-wN.fa" \
        "$query" \
        -p "$wkdir/$prefix"

    delta-filter -m \
        "$wkdir/${prefix}.delta" \
        > "$wkdir/${prefix}.filter.delta"

    show-coords -THrd \
        "$wkdir/${prefix}.filter.delta" \
        > "$wkdir/${prefix}.coords"

    syri \
        -c "$wkdir/${prefix}.coords" \
        -d "$wkdir/${prefix}.filter.delta" \
        -r "$wkdir/MARINE_ChrI_Inv_wN.fa" \
        -q "$query" \
        --dir "$wkdir/syri" \
        --prefix "${prefix}_Sen"
}

# Quick removal of other contigs from SYL
bioawk -c fastx '$name == "VDFK01015835.1" {print ">"$name"\n"$seq}' $wkdir/SYL_ChrI_Inv.fa > $wkdir/SYL_ChrI_Inv.sub.fa

#######################################
# Run all comparisons
#######################################

echo "Running alignment"
run_syri "MARINE_FRESHWATER" "$wkdir/FRESHWATER_ChrI_Inv.fa" 
run_syri "MARINE_DUINHap1" "$wkdir/DUIN_hap1_ChrI_Inv.fa" 
run_syri "MARINE_DUINHap2" "$wkdir/DUIN_hap2_ChrI_Inv.fa" 
run_syri "MARINE_SCAD"     "$wkdir/SCAD_ChrI_Inv.fa" 
run_syri "MARINE_DUIN_ONT" "$wkdir/DUIN_ONT_ChrI_Inv.fa"
run_syri "MARINE_DTOL" "$wkdir/DTOL_ChrI_Inv.fa" 
run_syri "MARINE_NID" "$wkdir/NID_ChrI_Inv.fa" 
run_syri "MARINE_SYL" $wkdir/SYL_ChrI_Inv.sub.fa 

#######################################
          # Merge vcfs #
#######################################

## Merge all vcfs
# 1) Sort vcfs and add in sample name
bcftools sort $wkdir/syri/MARINE_FRESHWATER_Sensyri.vcf | bcftools reheader -s <(echo -e "sample\tFRESHWATER") | bcftools view -Ob -o $wkdir/syri/MARINE_FRESHWATER_syri.bcf 
bcftools sort $wkdir/syri/MARINE_SCAD_Sensyri.vcf | bcftools reheader -s <(echo -e "sample\tSCAD") | bcftools view -Ob -o $wkdir/syri/MARINE_SCAD_syri.bcf 
bcftools sort $wkdir/syri/MARINE_DUIN_ONT_Sensyri.vcf | bcftools reheader -s <(echo -e "sample\tDUIN_ONT") | bcftools view -Ob -o $wkdir/syri/MARINE_DUIN_ONT_syri.bcf
bcftools sort $wkdir/syri/MARINE_DUINHap1_Sensyri.vcf | bcftools reheader -s <(echo -e "sample\tDUINHap1") | bcftools view -Ob -o $wkdir/syri/MARINE_DUINHap1_syri.bcf
bcftools sort $wkdir/syri/MARINE_DUINHap2_Sensyri.vcf | bcftools reheader -s <(echo -e "sample\tDUINHap2") | bcftools view -Ob -o $wkdir/syri/MARINE_DUINHap2_syri.bcf
bcftools sort $wkdir/syri/MARINE_DTOL_Sensyri.vcf | bcftools reheader -s <(echo -e "sample\tDTOL") | bcftools view -Ob -o $wkdir/syri/MARINE_DTOL_syri.bcf
bcftools sort $wkdir/syri/MARINE_NID_Sensyri.vcf | bcftools reheader -s <(echo -e "sample\tNID") | bcftools view -Ob -o $wkdir/syri/MARINE_NID_syri.bcf
bcftools sort $wkdir/syri/MARINE_SYL_Sensyri.vcf | bcftools reheader -s <(echo -e "sample\tSYL") | bcftools view -Ob -o $wkdir/syri/MARINE_SYL_syri.bcf


# Index before mereging
bcftools index -f $wkdir/syri/MARINE_FRESHWATER_syri.bcf
bcftools index -f $wkdir/syri/MARINE_SCAD_syri.bcf
bcftools index -f $wkdir/syri/MARINE_DUIN_ONT_syri.bcf
bcftools index -f $wkdir/syri/MARINE_DUINHap1_syri.bcf
bcftools index -f $wkdir/syri/MARINE_DUINHap2_syri.bcf
bcftools index -f $wkdir/syri/MARINE_DTOL_syri.bcf
bcftools index -f $wkdir/syri/MARINE_NID_syri.bcf
bcftools index -f $wkdir/syri/MARINE_SYL_syri.bcf

# SYN = Syntenic region, INV = Inversion, TRANS = Translocation, INVTR = Inverted Translocation
# SYNAL = Syntenic alignment, DUP = Duplication, INVDP = Inverted Duplication, SYNAL = Syntenic alignment, INVAL = Inversion alignment
# TRANSAL = Translocation alignment, INVTRAL = Inverted Translocation alignment, DUPAL = Duplication alignment, 
# INVDPAL = Inverted Duplication alignment, HDR = Highly diverged regions, INS = Insertion in non-reference genome, 
# DEL = Deletion in non-reference genome, CPG = Copy gain in non-reference genome, CPL = Copy loss in non-reference genome, 
# SNP = Single nucleotide polymorphism, TDM = Tandem repeat

## Concantonate all aligned and non aligned regions of the genome
## Retain all regions that don't have alignments
# NOTAL = Not Aligned region, TDM = Tandem repeat, DEL = Deletion in non-reference genome, HDR = Highly diverged regions
# HDR do not contain any SNPs within that region
cat $wkdir/syri/MARINE_FRESHWATER_Sensyri.out $wkdir/syri/MARINE_SCAD_Sensyri.out $wkdir/syri/MARINE_DUIN_ONT_Sensyri.out \
    $wkdir/syri/MARINE_DUINHap1_Sensyri.out $wkdir/syri/MARINE_DUINHap2_Sensyri.out \
    $wkdir/syri/MARINE_DTOL_Sensyri.out $wkdir/syri/MARINE_NID_Sensyri.out | \
  awk -v OFS='\t' '$11 ~ /^(NOTAL|TDM|DEL|HDR)$/ && $1 != "-" {print $1, $2, $3}' | \
  bedtools sort -i stdin | bedtools merge -i stdin > $wkdir/syri/Non_homologous_regions.bed

# Merging vcf. This needs to be done carefully to avoid imputing missing values leading to increased "marine" genome
# The -0 imputes the sample to have the reference genotype (Marine) if missing
bcftools merge -m snps -0 $wkdir/syri/MARINE_FRESHWATER_syri.bcf $wkdir/syri/MARINE_SCAD_syri.bcf $wkdir/syri/MARINE_DUIN_ONT_syri.bcf \
    $wkdir/syri/MARINE_DUINHap1_syri.bcf $wkdir/syri/MARINE_DUINHap2_syri.bcf \
    $wkdir/syri/MARINE_DTOL_syri.bcf $wkdir/syri/MARINE_NID_syri.bcf | \
    bcftools view -v snps -t CM102076.1:26500000-27200000 | \
    bcftools view -T ^$wkdir/syri/Non_homologous_regions.bed -Ob -o $wkdir/syri/genome_compare.bcf
bcftools index -f $wkdir/syri/genome_compare.bcf
# Convert to vcf to increase programs that can use it
bcftools view -Oz -o $wkdir/syri/genome_compare.vcf.gz $wkdir/syri/genome_compare.bcf

# Species pairs data
SpPairs=/gpfs01/home/mbzcp2/data/sticklebacks/vcfs/GCA_046562415.1_Duke_GAcu_1.0_genomic/ploidy_aware_HWEPops_MQ10_BQ20/stickleback_all.NOGTDP5.MEANGTDP5_200.Q60.SAMP0.8.MAF2.vcf.gz
bcftools view -t CM102076.1:26500000-27200000 -Ob -o $wkdir/syri/species_pairs_chrI_inv_HQ.bcf $SpPairs
bcftools index -f $wkdir/syri/species_pairs_chrI_inv_HQ.bcf
bcftools merge -m snps $wkdir/syri/genome_compare.bcf $wkdir/syri/species_pairs_chrI_inv_HQ.bcf | bcftools view -Oz -o $wkdir/syri/genome_compare_wSpPairs_HQ.vcf.gz

SpPairs=/gpfs01/home/mbzcp2/data/sticklebacks/vcfs/GCA_046562415.1_Duke_GAcu_1.0_genomic/ploidy_aware_HWEPops_MQ10_BQ20/stickleback.bcf
bcftools view -t CM102076.1:26500000-27200000 -Ob -o $wkdir/syri/species_pairs_chrI_inv_LQ.bcf $SpPairs
bcftools index -f $wkdir/syri/species_pairs_chrI_inv_LQ.bcf
bcftools merge -m snps $wkdir/syri/genome_compare.bcf $wkdir/syri/species_pairs_chrI_inv_LQ.bcf | bcftools view -Oz -o $wkdir/syri/genome_compare_wSpPairs_LQ.vcf.gz

### Extract sequences of HDR
seqkit subseq --bed <(awk -v OFS="\t" '$11=="HDR" && $8-$7 >= 1000 {print $6, $7-10000, $8+10000}' $wkdir/syri/MARINE_DTOL_Sensyri.out) "$wkdir/DTOL_ChrI_Inv.fa" > "$wkdir/DTOL_ChrI_Inv_HDR.fa"
seqkit subseq --bed <(awk -v OFS="\t" '$11=="HDR" && $8-$7 >= 1000 {print $1, $2-10000, $3+10000}' $wkdir/syri/MARINE_DTOL_Sensyri.out) $wkdir/MARINE_ChrI_Inv_wN.fa > "$wkdir/MARINE_ChrI_Inv_HDR.fa"

nucmer "$wkdir/MARINE_ChrI_Inv_HDR.fa" "$wkdir/DTOL_ChrI_Inv_HDR.fa" -p "$wkdir/MARINE_DTOL_ChrI_Inv_HDR"
mummerplot -t svg --layout "$wkdir/MARINE_DTOL_ChrI_Inv_HDR.delta" -p "$wkdir/MARINE_DTOL_ChrI_Inv_HDR"
nucmer "$wkdir/DTOL_ChrI_Inv_HDR.fa" "$wkdir/MARINE_ChrI_Inv_HDR.fa" -p "$wkdir/DTOL_MARINE_ChrI_Inv_HDR"
mummerplot -t svg --layout "$wkdir/DTOL_MARINE_ChrI_Inv_HDR.delta" -p "$wkdir/DTOL_MARINE_ChrI_Inv_HDR"

nucmer $MARINE "$wkdir/DTOL_ChrI_Inv_HDR.fa" -p "$wkdir/MARINE_DTOL_ChrI_Inv_HDR"
mummerplot -t svg --layout "$wkdir/MARINE_DTOL_ChrI_Inv_HDR.delta" -p "$wkdir/MARINE_DTOL_ChrI_Inv_HDR"


#### MARINE_CDS=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/GCA_046562415.1_Duke_GAcu_1.0_genomic_functional_annotation/GCA_046562415.1_Duke_GAcu_1.0_genomic_CDS.fa
#### 
#### grep -w "g1118" /gpfs01/home/mbzcp2/data/sticklebacks/genomes/GCA_046562415.1_Duke_GAcu_1.0_genomic_functional_annotation/GCA_046562415.1_Duke_GAcu_1.0_genomic_blast_matches.gtf | \
####     awk -v OFS='\t' '$5=="gene" {print $1, $2, $3}' > ${output_dir}/atp1a1a_gene.bed
#### bedtools getfasta -fi $MARINE -bed ${output_dir}/atp1a1a_gene.bed > $wkdir/MARINE_Hap1_atp1a1a.fa
#### 
#### blastn -query  $wkdir/MARINE_Hap1_atp1a1a.fa -subject $DUIN_hap1 \
####     -out $wkdir/DUIN_Hap1_atp1a1a.blast.out -evalue 1e-5 -outfmt "6"
#### 
#### # Pull out all the matching regions of the DUIN hap1 genome and make a new fasta file
#### awk '$3 > 80 {
####     if ($9 < $10)
####         print $2"\t"$9"\t"$10;
####     else
####         print $2"\t"$10"\t"$9;
#### }' $wkdir/DUIN_Hap1_atp1a1a.blast.out | sort -k1,1 -k2,2n | awk 'BEGIN{OFS="\t"} {print $1,$2,$3}' > $wkdir/DUIN_Hap1_atp1a1a.blast.merged.bed
#### # Merge overlapping regions
#### bedtools merge -i $wkdir/DUIN_Hap1_atp1a1a.blast.merged.bed > $wkdir/DUIN_Hap1_atp1a1a.blast.merged.sorted.bed
#### # Extract the sequences from the DUIN hap1 genome
#### bedtools getfasta -fi $DUIN_hap1 -bed $wkdir/DUIN_Hap1_atp1a1a.blast.merged.bed > $wkdir/DUIN_Hap1_atp1a1a.blast.merged.sorted.fa
#### 

