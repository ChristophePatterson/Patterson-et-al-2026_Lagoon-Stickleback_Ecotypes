#!/bin/bash
# Christophe Patterson
# 10/04/25
# for running on the UoN HPC Ada

#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=25g
#SBATCH --time=24:00:00
#SBATCH --job-name=genome-synteny
#SBATCH --output=/gpfs01/home/mbzcp2/slurm_outputs/slurm-%x-%j.out

# Install programs
### conda create -n synteny -c conda-forge -c bioconda \
###     minimap2 samtools syri plotsr

source "/gpfs01/home/${USER}/.bashrc"
conda activate synteny

# Set output directory
wkdir=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/genome_comparison

# Location of genomes
MARINE=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/GCA_046562415.1_Duke_GAcu_1.0_genomic.fna
DUIN_hap1=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/DUIN_assemblies/Duin_resident.asm.bp.hap1.p_ctg.gfa.fasta
DUIN_hap2=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/DUIN_assemblies/Duin_resident.asm.bp.hap2.p_ctg.gfa.fasta
SCAD=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/DUIN_assemblies/Scad_v1_ont_blobs.fa
DUIN_ONT=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/DUIN_assemblies/Duin_v1_ont_blobs.fa
BC_Hap1=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/DUIN_assemblies/BC_SheffieldPond.asm.bp.hap1.p_ctg.gfa.fasta
BC_Hap2=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/DUIN_assemblies/BC_SheffieldPond.asm.bp.hap2.p_ctg.gfa.fasta

minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $DUIN_hap1 | gzip > $wkdir/MARINE_DUIN_hap1.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $DUIN_hap2 | gzip > $wkdir/MARINE_DUIN_hap2.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $SCAD | gzip > $wkdir/MARINE_SCAD.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $DUIN_hap1 $SCAD | gzip > $wkdir/DUIN_SCAD.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $DUIM | gzip > $wkdir/MARINE_DUIM.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $DUIN_hap1 $DUIN_ONT | gzip > $wkdir/DUIN_hap1_DUIN_ONT.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $DUIN_ONT | gzip > $wkdir/MARINE_DUIN_ONT.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $BC_Hap1 | gzip > $wkdir/MARINE_BC_Hap1.paf.gz
minimap2 -t $SLURM_CPUS_PER_TASK -r 5000 -g 5000 -N 10 -x asm20 $MARINE $BC_Hap2 | gzip > $wkdir/MARINE_BC_Hap2.paf.gz

conda deactivate
# Extract atp1a1a from each of the genomes

### Plot results
module load R-uoneasy/4.5.1-gfbf-2025a
module load R-bundle-CRAN/2025.10-foss-2025a
Rscript /gpfs01/home/mbzcp2/code/Github/stickleback-Uist-species-pairs/2_Results/2_2_Divergence_estimates/20.01-genome-alignment-chrI-synteny.R
module purge

conda activate synteny

# Extract contigs that matched with the inversion
#DUIN
bioawk -v dir="$wkdir" -c fastx 'BEGIN{while((getline k < (dir "/DUIN_hap1_chrI_inv_contigs.txt"))>0) i[k]=1} {if(i[$name]) print ">"$name"\n"revcomp($seq)}' "$DUIN_hap1" > "$wkdir/DUIN_Hap1_ChrInv.fa"
#SCAD
bioawk -v dir="$wkdir" -c fastx 'BEGIN{while((getline k < (dir "/MARINE_SCAD_hap1_inv1_contigs.txt"))>0) i[k]=1} {if(i[$name]) print ">"$name"\n"revcomp($seq)}' "$SCAD" > "$wkdir/SCAD_ChrInv.fa"
bioawk -c fastx 'length($seq) >= 100000 { print ">"$name"\n"$seq}' "$wkdir/SCAD_ChrInv.fa" > $wkdir/SCAD_ChrInv_sub.fa

# DUIN ONT
bioawk -v dir="$wkdir" -c fastx 'BEGIN{while((getline k < (dir "/DUIN_ONT_chrI_inv_contigs.txt"))>0) i[k]=1} {if(i[$name]) print ">"$name"\n"revcomp($seq)}' "$DUIN_ONT" > "$wkdir/DUIN_ONT_ChrInv.fa"

#BC
bioawk -v dir="$wkdir" -c fastx 'BEGIN{while((getline k < (dir "/MARINE_BC_Hap1_chrI_contigs.txt"))>0) i[k]=1} {if(i[$name]) print ">"$name"\n"revcomp($seq)}' "$BC_Hap1" > "$wkdir/BC_Hap1_ChrInv.fa"

# Approx position of inversion CM102076.1 26500000, 27130000
bioawk -c fastx '$name == "CM102076.1" {print ">"$name"\n"$seq}' $MARINE > $wkdir/MARINE_ChrInv.fa

mkdir -p $wkdir/syri
## MARINE DUIN
nucmer \
--maxmatch \
    -l 100 \
    -c 500 \
    $wkdir/MARINE_ChrInv.fa \
    $wkdir/DUIN_Hap1_ChrInv.fa \
    -p $wkdir/MARINE_DUIN

delta-filter -m \
  $wkdir/MARINE_DUIN.delta \
  > $wkdir/MARINE_DUIN.filter.delta

show-coords -THrd \
  $wkdir/MARINE_DUIN.filter.delta \
  > $wkdir/MARINE_DUIN.coords

syri \
  -c $wkdir/MARINE_DUIN.coords \
  -d $wkdir/MARINE_DUIN.filter.delta \
  -r $wkdir/MARINE_ChrInv.fa \
  -q $wkdir/DUIN_Hap1_ChrInv.fa \
  --dir $wkdir/syri \
  --prefix MARINE_DUIN_

## MARINE SCAD
nucmer \
--maxmatch \
    -l 100 \
    -c 500 \
    $wkdir/MARINE_ChrInv.fa \
    $wkdir/SCAD_ChrInv_sub.fa \
    -p $wkdir/MARINE_SCAD

delta-filter -m \
  $wkdir/MARINE_SCAD.delta \
  > $wkdir/MARINE_SCAD.filter.delta

show-coords -THrd \
  $wkdir/MARINE_SCAD.filter.delta \
  > $wkdir/MARINE_SCAD.coords

syri \
  -c $wkdir/MARINE_SCAD.coords \
  -d $wkdir/MARINE_SCAD.filter.delta \
  -r $wkdir/MARINE_ChrInv.fa \
  -q $wkdir/SCAD_ChrInv_sub.fa \
  --dir $wkdir/syri \
  --prefix MARINE_SCAD_

nucmer \
--maxmatch \
    -l 100 \
    -c 500 \
    $wkdir/MARINE_ChrInv.fa \
    $wkdir/BC_Hap1_ChrInv.fa \
    -p $wkdir/MARINE_BC

delta-filter -m \
  $wkdir/MARINE_BC.delta \
  > $wkdir/MARINE_BC.filter.delta

show-coords -THrd \
  $wkdir/MARINE_BC.filter.delta \
  > $wkdir/MARINE_BC.coords

syri \
  -c $wkdir/MARINE_BC.coords \
  -d $wkdir/MARINE_BC.filter.delta \
  -r $wkdir/MARINE_ChrInv.fa \
  -q $wkdir/BC_Hap1_ChrInv.fa \
  --dir $wkdir/syri \
  --prefix MARINE_BC_


nucmer \
--maxmatch \
    -l 100 \
    -c 500 \
    $wkdir/MARINE_ChrInv.fa \
    $wkdir/DUIN_ONT_ChrInv.fa \
    -p $wkdir/MARINE_DUIN_ONT

delta-filter -m \
  $wkdir/MARINE_DUIN_ONT.delta \
  > $wkdir/MARINE_DUIN_ONT.filter.delta

show-coords -THrd \
  $wkdir/MARINE_DUIN_ONT.filter.delta \
  > $wkdir/MARINE_DUIN_ONT.coords

syri \
  -c $wkdir/MARINE_DUIN_ONT.coords \
  -d $wkdir/MARINE_DUIN_ONT.filter.delta \
  -r $wkdir/MARINE_ChrInv.fa \
  -q $wkdir/DUIN_ONT_ChrInv.fa \
  --dir $wkdir/syri \
  --prefix MARINE_DUIN_ONT_

## Merge all vcfs
bcftools sort $wkdir/syri/MARINE_SCAD_syri.vcf | bcftools reheader -s <(echo -e "sample\tSCAD") | bcftools view -Ob -o $wkdir/syri/MARINE_SCAD_syri.bcf 
bcftools sort $wkdir/syri/MARINE_DUIN_syri.vcf | bcftools reheader -s <(echo -e "sample\tDUIN") | bcftools view -Ob -o $wkdir/syri/MARINE_DUIN_syri.bcf
bcftools sort $wkdir/syri/MARINE_BC_syri.vcf | bcftools reheader -s <(echo -e "sample\tBCSP") | bcftools view -Ob -o $wkdir/syri/MARINE_BC_syri.bcf

bcftools index -f $wkdir/syri/MARINE_DUIN_syri.bcf
bcftools index -f $wkdir/syri/MARINE_SCAD_syri.bcf
bcftools index -f $wkdir/syri/MARINE_BC_syri.bcf

bcftools view -t CM102076.1:26500000-27130000 -Ob -o $wkdir/syri/species_pairs_chrI_inv.bcf /gpfs01/home/mbzcp2/data/sticklebacks/vcfs/GCA_046562415.1_Duke_GAcu_1.0_genomic/ploidy_aware_HWEPops_MQ10_BQ20/stickleback.bcf
bcftools index -f $wkdir/syri/species_pairs_chrI_inv.bcf

bcftools merge -m snps -0 $wkdir/syri/MARINE_DUIN_syri.bcf $wkdir/syri/MARINE_SCAD_syri.bcf $wkdir/syri/MARINE_BC_syri.bcf  | \
    bcftools view -v snps -t CM102076.1:26500000-27130000 -Ob -o $wkdir/syri/genome_compare.bcf
bcftools index -f $wkdir/syri/genome_compare.bcf

bcftools merge -m snps $wkdir/syri/species_pairs_chrI_inv.bcf $wkdir/syri/genome_compare.bcf | bcftools view -Oz -o $wkdir/syri/genome_compare_wSpPairs.vcf.gz


module load blast-uoneasy/2.14.1-gompi-2023a
module load bedtools-uoneasy

MARINE_CDS=/gpfs01/home/mbzcp2/data/sticklebacks/genomes/GCA_046562415.1_Duke_GAcu_1.0_genomic_functional_annotation/GCA_046562415.1_Duke_GAcu_1.0_genomic_CDS.fa

grep -w "g1118" /gpfs01/home/mbzcp2/data/sticklebacks/genomes/GCA_046562415.1_Duke_GAcu_1.0_genomic_functional_annotation/GCA_046562415.1_Duke_GAcu_1.0_genomic_blast_matches.gtf | \
    awk -v OFS='\t' '$5=="gene" {print $1, $2, $3}' > ${output_dir}/atp1a1a_gene.bed
bedtools getfasta -fi $MARINE -bed ${output_dir}/atp1a1a_gene.bed > $wkdir/MARINE_Hap1_atp1a1a.fa

blastn -query  $wkdir/MARINE_Hap1_atp1a1a.fa -subject $DUIN_hap1 \
    -out $wkdir/DUIN_Hap1_atp1a1a.blast.out -evalue 1e-5 -outfmt "6"

# Pull out all the matching regions of the DUIN hap1 genome and make a new fasta file
awk '$3 > 80 {
    if ($9 < $10)
        print $2"\t"$9"\t"$10;
    else
        print $2"\t"$10"\t"$9;
}' $wkdir/DUIN_Hap1_atp1a1a.blast.out | sort -k1,1 -k2,2n | awk 'BEGIN{OFS="\t"} {print $1,$2,$3}' > $wkdir/DUIN_Hap1_atp1a1a.blast.merged.bed
# Merge overlapping regions
bedtools merge -i $wkdir/DUIN_Hap1_atp1a1a.blast.merged.bed > $wkdir/DUIN_Hap1_atp1a1a.blast.merged.sorted.bed
# Extract the sequences from the DUIN hap1 genome
bedtools getfasta -fi $DUIN_hap1 -bed $wkdir/DUIN_Hap1_atp1a1a.blast.merged.bed > $wkdir/DUIN_Hap1_atp1a1a.blast.merged.sorted.fa



#################
## MARINE DUIN ##
#################

nucmer \
--maxmatch \
    -l 100 \
    -c 500 \
    $MARINE \
    $DUIN \
    -p $wkdir/MARINE_DUIN

delta-filter -m \
  $wkdir/MARINE_DUIN.delta \
  > $wkdir/MARINE_DUIN.filter.delta

show-coords -THrd \
  $wkdir/MARINE_DUIN.filter.delta \
  > $wkdir/MARINE_DUIN.coords

syri \
  -c $wkdir/MARINE_DUIN.coords \
  -d $wkdir/MARINE_DUIN.filter.delta \
  -r $MARINE \
  -q $DUIN \
  --nosnp \
  --dir $wkdir/syri_MARINE_DUIN \
  --prefix MARINE_DUIN_


#################
## MARINE SCAD ##
#################

### nucmer \
### --maxmatch \
###     -l 100 \
###     -c 500 \
###     $MARINE \
###     $SCAD \
###     -p $wkdir/MARINE_SCAD
### 
### delta-filter -m \
###   $wkdir/MARINE_SCAD.delta \
###   > $wkdir/MARINE_SCAD.filter.delta
### 
### show-coords -THrd \
###   $wkdir/MARINE_SCAD.filter.delta \
###   > $wkdir/MARINE_SCAD.coords
### 
### syri \
###   -c $wkdir/MARINE_SCAD.coords \
###   -d $wkdir/MARINE_SCAD.filter.delta \
###   -r $MARINE \
###   -q $SCAD \
###   --nosnp \
###   --dir $wkdir \
###   --prefix MARINE_SCAD_

####### #################
#######  ## DUIN SCAD ##
####### #################
####### 
####### ## DUIN SCAD
####### nucmer \
####### --maxmatch \
#######     -l 100 \
#######     -c 500 \
#######     $DUIN \
#######     $SCAD \
#######     -p $wkdir/DUIN_SCAD
####### 
####### delta-filter -m \
#######   $wkdir/DUIN_SCAD.delta \
#######   > $wkdir/DUIN_SCAD.filter.delta
####### 
####### show-coords -THrd \
#######   $wkdir/DUIN_SCAD.filter.delta \
#######   > $wkdir/DUIN_SCAD.coords
####### 
####### syri \
#######   -c $wkdir/DUIN_SCAD.coords \
#######   -d $wkdir/DUIN_SCAD.filter.delta \
#######   -r $DUIN \
#######   -q $SCAD \
#######   --nosnp \
#######   --dir $wkdir/syri_DUIN_SCAD \
#######   --prefix DUIN_SCAD_