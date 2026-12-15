#!/bin/bash
# Christophe Patterson
# 20/03/25
# For running on the UoN HPC Ada

#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10g
#SBATCH --time=100:00:00
#SBATCH --job-name=sequence_ena_upload
#SBATCH --output=/gpfs01/home/mbzcp2/slurm_outputs/slurm-%x-%j.out

# load the Rclone module
module load rclone-uoneasy/1.75.1
# Check rclone remotes
rclone listremotes

ENA_Data="/gpfs01/home/mbzcp2/code/Github/stickleback-Uist-species-pairs/Checklist_ENA-default-sample-checklist_ERC000011_1796744196986.tsv"
bigdata="/gpfs01/home/mbzcp2/code/Github/stickleback-Uist-species-pairs/bigdata_Christophe_header_2025-04-28.csv"

# Creat tmp folder for upload
uplddir="/gpfs01/home/mbzcp2/data/sticklebacks/seq/tmp_upload"
mkdir -p $uplddir
cd $uplddir

## Get list of samples to upload
awk -F "\t" 'NR>3 {print $3}' $ENA_Data > samples_to_upload.txt

# Subset metadata to just those samples
awk -F ',' -v OFS="\t" 'NR>1 { print $1,$2,$3,$4,$5}' $bigdata | grep -w -f samples_to_upload.txt > seq_meta.txt
# Are there any samples that need uploading that we don't have the location of sequence data for
# Below should only print three
grep -v -f <(awk '{print $1}' seq_meta.txt) $ENA_Data | wc -l 

# Example line from seq_meta.txt (Sample_name, forwards_read, reverse_read, inpaired read, location on onedrive)
# Obsm_636        Fish_T_93_1_val_1.fq.gz Fish_T_93_2_val_2.fq.gz NA      sites/MacCollSticklebackLab/Shared Documents/Laura_Dean/HPC_data_backup/Tubingen_data/Named_trimmed_reads
#Loop through each sample 
# 1) download from sharepoint using rclone
# 2) upload using curl
# 3) remove

# If location is within sites/MacCollSticklebackLab/Shared Documents/ = MacCollSticklebackLab
# If location is within sites/MacColl_stickleback_lab_2/Shared Documents/ = MacCollSticklebackLab_2
# NOTE: The remote names 'MacCollSticklebackLab' and 'MacCollSticklebackLab_2' must match those configured in your rclone config.
while IFS=$'\t' read -r sample forward_read reverse_read inpaired_read location; do
    echo "Processing sample: $sample"
    # Download the files from SharePoint using rclone
    # Determine the correct rclone remote based on the location
    if [[ "$location" == *"MacColl_stickleback_lab_2"* ]]; then
        rclone_remote="MacCollSticklebackLab_2"
    elif [[ "$location" == *"MacCollSticklebackLab"* ]]; then
        rclone_remote="MacCollSticklebackLab"
    else
        echo "Unknown location for sample: $sample. Skipping."
        continue
    fi
    
    # Remove leading string from location path
    location="${location#*Shared Documents/}"
    # Print information
    echo "Downloading files for sample: $sample from location: $location"
    echo "$rclone_remote:$location/$forward_read"
    echo "$rclone_remote:$location/$reverse_read"

    # Download from onedrive
    rclone copyto "$rclone_remote:$location/$forward_read" "$uplddir/$forward_read"
    rclone copyto "$rclone_remote:$location/$reverse_read" "$uplddir/$reverse_read"

    # Create mds5 check
    md5sum $uplddir/$forward_read > $uplddir/${sample}_fw.mds.chk
    md5sum $uplddir/$reverse_read > $uplddir/${sample}_rev.mds.chk

    # Upload the files to ENA using curl
    echo "Uploading files for sample: $sample to ENA"
    curl  --upload-file "$uplddir/$forward_read" --user username:password "ftp://webin2.ebi.ac.uk"
    curl  --upload-file "$uplddir/$reverse_read"  --user username:password "ftp://webin2.ebi.ac.uk"


    # Remove the downloaded files to save space
    rm "$uplddir/$forward_read"
    rm "$uplddir/$reverse_read"
done < seq_meta.txt




