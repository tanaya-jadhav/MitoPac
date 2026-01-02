# MitoPac: A snakemake workflow for mtDNA analysis from PacBio LRS data

This is a workflow to identify large-scale deletions in mtDNA as well as SNVs with a heteroplasmy >10% from PacBio HiFi reads. It accepts PacBio wgs data and aligns to the Hg38 reference to extract reads that specifically align to the mitogenome. 

This workflow is run from a conda environment. You can utilize mito_environment.yml to create this conda environment. 

Inputs:\
Specify Sample ID and input files in config.yaml. You can also specify the number of threads used for alignment as well as cpu and memory used by the workflow. 

To run:\
./submissionscript.sh

Outputs:\
*_Hg38alignment.bam : Whole genome alignment\
*_chrM.isoseqrealigned.bam : chrM alignment showing large-scale mtDNA deletions\
*_chrM.deletionsfound.tsv : Coordinates of all Large-scale deletions identified excluding deletions overlapping the D-loop.\
*.recurring_clustered_deletions.tsv : Coordinates for deletions that cluster together. In samples with Single Large Scale Deletions, this would results in only 1 cluster. In samples with Multiple Large Scale Deletions, this can produce multiple clusters.\
*.unique_outlier_deletions.tsv : Coordinates for deletions that don't cluster with any other deletions in the sample. In samples with Single Large Scale Deletions, this file would be empty. In samples with Multiple Large Scale Deletions, this can contain multiple deletion breakpoints.\
*_chrM.lofreq.vcf : SNV calls

Known Issues: If the sample contains a Single Large Scale Deletion at a significantly high heteroplasmy, this may affect SNV calling within the deleted region. To subvert this issue and identify any potentially missed SNVs within the deleted region, you can extract all reads without deletions in the sample and re-run just the lofreq SNV calling step on this subset of reads to find SNVs within the deleted region. Future versions of this workflow will integrate this additional step within the workflow.
