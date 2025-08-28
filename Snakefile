# Mitochondrial variant calling workflow in snakemake - Tanaya Jadhav
# Run in conda environment mito
# To make new conda environment use environment.yaml
# To generate a DAG run: snakemake --dag | dot -Tsvg > dag.svg
# The workflow accepts whole genome bam files and aligns them to hg38 to identify relevant mitogenome reads

configfile: "config.yaml"

# Define the main rule
rule all:
    input:  expand(["output/{sample}/{sample}_chrM.excludingDloop.deletionsfound.tsv", "output/{sample}/{sample}_chrM.lofreq.vcf"], sample=config["Sample"])

# Align reads to hg38
rule align_wholegenome:
    input:
        ref=config["Hg38Reference_fasta"],
        bam=config["Input_bam"]
    output:
        alignedbam="output/{sample}/{sample}_Hg38alignment.bam"
    threads:
        config["alignment_threads"]
    shell:
        """
        pbmm2 align {input.ref} {input.bam} {output.alignedbam} --sort -j {threads} -J {threads}
        """

# Extract reads aligned to chrM
rule extract_mito_reads:
    input:
        hg38bam="output/{sample}/{sample}_Hg38alignment.bam"
    output:
        chrMbam="output/{sample}/{sample}_chrM.bam"
    shell:
        """
        samtools view -hb {input.hg38bam} chrM -o {output.chrMbam}
        samtools index {output.chrMbam}
        """

# Realign to chrM ref using isoseq preset
rule align_mitogenome:
    input:
        chrMbam="output/{sample}/{sample}_chrM.bam",
        chrMref=config["chrMReference_fasta"]
    output:
        chrMaligned_BAM="output/{sample}/{sample}_chrM.isoseqrealigned.bam",
        chrMdeletions_BAM="output/{sample}/{sample}_chrM.isoseqrealigned.delreplaced.bam",
        deletions_TSV="output/{sample}/{sample}_chrM.isoseqrealigned.delreplaced.6columns.tsv"
    threads:
        config["alignment_threads"]
    shell:
        """
        pbmm2 align {input.chrMref} {input.chrMbam} {output.chrMaligned_BAM} --sort -j {threads} -J {threads} --preset ISOSEQ
        samtools view -h {output.chrMaligned_BAM} > temp.realigned.sam
        awk -F'\t' -vOFS='\t' '{{gsub("N","D",$6); print }}' temp.realigned.sam > temp.sam
        samtools view -hb temp.sam > {output.chrMdeletions_BAM}
        samtools index {output.chrMdeletions_BAM}
        samtools view {output.chrMdeletions_BAM} | cut -f 1-6 > {output.deletions_TSV}
        rm temp.realigned.sam
        rm temp.sam
        """

# Call and cluster deletions
rule call_deletions:
    input:
        deletions_TSV="output/{sample}/{sample}_chrM.isoseqrealigned.delreplaced.6columns.tsv"
    output:
        filtered_deletions_TSV="output/{sample}/{sample}_chrM.excludingDloop.deletionsfound.tsv"
    shell:
        """
        python3 finddeletions.py {wildcards.sample} {input.deletions_TSV} output/{wildcards.sample}/
        """

# Call SNVs
rule run_lofreq:
    input:
        input_BAM="output/{sample}/{sample}_chrM.isoseqrealigned.bam",
        chrMref=config["chrMReference_fasta"]
    output:
        indelqual_BAM="output/{sample}/{sample}_chrM.isoseqrealigned.indelqualsadded.bam",
        output_VCF="output/{sample}/{sample}_chrM.lofreq.vcf"
    params:
        indel_error_rate=config["indel_error_rate"]
    shell:
        """
        lofreq indelqual {input.input_BAM} -o {output.indelqual_BAM} -u 1
        lofreq call -f {input.chrMref} --call-indels -o {output.output_VCF} {output.indelqual_BAM}
        """
        
