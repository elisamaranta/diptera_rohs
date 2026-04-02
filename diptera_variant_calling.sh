#!/bin/bash
#SBATCH --job-name=diptera_pipeline

set -euo pipefail
set -x 

# Set paths
DATA=/data/zool-barralab/magd6217
SPECIES_LIST=$DATA/diptera/diptera_species_assembly_nohead.tsv
PACBIO_ID_DIR=$DATA/diptera/pacbio_reads/pacbio_ids
OUTDIR=$DATA/diptera/results
INTERVAL_SCATTER=32

# DeepVariant version
DEEPVARIANT_VERSION="1.9.0"

# Activate conda env
module load Anaconda3
source $(conda info --base)/etc/profile.d/conda.sh
conda activate /data/zool-barralab/magd6217/diptera_pipeline

# Load necessary modules
module load SAMtools/1.16.1-GCC-11.3.0

mkdir -p "$OUTDIR" "$OUTDIR/logs"

# -------- Functions -------- #

download_reference() {
    species=$1
    accession=$2
    ref_dir=$OUTDIR/$species/ref
    mkdir -p "$ref_dir"
    cd "$ref_dir"

    REF_FA="${accession}.fa"
    REF_PRIMARY_FA="${accession}.primary.fa"

    if [[ ! -f "$REF_PRIMARY_FA" ]]; then
        echo "=== Downloading genome bundle for $species ($accession) ==="
        datasets download genome accession "$accession" --assembly-level chromosome --include genome --include seq-report --filename genome_bundle.zip
        unzip genome_bundle.zip -d genome_bundle
        cp genome_bundle/ncbi_dataset/data/"$accession"/*genomic.fna "$REF_FA"
        cp genome_bundle/ncbi_dataset/data/"$accession"/sequence_report.jsonl "${accession}_sequence_report.jsonl"
        samtools faidx "$REF_FA"

        grep -v '^#' "${accession}_sequence_report.jsonl" \
          | jq -r 'select(.role=="assembled-molecule") | "\(.genbankAccession)\t\(.length)\t\(.chrName)"' \
          > "${accession}.chrom_acc_and_len.txt"
        #remove mitochondrial chromosome
        #sed -i '$d' "${accession}.chrom_acc_and_len.txt"
        #cut -f1 "${accession}.chrom_acc_and_len.txt" | xargs samtools faidx "$REF_FA" > "$REF_PRIMARY_FA"
        awk '$3 != "MT"' "${accession}.chrom_acc_and_len.txt" | cut -f1 | xargs samtools faidx "$REF_FA" > "$REF_PRIMARY_FA"
        samtools faidx "$REF_PRIMARY_FA"

        rm -r genome_bundle genome_bundle.zip "${accession}_sequence_report.jsonl" "$REF_FA" "$REF_FA.fai"
    else
        echo "Reference already exists: $REF_PRIMARY_FA"
    fi

    echo "=== Reference prepared: $REF_PRIMARY_FA ==="
}

download_fastq_from_ENA() {
    accession=$1
    outdir=$2

    mkdir -p "$outdir"

    # Skip if FASTQs already exist
    if ls "$outdir"/*.fastq.gz >/dev/null 2>&1; then
        echo "FASTQ files already present in $outdir. Skipping ENA download."
        return
    fi

    echo "No FASTQ files found. Downloading from ENA for $accession..."

    file_urls=$(curl -s \
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$accession&result=read_run&fields=fastq_ftp" \
        | tail -n +2)

    if [[ -z "$file_urls" ]]; then
        echo "No FASTQ files for $accession"
        return
    fi

    IFS=';' read -ra urls <<< "$file_urls"
    for url in "${urls[@]}"; do
        clean_url=$(echo "$url" | awk '{print $NF}')
        if [[ $clean_url == *.fastq.gz ]]; then
            https_url="https://${clean_url}"

            echo "Attempting HTTPS download: $https_url"
            if ! wget -P "$outdir" "$https_url"; then
                echo "HTTPS download failed, trying FTP for $clean_url"
                wget -P "$outdir" "ftp://${clean_url}" || {
                    echo "ERROR: Both HTTPS and FTP download failed for $clean_url"
                }
            fi
        fi
    done
}


# -------- Main loop -------- #

while read -r species ref_id othercols; do
    [[ -z "$species" ]] && continue
    species_out=$OUTDIR/$species
    
    # Skip species if VCF already exists
    if [[ -f "$species_out/${species}.deepvariant.filtered.vcf.gz" ]]; then
        echo "Final VCF already exists for $species ($species_out/${species}.deepvariant.filtered.vcf.gz). Skipping this species entirely."
        continue
    fi

    echo "=== Processing species: $species ==="
    mkdir -p "$species_out"

    if [[ ! -f "$species_out/${species}_merged.bam" ]]; then
        echo "No merged BAM found. Running reference prep and steps 2–4."

        # Step 1: Reference genome
        download_reference "$species" "$ref_id"
        ref_fasta="$OUTDIR/$species/ref/${ref_id}.primary.fa"

        # Step 2: PacBio reads
        pacbio_id_file="$PACBIO_ID_DIR/${species}_pacbio_ids.txt"
        fastq_dir=$species_out/fastq
        mkdir -p "$fastq_dir"

        while read -r accession; do
            [[ -z "$accession" ]] && continue
            download_fastq_from_ENA "$accession" "$fastq_dir"
        done < "$pacbio_id_file"

        # Step 3: Index ref and align reads with pbmm2
        merged_bam=$species_out/${species}_merged.bam

        bam_dir=$species_out/bams
        mkdir -p "$bam_dir"
        pbmm_index="$ref_fasta.mmi"

        if [[ ! -f "$pbmm_index" ]]; then
            pbmm2 index "$ref_fasta" "$pbmm_index"
        fi

        for fq in "$fastq_dir"/*.fastq.gz; do
            base=$(basename "$fq" .fastq.gz)
            bam="$bam_dir/${base}.bam"
            if [[ ! -f "$bam" ]]; then
                pbmm2 align "$pbmm_index" "$fq" "$bam" \
                    --preset CCS --rg "@RG\tID:$base\tSM:$species" --num-threads 8 --log-level INFO
            fi
        done

        # Step 4a: Merge, sort, mark dups and index
        samtools merge -@ 8 -o "$species_out/${species}_merged.unsorted.bam" "$bam_dir"/*.bam
        samtools sort -@ 8 -o "$merged_bam" "$species_out/${species}_merged.unsorted.bam"

        # Cleanup after merged BAM created
        rm -rf "$bam_dir" "$pbmm_index" "$species_out/${species}_merged.unsorted.bam"
    else
        echo "Merged BAM already exists: $species_out/${species}_merged.bam. Skipping steps 1–4."
    fi
    
    if [[ ! -f "$species_out/${species}_merged.dedup.bam" ]]; then
        dedup_bam="$species_out/${species}_merged.dedup.bam"    
        # Step 4b: Mark duplicates
        samtools markdup -@ 8 "$species_out/${species}_merged.bam" "$dedup_bam"
        samtools index -@ 8 "$dedup_bam"
    fi

    # Step 5: Summaries
    if [[ ! -f "$species_out/${species}.mosdepth.summary.txt" ]]; then
        mosdepth -b 1000 -t 16 "$species_out/${species}" "$dedup_bam"
    fi

    if [[ ! -f "$species_out/${species}.flagstat.txt" ]]; then
        samtools flagstat "$dedup_bam" > "$species_out/${species}.flagstat.txt"
    fi

    # Plot coverage across chromosomes
    if [[ -f "$species_out/plots/coverage_grid.png" ]]; then
        echo "Coverage plot already exists for $species, skipping coverage plot."
    else
        echo "Plotting coverage across chromosomes for $species"   
        python3 << EOF
import pandas as pd
import matplotlib.pyplot as plt
import os
import math

# Input file
input_file = "${species_out}/${species}.regions.bed.gz"

# Read file
df = pd.read_csv(input_file, sep="\t", header=None,
                 names=["contig", "start", "end", "coverage"])

# Create output directory
output_dir = "${species_out}/plots"
os.makedirs(output_dir, exist_ok=True)

# Get contigs
contigs = df["contig"].unique()
n_contigs = len(contigs)

# Choose grid size (square-ish)
ncols = math.ceil(math.sqrt(n_contigs))
nrows = math.ceil(n_contigs / ncols)

# Create subplots
fig, axes = plt.subplots(nrows=nrows, ncols=ncols, figsize=(4*ncols, 3*nrows), squeeze=False)

# Plot each contig
for ax, contig in zip(axes.flat, contigs):
    group = df[df["contig"] == contig]
    ax.plot(group["start"], group["coverage"], color="blue", linewidth=0.8)
    ax.set_title(contig, fontsize=9)
    ax.set_xlabel("Position (bp)", fontsize=8)
    ax.set_ylabel("Coverage (X)", fontsize=8)
    ax.grid(True, linestyle="--", alpha=0.5)

# Hide unused axes
for ax in axes.flat[n_contigs:]:
    ax.axis("off")

plt.tight_layout()
plt.savefig(os.path.join(output_dir, "coverage_grid.png"), dpi=300)
plt.close()

print(f"Grid plot saved in: {os.path.join(output_dir, 'coverage_grid.png')}")
EOF
    fi

    # Step 6: Deepvariant
    # Only submit array job if no VCFs exist yet
    if [[ -f "$species_out/${species}.deepvariant.vcf.gz" ]]; then
        echo "VCF files already exist for $species – skipping initial Deepvariant calling"
    else
        echo "No VCF files found — submitting Deepvariant"

    sbatch --wait <<EOT
#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=30:00:00
#SBATCH --mem=45G
#SBATCH --job-name=${species}_deepvariant
#SBATCH --output=${OUTDIR}/logs/${species}_deepvariant.log

conda deactivate

REF="${species_out}/ref/${ref_id}.primary.fa"
BAM="${species_out}/${species}_merged.dedup.bam"
OUTPUT_VCF="${species_out}/${species}.deepvariant.vcf.gz"
THREADS=16

singularity run \
  -B "${DATA}:${DATA}" \
  docker://google/deepvariant:${DEEPVARIANT_VERSION} \
  /opt/deepvariant/bin/run_deepvariant \
    --model_type PACBIO \
    --ref "\$REF" \
    --reads "\$BAM" \
    --output_vcf "\$OUTPUT_VCF" \
    --num_shards "\$THREADS"

echo "Deepvariant job finished"
EOT
    fi    

    conda activate /data/zool-barralab/magd6217/diptera_pipeline
    module load BCFtools/1.14-GCC-11.2.0

    # Step 7: filter out sex chromosomes from vcf
    if [[ ! -f "$species_out/${species}.deepvariant.filtered.vcf.gz" ]]; then
    final_vcf="$species_out/${species}.deepvariant.vcf.gz"
    vcf_noX="$species_out/${species}.noX.vcf.gz"
    # Get accessions for X and Y
    exclude=$(awk '$3=="X" || $3=="Y" {print $1}' "$species_out/ref/${ref_id}.chrom_acc_and_len.txt")
    if [[ -n "$exclude" ]]; then
        # Build bcftools OR expression: CHROM=="OX439486.1" || CHROM=="OX439487.1"
        expr=$(echo "$exclude" | awk '{printf "CHROM==\"%s\" || ", $1}' | sed 's/ || $//')
        bcftools view -e "$expr" "$final_vcf" -Oz -o "$vcf_noX"
        echo "Filtered out for $species: $exclude"
    else
        ln -s "$final_vcf" "$vcf_noX"
        echo "No X or Y chromosome found for $species, using full VCF"
    fi
    bcftools index -t "$vcf_noX"

    #x_chrom=$(tail -n 1 "$species_out/ref/${ref_id}.chrom_acc_and_len.txt" | awk '{print $1}')
    #bcftools view -e "CHROM == '${x_chrom}'" "$final_vcf" -Oz -o "$vcf_noX"
    #echo "Sex chromosome filtered out for $species: $x_chrom"

    # Step 8: summarise VCF stats
    bcftools stats "$vcf_noX" > "$species_out/${species}.deepvariant.vcf.stats.tsv"
    bcftools query -f '[%GT]\n' "$vcf_noX" | sort \
        | uniq -c \
        | sort -nr >> "$species_out/${species}.deepvariant.vcf.genotype_counts.tsv"
    bcftools view -v snps "$vcf_noX" | bcftools query -f '%QUAL\t[%DP]\t[%GQ]\t[%VAF]\n' > "$species_out/${species}.deepvariant.vcf.summary.tsv"

    #Step 9: Quality filter variants (SNPs only, PHRED score, depth, genotype quality, remove hom-alt sites)
    echo "Filtering VCF for $species"
    filtered_vcf="$species_out/${species}.deepvariant.filtered.vcf.gz"
    #get average coverage
    avg_cov=$(tail -n 2 "$species_out/${species}.mosdepth.summary.txt" | head -n 1 | awk '{printf("%d", $4)}')
    max_dp=$((avg_cov * 2))
    echo "Average coverage: $avg_cov, Max depth cutoff: $max_dp"
    bcftools view -m2 -M2 -v snps "$vcf_noX" | \
        bcftools filter -i "FILTER=\"PASS\" && QUAL>15 && FMT/DP>=6 && FMT/DP<=${max_dp} && FMT/GQ>15 && (FMT/GT=\"0/1\" || FMT/GT=\"./.\")" \
        -Oz -o "$filtered_vcf"

    bcftools index "$filtered_vcf"
    echo "Filtered VCF saved to $filtered_vcf"
    else
    echo "Filtered VCF already exists for $species – skipping filtering"
    fi

    #Extract QUAL, DP, GQ from SNPs only after filtering
    if [[ ! -f "$species_out/${species}.deepvariant.filtered.vcf.stats.tsv" ]]; then
    bcftools stats "$filtered_vcf" > "$species_out/${species}.deepvariant.filtered.vcf.stats.tsv"
    bcftools query -f '[%GT]\n' "$filtered_vcf" | sort \
        | uniq -c \
        | sort -nr >> "$species_out/${species}.deepvariant.filtered.vcf.genotype_counts.tsv"
    bcftools view -v snps "$filtered_vcf" | bcftools query -f '%QUAL\t[%DP]\t[%GQ]\t[%VAF]\n' > "$species_out/${species}.deepvariant.filtered.vcf.summary.tsv"
    echo "Filtered VCF stats generated for $species"
    fi

    #Clean up
    [[ -f "$vcf_noX" ]] && rm "$vcf_noX"
    [[ -f "$species_out/${species}_merged.dedup.bam" ]] && rm "$species_out/${species}_merged.bam"
    
done < <(cut -f1-2 "$SPECIES_LIST")

echo "All species processed"
