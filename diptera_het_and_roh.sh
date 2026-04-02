#!/bin/bash
#SBATCH --job-name=diptera_variants

# ------------------------------------------------------------
# diptera_variants.sh
#
# Description:
# This pipeline calculates genome-wide heterozygosity and identifies
# runs of homozygosity (ROH) for multiple Diptera species.
#
# For each species, the script:
#   1. Generates fixed-size genomic windows (default: 10 kb),
#      excluding sex chromosomes (X and Y).
#   2. Computes the number of callable sites per window from
#      per-base coverage (mosdepth output), applying depth filters.
#   3. Counts heterozygous variants per window from a filtered VCF.
#   4. Calculates heterozygosity per site (het_sites / cov_sites).
#   5. Computes genome-wide average heterozygosity.
#   6. Runs an external ROH detection script to identify regions
#      of reduced heterozygosity (putative ROH).
#
# Inputs (per species):
#   - Filtered VCF: <species>.deepvariant.filtered.vcf.gz
#   - Per-base coverage: <species>.per-base.bed.gz
#   - Mosdepth summary: <species>.mosdepth.summary.txt
#   - Reference chromosome info: ref/<ref_id>.chrom_acc_and_len.txt
#
# Outputs:
#   - Genome-wide heterozygosity table:
#       het_results/<species>_gw_het.txt
#   - Average heterozygosity:
#       het_results/<species>_het_average.txt
#   - ROH calls:
#       roh_results/<species>_runs_of_homozygosity.txt
#
# Notes:
#   - Only windows with sufficient callable sites (>=6000 bp) are retained.
#   - Maximum depth threshold is set dynamically (2x mean coverage).
#   - ROH detection is performed using 09_roh_finder.py.
#
# ------------------------------------------------------------

set -euo pipefail
set -x

# Adjust these paths for your system
DATA=/data/zool-barralab/magd6217
SPECIES_LIST=$DATA/diptera/diptera_species_assembly_joined.tsv
OUTDIR=$DATA/diptera/results

# Activate conda env
module load Anaconda3
source $(conda info --base)/etc/profile.d/conda.sh
conda activate /data/zool-barralab/magd6217/diptera_pipeline

# Load necessary modules and scripts
module load SAMtools/1.16.1-GCC-11.3.0
module load BEDTools/2.30.0-GCC-11.2.0

ROH_SCRIPT="$DATA/diptera/scripts/09_roh_finder.py"

mkdir -p "$OUTDIR" logs

# -------- Functions -------- #

#Getting genome wide heterozygosity
gw_het_calc() {
  local species=$1
  local ref_id=$2
  local indir=$3
  local outdir=$4
  local WINDOW=10000

  # Files
  local CHROM_FILE="$indir/ref/${ref_id}.chrom_acc_and_len.txt"
  local PER_BASE="$indir/${species}.per-base.bed.gz"
  local VCF="$indir/${species}.deepvariant.filtered.vcf.gz"
  local OUT="${outdir}/${species}_gw_het.txt"
  local MOSDEPTH="$indir/${species}.mosdepth.summary.txt"

  mkdir -p "$outdir"

  # 1. Create genome windows (10 kb) excluding X and Y chromosomes
  awk '$3 != "X" && $3 != "Y"' "$CHROM_FILE" | cut -f1,2 | \
    bedtools makewindows -g - -w "$WINDOW" > "${outdir}/windows_10kb.bed"

  # 2. Count callable sites per window (6 <= cov <= MAX_DEPTH)
  local MAX_DEPTH
  MAX_DEPTH=$(tail -n 2 "$MOSDEPTH" | head -n 1 | awk '{print $4*2}')
  echo "Max depth: $MAX_DEPTH"

  # Generate callable site counts from BAM directly
  zcat "$PER_BASE" |
    awk -v maxd="$MAX_DEPTH" '$4>=6 && $4<=maxd' |
    bedtools intersect -a "${outdir}/windows_10kb.bed" -b - -wo |
    awk 'BEGIN{OFS="\t"} {cov[$1"\t"$2"\t"$3]+=$NF} 
         END{for (k in cov) print k, cov[k]}' | \
    sort -k1,1 -k2,2n > "${outdir}/cov_sites.bed"

  # 3. Count heterozygous sites per window (depth-filtered within VCF)
  bcftools view -i "GT='het'" -Ou "$VCF" | \
    bcftools query -f'%CHROM\t%POS0\t%END\n' | \
    bedtools intersect -a "${outdir}/windows_10kb.bed" -b stdin -c > "${outdir}/het_sites.bed"

  # 4. Combine counts and calculate heterozygosity per callable site
  echo -e "chrom\tstart\tend\tcov_sites\thet_sites\thet_per_site" > "$OUT"
  paste "${outdir}/cov_sites.bed" "${outdir}/het_sites.bed" | \
  awk 'BEGIN{OFS="\t"}
       {cov=$4; het=$8; rate=(cov>0)?het/cov:0}
       cov >= 6000 {print $1,$2,$3,cov,het,rate}' \
  >> "$OUT"

  # 5. Clean up
  rm -f "${outdir}/windows_10kb.bed" "${outdir}/cov_sites.bed" "${outdir}/het_sites.bed"
}

# -------- Main Pipeline -------- #

while read -r species ref_id othercols; do
  echo "Processing $species"
  species_out=$OUTDIR/$species
    [[ -z "$species" ]] && continue

    #Get genome-wide heterozygosity
    mkdir -p "$species_out/het_results"
    if [[ ! -f "$species_out/het_results/${species}_gw_het.txt" ]]; then
      if [[ -f "$species_out/${species}.deepvariant.filtered.vcf.gz" ]]; then
        vcf="$species_out/${species}.deepvariant.filtered.vcf.gz"

        echo "Calculating genome-wide heterozygosity for $species"
        gw_het_calc "$species" "$ref_id" "$species_out" "$species_out/het_results"
        AVG_HET=$(awk 'NR>1 {sum+=$6; n++} END {if(n>0) print sum/n; else print 0}' "$species_out/het_results/${species}_gw_het.txt")
        echo -e "${species}\t${AVG_HET}" > "$species_out/het_results/${species}_het_average.txt"
        echo "Genome-wide heterozygosity calculated."

        #Run ROH finder
        mkdir -p "$species_out/roh_results"
        python "$ROH_SCRIPT" --input "$species_out/het_results/${species}_gw_het.txt" \
          --outdir "$species_out/roh_results" --outfile "${species}_runs_of_homozygosity.txt"
        else 
          echo "VCF file not found for $species, cannot calculate heterozygosity."
        fi
      else
      echo "Heterozygosity results already exist for $species. Skipping gw_het_calc and ROH finder."
    fi
  
done < "$SPECIES_LIST"
