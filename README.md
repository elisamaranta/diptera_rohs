# diptera_rohs
Supplementary code and data from the manuscript "Assessing signatures of inbreeding and population decline among British flies using reference genomes"

Code description:

R_main_analysis.R - Analysis of ROH and Average Heterozygosity values along ecological and phylogenetic data across flies.

diptera_het_and_roh.sh - ROH and heterozygosity analysis from variant data across species.

diptera_variant_calling.sh - Variant calling pipeline from raw read files and ref genomes.

roh_finder.py - Python script which produces list of ROHs from a heterozygosity summary file. This summary file divides the genome into windows of a given size (e.g. 10 kb) and summarises the callable sites (cov_sites) and heterozygous sites (het_sites) across windows.

### Example input file

| chrom       | start | end   | cov_sites | het_sites | het_per_site |
|------------|------:|------:|----------:|----------:|-------------:|
| OX639993.1 |     0 | 10000 |      9996 |         8 |   0.00080032 |
| OX639993.1 | 10000 | 20000 |     10000 |        13 |   0.0013     |
| OX639993.1 | 20000 | 30000 |     10000 |        28 |   0.0028     |
| OX639993.1 | 30000 | 40000 |     10000 |        39 |   0.0039     |
| OX639993.1 | 40000 | 50000 |     10000 |        45 |   0.0045     |
| OX639993.1 | 50000 | 60000 |     10000 |        28 |   0.0028     |
| OX639993.1 | 60000 | 70000 |     10000 |        33 |   0.0033     |

roh_finder_multi.py - ROH analysis script from a heterozygosity summary file for multiple individual VCFs (as in SLiM simulation outputs).
