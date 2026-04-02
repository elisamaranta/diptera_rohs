#!/usr/bin/env python3
"""
09_roh_finder.py
Usage example:
  python 09_roh_finder.py --input GCA_916048285.2.genomewide_heterozygosity.filtered.txt \
                      --outdir roh_output --outfile runs_of_homozygosity.txt
You can optionally pass --avg-het to override the computed genome-wide average.
"""
import argparse
from pathlib import Path
from statistics import mean
from collections import defaultdict
from itertools import islice
import pandas as pd

def compute_average_het(input_path):
    # read skipping commented lines that start with '#'
    df = pd.read_csv(input_path, sep="\t", comment='#', header=0, engine='python')
    if "het_per_site" in df.columns:
        return float(df["het_per_site"].mean())
    elif {"het_sites", "cov_sites"}.issubset(df.columns):
        return float((df["het_sites"] / df["cov_sites"]).mean())
    else:
        raise ValueError("Input file must contain 'het_per_site' or both 'het_sites' and 'cov_sites' columns.")

def filter_consecutive_bins(data_path, average_genome_wide_heterozygosity,
                            consecutive_bins=10, min_cov_sites=0):
    """
    Read the input file, group bins by chromosome, then call filter_bins
    to classify bins into insideROH vs outsideROH lists.
    """
    outsideROH = []
    insideROH = []
    lines = defaultdict(list)

    # Read file (skip comment lines)
    with open(data_path, 'r') as f:
        # try to skip a header if it exists (line starting with "chrom" or "#")
        first = next(f)
        if first.strip().startswith('#') or "chrom" in first:
            # if header or commented, continue reading rest
            # if header line contains column names, don't re-parse it
            # else if it was data, we still skip -- but most files have a header
            pass
        else:
            # if first line was actual data, process it
            parts = first.strip().split('\t')
            if len(parts) >= 6:
                chrom, start, end, cov_sites, het_sites, het_per_site = parts[:6]
                lines[chrom].append((int(start), int(end), int(cov_sites), float(het_per_site)))

        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')
            if len(parts) < 6:
                continue
            chrom, start, end, cov_sites, het_sites, het_per_site = parts[:6]
            lines[chrom].append((int(start), int(end), int(cov_sites), float(het_per_site)))

    # call the classifier
    outsideROH, insideROH = filter_bins(lines, average_genome_wide_heterozygosity,
                                        consecutive_bins, min_cov_sites, outsideROH, insideROH)
    return outsideROH, insideROH

def filter_bins(lines, average_genome_wide_heterozygosity, consecutive_bins,
                min_cov_sites, outsideROH, insideROH):
    """
    For each chromosome, examine non-overlapping windows of `consecutive_bins`.
    Compute the mean heterozygosity among bins in the window that meet min_cov_sites,
    and classify bins in that window as inside/outside ROH based on:
      het_window_avg <= 0.10 * average_genome_wide_heterozygosity => insideROH
    """
    for chrom, bin_list in lines.items():
        # ensure bins are sorted by start
        bin_list.sort(key=lambda x: x[0])
        for i in range(0, len(bin_list), consecutive_bins):
            window = list(islice(bin_list, i, i + consecutive_bins))
            # heterozygosity values only from sufficiently covered bins
            window_hets = [b[3] for b in window if b[2] >= min_cov_sites]
            if not window_hets:
                continue
            # compute numeric average
            het_avg = mean(window_hets)
            # classify each bin in the window (but only those meeting min_cov_sites)
            for (start, end, cov_sites, het_per_site) in window:
                if cov_sites < min_cov_sites:
                    continue
                if het_avg <= 0.1 * average_genome_wide_heterozygosity:
                    insideROH.append([chrom, start, end, cov_sites, het_per_site])
                else:
                    outsideROH.append([chrom, start, end, cov_sites, het_per_site])
    return outsideROH, insideROH

def identity_runs_of_homozygosity(insideROH, average_genome_wide_heterozygosity,
                                  outdir, outfile, max_gap=1, min_run_bins=1):
    """
    Group adjacent/nearby insideROH bins into runs.
      - max_gap: maximum allowed gap (in bases) between successive bins to consider them contiguous.
      - min_run_bins: minimum nu3mber of bins in a run to be reported.
    Filter runs by run-average heterozygosity: avg_run_het <= 0.10 * genome_avg.
    Write results `chrom start end num_bins avg_het` to file.
    """
    # sort insideROH by chrom then start
    inside_sorted = sorted(insideROH, key=lambda x: (x[0], x[1]))
    runs = []
    cur_run = []

    prev_chrom = None
    prev_end = None

    for chrom, start, end, cov_sites, het_per_site in inside_sorted:
        if not cur_run:
            cur_run = [(chrom, start, end, het_per_site)]
            prev_chrom = chrom
            prev_end = end
            continue

        # if same chromosome and gap small enough -> extend current run
        if chrom == prev_chrom and start <= prev_end + max_gap:
            cur_run.append((chrom, start, end, het_per_site))
            prev_end = end
        else:
            # finalize previous run
            runs.append(cur_run)
            cur_run = [(chrom, start, end, het_per_site)]
            prev_chrom = chrom
            prev_end = end

    if cur_run:
        runs.append(cur_run)

    # prepare output directory/file
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    outpath = outdir / outfile

    with open(outpath, 'w') as out:
        out.write("chrom\tstart\tend\tnum_bins\tavg_het\n")
        for run in runs:
            if len(run) < min_run_bins:
                continue
            avg_het = mean([r[3] for r in run])
            if avg_het <= 0.1 * average_genome_wide_heterozygosity:
                chrom = run[0][0]
                run_start = run[0][1]
                run_end = run[-1][2]
                out.write(f"{chrom}\t{run_start}\t{run_end}\t{len(run)}\t{avg_het:.8f}\n")

    return str(outpath)

def main():
    parser = argparse.ArgumentParser(description="Find runs of homozygosity (ROH) from genome-wide heterozygosity bins.")
    parser.add_argument("--input", "-i", required=True, help="Input tab-delimited file (chrom start end cov_sites het_sites het_per_site).")
    parser.add_argument("--outdir", "-d", default="roh_output", help="Output directory.")
    parser.add_argument("--outfile", "-o", default="runs_of_homozygosity.txt", help="Output filename.")
    parser.add_argument("--consecutive-bins", "-b", type=int, default=10, help="Number of consecutive bins per window.")
    parser.add_argument("--min-cov", type=int, default=0, help="Minimum covered sites per bin to be considered (if file already filtered, set 0).")
    parser.add_argument("--avg-het", type=float, default=None, help="Override genome-wide average heterozygosity (optional).")
    parser.add_argument("--max-gap", type=int, default=1, help="Max gap (bp) between bins to join in a run.")
    parser.add_argument("--min-run-bins", type=int, default=1, help="Minimum number of bins to report a run.")
    args = parser.parse_args()

    if args.avg_het is not None:
        avg_het = args.avg_het
        print(f"Using provided genome-wide average het: {avg_het}")
    else:
        avg_het = compute_average_het(args.input)
        print(f"Computed genome-wide average het from file: {avg_het}")

    outsideROH, insideROH = filter_consecutive_bins(
        args.input,
        avg_het,
        consecutive_bins=args.consecutive_bins,
        min_cov_sites=args.min_cov
    )

    outpath = identity_runs_of_homozygosity(
        insideROH,
        avg_het,
        args.outdir,
        args.outfile,
        max_gap=args.max_gap,
        min_run_bins=args.min_run_bins
    )
    print(f"ROH runs written to: {outpath}")

if __name__ == "__main__":
    main()
