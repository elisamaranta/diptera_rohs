#!/usr/bin/env python3
"""
roh_finder.py - runs-of-homozygosity (ROH) finder

Reads windowed heterozygosity bins (chrom, start, end, cov_sites, het_sites,
het_per_site), classifies bins as inside/outside ROH by comparing each
window's mean heterozygosity to a fraction of the genome-wide average, then
merges adjacent ROH bins into runs.

Usage:
  python roh_finder.py --input FILE.txt --outdir roh_output \
      --outfile runs.txt --min-cov-sites 6000 --window-size 10 --max-gap 20000
"""
import argparse
from pathlib import Path
import pandas as pd

COLUMNS = ["chrom", "start", "end", "cov_sites", "het_sites", "het_per_site"]


def load_bins(path):
    df = pd.read_csv(path, sep="\t", comment="#", header=0, engine="python")
    if not set(COLUMNS).issubset(df.columns):
        # fall back to positional columns if the header doesn't match
        df = pd.read_csv(path, sep="\t", comment="#", header=None, names=COLUMNS, engine="python")
    return df[COLUMNS].sort_values(["chrom", "start"]).reset_index(drop=True)


def genome_avg_het(df):
    return float(df["het_per_site"].mean())


def classify_windows(df, genome_avg, min_cov_sites, window_size, het_fraction):
    """
    Sliding window approach:
    - bins are 10 kb each
    - window_size=20 means a 200 kb window
    - the window slides by 1 bin at a time
    - a bin is marked inside_roh if the rolling mean het in its local window
      is <= het_fraction * genome_avg
    """
    df = df[df["cov_sites"] >= min_cov_sites].copy()
    df["inside_roh"] = False

    for chrom, chrom_df in df.groupby("chrom", sort=False):
        chrom_df = chrom_df.sort_values("start").copy()

        # Rolling mean across consecutive bins
        roll_mean = chrom_df["het_per_site"].rolling(
            window=window_size,
            min_periods=window_size,
            center=True
        ).mean()

        inside = roll_mean <= het_fraction * genome_avg

        # Write results back to the original dataframe
        df.loc[chrom_df.index, "inside_roh"] = inside.fillna(False).to_numpy()

    return df


def build_runs(df, genome_avg, het_fraction, max_gap, min_run_bins):
    """Merge consecutive insideROH bins into runs, bridging gaps <= max_gap bp
    (so a bin that was filtered out, e.g. for low cov_sites, doesn't split a
    real run in two)."""
    inside = df[df["inside_roh"]].sort_values(["chrom", "start"])
    runs, cur = [], None
    for _, row in inside.iterrows():
        if cur and row["chrom"] == cur["chrom"] and row["start"] <= cur["end"] + max_gap:
            cur["end"] = row["end"]
            cur["hets"].append(row["het_per_site"])
        else:
            if cur:
                runs.append(cur)
            cur = {"chrom": row["chrom"], "start": row["start"], "end": row["end"],
                   "hets": [row["het_per_site"]]}
    if cur:
        runs.append(cur)

    out_rows = []
    for r in runs:
        if len(r["hets"]) < min_run_bins:
            continue
        avg_het = sum(r["hets"]) / len(r["hets"])
        if avg_het <= het_fraction * genome_avg:
            out_rows.append([r["chrom"], r["start"], r["end"], len(r["hets"]), avg_het])
    return pd.DataFrame(out_rows, columns=["chrom", "start", "end", "num_bins", "avg_het"])


def main():
    p = argparse.ArgumentParser(description="Find runs of homozygosity from windowed heterozygosity bins.")
    p.add_argument("--input", "-i", required=True)
    p.add_argument("--outdir", "-d", default="roh_output")
    p.add_argument("--outfile", "-o", default="runs_of_homozygosity.txt")
    p.add_argument("--min-cov-sites", type=int, default=6000,
                    help="Minimum covered/callable sites required for a bin to be used (default: 6000).")
    p.add_argument("--window-size", "-w", type=int, default=10,
                    help="Number of consecutive bins averaged together per window (default: 10).")
    p.add_argument("--max-gap", type=int, default=20000,
                    help="Max gap in bp between two ROH bins to still join them into one run (default: 20000, i.e. 20kb).")
    p.add_argument("--bin-size", type=int, default=10000,
                    help="Width of each bin in bp, used only to interpret --max-gap-bins (default: 10000).")
    p.add_argument("--max-gap-bins", type=int, default=None,
                    help="Alternative to --max-gap: max number of consecutive missing bins to tolerate. "
                         "If set, overrides --max-gap as max_gap_bins * bin_size.")
    p.add_argument("--min-run-bins", type=int, default=1,
                    help="Minimum number of bins for a run to be reported.")
    p.add_argument("--het-fraction", type=float, default=0.1,
                    help="A window/run is classified as ROH if its mean het <= this fraction of the genome average (default: 0.1).")
    p.add_argument("--avg-het", type=float, default=None,
                    help="Override the computed genome-wide average heterozygosity.")
    args = p.parse_args()

    max_gap = args.max_gap
    if args.max_gap_bins is not None:
        max_gap = args.max_gap_bins * args.bin_size
        print(f"Using --max-gap-bins {args.max_gap_bins} x --bin-size {args.bin_size} = max_gap {max_gap} bp")

    df = load_bins(args.input)
    genome_avg = args.avg_het if args.avg_het is not None else genome_avg_het(df)
    print(f"Genome-wide average heterozygosity: {genome_avg:.6f}")

    classified = classify_windows(df, genome_avg, args.min_cov_sites, args.window_size, args.het_fraction)
    runs = build_runs(classified, genome_avg, args.het_fraction, max_gap, args.min_run_bins)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    outpath = outdir / args.outfile
    runs.to_csv(outpath, sep="\t", index=False, float_format="%.8f")
    print(f"{len(runs)} ROH runs written to: {outpath}")


if __name__ == "__main__":
    main()
