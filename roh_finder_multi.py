#!/usr/bin/env python3
"""Find ROH-like runs from a wide heterozygosity table with multiple samples.

Input columns:
  chrom, start, end, <sample>_het_per_site

Output:
  <outdir>/<prefix>_<sample>.txt
"""

from __future__ import annotations

import argparse
from pathlib import Path
from statistics import mean

import pandas as pd

THRESHOLD = 0.1  # inside-ROH threshold = 10% of genome-wide mean het


def get_samples(df: pd.DataFrame) -> list[str]:
    suffix = "_het_per_site"
    samples = [c[: -len(suffix)] for c in df.columns if c.endswith(suffix)]
    if not samples:
        raise ValueError("No samples found. Expected columns like '<sample>_het_per_site'.")
    return samples


def load_input(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", comment="#")
    for col in ("chrom", "start", "end"):
        if col not in df.columns:
            raise ValueError(f"Missing required column: {col}")
    df["start"] = pd.to_numeric(df["start"], errors="coerce")
    df["end"] = pd.to_numeric(df["end"], errors="coerce")
    return df.dropna(subset=["chrom", "start", "end"]).copy()


def average_het(df: pd.DataFrame, samples: list[str], override: float | None) -> dict[str, float]:
    if override is not None:
        return {s: override for s in samples}

    avgs = {}
    for s in samples:
        col = f"{s}_het_per_site"
        if col not in df.columns:
            raise ValueError(f"Missing expected column: {col}")
        avgs[s] = float(pd.to_numeric(df[col], errors="coerce").mean() or 0.0)
    return avgs


def sample_bins(df: pd.DataFrame, samples: list[str]) -> dict[str, list[tuple[str, int, int, int, float | None]]]:
    bins = {s: [] for s in samples}
    for _, row in df.iterrows():
        chrom = str(row["chrom"])
        start = int(row["start"])
        end = int(row["end"])
        cov_sites = end - start
        for s in samples:
            val = pd.to_numeric(row.get(f"{s}_het_per_site"), errors="coerce")
            bins[s].append((chrom, start, end, cov_sites, None if pd.isna(val) else float(val)))
    return bins


def call_runs(
    bins: list[tuple[str, int, int, int, float | None]],
    genome_avg_het: float,
    consecutive_bins: int,
    min_cov: int,
    max_gap: int,
    min_run_bins: int,
) -> list[tuple[str, int, int, int, float]]:
    if not bins:
        return []

    inside = []
    bins = sorted(bins, key=lambda x: (x[0], x[1]))

    for chrom in sorted({b[0] for b in bins}):
        chrom_bins = [b for b in bins if b[0] == chrom]
        for i in range(0, len(chrom_bins), consecutive_bins):
            window = [b for b in chrom_bins[i : i + consecutive_bins] if b[3] >= min_cov and b[4] is not None]
            if not window:
                continue
            window_avg = mean(b[4] for b in window if b[4] is not None)
            if window_avg > THRESHOLD * genome_avg_het:
                continue
            inside.extend(window)

    runs = []
    cur = []
    prev_chrom = None
    prev_end = None

    for chrom, start, end, cov, het in sorted(inside, key=lambda x: (x[0], x[1])):
        if not cur or chrom != prev_chrom or start > prev_end + max_gap:
            if len(cur) >= min_run_bins:
                runs.append(cur)
            cur = [(chrom, start, end, cov, het)]
        else:
            cur.append((chrom, start, end, cov, het))
        prev_chrom, prev_end = chrom, end

    if len(cur) >= min_run_bins:
        runs.append(cur)

    return [
        (run[0][0], run[0][1], run[-1][2], len(run), mean(b[4] for b in run if b[4] is not None))
        for run in runs
        if run and mean(b[4] for b in run if b[4] is not None) <= THRESHOLD * genome_avg_het
    ]


def write_runs(path: Path, runs: list[tuple[str, int, int, int, float]]) -> None:
    with path.open("w") as fh:
        fh.write("chrom\tstart\tend\tnum_bins\tavg_het\n")
        for chrom, start, end, n_bins, avg_het in runs:
            fh.write(f"{chrom}\t{start}\t{end}\t{n_bins}\t{avg_het:.8f}\n")


def main() -> None:
    p = argparse.ArgumentParser(description="Find ROH-like runs from a wide heterozygosity table.")
    p.add_argument("-i", "--input", required=True, help="Tab-delimited input table.")
    p.add_argument("-d", "--outdir", default="roh_output", help="Output directory.")
    p.add_argument("-o", "--outfile-prefix", default="runs_of_homozygosity", help="Output file prefix.")
    p.add_argument("-b", "--consecutive-bins", type=int, default=10, help="Bins per non-overlapping window.")
    p.add_argument("--min-cov", type=int, default=0, help="Minimum covered sites per bin.")
    p.add_argument("--avg-het", type=float, default=None, help="Override genome-wide average het for all samples.")
    p.add_argument("--max-gap", type=int, default=1, help="Maximum bp gap allowed when merging bins into a run.")
    p.add_argument("--min-run-bins", type=int, default=1, help="Minimum bins required to report a run.")
    args = p.parse_args()

    df = load_input(args.input)
    samples = get_samples(df)
    avg = average_het(df, samples, args.avg_het)
    bins = sample_bins(df, samples)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    for sample in samples:
        runs = call_runs(
            bins[sample],
            avg[sample],
            consecutive_bins=args.consecutive_bins,
            min_cov=args.min_cov,
            max_gap=args.max_gap,
            min_run_bins=args.min_run_bins,
        )
        outpath = outdir / f"{args.outfile_prefix}_{sample}.txt"
        write_runs(outpath, runs)
        print(f"{sample}: wrote {len(runs)} runs -> {outpath}")


if __name__ == "__main__":
    main()
