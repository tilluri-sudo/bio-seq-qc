"""Draw a bar chart of GC content from the QC summary."""
import argparse
import csv
from pathlib import Path

import matplotlib

# "Agg" saves the chart to a file without opening a window
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_gc(path):
    """Return {gene: GC percent} using the GenBank rows only."""
    values = {}
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            name = Path(row["file"])
            # FASTA and GenBank rows repeat each gene, so keep one of them
            if name.suffix == ".gb":
                values[name.stem] = float(row["gc_fraction"]) * 100
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", default="outputs/qc_summary.csv")
    parser.add_argument("--out", default="outputs/gc_content.png")
    args = parser.parse_args()

    values = read_gc(args.summary)
    if not values:
        raise SystemExit("No GenBank results found. Run analyze_seqs.py first.")

    fig, ax = plt.subplots(figsize=(6, 4))
    bars = ax.bar(list(values), list(values.values()))
    ax.bar_label(bars, fmt="%.1f%%")
    ax.set_ylabel("GC content (%)")
    ax.set_title("GC content of four reference transcripts")
    # Start at zero so differences are not visually exaggerated
    ax.set_ylim(0, 65)
    fig.tight_layout()
    fig.savefig(args.out, dpi=150)
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()