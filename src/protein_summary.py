"""Summarize the proteins annotated in GenBank files."""
import argparse
import csv
from pathlib import Path

from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# The 20 standard amino acids
STANDARD = set("ACDEFGHIKLMNPQRSTVWY")


def summarize_protein(protein):
    """Return length, molecular weight (kDa) and isoelectric point."""
    # Unusual letters such as X have no single weight, so reject them
    if not protein or set(protein) - STANDARD:
        raise ValueError("protein contains non-standard amino acids")
    analysis = ProteinAnalysis(protein)
    return {
        "amino_acids": len(protein),
        "weight_kda": round(analysis.molecular_weight() / 1000, 1),
        # The pH at which the protein has no overall charge
        "isoelectric_point": round(analysis.isoelectric_point(), 2),
    }


def proteins_in(path):
    """Yield the first annotated protein of each record."""
    for record in SeqIO.parse(path, "genbank"):
        for feature in record.features:
            if feature.type == "CDS" and "translation" in feature.qualifiers:
                yield record.id, feature.qualifiers["translation"][0]
                break


def make_table(rows):
    """Return the results as a Markdown table."""
    lines = [
        "| Gene | Amino acids | Weight (kDa) | Isoelectric point |",
        "|---|---|---|---|",
    ]
    for row in rows:
        # The file name without ".gb" is the gene name
        lines.append(
            f"| {Path(row['file']).stem} | {row['amino_acids']} "
            f"| {row['weight_kda']} | {row['isoelectric_point']} |"
        )
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", help="GenBank files")
    parser.add_argument("--out", default="outputs/protein_summary.csv")
    args = parser.parse_args()

    rows = []
    for name in args.files:
        for record_id, protein in proteins_in(name):
            row = {"file": Path(name).name, "id": record_id}
            row.update(summarize_protein(protein))
            rows.append(row)
    if not rows:
        raise SystemExit("No annotated proteins found. Use GenBank (.gb) files.")

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    # Show the table and save a copy next to the CSV file
    table = make_table(rows)
    print(table)
    out.with_suffix(".md").write_text(table + "\n")


if __name__ == "__main__":
    main()