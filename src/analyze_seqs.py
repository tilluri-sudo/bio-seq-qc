"""Summarize sequence files and check coding regions."""
import argparse
import csv
import json
from pathlib import Path

from Bio import SeqIO
from Bio.Data import CodonTable
from Bio.SeqUtils import gc_fraction

from validate_seqs import FORMATS, validate_file


def translate_frames(sequence):
    """Translate the three forward reading frames."""
    frames = {}
    for start in range(3):
        part = sequence[start:]
        # Drop leftover bases that do not make a full codon
        part = part[: len(part) - len(part) % 3]
        frames[f"frame_{start + 1}"] = str(part.translate())
    return frames


def check_cds(record):
    """Compare our translation of the CDS with the protein NCBI lists."""
    for feature in record.features:
        if feature.type != "CDS" or "translation" not in feature.qualifiers:
            continue
        qualifiers = feature.qualifiers
        # Use the record's genetic code and starting position, if it lists them
        table = int(qualifiers.get("transl_table", [1])[0])
        offset = int(qualifiers.get("codon_start", [1])[0]) - 1
        coding = feature.extract(record.seq)[offset:].upper()
        if len(coding) % 3 != 0:
            return "FAIL"
        # "*" marks a stop codon; there should be exactly one, at the end
        protein = str(coding.translate(table=table))
        # Some genes start with a codon other than ATG that still makes Met
        start_codons = CodonTable.unambiguous_dna_by_id[table].start_codons
        if offset == 0 and str(coding[:3]) in start_codons:
            protein = "M" + protein[1:]
        expected = qualifiers["translation"][0] + "*"
        return "PASS" if protein == expected else "FAIL"
    # FASTA files have no annotation to compare against
    return "NA"


def analyze_file(path):
    """Yield a summary row and reading frames for each record."""
    for record in SeqIO.parse(path, FORMATS[path.suffix.lower()]):
        sequence = record.seq.upper()
        row = {
            "file": path.name,
            "id": record.id,
            "length": len(sequence),
            # Fraction from 0 to 1; N bases are left out of the calculation
            "gc_fraction": round(gc_fraction(sequence), 4),
            "n_count": sequence.count("N"),
            "cds_check": check_cds(record),
        }
        yield row, translate_frames(sequence)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", help="FASTA or GenBank files")
    parser.add_argument("--outdir", default="outputs")
    parser.add_argument("--min-length", type=int, default=9)
    args = parser.parse_args()

    results = []
    for name in args.files:
        path = Path(name)
        # Stop early so bad input never reaches the summary
        problems = validate_file(path, args.min_length)
        if problems:
            raise SystemExit(f"{path} failed validation: {problems}")
        for row, frames in analyze_file(path):
            results.append((row, frames))
            print(row)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    with open(outdir / "qc_summary.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=results[0][0].keys())
        writer.writeheader()
        writer.writerows(row for row, _ in results)

    detailed = [{**row, "reading_frames": frames} for row, frames in results]
    (outdir / "qc_summary.json").write_text(json.dumps(detailed, indent=2))


if __name__ == "__main__":
    main()