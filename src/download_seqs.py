"""Download transcripts listed in a CSV file from NCBI (FASTA and GenBank)."""
import argparse
import csv
import time
from pathlib import Path

from Bio import Entrez


def read_genes(path):
    """Return {gene: accession} from a CSV with columns gene,accession."""
    genes = {}
    # utf-8-sig also handles files saved by Excel
    with open(path, newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            gene = (row.get("gene") or "").strip()
            accession = (row.get("accession") or "").strip()
            if not gene or not accession:
                raise SystemExit(f"{path}: every row needs a gene and an accession")
            genes[gene] = accession
    if not genes:
        raise SystemExit(f"{path}: no genes listed")
    return genes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--email", required=True, help="NCBI asks for a contact email")
    parser.add_argument("--genes", default="genes.csv")
    parser.add_argument("--outdir", default="data/raw")
    args = parser.parse_args()

    genes = read_genes(args.genes)
    Entrez.email = args.email
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    for gene, accession in genes.items():
        # Each pair is (NCBI format name, file extension)
        for rettype, extension in [("fasta", "fasta"), ("gb", "gb")]:
            with Entrez.efetch(db="nuccore", id=accession,
                               rettype=rettype, retmode="text") as handle:
                (outdir / f"{gene}.{extension}").write_text(handle.read())
            # Pause so we do not send NCBI requests too quickly
            time.sleep(0.5)
        print(f"Downloaded {gene} ({accession})")


if __name__ == "__main__":
    main()