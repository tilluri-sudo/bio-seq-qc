"""Download the four-gene panel from NCBI in FASTA and GenBank formats."""
import argparse
import time
from pathlib import Path

from Bio import Entrez

# Version numbers are fixed so everyone gets the same sequences
PANEL = {
    "KIT": "NM_000222.3",
    "PDGFRA": "NM_006206.6",
    "TP53": "NM_000546.6",
    "BRCA1": "NM_007294.4",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--email", required=True, help="NCBI asks for a contact email")
    parser.add_argument("--outdir", default="data/raw")
    args = parser.parse_args()

    Entrez.email = args.email
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    for gene, accession in PANEL.items():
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