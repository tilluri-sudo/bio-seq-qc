"""Quality checks for FASTA and GenBank sequence files."""
import argparse
import sys
from pathlib import Path

from Bio import SeqIO

# File extension -> format name that Biopython expects
FORMATS = {".fasta": "fasta", ".fa": "fasta", ".gb": "genbank", ".gbk": "genbank"}

# N is allowed because it marks a base that could not be determined
ALLOWED_BASES = set("ACGTN")


def validate_file(path, min_length):
    """Return a list of problems found in one file (empty list = pass)."""
    path = Path(path)
    file_format = FORMATS.get(path.suffix.lower())
    if file_format is None:
        return [f"unsupported file type: {path.suffix}"]

    try:
        records = list(SeqIO.parse(path, file_format))
    except (OSError, ValueError) as error:
        return [f"could not read file: {error}"]

    # A file with no records is usually a failed or wrong download
    if not records:
        return ["no records found"]

    problems = []
    seen_ids = set()
    for record in records:
        # Repeated IDs would make results impossible to tell apart
        if record.id in seen_ids:
            problems.append(f"{record.id}: duplicate ID")
        seen_ids.add(record.id)

        # Some GenBank files list a length but contain no actual bases
        if not record.seq.defined:
            problems.append(f"{record.id}: sequence is missing")
            continue

        sequence = str(record.seq).upper()
        if not sequence:
            problems.append(f"{record.id}: empty sequence")
            continue

        # Catches protein letters, RNA (U) and other unexpected characters
        bad_bases = sorted(set(sequence) - ALLOWED_BASES)
        if bad_bases:
            problems.append(f"{record.id}: invalid characters {bad_bases}")

        # Very short sequences may be truncated
        if len(sequence) < min_length:
            problems.append(f"{record.id}: shorter than {min_length} bases")

    return problems


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", help="FASTA or GenBank files")
    parser.add_argument("--min-length", type=int, default=9)
    args = parser.parse_args()

    failed = False
    for path in args.files:
        problems = validate_file(path, args.min_length)
        if problems:
            failed = True
            print(f"FAIL {path}")
            for problem in problems:
                print(f"  - {problem}")
        else:
            print(f"PASS {path}")

    # A nonzero exit code tells automated tools that something failed
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()