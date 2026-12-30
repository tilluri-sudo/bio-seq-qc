"""Tests for the validator and the analysis script."""
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from analyze_seqs import analyze_file
from validate_seqs import validate_file

FIXTURES = ROOT / "data" / "fixtures"
GENES = ["KIT", "PDGFRA", "TP53", "BRCA1"]
PANEL = [ROOT / "data" / "raw" / f"{g}.{e}" for g in GENES for e in ("fasta", "gb")]


def run_batch(files, outdir):
    """Run the analysis script the same way a user would."""
    command = [sys.executable, str(ROOT / "src" / "analyze_seqs.py")]
    command += [str(f) for f in files] + ["--outdir", str(outdir)]
    subprocess.run(command, check=True)
    rows = json.loads((outdir / "qc_summary.json").read_text())
    for row in rows:
        del row["reading_frames"]
    return rows


@pytest.mark.parametrize("text", [
    "",                                  # no records
    ">a\nATGXXXATG\n",                   # invalid characters
    ">a\nATG\n",                         # too short
    ">a\nATGGCCTAA\n>a\nATGGCCTAA\n",    # duplicate ID
])
def test_validator_rejects_bad_input(tmp_path, text):
    path = tmp_path / "bad.fasta"
    path.write_text(text)
    assert validate_file(path, 9)


def test_values_match_hand_calculation():
    rows = [row for row, _ in analyze_file(FIXTURES / "small.fasta")]
    # seq1 ATGGCCTAA: 4 G/C out of 9 bases, no N
    # seq2 ATGNNNGGGTAA: 4 G/C out of 9 known bases, 3 N
    assert [r["length"] for r in rows] == [9, 12]
    assert [r["gc_fraction"] for r in rows] == [0.4444, 0.4444]
    assert [r["n_count"] for r in rows] == [0, 3]


def test_cds_check_passes_on_genbank():
    row, _ = next(analyze_file(FIXTURES / "small.gb"))
    assert row["cds_check"] == "PASS"


def check_batch_matches_single(files, tmp_path):
    batch = run_batch(files, tmp_path / "batch")
    single = []
    for number, path in enumerate(files):
        single += run_batch([path], tmp_path / str(number))
    assert batch == single


def test_batch_matches_single_fixtures(tmp_path):
    check_batch_matches_single(
        [FIXTURES / "small.fasta", FIXTURES / "small.gb"], tmp_path)


# Skipped where the downloads are absent, such as on GitHub
@pytest.mark.skipif(not all(p.exists() for p in PANEL), reason="panel not downloaded")
def test_batch_matches_single_panel(tmp_path):
    check_batch_matches_single(PANEL, tmp_path)
    