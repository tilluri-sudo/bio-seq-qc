"""Tests for the gene list reader and unusual coding regions."""
import sys
from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from analyze_seqs import check_cds
from download_seqs import read_genes


def make_record(sequence, protein, **extra):
    """Build a tiny record with one coding region."""
    record = SeqRecord(Seq(sequence), id="test")
    qualifiers = {"translation": [protein]}
    qualifiers.update({key: [value] for key, value in extra.items()})
    location = FeatureLocation(0, len(sequence), strand=1)
    record.features = [SeqFeature(location, type="CDS", qualifiers=qualifiers)]
    return record


@pytest.mark.parametrize("sequence, protein, extra", [
    ("CATGGCCTAA", "MA", {"codon_start": "2"}),  # skips the first base
    ("ATGTGATAA", "MW", {"transl_table": "2"}),  # mitochondrial code
    ("GTGGCCTAA", "MA", {"transl_table": "11"}),  # bacterial GTG start
])
def test_unusual_coding_regions_pass(sequence, protein, extra):
    assert check_cds(make_record(sequence, protein, **extra)) == "PASS"


def test_wrong_protein_fails():
    assert check_cds(make_record("ATGGCCTAA", "MW")) == "FAIL"


def test_gene_list_is_read(tmp_path):
    path = tmp_path / "genes.csv"
    path.write_text("gene,accession\nKIT,NM_000222.3\n")
    assert read_genes(path) == {"KIT": "NM_000222.3"}


def test_gene_list_with_missing_accession_is_rejected(tmp_path):
    path = tmp_path / "genes.csv"
    path.write_text("gene,accession\nKIT,\n")
    with pytest.raises(SystemExit):
        read_genes(path)