"""Tests for the protein summary."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from protein_summary import summarize_protein


def test_small_protein():
    # Glycine-alanine weighs about 146 daltons, or 0.1 kDa
    result = summarize_protein("GA")
    assert result["amino_acids"] == 2
    assert result["weight_kda"] == 0.1


def test_unknown_amino_acid_is_rejected():
    with pytest.raises(ValueError):
        summarize_protein("MAX")