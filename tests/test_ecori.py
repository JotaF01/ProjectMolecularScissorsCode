from pathlib import Path

import pytest

from dfa import SiteDFA, PatternDFA
from jflap import load_jff
from scanner import scan


JFF_FILE = Path(__file__).parent.parent / "jflap" / "EcoRIScannerDFA.jff"
ECORI = SiteDFA("GAATTC")


ACCEPTED = [
    "GAATTC",
    "AAGAATTC",
    "GAGAATTC",
    "GGAATTC",
    "GAATTCGAATTC",
]

@pytest.mark.parametrize("word", ACCEPTED)
def test_accepted(word):
    assert ECORI.accepts(word) is True

REJECTED = [
    "",
    "GAATT",
    "GAATTCA",
    "GAATTG",
    "GAATCC",
]

@pytest.mark.parametrize("word", REJECTED)
def test_rejected(word):
    assert ECORI.accepts(word) is False

SCAN_CASES = [
    ("AAGAATTCTT", [3]),
    ("GAATTCGAATTC", [1, 7]),
    (" acgt gaattc", [5]),
    ("ACGTACGT",   []),
]

@pytest.mark.parametrize("sequence, expected", SCAN_CASES)
def test_scan(sequence, expected):
    assert scan(ECORI, sequence) == expected


def test_jflap_matches_code():
    delta, start, finals = load_jff(JFF_FILE)
    assert start == ECORI.start
    assert finals == {ECORI.final}
    assert delta == ECORI.delta

BAMHI_FILE = Path(__file__).parent.parent / "jflap" / "BamHIScannerDFA.jff"
BAMHI = SiteDFA("GGATCC")

def test_bamhi_jflap_matches_code():
    delta, start, finals = load_jff(BAMHI_FILE)
    assert start == BAMHI.start
    assert finals == {BAMHI.final}
    assert delta == BAMHI.delta

HINCII_FILE = Path(__file__).parent.parent / "jflap" / "HincIIScannerDFA.jff"
HINCII = PatternDFA("GTYRAC")

def test_hincii_jflap_matches_code():
    delta, start, finals = load_jff(HINCII_FILE)
    assert start == HINCII.start
    assert finals == {HINCII.final}
    assert delta == HINCII.delta