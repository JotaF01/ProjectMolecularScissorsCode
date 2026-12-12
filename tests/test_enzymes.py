import re
import pytest

from dfa import SiteDFA, PatternDFA
from scanner import scan
from pathlib import Path
from run_puc19 import load_plasmid, find_sites

SITES = {"EcoRI": "GAATTC","BamHI": "GGATCC", "HincII": "GTYRAC"}
MACHINES = {enzyme: PatternDFA(site) for enzyme, site in SITES.items()}

LANGUAGE_TABLE = [
    pytest.param("BamHI", "GGATCC", True, id="BamHI-exact"),
    pytest.param("BamHI", "TTGGATCC", True, id="BamHI-at-end"),
    pytest.param("BamHI", "GGATCC", True, id="BamHI-extra-G"),
    pytest.param("BamHI", "GGATCCGGATCC", True, id="BamHI-two-sites"),
    pytest.param("BamHI", "GGATC", False, id="BamHI-incomplete"),
    pytest.param("BamHI","GGATCCA", False,id="BamHI-extra-base"),
    pytest.param("BamHI", "GAATTC", False, id="BamHIU-vs-EcoRI"),
    pytest.param("HincII","GTCAAC", True, id="HinCII-YC-RA"),
    pytest.param("HincII", "GTCGAC", True, id="HincII-YC-RG"),
    pytest.param("HincII", "GTTAAC", True, id="HincII-YT-RA"),
    pytest.param("HincII","GTTGAC", True, id="HincII-YT-RG"),
    pytest.param("HincII","AGTCAAC", True, id="HincII-proposal"),
    pytest.param("HincII","GTCGTCAAC", True, id="HincII-through-q5"),
    pytest.param("HincII","GTGCAC", False, id="HincII-G-for-Y"),
    pytest.param("HincII","GTCAA", False, id="HincII-incomplete"),
    pytest.param("HincII","GTCAACA", False, id="HincII-extra-base"),
]

@pytest.mark.parametrize("enzyme,word,in_language", LANGUAGE_TABLE)
def test_membership(enzyme,word,in_language):
    assert MACHINES[enzyme].accepts(word)== in_language

SCAN_TABLE = [
    pytest.param("BamHI", "AAGGATCCGGATCC", [3,9], id="BamHI-two-sites"),
    pytest.param("HincII", "GTCGTCAAC", [4], id="HincII-overlap"),
]

@pytest.mark.parametrize("enzyme,sequence, starts", SCAN_TABLE)
def test_scanner_positions(enzyme,sequence,starts):
    assert scan(MACHINES[enzyme],sequence) == starts

@pytest.mark.parametrize("enzyme",["EcoRI","BamHI"])
def test_same_machine_both_ways(enzyme):
    counting = SiteDFA(SITES[enzyme])
    subsets = MACHINES[enzyme]
    assert counting.delta == subsets.delta

def regex_for(site):
    pattern = site.replace("Y", "[CT]").replace("R","[AG]")
    return re.compile(".*"+pattern)

def walk_all(dfa, state=None, word="", seen=None):
    if seen is None:
        state, seen = dfa.start, {}
    seen[state] = word
    for base in "ACGT":
        nxt = dfa.delta[(state,base)]
        if nxt not in seen:
            walk_all(dfa,nxt,word+base, seen)
    return seen

@pytest.mark.parametrize("enzyme",SITES.keys())
def test_full_coverage_against_regex(enzyme):
    dfa = MACHINES[enzyme]
    checker = regex_for(SITES[enzyme])
    reached = walk_all(dfa)

    all_states = {q for q, _ in dfa.delta}
    assert set(reached) == all_states, "some state is never reached"
    tested = 0

    for (q, base), _ in dfa.delta.items():
        word = reached[q]+base
        assert dfa.accepts(word) == bool(checker.fullmatch(word)), word
        tested += 1
    assert tested == 4 * len(all_states), "some transition was skipped"

PUC19 = load_plasmid(Path(__file__).parent.parent / "data" / "pUC19.fasta")
NEBCUTTER = {"EcoRI":[396],"BamHI":[417],"HincII":[429]}

@pytest.mark.parametrize("enzyme",NEBCUTTER.keys())
def test_puc19_mathces_nebcutter(enzyme):
    assert find_sites(MACHINES[enzyme],PUC19)== NEBCUTTER[enzyme]
        