from eviannpy.integrate.candidates import read_candidates, select_candidates
from eviannpy.model import CdsCandidate, Interval, Transcript


def test_external_selection_keeps_protein_support():
    chain = (Interval(10, 20), Interval(30, 40))
    protein = CdsCandidate("protein", "protein", "=", chain, 1, 30)
    other = CdsCandidate("other", "protein", "j", (Interval(15, 20), Interval(30, 40)), 1, 25)
    external = CdsCandidate("new_EXTERNAL", "external", "j", chain, 1, 30)
    tx = Transcript("transcript", "contig", "+", "StringTie", chain, 2, (protein, other, external))
    fallback = ("protein", "=")

    assert select_candidates(tx, (external.reference_id, "j"), fallback) == (fallback, frozenset())
    preferred = (external.reference_id, "k")
    assert select_candidates(tx, preferred, fallback) == (preferred, frozenset({"protein"}))


def test_trmap_strand_blocks_share_the_candidate_list(tmp_path):
    matches = tmp_path / "matches.trmap"
    matches.write_text(
        ">tx chr:1-90 + 1-20,30-90\n"
        "j\tchr\t+\t1\t90\tprotein\t1-20,30-90\n"
        "=\tchr\t+\t1\t90\texact_EXTERNAL\t1-20,30-90\n"
        ">tx chr:1-90 + 1-20,30-90\n"
        "x\tchr\t-\t1\t90\tantisense\t1-90\n"
    )
    tx = read_candidates(matches)["tx"]
    assert {candidate.reference_id for candidate in tx.candidates} == {"protein", "exact_EXTERNAL", "antisense"}
    assert select_candidates(tx, ("exact_EXTERNAL", "="), (None, "u")) == (
        ("exact_EXTERNAL", "="), frozenset({"protein"}),
    )
