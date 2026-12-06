from eviannpy.integrate.candidates import select_candidates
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
