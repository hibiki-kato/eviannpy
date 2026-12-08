from eviannpy.integrate.candidates import (
    NO_MATCH, SELECTION_RULES, Match, Selection, keep_accepted_external, read_candidates, select,
)
from eviannpy.model import CdsCandidate, Interval, Origin, Transcript, reference_origin


CHAIN = (Interval(10, 20), Interval(30, 40))


def _transcript(*candidates):
    return Transcript("transcript", "contig", "+", "StringTie", CHAIN, 2, candidates)


def test_external_selection_keeps_protein_support():
    protein = CdsCandidate("protein", Origin.PROTEIN, "=", CHAIN, 1, 30)
    other = CdsCandidate("other", Origin.PROTEIN, "j", (Interval(15, 20), Interval(30, 40)), 1, 25)
    external = CdsCandidate("new_EXTERNAL", Origin.EXTERNAL, "j", CHAIN, 1, 30)
    tx = _transcript(protein, other, external)
    without_externals = Match("protein", "=")

    assert select(tx, Match(external.reference_id, "j"), without_externals) == Selection(without_externals)
    preferred = Match(external.reference_id, "k")
    assert select(tx, preferred, without_externals) == Selection(preferred, frozenset({"protein"}))


def test_rejected_external_moves_to_an_accepted_one():
    rejected = CdsCandidate("a_EXTERNAL", Origin.EXTERNAL, "j", CHAIN, 1, 30)
    accepted = CdsCandidate("b_EXTERNAL", Origin.EXTERNAL, "k", CHAIN, 1, 30)
    selection = select(_transcript(rejected, accepted), Match("a_EXTERNAL", "j"), NO_MATCH)
    assert selection == Selection(Match("b_EXTERNAL", "k"))


def test_without_a_protein_match_the_best_evidence_candidate_is_used():
    rejected = CdsCandidate("a_EXTERNAL", Origin.EXTERNAL, "j", CHAIN, 1, 30)
    weak = CdsCandidate("weak", Origin.PROTEIN, "m", CHAIN, 1, 30)
    strong = CdsCandidate("strong", Origin.PROTEIN, "j", CHAIN, 1, 30)
    tx = _transcript(rejected, weak, strong)
    assert select(tx, Match("a_EXTERNAL", "j"), NO_MATCH) == Selection(Match("strong", "j"))
    assert select(_transcript(rejected), Match("a_EXTERNAL", "j"), NO_MATCH) == Selection(NO_MATCH)


def test_rules_can_be_replaced():
    external = CdsCandidate("a_EXTERNAL", Origin.EXTERNAL, "j", CHAIN, 1, 30)
    tx = _transcript(external)

    def accept_j(transcript, best, protein_best):
        return best if best.class_code == "j" else None

    rules = (SELECTION_RULES[0], keep_accepted_external, accept_j, *SELECTION_RULES[2:])
    assert select(tx, Match("a_EXTERNAL", "j"), NO_MATCH, rules).match == Match("a_EXTERNAL", "j")


def test_reference_origin():
    assert reference_origin("x_EXTERNAL") is Origin.EXTERNAL
    assert reference_origin("XLOC_000001") is Origin.TRANSCRIPT
    assert reference_origin("contig-snap.4") is Origin.ABINITIO
    assert reference_origin("contig-snap.4", "miniprot") is Origin.PROTEIN
    assert reference_origin("anything", "SNAP") is Origin.ABINITIO
    assert reference_origin("XP_1.1") is Origin.PROTEIN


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
    assert select(tx, Match("exact_EXTERNAL", "="), NO_MATCH) == Selection(
        Match("exact_EXTERNAL", "="), frozenset({"protein"}),
    )
