import pytest

from eviannpy.integrate.annotations import Model
from eviannpy.integrate.placement import ResolvedCds
from eviannpy.integrate.selection import (
    Locus, drop_consumed_protein_models, is_redundant, select_coding_genes,
)
from eviannpy.io.annotation import Feature
from eviannpy.model import CdsCandidate, Interval, ModelSource, Origin, Transcript


def _model(name, source, reference="protein", *, code="=", contained_in=None, start=1, end=100):
    header = Feature("contig", source, "transcript", start, end, ".", "+", ".", "")
    transcript = Transcript(name, "contig", "+", source, (Interval(start, end),), None, ())
    return Model(transcript, header, (header,), "XLOC_1", CdsCandidate(reference, Origin.PROTEIN, code, (), 0, 0),
                 Interval(start, end), contained_in)


def _genes(*placed):
    locus = Locus("XLOC_1", [(model, ResolvedCds(model, region, "ATG", "TAA")) for model, region in placed])
    return select_coding_genes({locus.id: locus}, {})


def _names(genes):
    return [model.transcript_name for gene in genes.values() for model in gene.models]


@pytest.mark.parametrize("source, container, redundant", [
    (ModelSource.ASSEMBLED, None, False),
    (ModelSource.ASSEMBLED, "MSTRG_1:2:3", True),
    (ModelSource.PROTEIN, "MSTRG_1:2:3", False),
    (ModelSource.PROTEIN, "other_protein", True),
    (ModelSource.EXTERNAL, "other_protein", False),
])
def test_contained_models_are_redundant_with_two_exceptions(source, container, redundant):
    assert is_redundant(_model("model", source, contained_in=container)) is redundant


def test_a_protein_only_model_needs_an_unused_protein_and_new_cds_exons():
    cds, other = Interval(10, 39), Interval(50, 79)
    genes, used = _genes(
        (_model("same-protein", ModelSource.PROTEIN, "a"), other),
        (_model("same-cds", ModelSource.PROTEIN, "b"), cds),
        (_model("new", ModelSource.PROTEIN, "c"), other),
        (_model("external-same-cds", ModelSource.EXTERNAL, "d"), cds),
        (_model("weaker", ModelSource.ASSEMBLED, "a", code="k"), cds),
        (_model("rna", ModelSource.ASSEMBLED, "a"), cds),
    )
    assert _names(genes) == ["rna", "weaker", "new"]
    assert used == {"a", "b", "c", "d"}


def test_a_consumed_protein_drops_its_model_and_shrinks_the_gene():
    genes, _ = _genes(
        (_model("rna", ModelSource.ASSEMBLED, "x_EXTERNAL", end=60), Interval(10, 39)),
        (_model("a", ModelSource.PROTEIN, "a"), Interval(50, 79)),
    )
    assert drop_consumed_protein_models(genes, {"not-written": frozenset({"a"})})[0] == genes
    remaining, proteins = drop_consumed_protein_models(genes, {"rna": frozenset({"a"})})
    assert _names(remaining) == ["rna"] and proteins == {"a"}
    assert [gene.span for gene in remaining.values()] == [Interval(1, 60)]
