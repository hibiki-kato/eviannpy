from pathlib import Path

from eviannpy.cli import _evidence_mode
from eviannpy.stages.common import EvidenceMode


def test_external_cds_mode_follows_checkpoint_alignments(tmp_path):
    genome, proteins, external = map(Path, ("genome.fna", "proteins.faa", "external.gff3"))
    alignment = tmp_path / "genome.fna.proteins.faa.uniq.palign.gff"
    checkpoint = {alignment.name: alignment}
    assert _evidence_mode(None, genome, proteins, checkpoint) is EvidenceMode.PROTEIN_ONLY
    assert _evidence_mode(external, genome, None, None) is EvidenceMode.EXTERNAL_CDS_ONLY
    assert _evidence_mode(external, genome, proteins, None) is None
    alignment.touch()
    assert _evidence_mode(external, genome, proteins, checkpoint) is EvidenceMode.EXTERNAL_CDS_ONLY
    alignment.write_text("protein alignment\n")
    assert _evidence_mode(external, genome, proteins, checkpoint) is EvidenceMode.PROTEIN_AND_EXTERNAL_CDS
