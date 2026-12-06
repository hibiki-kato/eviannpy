from pathlib import Path

from eviannpy.io.reads import load_manifest
from eviannpy.stages.transcripts_merge import _junction_counts, _strand


def test_fixture_manifest_resolves_relative_mates():
    fixture = Path(__file__).parent / "data" / "spom-small"
    libraries = load_manifest(fixture / "rnaseq.txt")
    assert len(libraries) == 5
    assert all(library.kind == "fastq" and len(library.paths) == 2 for library in libraries)
    assert libraries[0].paths[0] == fixture.resolve() / "DRR099430_1.fastq.gz"
    assert libraries[-1].paths[-1] == fixture.resolve() / "DRR099440_2.fastq.gz"


def test_junction_counts_use_reference_offsets():
    alignment = "read\t0\tchr\t11\t60\t4S10M3I5N5M1D15N2M\t*\n"
    counts = _junction_counts(iter([alignment, alignment]))
    assert counts == {("chr", 20, 25): 2, ("chr", 31, 46): 2}
    assert _strand(b"GAAAG", 0, 5) == "+"
    assert _strand(b"CAAAC", 0, 5) == "-"
    assert _strand(b"GAAAC", 0, 5) == "."
