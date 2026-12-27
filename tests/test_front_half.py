from collections import Counter
import gzip
from pathlib import Path
from shutil import which

import pytest

from eviannpy.io.annotation import read_features
from eviannpy.io.reads import load_manifest
from eviannpy.stages.common import EvidenceMode, Inputs
from eviannpy.stages.splice_filter import _split_off_models, prepare_transcripts
from eviannpy.stages.transcripts_merge import _junction_counts, _strand
from eviannpy.tools import Tools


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


@pytest.mark.skipif(not all(map(which, ("gffread", "gffcompare"))), reason="requires gffread and gffcompare")
def test_prepare_transcripts_with_no_single_exon_models(tmp_path, monkeypatch):
    fixture = Path(__file__).resolve().parent / "data" / "spom-checkpoint"
    monkeypatch.chdir(tmp_path)
    tools = Tools(Path("tools.log"))
    config = Inputs(
        genome=Path("genome.fna"), proteins=Path("soct.faa"), threads=1, max_intron=112210,
        min_prot=75, lnc_min_tpm=0.0, partial=False, mito=Path("mito.txt"), external=None,
        mode=EvidenceMode.PROTEIN_ONLY,
    )
    gtf = config.file("merged.gtf")
    original = gzip.decompress((fixture / f"{gtf}.gz").read_bytes())
    gtf.write_bytes(tools.run("gffread", "-T", "-U", stdin=original))
    palign = config.protein_alignment
    palign.write_bytes(gzip.decompress((fixture / f"{palign}.gz").read_bytes()))
    expected = Counter(read_features(gtf))
    assert expected
    assert b"exonCount=1;" not in tools.run("gffread", "--tlf", gtf)

    prepared = prepare_transcripts(config, tools, palign)

    assert prepared.matches.stat().st_size > 0
    assert Counter(read_features(prepared.transcripts)) == expected
    assert _strand(b"GAAAC", 0, 5) == "."


def test_a_model_split_off_a_readthrough_counts_as_assembled(tmp_path):
    def row(kind, tid, code=""):
        return f'c\tEviAnn\t{kind}\t1\t90\t.\t+\t.\ttranscript_id "{tid}"; gene_id "g";{code}\n'

    annotated = tmp_path / "readthrough1.annotated.gtf"
    annotated.write_text(row("transcript", "MSTRG_1:2:3.5.3p", ' class_code "=";') + row("exon", "MSTRG_1:2:3.5.3p")
                         + row("transcript", "MSTRG_2:2:3.5.5p", ' class_code "j";') + row("exon", "MSTRG_2:2:3.5.5p"))
    rows = list(_split_off_models(annotated))
    assert [(row.kind, row.source) for row in rows] == [("transcript", "StringTie"), ("exon", "StringTie")]
    assert {row.attrs["transcript_id"] for row in rows} == {"MSTRG_1.3p:2:3.5"}
