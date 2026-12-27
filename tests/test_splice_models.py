from dataclasses import replace
import io

from eviannpy.io.annotation import Feature
from eviannpy.stages.splice_models import filter_transcripts


def _tlf(seqid: str, strand: str, name: str, exons: str) -> Feature:
    start, end = exons.split("-")[0], exons.split("-")[-1]
    return Feature(seqid, "StringTie", "transcript", int(start), int(end), ".", strand, ".",
                   f"ID={name}:2:1.0;exonCount=2;exons={exons};geneID=G_{name}")


def _filter(rows, tmp_path):
    scores = tmp_path / "scores.txt"
    scores.write_text("".join(f"{row.attrs['ID']} 0 50 50 50\n" for row in rows))
    reliable = tmp_path / "reliable.txt"
    reliable.write_text("")
    return list(filter_transcripts(rows, 10, scores, reliable, io.StringIO()))


def test_same_intron_chain_on_other_contigs_keeps_its_own_ends(tmp_path):
    # Capitella teleta, EviAnn 44df8e5: averaging these two gave 94-1205 on a 1,058 bp contig
    rows = [_tlf("KB306945.1", "+", "MSTRG_00105731", "161-253,313-589"),
            _tlf("KB309286.1", "+", "MSTRG_00129282", "28-253,313-1821"),
            _tlf("KB309286.1", "-", "MSTRG_00200000", "40-253,313-700")]
    out = {(row.seqid, row.strand): (row.start, row.end, row.attrs["exons"]) for row in _filter(rows, tmp_path)}
    assert out == {("KB306945.1", "+"): (161, 589, "161-253,313-589"),
                   ("KB309286.1", "+"): (28, 1821, "28-253,313-1821"),
                   ("KB309286.1", "-"): (40, 700, "40-253,313-700")}


def test_same_intron_chain_on_one_contig_and_strand_averages_ends(tmp_path):
    rows = [_tlf("chr1", "+", "A", "100-253,313-589"),
            _tlf("chr1", "+", "B", "151-253,313-700")]
    (row,) = _filter(rows, tmp_path)
    assert (row.start, row.end, row.attrs["exons"], row.attrs["ID"]) == (125, 644, "125-253,313-644", "A:2:1.0")


def test_every_kept_transcript_counts_as_assembled(tmp_path):
    # a model split off a readthrough transcript arrives with the source of the first-pass annotation
    rows = [replace(_tlf("chr1", "+", name, exons), source="EviAnn")
            for name, exons in (("A.3p", "100-500"), ("B.5p", "100-253,313-589"))]
    assert [row.source for row in _filter(rows, tmp_path)] == ["StringTie", "StringTie"]
