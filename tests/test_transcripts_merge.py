from pathlib import Path

from eviannpy.stages.transcripts_merge import _settle_ties


def _gtf(path: Path, start: int, end: int, name: str) -> str:
    row = 'chr1\tStringTie\t{}\t{}\t{}\t.\t+\t.\ttranscript_id "{}";\n'
    path.write_text(row.format("transcript", start, end, name) + row.format("exon", start, 50, name)
                    + row.format("exon", 80, end, name))
    return str(path)


def test_equal_lengths_take_the_first_sample(tmp_path):
    shorter = _gtf(tmp_path / "1.gtf", 12, 120, "a")
    first = _gtf(tmp_path / "2.gtf", 11, 121, "b")
    second = _gtf(tmp_path / "3.gtf", 10, 120, "c")
    for chosen in (first, second):
        rows = list(_settle_ties(Path(chosen), (shorter, first, second)))
        assert [(row.start, row.end) for row in rows] == [(11, 121), (11, 50), (80, 121)]
