from eviannpy.stages.transcripts_assemble import _number_loci


def _locus(number: int, start: int, *, isoforms: int = 1) -> list[str]:
    rows = []
    for isoform in range(1, isoforms + 1):
        ids = f'gene_id "STRG.{number}"; transcript_id "STRG.{number}.{isoform}";'
        rows.append(f'chr1\tStringTie\ttranscript\t{start}\t{start + 99}\t1000\t+\t.\t{ids} cov "2.0"; TPM "5.0";')
        rows.append(f'chr1\tStringTie\texon\t{start}\t{start + 99}\t1000\t+\t.\t{ids} exon_number "1"; cov "2.0";')
    return rows


def test_locus_numbers_do_not_depend_on_the_order_stringtie_finishes_them():
    single_thread = _locus(1, 100) + _locus(2, 500, isoforms=2) + _locus(3, 900)
    threaded = ["# stringtie -p 4"] + _locus(1, 900) + _locus(2, 100) + _locus(10, 500, isoforms=2)

    assert list(_number_loci(threaded)) == single_thread
    assert list(_number_loci(single_thread)) == single_thread


def test_locus_numbering_keeps_the_requested_label():
    rows = [row.replace("STRG", "REFSTRG") for row in _locus(7, 100)]
    assert list(_number_loci(rows, "REFSTRG")) == [row.replace("STRG", "REFSTRG") for row in _locus(1, 100)]
