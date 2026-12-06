from compare import RefSeq, load


def test_refseq_gff_children_attach_to_id(tmp_path):
    reference = tmp_path / "refseq.gff3"
    reference.write_text(
        "chr\tRefSeq\tgene\t1\t20\t.\t+\t.\tID=gene-a\n"
        "chr\tRefSeq\tmRNA\t1\t20\t.\t+\t.\tID=rna-a;Parent=gene-a;transcript_id=NM_a\n"
        "chr\tRefSeq\texon\t1\t20\t.\t+\t.\tParent=rna-a\n"
        "chr\tRefSeq\tCDS\t3\t17\t.\t+\t0\tParent=rna-a\n"
    )
    models = load(reference)
    assert models["transcript"][0].id == "rna-a"
    assert models["transcript"][0].cds == ((3, 17),)
    assert RefSeq(models).match(models["cds"][0])


def test_intermediate_comparison_preserves_structure_with_native_ids(tmp_path):
    first = tmp_path / "first.gtf"
    second = tmp_path / "second.gtf"
    row = (
        'chr\tStringTie\ttranscript\t1\t20\t.\t+\t.\ttranscript_id "{tid}"; '
        'gene_id "{gene}"; cmp_ref "{reference}"; class_code "k";\n'
        'chr\tStringTie\texon\t1\t20\t.\t+\t.\ttranscript_id "{tid}"; gene_id "{gene}";\n'
    )
    first.write_text(row.format(tid="STRG.1.1", gene="STRG.1", reference="match-a"))
    second.write_text(row.format(tid="STRG.3.1", gene="STRG.3", reference="match-b"))
    initial = load(first, intermediate=True)["transcript"][0]
    assert initial.key == load(second, intermediate=True)["transcript"][0].key
    second.write_text(second.read_text().replace("\texon\t1\t20\t", "\texon\t1\t19\t"))
    assert initial.key != load(second, intermediate=True)["transcript"][0].key
