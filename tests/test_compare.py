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
