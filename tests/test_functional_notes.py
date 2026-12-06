from eviannpy.stages.functional_notes import add_features


def test_extra_features_are_filtered_on_their_own_strand(tmp_path):
    annotation = tmp_path / "annotation.gff3"
    annotation.write_text("chr\tEviAnn\tgene\t30\t60\t.\t+\t.\tID=existing\n")
    extra = tmp_path / "extra.gff3"
    extra.write_text(
        "chr\textra\tgene\t20\t70\t.\t+\t.\tID=covering\n"
        "chr\textra\tgene\t20\t70\t.\t-\t.\tID=opposite\n"
        "chr\textra\tgene\t71\t90\t.\t+\t.\tID=adjacent\n"
    )
    assert {row.attrs["ID"] for row in add_features(annotation, extra)} == {
        "existing", "opposite", "adjacent",
    }
