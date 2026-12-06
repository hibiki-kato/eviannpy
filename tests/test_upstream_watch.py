from pathlib import Path

from scripts.upstream_watch import affected_stages, existing_issue, read_stage_map


def test_watch_maps_pinned_driver_lines_and_helpers():
    mapping = Path(__file__).resolve().parents[1] / "docs" / "stage_map.md"
    lines, files = read_stage_map(mapping)
    diff = "@@ -413,2 +413,4 @@\n@@ -1150,0 +1151 @@"
    stages = affected_stages("src/eviann.sh", diff, lines, files)

    assert stages == ["`stages.transcripts_merge`", "`stages.finalize.add_external`"]
    assert affected_stages("src/combine_gene_protein_gff.pl", "", lines, files) == ["`merge`, `ab_initio`"]
    assert affected_stages("src/unknown.pl", "", lines, files) == []


def test_watch_skips_existing_open_issues_across_pages():
    head = "f" * 40
    pages = [
        [{"number": 7, "title": head, "pull_request": {}}],
        [{"number": 8, "title": "Known", "body": f"Already documented {head}"}],
    ]

    assert existing_issue(pages, head) == 8
    assert existing_issue(pages, "7" * 40) is None
