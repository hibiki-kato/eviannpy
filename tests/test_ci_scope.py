from scripts.ci_scope import docs_only, revision_and_scope


def test_docs_only_paths_skip_but_implementation_and_fixture_paths_run():
    assert docs_only(["README.md", "docs/ci.md", "example/prepare_data.sh"])
    for path in ("src/README.md", "tests/data/README.md", "scripts/example.md", ".github/README.md",
                 "environment.yml", "pyproject.toml", "upstream/eviann", "LICENSE"):
        assert not docs_only(["docs/ci.md", path])


def test_scheduled_and_initial_pushes_run_full_suite():
    assert revision_and_scope("schedule", {}) == ("", True)
    assert revision_and_scope("push", {"before": "0" * 40}) == ("", True)
