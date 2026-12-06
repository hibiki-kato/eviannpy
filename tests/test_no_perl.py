from pathlib import Path
import sys


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from check_no_perl import violations


def test_detects_perl_sources_and_invocations(tmp_path):
    (tmp_path / "source.pl").write_text("print 1;\n")
    (tmp_path / "extensionless").write_text("#!/usr/bin/env perl\n")
    (tmp_path / "invoke.py").write_text('tools.run("/usr/bin/perl", "external")\n')
    (tmp_path / "shell").write_text("#!/bin/bash\nperl external\n")
    assert {path.name for path, _, _ in violations(tmp_path)} == {
        "source.pl", "extensionless", "invoke.py", "shell",
    }


def test_allows_the_external_tool_wrappers(tmp_path):
    wrapper = tmp_path / "eviannpy/stages/ab_initio.py"
    wrapper.parent.mkdir(parents=True)
    wrapper.write_text('tools.run("gff3_to_zff.pl", training)\ntools.run("hmm-assembler.pl", config)\n')
    assert not list(violations(tmp_path))
