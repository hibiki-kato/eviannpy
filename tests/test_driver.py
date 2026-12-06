from pathlib import Path
import json
import signal
import subprocess
import sys

from eviannpy.driver import Driver, Stage


def test_killed_stage_is_retried(tmp_path):
    script = """
from pathlib import Path
import os
import signal
from eviannpy.driver import Driver, Stage

def killed():
    Path("annotation.gff").write_text("incomplete")
    os.kill(os.getpid(), signal.SIGKILL)

Driver(Path.cwd(), {}).run(Stage("merge", killed, {}, {"annotation.gff": "annotation.gff"}))
"""
    result = subprocess.run([sys.executable, "-c", script], cwd=tmp_path, check=False)
    assert result.returncode == -signal.SIGKILL
    assert not (tmp_path / "merge.success").exists()
    assert not (tmp_path / "annotation.gff").exists()

    def complete():
        Path("annotation.gff").write_text("complete")

    stage = Stage("merge", complete, {}, {"annotation.gff": "annotation.gff"})
    driver = Driver(tmp_path, {})
    driver.run(stage)
    assert (tmp_path / "annotation.gff").read_text() == "complete"
    assert json.loads((tmp_path / "merge.success").read_text())["stage"] == "merge"
    assert not list((tmp_path / ".eviannpy").glob("merge.*.tmp"))

    def unexpected():
        raise AssertionError("valid stage ran again")
    driver.run(Stage("merge", unexpected, {}, stage.outputs))
    (tmp_path / "annotation.gff").write_text("corrupt")
    driver.run(stage)
    assert (tmp_path / "annotation.gff").read_text() == "complete"
