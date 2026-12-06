from collections.abc import Iterable
from contextlib import ExitStack
from pathlib import Path
import json
import os
import shlex
import shutil
import subprocess


VERSION_FLAGS = {
    "blastp": "-version",
    "gffcompare": "--version",
    "gffread": "--version",
    "makeblastdb": "-version",
    "perl": "-v",
    "ufasta": "--version",
    "TransDecoder.LongOrfs": "--version",
    "TransDecoder.Predict": "--version",
}


class Tools:
    def __init__(self, log: Path, tool_dir: Path | None = None, verbose: bool = False):
        self.log = log
        self.verbose = verbose
        self.env = os.environ.copy()
        if tool_dir is not None:
            self.env["PATH"] = os.pathsep.join((str(tool_dir), self.env.get("PATH", "")))

    def preflight(self, names: Iterable[str]) -> dict[str, str]:
        versions = {}
        for name in sorted(names):
            executable = shutil.which(name, path=self.env.get("PATH"))
            if not executable:
                raise RuntimeError(f"Required tool {name!r} was not found on PATH")
            if name not in VERSION_FLAGS:
                versions[name] = executable
                continue
            if name == "perl":
                versions[name] = self.run("perl", "-e", 'print "$^V"').decode().strip()
            else:
                versions[name] = self.run(name, VERSION_FLAGS[name], merge_stderr=True).decode().strip()
        with self.log.open("a") as stream:
            print(json.dumps({"tools": versions}, sort_keys=True), file=stream)
        return versions

    def run(
        self,
        *command: object,
        stdin: Path | bytes | None = None,
        stdout: Path | None = None,
        stderr: Path | None = None,
        env: dict[str, str] | None = None,
        cwd: Path | None = None,
        merge_stderr: bool = False,
    ) -> bytes:
        args = [str(arg) for arg in command]
        if self.verbose:
            print(shlex.join(args), flush=True)
        with ExitStack() as stack:
            log = stack.enter_context(self.log.open("ab"))
            log.write((shlex.join(args) + "\n").encode())
            log.flush()
            input_file = stack.enter_context(stdin.open("rb")) if isinstance(stdin, Path) else None
            output_file = stack.enter_context(stdout.open("wb")) if stdout else subprocess.PIPE
            error_file = stack.enter_context(stderr.open("wb")) if stderr else log
            if merge_stderr:
                error_file = subprocess.STDOUT
            completed = subprocess.run(
                args, stdin=input_file, input=stdin if isinstance(stdin, bytes) else None,
                stdout=output_file, stderr=error_file, env=self.env | (env or {}),
                cwd=cwd, check=False,
            )
        if completed.returncode:
            raise RuntimeError(f"{shlex.join(args)} exited {completed.returncode}. See {stderr or self.log}")
        return completed.stdout or b""

    def perl(self, helper: str, *args: object, **options) -> bytes:
        script = Path(__file__).parent / "_upstream" / helper
        return self.run("perl", script, *args, **options)
