from collections.abc import Iterable, Iterator, Sequence
from contextlib import ExitStack, contextmanager
from pathlib import Path
import json
import os
import shlex
import shutil
import signal
import subprocess


VERSION_FLAGS = {
    "blastp": "-version",
    "gffcompare": "--version",
    "gffread": "--version",
    "hisat2": "--version",
    "makeblastdb": "-version",
    "minimap2": "--version",
    "miniprot": "--version",
    "samtools": "--version",
    "stringtie": "--version",
    "TransDecoder.LongOrfs": "--version",
    "TransDecoder.Predict": "--version",
}

# GNU sort orders lines by the locale's collation; fix it to byte order.
SORT_ENV = {"LC_ALL": "C"}


class ToolError(RuntimeError):
    def __init__(self, command: Sequence[str], code: int, log: Path):
        # The kernel kills a process that runs out of RAM; miniprot aborts when an allocation fails.
        self.out_of_memory = code in (-signal.SIGKILL, -signal.SIGABRT)
        hint = " (probably out of RAM: use fewer threads or a higher --max-ram)" if self.out_of_memory else ""
        super().__init__(f"{shlex.join(command)} exited {code}{hint}. See {log}")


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
        with ExitStack() as stack:
            log = stack.enter_context(self.log.open("ab"))
            self._log_command(log, shlex.join(args))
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
            raise ToolError(args, completed.returncode, stderr or self.log)
        return completed.stdout or b""

    @contextmanager
    def lines(self, *command: object) -> Iterator[Iterator[str]]:
        args = [str(arg) for arg in command]
        with self.log.open("ab") as log:
            self._log_command(log, shlex.join(args))
            with subprocess.Popen(args, stdout=subprocess.PIPE, stderr=log, env=self.env, text=True) as process:
                assert process.stdout is not None
                try:
                    yield process.stdout
                except BaseException:
                    process.kill()
                    raise
                finally:
                    process.stdout.close()
                code = process.wait()
                if code:
                    raise ToolError(args, code, self.log)

    def pipeline(self, commands: Sequence[Sequence[object]], output: Path) -> None:
        args = [[str(arg) for arg in command] for command in commands]
        with self.log.open("ab") as log, output.open("wb") as stream, ExitStack() as stack:
            self._log_command(log, " | ".join(map(shlex.join, args)))
            processes = []
            incoming = None
            try:
                for index, command in enumerate(args):
                    destination = stream if index == len(args) - 1 else subprocess.PIPE
                    process = stack.enter_context(subprocess.Popen(
                        command, stdin=incoming, stdout=destination, stderr=log, env=self.env,
                    ))
                    if incoming is not None:
                        incoming.close()
                    incoming = process.stdout
                    processes.append(process)
                statuses = [process.wait() for process in processes]
            except BaseException:
                for process in processes:
                    process.kill()
                raise
            for command, code in zip(args, statuses, strict=True):
                if code:
                    raise ToolError(command, code, self.log)

    def _log_command(self, log, line: str) -> None:
        if self.verbose:
            print(line, flush=True)
        log.write((line + "\n").encode())
        log.flush()
