"""Keep first-party Perl out of the Python source tree."""

from pathlib import Path
import ast
import re


SOURCE = Path(__file__).resolve().parents[1] / "src"
SHEBANG = re.compile(r"^#!.*\bperl(?:[0-9.]+)?\b", re.IGNORECASE)
COMMAND = re.compile(r"(?:^|[\s/;|&'\"(])perl(?:[0-9.]+)?(?=$|[\s;|&'\")])", re.IGNORECASE)
SHELL_SHEBANG = re.compile(r"^#!.*\b(?:sh|bash|zsh|dash|ksh)\b")
SCRIPT = re.compile(r"^[\w./-]+\.pl$")
SNAP_WRAPPER = Path("eviannpy/stages/ab_initio.py")
SNAP_COMMANDS = {"gff3_to_zff.pl", "hmm-assembler.pl"}
TOOL_REGISTRY = {Path("eviannpy/pipeline.py"), Path("eviannpy/tools.py")}


def _python_invocations(source: str, relative: Path):
    for node in ast.walk(ast.parse(source, filename=str(relative))):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr == "perl":
            yield node.lineno, "Perl wrapper call"
        if not isinstance(node, ast.Constant) or not isinstance(node.value, str):
            continue
        command = node.value
        if command in SNAP_COMMANDS and relative in TOOL_REGISTRY | {SNAP_WRAPPER}:
            continue
        if COMMAND.search(command) or SCRIPT.fullmatch(command):
            yield node.lineno, f"Perl command {command!r}"


def violations(root: Path):
    for path in sorted(root.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts:
            continue
        relative = path.relative_to(root)
        if path.suffix.lower() == ".pl":
            yield relative, 1, "Perl source file"
        source = path.read_bytes()
        first = source.split(b"\n", 1)[0].decode("utf-8", errors="ignore")
        if SHEBANG.match(first):
            yield relative, 1, "Perl shebang"
        if path.suffix == ".py":
            for line, detail in _python_invocations(source.decode("utf-8"), relative):
                yield relative, line, detail
        elif path.suffix in {".sh", ".bash"} or SHELL_SHEBANG.match(first):
            for number, line in enumerate(source.decode("utf-8").splitlines(), 1):
                if not line.lstrip().startswith("#") and COMMAND.search(line):
                    yield relative, number, "Perl command"


def main() -> int:
    results = list(violations(SOURCE))
    for file, line, detail in results:
        print(f"{file}:{line}: {detail}")
    if not results:
        print("Source tree passed the Perl check")
    return int(bool(results))


if __name__ == "__main__":
    raise SystemExit(main())
