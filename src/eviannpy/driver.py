from collections.abc import Callable, Mapping
from contextlib import chdir, contextmanager
from dataclasses import dataclass, field
from hashlib import file_digest
from pathlib import Path
import fcntl
import json
import os
import shutil
import tempfile
from typing import Any

from . import UPSTREAM_PIN, __version__


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def nonempty(path: Path) -> bool:
    return path.is_file() and path.stat().st_size > 0


def load_checkpoint(root: Path, genome: Path, proteins: Path | None) -> dict[str, Path]:
    manifest = json.loads((root / "manifest.json").read_text())
    required = {f"{genome.name}.merged.gtf", f"{genome.name}.junc.bed"}
    if proteins:
        required |= {f"{proteins.name}.uniq", f"{genome.name}.{proteins.name}.uniq.palign.gff"}
    recorded = manifest["sha256"]
    if required - recorded.keys():
        raise ValueError(f"Checkpoint is missing {', '.join(sorted(required - recorded.keys()))}")
    inputs = {}
    for name, digest in recorded.items():
        if Path(name).name != name or name in {".", ".."}:
            raise ValueError(f"Invalid checkpoint manifest path {name!r}")
        path = root / name
        if sha256(path) != digest:
            raise ValueError(f"Checkpoint checksum mismatch: {path}")
        inputs[name] = path
    supplied = {path.name: path for path in (genome, proteins) if path is not None}
    for original, digest in manifest.get("input_sha256", {}).items():
        current = supplied.get(Path(original).name)
        if current is not None and sha256(current) != digest:
            raise ValueError(f"Checkpoint input checksum mismatch: {current}")
    return inputs


@contextmanager
def lock_workdir(root: Path):
    root.mkdir(parents=True, exist_ok=True)
    with (root / ".eviannpy.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError(f"Another eviannpy process is using {root}") from error
        yield


@dataclass(frozen=True)
class Stage:
    name: str
    action: Callable[[], None]
    inputs: Mapping[str, Path]
    outputs: Mapping[str, str]
    required_nonempty: frozenset[str] = field(default_factory=frozenset)


class Driver:
    def __init__(self, root: Path, options: Mapping[str, Any]):
        self.root = root.resolve()
        self.options = dict(options)
        self.state = self.root / ".eviannpy"
        self.state.mkdir(exist_ok=True)

    def run(self, stage: Stage) -> None:
        marker = self.root / f"{stage.name}.success"
        pending_marker = marker.with_suffix(".success.tmp")
        for stale in self.state.glob(f"{stage.name}.*.tmp"):
            if stale.is_dir() and not stale.is_symlink():
                shutil.rmtree(stale)
        pending_marker.unlink(missing_ok=True)
        for destination in stage.outputs.values():
            target = self.root / destination
            target.with_name(target.name + ".tmp").unlink(missing_ok=True)

        signature = {
            "stage": stage.name, "version": __version__, "upstream": UPSTREAM_PIN,
            "inputs": {name: sha256(path) for name, path in stage.inputs.items()},
            "options": self.options,
        }
        if self._complete(marker, signature, set(stage.outputs.values())):
            print(f"Reusing {stage.name}", flush=True)
            return

        marker.unlink(missing_ok=True)
        print(f"Running {stage.name}", flush=True)
        with tempfile.TemporaryDirectory(prefix=f"{stage.name}.", suffix=".tmp", dir=self.state) as tmp:
            stage_dir = Path(tmp)
            for name, path in stage.inputs.items():
                (stage_dir / name).symlink_to(os.path.relpath(path, stage_dir))
            with chdir(stage_dir):
                stage.action()
            hashes = {}
            for source, destination in stage.outputs.items():
                output = stage_dir / source
                if not output.is_file() or (source in stage.required_nonempty and not nonempty(output)):
                    raise RuntimeError(f"{stage.name} failed to produce {source}")
                hashes[destination] = sha256(output)
            for source, destination in stage.outputs.items():
                target = self.root / destination
                pending = target.with_name(target.name + ".tmp")
                output = stage_dir / source
                if output.is_symlink():
                    shutil.copyfile(output, pending)
                else:
                    output.replace(pending)
                pending.replace(target)
            pending_marker.write_text(json.dumps(signature | {"outputs": hashes}, sort_keys=True) + "\n")
            pending_marker.replace(marker)

    def _complete(self, marker: Path, signature: dict, destinations: set[str]) -> bool:
        try:
            state = json.loads(marker.read_text())
            hashes = state.pop("outputs")
            return (
                state == signature
                and destinations == hashes.keys()
                and all(sha256(self.root / path) == digest for path, digest in hashes.items())
            )
        except (OSError, ValueError, KeyError, TypeError, AttributeError):
            return False
