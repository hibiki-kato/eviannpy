"""Decide whether the annotation suite is needed for this Actions event."""

import json
import os
from pathlib import Path
import subprocess


ALWAYS_RUN = {"src", "tests", "scripts", ".github", "upstream", "environment.yml", "pyproject.toml"}


def docs_only(paths: list[str]) -> bool:
    return all(
        path.split("/", 1)[0] not in ALWAYS_RUN
        and (path.startswith(("docs/", "example/")) or path.endswith(".md"))
        for path in paths
    )


def revision_and_scope(event: str, payload: dict) -> tuple[str, bool]:
    if event == "pull_request":
        base = payload["pull_request"]["base"]["sha"]
    elif event == "push":
        base = payload["before"]
    else:
        return "", True

    exists = subprocess.run(
        ["git", "cat-file", "-e", f"{base}^{{commit}}"], capture_output=True,
    ).returncode == 0
    if not exists:
        if event == "pull_request":
            raise ValueError(f"Cannot find PR base revision {base}")
        # An initial push has an all-zero previous revision. A force-push can
        # also leave the previous revision unavailable in the checkout.
        return "", True

    changed = subprocess.check_output(["git", "diff", "--name-only", "--no-renames", "-z", base, "HEAD", "--"])
    paths = [os.fsdecode(path) for path in changed.split(b"\0") if path]
    return base, not docs_only(paths)


if __name__ == "__main__":
    payload = json.loads(Path(os.environ["GITHUB_EVENT_PATH"]).read_text())
    base, run_annotation = revision_and_scope(os.environ["GITHUB_EVENT_NAME"], payload)
    with Path(os.environ["GITHUB_OUTPUT"]).open("a") as output:
        print(f"base={base}\nrun_annotation={str(run_annotation).lower()}", file=output)
