"""Report upstream changes since the EviAnn submodule pin."""

from argparse import ArgumentParser
from fnmatch import fnmatchcase
from pathlib import Path
import json
import os
import re
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]
UPSTREAM_URL = "https://github.com/alekseyzimin/eviann.git"
_HUNK = re.compile(r"^@@ -(\d+)(?:,(\d+))? \+", re.MULTILINE)


def _git(repo: Path, *args: str) -> str:
    return subprocess.check_output(["git", "-C", repo, *args], text=True).strip()


def read_stage_map(path: Path) -> tuple[list[tuple[int, int, str]], list[tuple[str, str]]]:
    lines = []
    files = []
    for row in path.read_text().splitlines():
        if not row.startswith("|"):
            continue
        columns = [value.strip() for value in row[1:].split("|")]
        if len(columns) == 6 and (match := re.fullmatch(r"(\d+)–(\d+)", columns[0])):
            first, last = map(int, match.groups())
            lines.append((first, last, columns[1]))
        if len(columns) == 3:
            patterns = re.findall(r"`([^`]+)`", columns[0])
            if patterns:
                files.extend((pattern, columns[1]) for pattern in patterns)
    if not lines or not files:
        raise ValueError(f"Missing upstream stage mappings in {path}")
    return lines, files


def affected_stages(
    path: str, diff: str, line_rules: list[tuple[int, int, str]], file_rules: list[tuple[str, str]],
) -> list[str]:
    if path == "src/eviann.sh":
        affected = []
        for start, width in _HUNK.findall(diff):
            first = int(start)
            last = first + max(int(width or 1), 1) - 1
            for lo, hi, stage in line_rules:
                if lo <= last and first <= hi:
                    affected.append(stage)
        if affected:
            return list(dict.fromkeys(affected))
    return list(dict.fromkeys(stage for pattern, stage in file_rules if fnmatchcase(path, pattern)))


def issue_description(repo: Path, pin: str, head: str, stage_map: Path) -> str:
    line_rules, file_rules = read_stage_map(stage_map)
    revision = f"{pin}..{head}"
    files = _git(repo, "diff", "--name-only", "-z", revision).split("\0")
    commits = _git(repo, "log", "--format=%h %s", revision).replace("`", "'")
    changed = []
    for path in filter(None, files):
        diff = _git(repo, "diff", "--no-ext-diff", "--unified=0", revision, "--", path) if path == "src/eviann.sh" else ""
        stages = ", ".join(affected_stages(path, diff, line_rules, file_rules)) or "Review needed"
        label = path.replace("`", "'").replace("\n", " ")
        changed.append(f"- `{label}` · {stages}")
    return "\n".join((
        f"Upstream main moved from `{pin}` to `{head}`.",
        f"[Compare upstream commits]({UPSTREAM_URL.removesuffix('.git')}/compare/{pin}...{head})",
        "",
        "### Commits", "", "```text", commits or "(none in the new head's history)", "```",
        "", "### Changed files and affected stages", "", *changed, "",
    ))


def existing_issue(pages: list[list[dict]], head: str) -> int | None:
    for page in pages:
        for issue in page:
            if "pull_request" in issue:
                continue
            if head in (issue.get("title") or "") or head in (issue.get("body") or ""):
                return issue["number"]
    return None


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--head", help="Use an existing local upstream commit")
    parser.add_argument("--dry-run", action="store_true", help="Print the report locally")
    args = parser.parse_args()
    upstream = ROOT / "upstream" / "eviann"
    pin = _git(ROOT, "rev-parse", "HEAD:upstream/eviann")
    if args.head is None:
        # CI checks the submodule out at depth 1; without its history the commit list would show only the head.
        deepen = ["--unshallow"] if _git(upstream, "rev-parse", "--is-shallow-repository") == "true" else []
        _git(upstream, "fetch", "--no-tags", *deepen, UPSTREAM_URL, "refs/heads/main")
    head = _git(upstream, "rev-parse", "--verify", "--end-of-options", (args.head or "FETCH_HEAD") + "^{commit}")
    if head == pin:
        print(f"Upstream main is still pinned at {pin}")
        return
    title = f"EviAnn upstream main {head}"
    body = issue_description(upstream, pin, head, ROOT / "docs" / "stage_map.md")
    if args.dry_run:
        print(title)
        print(body)
        return
    repository = os.environ["GITHUB_REPOSITORY"]
    pages = json.loads(subprocess.check_output(
        ["gh", "api", "--paginate", "--slurp", f"repos/{repository}/issues?state=open&per_page=100"],
        text=True,
    ))
    if (number := existing_issue(pages, head)) is not None:
        print(f"Open issue #{number} already covers {head}")
        return
    # An issue opened by GitHub Actions notifies only repository watchers; assigning it notifies the assignee.
    assignee = ["--assignee", owner] if (owner := os.environ.get("WATCH_ASSIGNEE")) else []
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8") as draft:
        draft.write(body)
        draft.flush()
        subprocess.run(["gh", "issue", "create", "--repo", repository, "--title", title, "--body-file", draft.name,
                        "--label", "upstream", *assignee], check=True)


if __name__ == "__main__":
    main()
