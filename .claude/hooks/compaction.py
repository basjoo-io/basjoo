# Copyright (c) 2026 basjoo development team. All rights reserved.
"""Claude Code compaction hooks: steer the summary, re-inject state, archive the summary.

The first argument picks the mode:
    instructions  PreCompact: print instructions for the compaction summary.
    state         SessionStart(compact): print the git state, recent failed commands and notes.
    rules         SessionStart(compact): print the path-scoped rules matching uncommitted files.
    archive       PostCompact: save the summary under out/compact_logs/.
"""

import fnmatch
import json
import os
import re
import subprocess
import sys
from datetime import UTC, datetime
from pathlib import Path

# Claude Code caps a hook's output at 10,000 characters.
LIMIT = 9500

INSTRUCTIONS = """\
Preserve in the summary, in this order of priority and verbatim where quoted:
1. Every file created, modified or deleted in this session, and whether it is committed.
2. Every error or failing test under investigation: the exact message, file and line, \
and what was tried.
3. The user's decisions and constraints.
4. The steps still to do.
Also keep the build preset and directory, the test targets and ctest regexes, the module \
being changed (common, math, cvxopm, bicycle, quadrotor), and which verification levels \
(L0, L1, L2) ran or were skipped."""


def git(*args: str) -> str:
    result = subprocess.run(["git", *args], capture_output=True, text=True, check=False)
    return result.stdout.rstrip()


def clip(text: str, limit: int, hint: str = "") -> str:
    if len(text) <= limit:
        return text
    return text[:limit] + f"\n... (truncated{hint})"


def text_of(content: object) -> str:
    if isinstance(content, str):
        return content
    if isinstance(content, list):
        return "\n".join(str(b.get("text", "")) for b in content if isinstance(b, dict))
    return ""


def failed_commands(transcript: Path, keep: int = 3) -> list[tuple[str, str]]:
    commands: dict[str, str] = {}
    failures: list[tuple[str, str]] = []
    for line in transcript.read_text(errors="replace").splitlines():
        try:
            entry = json.loads(line)
        except json.JSONDecodeError:
            continue
        message = entry.get("message") if isinstance(entry, dict) else None
        content = message.get("content") if isinstance(message, dict) else None
        if not isinstance(content, list):
            continue
        for block in content:
            if not isinstance(block, dict):
                continue
            if block.get("type") == "tool_use" and block.get("name") == "Bash":
                commands[str(block.get("id"))] = str(block.get("input", {}).get("command", ""))
            elif block.get("type") == "tool_result" and block.get("is_error"):
                command = commands.get(str(block.get("tool_use_id")))
                output = text_of(block.get("content"))
                if command is not None and output.startswith("Exit code"):
                    failures.append((command, output))
    return failures[-keep:]


def state(event: dict[str, object]) -> str:
    sections = [
        "## Uncommitted changes\n" + clip(git("status", "--short") or "(clean)", 1500),
        "## Diff against HEAD\n" + clip(git("diff", "--stat", "HEAD") or "(none)", 1000),
        "## Recent commits\n" + git("log", "--oneline", "-5"),
    ]
    transcript = Path(str(event.get("transcript_path", "")))
    if transcript.is_file():
        failures = failed_commands(transcript)
        if failures:
            lines = ["## Most recent failed commands (some may be fixed already)"]
            for command, output in failures:
                first, *rest = output.splitlines()
                tail = "\n".join([first, *rest[-20:]])
                lines.append(f"$ {clip(command, 300)}\n{clip(tail, 900)}")
            sections.append("\n\n".join(lines))
    notes = Path("out/notes") / f"{event.get('session_id', '')}.md"
    if notes.is_file():
        text = clip(notes.read_text(errors="replace"), 2500, f"; Read {notes} for the rest")
        sections.append(f"## Session notes ({notes})\n{text}")
    return clip("\n\n".join(sections), LIMIT)


def matches(path: str, pattern: str) -> bool:
    if fnmatch.fnmatch(path, pattern):
        return True
    return pattern.startswith("**/") and fnmatch.fnmatch(path, pattern[3:])


def rules() -> str:
    status = git("status", "--porcelain", "--untracked-files=all")
    paths = [line[3:].split(" -> ")[-1] for line in status.splitlines()]
    matched: list[tuple[Path, str]] = []
    for rule in sorted(Path(".github/instructions").glob("*.instructions.md")):
        text = rule.read_text()
        found = re.search(r'^applyTo: "([^"]*)"', text, re.MULTILINE)
        patterns = found.group(1).split(",") if found else []
        if any(matches(path, pattern) for path in paths for pattern in patterns):
            matched.append((rule, text.split("---", 2)[-1].strip()))
    if not matched:
        return ""
    header = "## Rules for the uncommitted files (compaction summarized them away)"
    full = "\n\n".join([header, *(body for _, body in matched)])
    if len(full) <= LIMIT:
        return full
    listed = "\n".join(f"- {rule}" for rule, _ in matched)
    return f"{header}\nRead these rules before editing the matching files:\n{listed}"


def archive(event: dict[str, object]) -> str:
    folder = Path("out/compact_logs")
    folder.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    name = f"{stamp}-{str(event.get('session_id', 'unknown'))[:8]}.md"
    summary = str(event.get("compact_summary") or "")
    (folder / name).write_text(f"trigger: {event.get('trigger')}\n\n{summary}\n")
    return ""


def main() -> None:
    try:
        event = json.load(sys.stdin)
    except json.JSONDecodeError:
        event = {}
    if not isinstance(event, dict):
        event = {}
    os.chdir(os.environ.get("CLAUDE_PROJECT_DIR") or str(event.get("cwd", ".")))
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "instructions":
        output = INSTRUCTIONS
    elif mode == "state":
        output = state(event)
    elif mode == "rules":
        output = rules()
    elif mode == "archive":
        output = archive(event)
    else:
        sys.exit(f"unknown mode: {mode!r}")
    if output:
        print(output)


if __name__ == "__main__":
    main()
