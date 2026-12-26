#!/usr/bin/env python3
"""Repository hygiene, privacy-leak, Markdown-math, and manifest SHA-256 checker."""
from __future__ import annotations

import gzip
import hashlib
import json
import pathlib
import re
import sys


LEAK_PAT = re.compile(
    "|".join([
        "xhu" + "ang6",
        "/p" + "scratch",
        "/global/" + "homes",
        "/global/" + "cfs",
        "m54" + "46",
        "login" + r"0\d",
        "nid" + r"\d{5,}",
        "perlm" + "utter",
        "ne" + "rsc",
        "6346" + "3775",
        "6393" + "0966",
    ]),
    re.IGNORECASE,
)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_balanced_math(text: str) -> tuple[bool, str]:
    # Strip fenced code blocks and inline code spans before counting $ delimiters.
    stripped = re.sub(r"```.*?```", "", text, flags=re.S)
    stripped = re.sub(r"`[^`\n]*`", "", stripped)
    # Count $$ display blocks first, remove them, then count unescaped single $.
    dd_count = len(re.findall(r"(?<!\\)\$\$", stripped))
    if dd_count % 2 != 0:
        return False, f"unbalanced $$ count={dd_count}"
    no_dd = re.sub(r"(?<!\\)\$\$", "", stripped)
    sd_count = len(re.findall(r"(?<!\\)\$", no_dd))
    if sd_count % 2 != 0:
        return False, f"unbalanced $ count={sd_count}"
    return True, "ok"


def main() -> int:
    repo = pathlib.Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else pathlib.Path(__file__).resolve().parent.parent
    extra_files = [pathlib.Path(p).resolve() for p in sys.argv[2:]]

    pyc_count = 0
    leak_hits = 0
    errors: list[str] = []

    for p in sorted(repo.rglob("*")):
        if ".git" in p.parts:
            continue
        if p.is_file():
            if p.suffix in {".pyc", ".pyo"} or "__pycache__" in p.parts:
                pyc_count += 1
            if p.suffix == ".gz":
                txt = gzip.decompress(p.read_bytes()).decode("utf-8", errors="replace")
            else:
                txt = p.read_text(encoding="utf-8", errors="replace")
            hits = LEAK_PAT.findall(txt)
            if hits:
                leak_hits += len(hits)
                errors.append(f"LEAK in {p.relative_to(repo)}: {sorted(set(hits))}")
            if p.suffix == ".md":
                ok, msg = check_balanced_math(txt)
                if not ok:
                    errors.append(f"MATH in {p.relative_to(repo)}: {msg}")

    for ef in extra_files:
        if ef.exists():
            txt = ef.read_text(encoding="utf-8", errors="replace")
            hits = LEAK_PAT.findall(txt)
            if hits:
                leak_hits += len(hits)
                errors.append(f"LEAK in {ef.name}: {sorted(set(hits))}")
            if ef.suffix == ".md":
                ok, msg = check_balanced_math(txt)
                if not ok:
                    errors.append(f"MATH in {ef.name}: {msg}")

    man_p = repo / "manifest.json"
    if man_p.exists():
        man = json.loads(man_p.read_text())
        for entry in man.get("files", []):
            fp = repo / entry["path"]
            if not fp.exists():
                errors.append(f"MISSING manifest file: {entry['path']}")
            elif sha256_file(fp) != entry["sha256"]:
                errors.append(f"SHA mismatch: {entry['path']}")
    else:
        errors.append("MISSING manifest.json")

    for e in errors:
        print("CHECK_FAIL:", e, file=sys.stderr)
    print(f"LEAK_HITS={leak_hits} PYC_COUNT={pyc_count} ERRORS={len(errors)}")
    return 0 if (leak_hits == 0 and pyc_count == 0 and not errors) else 1


if __name__ == "__main__":
    raise SystemExit(main())
