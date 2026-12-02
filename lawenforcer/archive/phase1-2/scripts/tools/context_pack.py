#!/usr/bin/env python3
"""context_pack.py -- list, check, bundle or concatenate a context pack.

A context pack is a curated, ordered reading list for one line of work,
kept as a markdown file in context/.  It exists so that a fresh session (or
another agent) can pick up that line of work without rediscovering which of
the corpus's thousands of files matter and in what order.

Pack format (context/<name>.md):

    # Context pack: <title>

    <one paragraph: when to use this pack>

    ## <group heading>
    - `repo/relative/path.md` -- why it is on the list
    - `spectral_route_2026-09/RESULTS_2026-09-22_*.md` -- globs are allowed
    - `spectral_route_2026-09/paper_reading_A/` -- a trailing slash takes a directory

Every list item whose first token is a backticked path is an entry; other
text is commentary.  Only "- `path`" is recognised, not a numbered, bolded or
linked item.  Paths are relative to the repository root, and a pattern that is
absolute or climbs out of the repository never resolves.

Usage:
    python scripts/tools/context_pack.py                    # list the packs
    python scripts/tools/context_pack.py NAME               # files in reading order
    python scripts/tools/context_pack.py NAME --cat OUT.md  # concatenate the text files
    python scripts/tools/context_pack.py NAME --bundle DIR  # copy files, keeping paths
    python scripts/tools/context_pack.py --check            # every entry resolves

--cat skips binaries and any file above --max-kb (default 400), so the 2 MB
monolith is listed but not inlined unless asked for; --cat and --bundle stop
at --max-mb (default 25) in total.  Both report unresolved entries and exit
non-zero, so a stale pack never hands on a silently incomplete bundle.
"""
from __future__ import annotations

import argparse
import re
import shutil
import sys
from pathlib import Path

V94 = Path(__file__).resolve().parent.parent.parent
PACKS = V94 / "context"

# A list item is an entry when its first token is a backticked path: it must
# contain a slash or end in a file suffix, so prose items that open with a
# backticked flag or symbol are commentary, not a broken entry.
ENTRY = re.compile(r"^\s*[-*]\s+`([^`]*(?:/|\.[A-Za-z0-9]{1,5})[^`]*)`"
                   r"\s*(?:[-–—:]+\s*)?(.*)$")
HEADING = re.compile(r"^(#{2,3})\s+(.*)$")
TEXT_SUFFIXES = {".md", ".tex", ".py", ".txt", ".json", ".tsv", ".csv", ".bib",
                 ".toml", ".cfg", ".sty"}
# Vendored package trees are never part of a pack, even inside a directory entry.
SKIP_PARTS = {"_deps", "_plotdeps", "__pycache__", ".git"}


def packs() -> list[Path]:
    return sorted(p for p in PACKS.glob("*.md") if p.name != "../record/README_working_repository.md")


def purpose(pack: Path) -> str:
    """First paragraph after the title."""
    lines = pack.read_text(encoding="utf-8").splitlines()
    para: list[str] = []
    for line in lines[1:]:
        if line.startswith("#"):
            break
        if line.strip():
            para.append(line.strip())
        elif para:
            break
    return " ".join(para)


def entries(pack: Path) -> list[tuple[str, str, str]]:
    """(group, pattern, note) in file order."""
    group = ""
    out = []
    for line in pack.read_text(encoding="utf-8").splitlines():
        h = HEADING.match(line)
        if h:
            group = h.group(2).strip()
            continue
        m = ENTRY.match(line)
        if m:
            out.append((group, m.group(1).strip(), m.group(2).strip()))
    return out


def natural(p: Path) -> tuple:
    """Sort key that orders sec2 before sec10."""
    return tuple(int(s) if s.isdigit() else s
                 for s in re.split(r"(\d+)", p.as_posix()))


def inside(p: Path) -> bool:
    """True if p is inside the repository and not in a vendored tree."""
    try:
        parts = p.resolve().relative_to(V94).parts
    except ValueError:
        return False
    return not SKIP_PARTS & set(parts)


def expand(pattern: str) -> list[Path]:
    """Resolve one entry to files.  Empty list = does not resolve.

    A pattern that is absolute, or that climbs out of the repository, never
    resolves: a pack describes this repository and nothing else.
    """
    if pattern.startswith(("/", "\\")) or re.match(r"^[A-Za-z]:", pattern):
        return []
    if pattern.endswith("/"):
        d = V94 / pattern
        if not d.is_dir() or not inside(d):
            return []
        return sorted((p for p in d.rglob("*") if p.is_file() and inside(p)), key=natural)
    if any(ch in pattern for ch in "*?["):
        return sorted((p for p in V94.glob(pattern) if p.is_file() and inside(p)), key=natural)
    p = V94 / pattern
    return [p] if p.is_file() and inside(p) else []


def resolve(pack: Path) -> tuple[list[tuple[str, str, str, list[Path]]], list[str]]:
    rows, missing = [], []
    for group, pattern, note in entries(pack):
        files = expand(pattern)
        if not files:
            missing.append(pattern)
        rows.append((group, pattern, note, files))
    return rows, missing


def find_pack(name: str) -> Path:
    p = PACKS / (name if name.endswith(".md") else f"{name}.md")
    if not p.is_file():
        names = ", ".join(q.stem for q in packs())
        raise SystemExit(f"no pack '{name}' in context/ (have: {names})")
    return p


def human(n: int) -> str:
    if n < 1024:
        return f"{n} B"
    if n < 1024 ** 2:
        return f"{n / 1024:.0f} KB"
    return f"{n / 1024 ** 2:.1f} MB"


def cmd_list() -> int:
    for p in packs():
        rows, missing = resolve(p)
        nfiles = len({f for *_, fs in rows for f in fs})
        flag = f"  [{len(missing)} unresolved]" if missing else ""
        print(f"{p.stem:24s} {nfiles:4d} files{flag}")
        print(f"    {purpose(p)}")
    print("\nshow one:  python scripts/tools/context_pack.py <name>")
    return 0


def cmd_show(pack: Path) -> int:
    rows, missing = resolve(pack)
    print(f"# {pack.stem}: {purpose(pack)}\n")
    group = None
    seen: set[Path] = set()
    for g, pattern, note, files in rows:
        if g != group:
            group = g
            print(f"\n## {g}")
        tail = f"  -- {note}" if note else ""
        if not files:
            print(f"  MISSING  {pattern}{tail}")
            continue
        fresh = [f for f in files if f not in seen]  # count each file once
        size = sum(f.stat().st_size for f in fresh)
        seen.update(files)
        if len(files) == 1 and not pattern.endswith("/") and "*" not in pattern:
            print(f"  {human(size):>7s}  {pattern}{tail}")
        else:
            extra = "" if len(fresh) == len(files) else f", {len(files) - len(fresh)} already listed"
            print(f"  {human(size):>7s}  {pattern}  ({len(fresh)} files{extra}){tail}")
    total = sum(f.stat().st_size for f in seen)
    print(f"\n{len(seen)} files, {human(total)}")
    return 1 if missing else 0


def ordered_files(pack: Path) -> tuple[list[Path], list[str]]:
    """(files in reading order, unresolved patterns)."""
    rows, missing = resolve(pack)
    out, seen = [], set()
    for *_, files in rows:
        for f in files:
            if f not in seen:
                seen.add(f)
                out.append(f)
    return out, missing


def warn_missing(missing: list[str]) -> None:
    for m in missing:
        print(f"[MISSING] {m} does not resolve and is not included")


def cmd_cat(pack: Path, dest: Path, max_kb: int, max_mb: int) -> int:
    files, missing = ordered_files(pack)
    warn_missing(missing)
    parts = [f"# Context pack: {pack.stem}\n\n{purpose(pack)}\n"]
    skipped = [f"{m} (UNRESOLVED)" for m in missing]
    total = 0
    for f in files:
        rel = f.relative_to(V94).as_posix()
        size = f.stat().st_size
        if f.suffix.lower() not in TEXT_SUFFIXES:
            skipped.append(f"{rel} (binary)")
            continue
        if size > max_kb * 1024:
            skipped.append(f"{rel} ({size // 1024} KB > {max_kb} KB)")
            continue
        if total + size > max_mb * 1024 ** 2:
            skipped.append(f"{rel} (pack exceeds {max_mb} MB; raise --max-mb)")
            continue
        total += size
        parts.append(f"\n\n===== {rel} =====\n\n"
                     + f.read_text(encoding="utf-8", errors="replace"))
    if skipped:
        parts.append("\n\n===== not inlined =====\n\n"
                     + "\n".join(f"- {s}" for s in skipped))
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text("".join(parts), encoding="utf-8", newline="\n")
    print(f"wrote {dest} ({dest.stat().st_size // 1024} KB; "
          f"{len(skipped)} entries not inlined)")
    return 1 if missing else 0


def cmd_bundle(pack: Path, dest: Path, max_mb: int) -> int:
    files, missing = ordered_files(pack)
    warn_missing(missing)
    total = sum(f.stat().st_size for f in files)
    if total > max_mb * 1024 ** 2:
        print(f"[FAIL] the pack is {human(total)}, above the {max_mb} MB limit; "
              "raise --max-mb if that is intended")
        return 1
    for f in files:
        target = dest / f.relative_to(V94)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(f, target)
    dest.mkdir(parents=True, exist_ok=True)
    shutil.copy2(pack, dest / f"CONTEXT_PACK_{pack.stem}.md")
    print(f"copied {len(files)} files ({human(total)}) into {dest}")
    return 1 if missing else 0


def cmd_check() -> int:
    bad = 0
    for p in packs():
        _, missing = resolve(p)
        for m in missing:
            print(f"[FAIL] {p.stem}: {m} does not resolve")
        bad += len(missing)
    n = len(packs())
    print(f"{n} packs checked; {'all entries resolve' if not bad else f'{bad} unresolved'}")
    return 1 if bad else 0


def main() -> int:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("name", nargs="?")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--cat", type=Path, metavar="OUT.md")
    ap.add_argument("--bundle", type=Path, metavar="DIR")
    ap.add_argument("--max-kb", type=int, default=400,
                    help="largest file --cat inlines (default 400)")
    ap.add_argument("--max-mb", type=int, default=25,
                    help="largest total --cat/--bundle writes (default 25)")
    a = ap.parse_args()
    if a.check:
        return cmd_check()
    if not a.name:
        return cmd_list()
    pack = find_pack(a.name)
    if a.cat:
        return cmd_cat(pack, a.cat, a.max_kb, a.max_mb)
    if a.bundle:
        return cmd_bundle(pack, a.bundle, a.max_mb)
    return cmd_show(pack)


if __name__ == "__main__":
    raise SystemExit(main())
