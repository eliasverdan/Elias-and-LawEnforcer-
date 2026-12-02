"""Build the papers-and-evidence archive as one zip. Run from the repository root.

File set: every tracked file under ROOTS at its working-tree bytes, plus untracked (not ignored) files under ROOTS,
minus EXCLUDE. Adds README.md, LICENSE, requirements.txt, papers/, MANIFEST.sha256, PATH_CHECK.txt, BUILD_INFO.txt.
Then reopens the zip and checks every member against the manifest.

Usage: python release_2026-11-12/build_archive.py [--dry]
"""
import hashlib
import os
import re
import subprocess
import sys
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "metric_bundle_standard_model_papers_and_evidence_2026-11-12.zip")
ROOTS = ["../../code", "../papers/crux_paper", "../../papers/S1_gauge_metric", "../papers/restatement_paper", "../papers/spectral_algebra_paper"]
EXCLUDE_PREFIX = [
    "../../code/studies/gu_audit_2026-10-26/",       # working notes on a third party's unpublished draft
    "../../code/results/audit_integration_before/",  # a manuscript snapshot (archive plan, section 3)
    "../papers/crux_paper/working/test_currency_2026-11-12/",             # test-build copies
]
EXCLUDE_PART = ["/__pycache__/", "/_deps/"]
PAPERS = [("../papers/crux_paper/crux.pdf", "papers/crux.pdf"), ("../papers/crux_paper/crux.tex", "papers/crux.tex"),
          ("../../papers/S1_gauge_metric/gauge_metric.pdf", "papers/gauge_metric.pdf"),
          ("../../papers/S1_gauge_metric/gauge_metric.tex", "papers/gauge_metric.tex")]
TOP = ["README.md", "LICENSE", "requirements.txt"]


def git(*args):
    return subprocess.run(["git", "-c", "core.quotepath=off", *args], capture_output=True, check=True).stdout


def listed(*args):
    return [p.decode("utf-8") for p in git(*args, "-z", "--", *ROOTS).split(b"\0") if p]


def keep(p):
    if any(p.startswith(x) for x in EXCLUDE_PREFIX):
        return False
    if any(x in "/" + p for x in EXCLUDE_PART):
        return False
    return os.path.isfile(p)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def path_check(files):
    """Resolve the paths that crux.tex names with \\file{...} against the file set."""
    tex = open("../papers/crux_paper/crux.tex", encoding="utf-8").read()
    names = []
    for m in re.finditer(r"\\file\{([^}]*)\}", tex):
        t = m.group(1).replace("\\_", "_").replace("\\allowbreak", "").strip()
        if t and t not in names:
            names.append(t)
    fileset = set(files)
    dirs = set()
    for f in files:
        parts = f.split("/")
        for i in range(1, len(parts)):
            dirs.add("/".join(parts[:i]) + "/")
    lines, n_ok, n_suffix, n_miss = [], 0, 0, 0
    # A name the paper composes from pieces, PREFIX_{a,b,...}.md, arrives as separate \file tokens: join them.
    prefixes = [t for t in names if t.endswith("_")]
    suffixes = [t for t in names if t.startswith(".")]
    composed = []
    if len(prefixes) == 1 and len(suffixes) == 1:
        pre = prefixes[0].replace("SR/", "../../code/", 1)
        middles = [t for t in names if "/" not in t and "." not in t and pre + t + suffixes[0] in set(files)]
        composed = [prefixes[0] + m + suffixes[0] for m in middles]
        names = [t for t in names if t not in prefixes + suffixes + middles] + composed
    for t in names:
        full = t
        if t.startswith("N/"):
            full = "../../code/studies/" + t[2:]
        elif t.startswith("SR/"):
            full = "../../code/" + t[3:]
        if full in fileset or full.rstrip("/") + "/" in dirs:
            lines.append("EXACT    %s -> %s" % (t, full))
            n_ok += 1
            continue
        hits = sorted(f for f in files if f.endswith("/" + t))
        if not hits:
            hits = sorted(d for d in dirs if d.endswith("/" + t.rstrip("/") + "/"))
        if hits:
            lines.append("BY NAME  %s -> %s%s" % (t, hits[0], " (+%d more)" % (len(hits) - 1) if len(hits) > 1 else ""))
            n_suffix += 1
        else:
            lines.append("NOT FOUND %s" % t)
            n_miss += 1
    head = ["Paths named by \\file{...} in crux_paper/crux.tex, resolved against this archive.",
            "EXACT: the path, with N/ and SR/ expanded, is a file or folder of the archive.",
            "BY NAME: a relative or bare name (the appendix's convention: a script of SR/scripts/, or a file under the",
            "  row's first note folder); the first file or folder of the archive that ends with it is shown.",
            "NOT FOUND: no file or folder of the archive ends with the name.",
            "%d names: %d exact, %d by name, %d not found." % (len(names), n_ok, n_suffix, n_miss), ""]
    return "\n".join(head + lines) + "\n", (len(names), n_ok, n_suffix, n_miss)


def main():
    dry = "--dry" in sys.argv
    tracked = listed("ls-files")
    untracked = listed("ls-files", "--others", "--exclude-standard")
    modified = listed("diff", "--name-only", "HEAD")
    files = sorted(set(p for p in tracked + untracked if keep(p)))
    total = sum(os.path.getsize(p) for p in files)
    head = git("rev-parse", "HEAD").decode().strip()
    branch = git("rev-parse", "--abbrev-ref", "HEAD").decode().strip()
    check_txt, counts = path_check(files)
    info = ["Built from the working tree at commit %s (branch %s)." % (head, branch),
            "%d files, %.1f MB uncompressed, under: %s." % (len(files), total / 1e6, ", ".join(ROOTS)),
            "Excluded prefixes: " + "; ".join(EXCLUDE_PREFIX),
            "Excluded path parts: " + "; ".join(EXCLUDE_PART),
            "", "Tracked files that differ from the commit (%d):" % len([m for m in modified if keep(m)])]
    info += ["  " + m for m in modified if keep(m)]
    kept_untracked = [u for u in untracked if keep(u)]
    info += ["", "Untracked files included (%d):" % len(kept_untracked)] + ["  " + u for u in kept_untracked]
    info_txt = "\n".join(info) + "\n"
    print(info[0]); print(info[1]); print("path check (names, exact, by name, not found):", counts)
    print("modified:", len([m for m in modified if keep(m)]), "untracked included:", len(kept_untracked))
    if dry:
        open(os.path.join(HERE, "PATH_CHECK.txt"), "w", encoding="utf-8", newline="\n").write(check_txt)
        return
    manifest = []
    with zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED, compresslevel=6, allowZip64=True) as z:
        def add_file(src, arc):
            z.write(src, arc)
            manifest.append((sha(src), os.path.getsize(src), arc))

        def add_text(arc, text):
            data = text.encode("utf-8")
            z.writestr(arc, data)
            manifest.append((hashlib.sha256(data).hexdigest(), len(data), arc))

        for t in TOP:
            add_file(os.path.join(HERE, t), t)
        for src, arc in PAPERS:
            add_file(src, arc)
        add_text("PATH_CHECK.txt", check_txt)
        add_text("BUILD_INFO.txt", info_txt)
        for i, p in enumerate(files):
            add_file(p, p)
            if i % 2000 == 0:
                print("  ...", i, "of", len(files), flush=True)
        man = "".join("%s  %12d  %s\n" % m for m in manifest)
        z.writestr("MANIFEST.sha256", man.encode("utf-8"))
    # verify
    bad = 0
    with zipfile.ZipFile(OUT) as z:
        names = set(z.namelist())
        for h, size, arc in manifest:
            if arc not in names:
                bad += 1
                continue
            hh = hashlib.sha256()
            with z.open(arc) as f:
                for chunk in iter(lambda: f.read(1 << 20), b""):
                    hh.update(chunk)
            if hh.hexdigest() != h:
                bad += 1
        test = z.testzip()
    print("members:", len(manifest) + 1, "zip size: %.1f MB" % (os.path.getsize(OUT) / 1e6),
          "manifest mismatches:", bad, "testzip:", test)
    print("zip sha256:", sha(OUT))
    sys.exit(1 if bad or test else 0)


if __name__ == "__main__":
    main()
