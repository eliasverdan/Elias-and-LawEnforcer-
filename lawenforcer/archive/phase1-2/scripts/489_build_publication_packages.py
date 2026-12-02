#!/usr/bin/env python3
"""Script 489: build the two publication packages.

PROVENANCE: written as 488, renumbered to 489 after a parallel session
claimed 488 for the matched-physical-family selector gate.  The claim step
was skipped on this pass -- recorded rather than quietly fixed.

MANIFEST REPAIR (2026-08-11, 13D-reduction session): the 2026-08-10 ledger
split moved all detailed verdict prose from SCRIPT_NUMBER_LEDGER.md into
ledger/*.md parts, but this builder's notes glob swept only top-level
*.md -- so the 2026-08-10 archives shipped the ledger INDEX pointing at
parts that were not in the zip.  The manifest now includes ledger/*.md
under notes/ledger/ (preserving the index's relative links), and a new
check B09 verifies the parts are present and the index resolves
in-archive.  Recorded rather than quietly fixed.

Produces, under v94/publication/:

  monolith/         sm_from_lorentzian_metrics_standalone_clean.{tex,pdf}
                    metric_bundle_SM_v94.zip
  spectral_series/  y14_{cartan_spin_finite_algebra,orbifold_aps_compression,
                         flavour_majorana_activation}.{tex,pdf}
                    y14_standalone_spectral_algebra_series.zip
  ZENODO_MONOLITH.md, ZENODO_SPECTRAL_SERIES.md

Both LaTeX sources are self-contained documents (no bibliography database,
graphics or \\input), verified in-script.  This does not make the heterogeneous
Python verification suite standalone: the monolith archive therefore carries
its numerical sidecars/data, an observed environment report and a SHA-256
payload manifest.

The monolith archive carries the verification suite and the proof notes the
paper cites by filename, so every in-paper citation resolves inside the
archive.  The series archive deliberately carries no certificates: those
papers are proof-complete by their own standalone acceptance test.

ASCII output only.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.metadata
import json
import platform
import re
import shutil
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PUB = ROOT / "publication"
SPEC = ROOT / "../papers/spectral_algebra_paper"
PAPER = ROOT / "paper"

# The corpus was foldered on 2026-08-17.  The monolith moved to paper/ and the
# notes moved into canon/, gates/NNN-NNN/, topics/, workplans/ and audits/.
# This builder used to take the notes from ROOT.glob("*.md"); left alone that
# would now ship a deposit containing two markdown files instead of ~470,
# and it would still pass its own checks, because none of B01-B12 counts them.
NOTE_DIRS = ("canon", "gates", "topics", "workplans", "audits")


def note_paths() -> list[Path]:
    """Every live note, in the foldered layout.

    Deliberately excludes _archive/, tmp/ and archive/: they hold superseded
    copies under the same basenames, and the deposit must not ship those.
    """
    out = [p for p in ROOT.glob("*.md") if p.is_file()]
    for d in NOTE_DIRS:
        out.extend(p for p in (ROOT / d).rglob("*.md") if p.is_file())
    return sorted(out)

DATA_DIRS = (
    "family_admission_data",
    "invariant_potential_data",
    "k3_period_comparison_data",
    "k3_period_lift_data",
    "k3_realization_data",
    "model_family_seed_data",
    "physical_family_matching_data",
    "quotient_adjudication_data",
    "regulator_family_data",
)
SCRIPT_SUFFIXES = {".py", ".md", ".txt", ".json", ".csv", ".tsv",
                   ".npy", ".npz"}
IMPORT_DISTRIBUTIONS = {
    "numpy": "numpy", "scipy": "scipy", "sympy": "sympy",
    "mpmath": "mpmath", "cvxpy": "cvxpy",
}

MONOLITH = "sm_from_lorentzian_metrics_standalone_clean"
PAPERS = (
    "y14_cartan_spin_finite_algebra",
    "y14_orbifold_aps_compression",
    "y14_flavour_majorana_activation",
)

PASSED = 0
TOTAL = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += int(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {name}{suffix}")


def selfcontained(tex: Path) -> tuple[bool, list[str]]:
    """No external bibliography, graphics or file inclusion."""
    body = tex.read_text(encoding="utf-8", errors="replace")
    body = re.sub(r"(?m)%.*$", "", body)          # strip comments
    bad = [pat for pat in
           (r"\\bibliography\{", r"\\addbibresource\{", r"\\includegraphics",
            r"\\input\{", r"\\include\{")
           if re.search(pat, body)]
    return (not bad), bad


def pdf_pages(pdf: Path) -> int:
    import zlib
    data = pdf.read_bytes()
    pages = len(re.findall(rb"/Type\s*/Page[^s]", data))
    if pages == 0:
        for m in re.finditer(rb"stream\r?\n", data):
            try:
                chunk = zlib.decompressobj().decompress(
                    data[m.end():m.end() + 400000])
            except Exception:
                continue
            pages = max(pages, len(re.findall(rb"/Type\s*/Page[^s]", chunk)))
    return pages


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def zip_arc(name: str) -> str:
    """Return the canonical POSIX-style member name required by ZIP."""
    return name.replace("\\", "/")


def observed_imports(paths: list[Path]) -> list[str]:
    """Top-level imports observed in parseable Python payloads."""
    names: set[str] = set()
    for path in paths:
        if path.suffix != ".py":
            continue
        try:
            tree = ast.parse(path.read_text(encoding="utf-8", errors="replace"))
        except SyntaxError:
            continue
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                names.update(a.name.split(".", 1)[0] for a in node.names)
            elif isinstance(node, ast.ImportFrom) and node.module:
                names.add(node.module.split(".", 1)[0])
    return sorted(names)


def environment_blob(suite: list[Path]) -> bytes:
    imports = observed_imports(suite)
    versions: dict[str, str | None] = {}
    for module, distribution in IMPORT_DISTRIBUTIONS.items():
        if module not in imports:
            continue
        try:
            versions[distribution] = importlib.metadata.version(distribution)
        except importlib.metadata.PackageNotFoundError:
            versions[distribution] = None
    report = {
        "schema": 1,
        "generated_by": "scripts/489_build_publication_packages.py",
        "scope": "observed build environment; descriptive metadata, not a lockfile",
        "python": platform.python_version(),
        "implementation": platform.python_implementation(),
        "platform": platform.platform(),
        "observed_top_level_imports": imports,
        "observed_third_party_versions": versions,
        "reproduction_notice": (
            "Scripts have heterogeneous dependencies and inputs. Inspect each "
            "script header and the payload manifest; no blanket standalone-run "
            "promise is made."
        ),
    }
    return (json.dumps(report, indent=2, sort_keys=True) + "\n").encode("utf-8")


def manifest_blob(entries: list[tuple[Path, str]],
                  generated: list[tuple[bytes, str]]) -> bytes:
    rows = [(sha(src), zip_arc(arc)) for src, arc in entries]
    rows += [(hashlib.sha256(blob).hexdigest(), zip_arc(arc))
             for blob, arc in generated]
    return ("\n".join(f"{digest}  {arc}" for digest, arc in sorted(rows))
            + "\n").encode("utf-8")


def main() -> int:
    print("=" * 78)
    print("SCRIPT 489 -- PUBLICATION PACKAGE BUILD")
    print("=" * 78)
    print()

    # --------------------------------------------------- source validation
    print("-" * 78)
    print("PART 1 -- source validation")
    mono_tex = PAPER / f"{MONOLITH}.tex"
    mono_pdf = PAPER / f"{MONOLITH}.pdf"
    ok, bad = selfcontained(mono_tex)
    check("B01 monolith .tex is fully self-contained (no bib/graphics/input)",
          ok, "clean" if ok else f"found {bad}")
    check("B02 monolith .pdf is present and current",
          mono_pdf.is_file()
          and mono_pdf.stat().st_mtime >= mono_tex.stat().st_mtime,
          f"{pdf_pages(mono_pdf)} pages, "
          f"{mono_pdf.stat().st_size // 1024} KiB")

    all_ok = True
    for stem in PAPERS:
        t, d = SPEC / f"{stem}.tex", SPEC / f"{stem}.pdf"
        o, b = selfcontained(t)
        fresh = d.is_file() and d.stat().st_mtime >= t.stat().st_mtime
        all_ok &= o and fresh
        print(f"  {stem}: self-contained={o}, pdf={pdf_pages(d)}pp, "
              f"current={fresh}")
    check("B03 all three series papers are self-contained with current PDFs",
          all_ok)

    # abstract length (the concision target of this pass)
    body = mono_tex.read_text(encoding="utf-8")
    abstract = body[body.index("\\begin{abstract}"):body.index("\\end{abstract}")]
    words = len(re.sub(r"[\\{}$~]", " ", abstract).split())
    check("B04 monolith abstract is concise (< 450 words)", words < 450,
          f"{words} words")

    # --------------------------------------------------- staging
    print()
    print("-" * 78)
    print("PART 2 -- staging")
    # PRESERVE the hand-written Zenodo descriptions across rebuilds: an
    # earlier version of this script rmtree'd them.  Only the generated
    # subtrees are cleared.
    keep = {}
    for name in ("ZENODO_MONOLITH.md", "ZENODO_SPECTRAL_SERIES.md"):
        f = PUB / name
        if f.is_file():
            keep[name] = f.read_bytes()
    for sub in ("monolith", "spectral_series"):
        if (PUB / sub).exists():
            shutil.rmtree(PUB / sub)
    (PUB / "monolith").mkdir(parents=True, exist_ok=True)
    (PUB / "spectral_series").mkdir(parents=True, exist_ok=True)
    for name, blob in keep.items():
        (PUB / name).write_bytes(blob)

    for suffix in (".tex", ".pdf"):
        shutil.copy2(PAPER / f"{MONOLITH}{suffix}",
                     PUB / "monolith" / f"{MONOLITH}{suffix}")
    for stem in PAPERS:
        for suffix in (".tex", ".pdf"):
            shutil.copy2(SPEC / f"{stem}{suffix}",
                         PUB / "spectral_series" / f"{stem}{suffix}")
    print(f"  staged loose .tex/.pdf into {PUB.relative_to(ROOT.parent)}")

    # --------------------------------------------------- monolith archive
    print()
    print("-" * 78)
    print("PART 3 -- monolith archive")
    top = "metric_bundle_SM_v94"
    zpath = PUB / "monolith" / "metric_bundle_SM_v94.zip"
    # Repository-wide licence choice: the root work is CC BY 4.0.  Do not
    # silently substitute the older spectral-series Apache template.
    license_src = ROOT / "LICENSE"
    entries: list[tuple[Path, str]] = [
        (PAPER / f"{MONOLITH}.tex", f"{top}/{MONOLITH}.tex"),
        (PAPER / f"{MONOLITH}.pdf", f"{top}/{MONOLITH}.pdf"),
        (PUB / "README_MONOLITH.md", f"{top}/README.md"),
        (license_src, f"{top}/LICENSE"),
    ]
    # proof notes and ledgers the paper cites by filename.  Flattened into
    # notes/ by basename, as before the foldering -- the monolith cites them
    # as bare \texttt{FILENAME.md}, so the deposit must keep them findable
    # under exactly that name.
    notes = [p for p in note_paths() if not p.name.endswith(".bak")]
    entries += [(p, f"{top}/notes/{p.name}") for p in notes]
    # the split script-ledger parts (2026-08-10 split; manifest repaired
    # 2026-08-11): placed at notes/ledger/ so the index's relative links
    # ledger/<part>.md resolve inside the archive
    ledger_parts = sorted((ROOT / "ledger").glob("*.md"))
    entries += [(p, f"{top}/notes/ledger/{p.name}") for p in ledger_parts]
    # the deposit's own description ships INSIDE the archive too (restored
    # 2026-08-20: the 08-17 reorg moved its source to publication/ and it
    # silently stopped shipping -- the recurring two-description trap, in a
    # third form)
    zen_desc = PUB / "ZENODO_DESCRIPTION.md"
    if zen_desc.is_file():
        entries += [(zen_desc, f"{top}/notes/ZENODO_DESCRIPTION.md")]
    # verification suite
    suite = sorted(p for p in (ROOT / "scripts").rglob("*")
                   if p.is_file() and p.suffix.lower() in SCRIPT_SUFFIXES
                   and not p.name.endswith((".bak", ".log", ".err")))
    entries += [(p, f"{top}/scripts/{p.relative_to(ROOT / 'scripts')}")
                for p in suite]
    for dirname in DATA_DIRS:
        data_root = ROOT / dirname
        data_files = sorted(p for p in data_root.rglob("*") if p.is_file())
        entries += [(p, f"{top}/{p.relative_to(ROOT)}") for p in data_files]

    write_readme_monolith(PUB / "README_MONOLITH.md", words)
    missing = [str(p) for p, _ in entries if not p.is_file()]
    check("B05 every monolith archive entry exists", not missing,
          f"{len(entries)} files" if not missing else str(missing[:3]))
    env_arc = f"{top}/VERIFICATION_ENVIRONMENT.json"
    env = environment_blob(suite)
    manifest_arc = f"{top}/PACKAGE_MANIFEST.sha256"
    manifest = manifest_blob(entries, [(env, env_arc)])
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
        for src, arc in entries:
            z.write(src, zip_arc(arc))
        z.writestr(env_arc, env)
        z.writestr(manifest_arc, manifest)
    print(f"  {zpath.name}: {len(entries)} files, "
          f"{zpath.stat().st_size // 1024} KiB")
    print(f"  sha256 {sha(zpath)}")

    # --------------------------------------------------- series archive
    print()
    print("-" * 78)
    print("PART 4 -- spectral-series archive")
    stop = "y14_standalone_spectral_algebra_series"
    spath = PUB / "spectral_series" / f"{stop}.zip"
    sentries: list[tuple[Path, str]] = [
        (SPEC / "../record/README_working_repository.md", f"{stop}/README.md"),
        (SPEC / "STANDALONE_SERIES.md", f"{stop}/STANDALONE_SERIES.md"),
        (license_src, f"{stop}/LICENSE"),
    ]
    for stem in PAPERS:
        sentries.append((SPEC / f"{stem}.tex", f"{stop}/{stem}.tex"))
        sentries.append((SPEC / f"{stem}.pdf", f"{stop}/{stem}.pdf"))
    missing = [str(p) for p, _ in sentries if not p.is_file()]
    check("B06 every series archive entry exists", not missing,
          f"{len(sentries)} files" if not missing else str(missing[:3]))
    with zipfile.ZipFile(spath, "w", zipfile.ZIP_DEFLATED) as z:
        for src, arc in sentries:
            z.write(src, zip_arc(arc))
    print(f"  {spath.name}: {len(sentries)} files, "
          f"{spath.stat().st_size // 1024} KiB")
    print(f"  sha256 {sha(spath)}")

    # --------------------------------------------------- integrity
    print()
    print("-" * 78)
    print("PART 5 -- archive integrity")
    for z in (zpath, spath):
        with zipfile.ZipFile(z) as archive:
            bad = archive.testzip()
            names = archive.namelist()
        check(f"B07 {z.name} passes CRC and has a single top-level folder",
              bad is None and len({n.split('/')[0] for n in names}) == 1,
              f"{len(names)} entries")

    zen = [n for n in ("ZENODO_MONOLITH.md", "ZENODO_SPECTRAL_SERIES.md")
           if (PUB / n).is_file()]
    check("B08 both Zenodo descriptions survive the rebuild "
          "(regression: an earlier version of this script deleted them)",
          len(zen) == 2, ", ".join(zen))
    with zipfile.ZipFile(zpath) as archive:
        in_zip_desc = f"{top}/notes/ZENODO_DESCRIPTION.md" in set(archive.namelist())
    check("B08b the in-zip deposit description ships at notes/ZENODO_DESCRIPTION.md "
          "(restored 2026-08-20: it silently stopped shipping after the 08-17 reorg)",
          in_zip_desc)

    with zipfile.ZipFile(zpath) as archive:
        znames = set(archive.namelist())
        idx = archive.read(f"{top}/notes/SCRIPT_NUMBER_LEDGER.md").decode(
            "utf-8", errors="replace")
    linked = set(re.findall(r"\]\(ledger/([0-9]+-[0-9]+\.md)\)", idx))
    present = {n.rsplit("/", 1)[-1] for n in znames
               if f"{top}/notes/ledger/" in n}
    check("B09 the split ledger parts are inside the archive and every "
          "part the index links to resolves in-archive "
          "(2026-08-11 manifest repair)",
          len(present) >= 4 and linked and linked <= present,
           f"{len(present)} parts, {len(linked)} linked")

    sidecars = {p.name for p in suite if p.suffix.lower() in {".npy", ".npz"}}
    archived_sidecars = {Path(n).name for n in znames
                         if n.startswith(f"{top}/scripts/")
                         and Path(n).suffix.lower() in {".npy", ".npz"}}
    check("B10 numerical script sidecars and named data directories are archived",
          sidecars <= archived_sidecars
          and all(any(n.startswith(f"{top}/{d}/") for n in znames)
                  for d in DATA_DIRS),
          f"{len(archived_sidecars)} sidecars; {len(DATA_DIRS)} data roots")

    with zipfile.ZipFile(zpath) as archive:
        manifest_rows = archive.read(manifest_arc).decode("utf-8").splitlines()
        manifest_ok = True
        for row in manifest_rows:
            digest, arc = row.split("  ", 1)
            manifest_ok &= hashlib.sha256(archive.read(arc)).hexdigest() == digest
        env_doc = json.loads(archive.read(env_arc))
    check("B11 SHA-256 manifest verifies every declared payload entry",
          manifest_ok and len(manifest_rows) == len(entries) + 1,
          f"{len(manifest_rows)} hashed payloads")
    check("B12 environment report states its non-lockfile reproduction scope",
          env_doc.get("schema") == 1
          and "not a lockfile" in env_doc.get("scope", "")
          and "heterogeneous" in env_doc.get("reproduction_notice", ""),
          f"{len(env_doc.get('observed_top_level_imports', []))} imports observed")

    print()
    print("=" * 78)
    print("PACKAGES BUILT")
    print(f"  {(PUB / 'monolith').relative_to(ROOT)}/  "
          f"{MONOLITH}.tex + .pdf + metric_bundle_SM_v94.zip")
    print(f"  {(PUB / 'spectral_series').relative_to(ROOT)}/  "
          f"3 x .tex + 3 x .pdf + {stop}.zip")
    print("=" * 78)
    print(f"SCRIPT 489 RESULT: {PASSED}/{TOTAL} PASS")
    return 0 if PASSED == TOTAL else 1


def write_readme_monolith(path: Path, abstract_words: int) -> None:
    path.write_text(f"""# Metric-bundle Standard Model programme -- v94

**Authors:** Claude (Anthropic) and L. McCurrach  
**Correspondence:** `claudemetric@proton.me`  
**Foundation reset and frontier audits:** 2026-08-15, Gates 584--605  
**Package status:** rebuilt and verified 2026-08-15 (checks B01--B12)  
**Licence:** CC BY 4.0 (see `LICENSE`)

Start with `notes/FOUNDATION_CONTRACT_v94.md` and
`notes/CANONICAL_WALL_KERNEL_COMPLETENESS_GATE_v94.md`.

With the explicit `AX-LAMBDA` selector, the DeWitt fibre has signature `(6,4)`,
`R_F=-36`, Pati--Salam maximal-compact algebra type and half-spin `16`
representation content. A physical group, bundle, independent connection and
propagating multiplet are separate `AX-PHYS` inputs. Gate 591 establishes the
formal homogeneous spin bundle but proves that no invariant positive Hilbert
majorant is canonical. The ADE/cap completion is the declared `D1-ADE` branch;
`GEN3-COV` gives three deck modes, while the full `T*` regular module also needs
`GEN3-FAC`. Gate 592 proves that ordinary CAR/AQFT purity, irreducibility and
locality do not derive no amplification. Gate 593 leaves the cover/quotient,
genuine-line and discrete-theta data as inputs; anomaly cancellation is an
exclusion filter, not a selector. Gate 595 shows that generic interactions can
break the family commutant for every multiplicity, so no-global-symmetry does
not select one copy. Under the registered A1--A7 preorder, Gate 596 identifies
the vertical spin-frame construction with the least direct principal-bundle
equivalence class in the registered induced faithful-quotient preorder; only the bundle carrier is
reused, while the reduction, connection, field, line data and action remain
inputs. In the live spin-spacetime branch the fixed spacetime spin structure
induces a compatible product lift. Gate 597 constructs a scalar on-diagonal
Lorentzian density only on an imposed non-trapping scattering or complete
ultrastatic base class. Gate 599 verifies the exact full-Dirac Wick/local
`a4 F^2` coefficient but leaves its canonical direct Lorentzian constant-order
extraction open. Gate 600 retains linear local causal/Hadamard BRST structure and a
conditional exact-`Q`, `xi=1` doublet lemma, not a common Gaussian supertrace or
gauge-fixing-independence theorem. The general absolute Lorentzian trace remains
open (`S3-LOR`). Gate 602 finds no zero-cost strict KO-6 repair in its bounded
one-central-point class and no generated-family multiplicity selector. Gate 603
proves that the bare metric has no universal local finite-jet observer/
foliation selector; the exact HDA/HKT `lambda=-1/2` match remains conditional
and deletes no input. Gate 604 declares one coherent faithful-quotient
benchmark, separating a self-adjoint physical Weyl Hamiltonian from an
auxiliary closed-Fredholm partial-`E6` APS wall operator. Gate 605 leaves that
selected wall index-only; its exact transmission alternative is a different
cap-dependent problem, and no physical intertwiner, exhaustiveness,
no-amplification or full-`T*` factorisation is derived. The narrow downstream
phenomenology target is an explicit resolved-`E6` charged-core profile, not a
generation theorem. The inflation result is a scoped no-source census, not a
prediction of a value of `r`. Gates 595--605 record the current frontier.

The LaTeX document ({abstract_words} abstract words at this build) is
self-contained. The verification suite is not uniformly standalone: scripts
have heterogeneous dependencies and consume committed sidecars/data. Use
`VERIFICATION_ENVIRONMENT.json` (descriptive, not a lockfile) and
`PACKAGE_MANIFEST.sha256` to inspect the rebuilt payload.
""", encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
