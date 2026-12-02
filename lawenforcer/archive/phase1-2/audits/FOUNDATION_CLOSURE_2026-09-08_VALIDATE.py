"""Validate this closure pass without running any historical program.

Only FOUNDATION_CLOSURE_2026-09-08_VALIDATION.json is written. Use --preflight
before root's final checker/build integration. Finite controls, written proofs,
hash preservation and the recorded human visual review remain distinct.
"""
from pathlib import Path
import argparse
import datetime
import hashlib
import json
import re
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "audits"
MANIFEST = HERE / "FOUNDATION_CLOSURE_2026-09-08_VALIDATION.json"
BUILD_PATH = ROOT / "paper/MONOLITH_CLOSURE_BUILD_2026-09-08.json"
REFERENCE_BASELINE_SHA256 = "32f9fac65e4f6acf3aba3ad876511c0389c133c119e950d350f0b3e9f0490a9e"
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preflight", action="store_true")
    args = parser.parse_args()
    errors, pending, artifacts = [], [], set()

    def require(ok, message, integration=False):
        if not ok:
            (pending if args.preflight and integration else errors).append(message)
        return bool(ok)

    def load(path, integration=False):
        if not require(path.exists(), "Missing file: " + str(path.relative_to(ROOT)), integration):
            return {}
        artifacts.add(path)
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except (ValueError, OSError) as exc:
            require(False, "Invalid JSON: " + path.name + ": " + str(exc))
            return {}

    def rootpath(name):
        path = Path(name)
        return path if path.is_absolute() else ROOT / path

    docs = [HERE / name for name in (
        "FOUNDATION_CLOSURE_2026-09-08_REGISTRATION.md",
        "FOUNDATION_CLOSURE_2026-09-08.md",
        "FOUNDATION_CLOSURE_BODY_2026-09-08.md",
        "FOUNDATION_CLOSURE_INVERSE_2026-09-08.md",
        "FOUNDATION_CLOSURE_ITERATION_2026-09-08.md",
    )]
    canon = [ROOT / "canon" / name for name in (
        "PROGRAMME_STATUS_2026-09-07.md",
        "CONSTRUCTION_CORRECTIONS_2026-09-07.md",
        "CLASSICAL_REFERENCE_MODEL_2026-09-08.md",
    )]
    reports, links = [], []
    for path in docs:
        if not require(path.exists(), "Missing closure document: " + path.name, True):
            continue
        artifacts.add(path)
        text = path.read_text(encoding="utf-8")
        tags = re.findall(r"\\tag\{([^}]+)\}", text)
        require(len(tags) == len(set(tags)), "Duplicate equation tags: " + path.name)
        require(len(re.findall(r"^\s*\\\[\s*$", text, re.M)) ==
                len(re.findall(r"^\s*\\\]\s*$", text, re.M)), "Unbalanced display math: " + path.name)
        require(not re.search(r"[\x00-\x08\x0b\x0c\x0e-\x1f]", text), "Control character: " + path.name)
        reports.append({"file":str(path.relative_to(ROOT)), "words":len(text.split()),
                        "equation_tags":len(tags)})
    for path in docs + canon:
        if not path.exists():
            require(False, "Missing current document: " + path.name, True)
            continue
        artifacts.add(path)
        text = re.sub(r"(?ms)^[ \t]*\\\[\s*\n.*?^[ \t]*\\\][ \t]*$", "", path.read_text(encoding="utf-8"))
        for a, b in re.findall(r"\]\((?:<([^>]+)>|([^)]+))\)", text):
            target = (a or b).split("#")[0]
            if not target or target.startswith(("https:", "http:", "mailto:")):
                continue
            clean = re.sub(r":\d+$", "", target)
            dest = Path(clean)
            if not dest.is_absolute():
                dest = path.parent / dest
            exists = dest.exists() or dest.resolve() == MANIFEST.resolve()
            links.append({"source":str(path.relative_to(ROOT)), "target":target, "exists":exists})
            require(exists, "Missing local link: " + str(dest),
                    dest.resolve() == BUILD_PATH.resolve() or "FOUNDATION_CLOSURE" in dest.name)

    checker = HERE / "FOUNDATION_CLOSURE_2026-09-08_CHECKS.py"
    exact = load(HERE / "FOUNDATION_CLOSURE_2026-09-08_RESULT.json", True)
    if exact:
        require(exact.get("status") == "PASS_BOUNDED_EXACT_CLOSURE_CONTROLS", "New exact-control status")
        require(exact.get("grouped_checks") == 10 and len(exact.get("checks", [])) == 10,
                "Expected 10 grouped exact controls")
        require(exact.get("expected_negative_detections") == 4 and len(exact.get("negative_controls", [])) == 4,
                "Expected four negative detections")
        require(all(c.get("status") == "PASS" for c in exact.get("checks", [])), "An exact group did not pass")
        require(all(c.get("status") == "EXPECTED_NEGATIVE_DETECTED" for c in exact.get("negative_controls", [])),
                "An expected negative was not detected")
        require(checker.exists() and exact.get("checker_sha256") == sha(checker), "New checker provenance mismatch", True)
        expected_proofs = {p.name for p in docs[2:]}
        require(set(exact.get("proof_sha256", {})) == expected_proofs, "Exact controls need all three current proof hashes")
        for name, digest in exact.get("proof_sha256", {}).items():
            path = HERE / name
            require(path.exists() and sha(path) == digest, "New proof provenance mismatch: " + name, True)
    if checker.exists():
        artifacts.add(checker)

    prior_names = (
        "FOUNDATION_REFERENCE_2026-09-08_VALIDATION.json",
        "FOUNDATION_INVERSE_2026-09-08_VALIDATION.json",
        "FOUNDATION_REGULARITY_2026-09-08_VALIDATION.json",
        "FOUNDATION_SMOOTH_2026-09-08_VALIDATION.json",
        "FOUNDATION_NONLINEAR_2026-09-08_VALIDATION.json",
        "FOUNDATION_COUPLED_2026-09-08_VALIDATION.json",
        "FOUNDATION_EVOLUTION_2026-09-07_VALIDATION.json",
        "FOUNDATION_ACTION_2026-09-07_VALIDATION.json",
    )
    expected_hashes, baseline_hashes, benchmark_hashes = {}, {}, {}
    for name in prior_names:
        path = HERE / name
        old = load(path)
        if not old:
            continue
        baseline_hashes[str(path.relative_to(ROOT))] = sha(path)
        if name == prior_names[0]:
            require(sha(path) == REFERENCE_BASELINE_SHA256, "Frozen reference validation manifest changed")
        for baseline_name, baseline_digest in old.get("baseline_manifest_sha256", {}).items():
            baseline_path = rootpath(baseline_name)
            require(baseline_path.exists() and sha(baseline_path) == baseline_digest,
                    "Recorded older validation manifest changed: " + baseline_name)
        require(old.get("status") == "PASS", "Prior validation is not PASS: " + name)
        for item, digest in old.get("artifact_sha256", {}).items():
            normalized = item.replace("\\", "/")
            prefixes = ("audits/",) if "ACTION_" in name else ("audits/", "paper/")
            if normalized.startswith(prefixes):
                if normalized in expected_hashes:
                    require(expected_hashes[normalized] == digest,
                            "Conflicting historical hashes: " + normalized)
                expected_hashes[normalized] = digest
            if name == prior_names[0] and (
                normalized.startswith("benchmarks/classical_reference/") or
                normalized == "output/pdf/classical_reference_radion_benchmark.pdf" or
                normalized.startswith("tmp/foundation_reference_2026-09-08/benchmark_qa/")):
                benchmark_hashes[normalized] = digest
    preserved = {name:rootpath(name).exists() and sha(rootpath(name)) == digest
                 for name, digest in sorted(expected_hashes.items())}
    require(len(preserved) == 78, "Historical audit/build inventory differs from 78")
    require(all(preserved.values()), "Historical audit/build artifact changed")
    benchmark_preserved = {name:rootpath(name).exists() and sha(rootpath(name)) == digest
                           for name, digest in sorted(benchmark_hashes.items())}
    require(len(benchmark_preserved) == 8, "Expected eight unchanged reference benchmark artifacts")
    require(all(benchmark_preserved.values()), "Reference benchmark artifact changed")

    card = HERE / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    package = HERE / "GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json"
    card_ok = card.exists() and sha(card) == "b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65"
    package_ok = package.exists() and sha(package) == "453616da00700dc44b10be256d4a9e73b8cefb906dc27d699e65b9449b6c6a85"
    require(card_ok, "Original Card changed")
    require(package_ok, "Original generator-coordinate package changed")

    build, manuscript = {}, {}
    if require(BUILD_PATH.exists(), "Closure monolith build is pending", True):
        build = load(BUILD_PATH)
        source = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"
        pdf_path = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.pdf"
        mirror = ROOT / "output/pdf/sm_from_lorentzian_metrics_standalone_clean.pdf"
        require(build.get("build_exit") == 0, "Closure monolith build did not succeed")
        require(build.get("source_sha256") == sha(source), "Current source differs from closure build")
        match = pdf_path.exists() and mirror.exists() and build.get("pdf_sha256") == sha(pdf_path) == sha(mirror)
        require(match, "Current PDF/mirror differs from closure build")
        pages = len(PdfReader(pdf_path).pages) if pdf_path.exists() else 0
        require(build.get("pages") == pages and pages > 0, "Closure PDF page count mismatch")
        require(build.get("source_self_contained"), "Closure source not recorded self-contained")
        require("undefined_references_or_missing_glyphs" in build and not build["undefined_references_or_missing_glyphs"],
                "Closure references/glyphs failed or are not recorded")
        require("old_labels_removed" in build and not build["old_labels_removed"], "Old-label preservation failed or is not recorded")
        require(build.get("visual_review_passed"), "Root's closure visual review is not recorded")
        renders = [rootpath(p) for p in build.get("rendered_qa_paths", [])]
        if not renders and build.get("qa_directory"):
            renders = sorted(rootpath(build["qa_directory"]).glob("*.png"))
        require(bool(renders), "Current closure rendered QA paths are absent")
        for path in renders:
            require(path.exists() and path.stat().st_size > 0, "Missing current closure QA: " + str(path))
            if path.exists():
                artifacts.add(path)
        page_range = build.get("foundation_pages", [])
        require(len(page_range) == 2 and 1 <= page_range[0] <= page_range[1] <= pages,
                "Invalid closure foundation page range")
        manuscript = {"build_record":str(BUILD_PATH.relative_to(ROOT)), "pages":pages,
                      "foundation_pages":page_range, "source_pdf_mirror_match":match,
                      "visual_review_passed":bool(build.get("visual_review_passed")),
                      "rendered_qa_paths":[str(p.relative_to(ROOT)) for p in renders],
                      "visual_review_provenance":"Root's explicit build record; hashes and image existence are not independent visual inspection."}

    for path in canon:
        if path.exists():
            text = path.read_text(encoding="utf-8")
            require("FOUNDATION_CLOSURE_2026-09-08.md" in text,
                    "Closure link missing from current canon: " + path.name, True)
    if canon[0].exists():
        require("Foundation step 11, incorporated" in canon[0].read_text(encoding="utf-8"),
                "Current status lacks step-11 incorporation marker", True)
    artifacts.add(Path(__file__))
    status = "FAIL" if errors else "PENDING_INTEGRATION" if pending else "PASS"
    result = {
        "status":status, "generated_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "preflight":args.preflight, "exact_checks":10, "expected_negative_controls":4,
        "check_scope":exact.get("scope"), "documents":reports, "local_links":links,
        "errors":errors, "pending":pending, "prior_artifacts_preserved":preserved,
        "baseline_manifest_sha256":baseline_hashes, "reference_benchmark_preserved":benchmark_preserved,
        "original_card_preserved":card_ok, "generator_coordinate_package_preserved":package_ok,
        "manuscript":manuscript,
        "current_reference_specification":"Intentionally current; closure footer changes are allowed. Its historical reference version is identified by the preserved reference manifest.",
        "independent_reviews":[
            "Joint time/base energy, weak Green commutators, normal-map derivative weights, terminal pressure transposition and source/body offsets were checked independently. These are written proof reviews, not deductions from finite tests.",
            "Physical coefficient transfer retains the strong natural Gauss rung and the weaker highest pure-time rung, the off-shell normalized-residual terms and ordered Wilson Hessian.",
            "Iteration, uniqueness and constraint recovery use their separately reviewed hypotheses; this validator checks their artifacts and provenance, not a numerical convergence experiment.",
        ],
        "artifact_sha256":{str(p.relative_to(ROOT)):sha(p) for p in sorted(artifacts) if p.exists()},
        "scope":"Selected classical S2 on the stated fixed positive reference chart and compatible initial-data class. Finite exact controls, continuum proofs, historical preservation and recorded human manuscript QA are distinct. No quantum completion, observed parameter matching, or unrestricted higher-curvature/domain claim is certified by this validator.",
    }
    MANIFEST.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"status":status, "exact_checks":10, "negative_controls":4,
                      "documents":len(reports), "links":len(links),
                      "preserved_artifacts":len(preserved), "benchmark_artifacts":len(benchmark_preserved),
                      "manuscript_pages":manuscript.get("pages"), "errors":errors, "pending":pending}, indent=2))
    raise SystemExit(1 if errors or (pending and not args.preflight) else 0)


if __name__ == "__main__":
    main()
