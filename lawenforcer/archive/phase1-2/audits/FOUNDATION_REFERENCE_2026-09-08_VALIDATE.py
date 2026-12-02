"""Validate reference artifacts without executing historical engines/checkers.

Use --preflight while the new manuscript build and canon integration are pending.
Only this pass's validation JSON is written. Algebra checks, directed numerical
enclosures, source preservation and human visual review have distinct provenance.
"""
from pathlib import Path
from decimal import Decimal
import argparse
import datetime
import hashlib
import json
import re
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "audits"
BENCH = ROOT / "benchmarks/classical_reference"
MANIFEST = HERE / "FOUNDATION_REFERENCE_2026-09-08_VALIDATION.json"
BUILD_PATH = ROOT / "paper/MONOLITH_REFERENCE_BUILD_2026-09-08.json"
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preflight", action="store_true")
    args = parser.parse_args()
    errors, pending, artifacts = [], [], []

    def require(condition, message, awaits_integration=False):
        if not condition:
            (pending if args.preflight and awaits_integration else errors).append(message)
        return bool(condition)

    def load(p):
        if not require(p.exists(), "Missing file: " + str(p.relative_to(ROOT))):
            return {}
        artifacts.append(p)
        return json.loads(p.read_text(encoding="utf-8"))

    def rootpath(name):
        p = Path(name)
        return p if p.is_absolute() else ROOT / p

    docs = sorted(HERE.glob("FOUNDATION_REFERENCE*2026-09-08*.md")) + [
        ROOT / "canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md", BENCH / "../record/README_working_repository.md"]
    require(len(docs) == 6, "Expected four reference audit notes, reference specification and workbench README")
    reports, links = [], []
    for p in docs:
        if not require(p.exists(), "Missing document: " + str(p)):
            continue
        artifacts.append(p)
        text = p.read_text(encoding="utf-8")
        tags = re.findall(r"\\tag\{([^}]+)\}", text)
        require(len(tags) == len(set(tags)), "Duplicate equation tags: " + p.name)
        require(len(re.findall(r"^\s*\\\[\s*$", text, re.M)) ==
                len(re.findall(r"^\s*\\\]\s*$", text, re.M)), "Unbalanced display math: " + p.name)
        require(not re.search(r"[\x00-\x08\x0b\x0c\x0e-\x1f]", text), "Control character: " + p.name)
        reports.append({"file":str(p.relative_to(ROOT)), "words":len(text.split()), "equation_tags":len(tags)})
    canon = [ROOT / "canon/PROGRAMME_STATUS_2026-09-07.md",
             ROOT / "canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md"]
    for p in docs + canon:
        if not p.exists():
            continue
        artifacts.append(p)
        text = re.sub(r"(?ms)^[ \t]*\\\[\s*\n.*?^[ \t]*\\\][ \t]*$", "", p.read_text(encoding="utf-8"))
        for a,b in re.findall(r"\]\((?:<([^>]+)>|([^)]+))\)", text):
            target = (a or b).split("#")[0]
            if not target or target.startswith(("https:", "http:", "mailto:")):
                continue
            target = re.sub(r":\d+$", "", target)
            path = Path(target)
            if not path.is_absolute():
                path = p.parent / path
            exists = path.exists() or path.resolve() == MANIFEST.resolve()
            links.append({"source":str(p.relative_to(ROOT)), "target":target, "exists":exists})
            require(exists, "Missing local link: " + str(path), path.resolve() == BUILD_PATH.resolve())

    exact = load(HERE / "FOUNDATION_REFERENCE_2026-09-08_RESULT.json")
    require(exact.get("status") == "PASS_FINITE_EXACT_REFERENCE_CONTROLS", "Exact control status")
    require(exact.get("passed_groups") == 19 and len(exact.get("checks", [])) == 19, "Exact check count must be 19 groups")
    require(exact.get("expected_negative_detections") == 3 and len(exact.get("negative_controls", [])) == 3,
            "Expected negative count must be 3")
    require(all(c.get("status") == "PASS" for c in exact.get("checks", [])), "A grouped check did not pass")
    require(all(c.get("status") == "EXPECTED_FAILURE_DETECTED" for c in exact.get("negative_controls", [])),
            "A negative control was not detected")
    for name,digest in exact.get("sha256", {}).items():
        p = rootpath(name)
        require(p.exists() and sha(p) == digest, "Exact control provenance mismatch: " + name)

    wilson = load(HERE / "FOUNDATION_REFERENCE_WILSON_2026-09-08_RESULT.json")
    wilson_checker = HERE / "FOUNDATION_REFERENCE_WILSON_2026-09-08_CHECKS.py"
    require(wilson.get("status") == "PASS_EXACT_FINITE_CONTROL_ONLY", "Wilson exact fixture status")
    require(wilson.get("summary") == {"grouped_checks":8,"passed":8,"expected_negative_detections":1,"failed":[]},
            "Wilson fixture must retain its separate 8 groups and one expected negative")
    require(wilson.get("checker_sha256") == sha(wilson_checker), "Wilson checker provenance mismatch")
    require(wilson.get("proof_note_sha256") == sha(HERE / "FOUNDATION_REFERENCE_TAME_2026-09-08.md"),
            "Wilson proof-note provenance mismatch")
    artifacts.append(wilson_checker)

    preserved, baseline_manifests = {}, {}
    for name,prefixes in [
        ("FOUNDATION_INVERSE_2026-09-08_VALIDATION.json", ("audits", "paper")),
        ("FOUNDATION_REGULARITY_2026-09-08_VALIDATION.json", ("audits", "paper")),
        ("FOUNDATION_SMOOTH_2026-09-08_VALIDATION.json", ("audits", "paper")),
        ("FOUNDATION_NONLINEAR_2026-09-08_VALIDATION.json", ("audits", "paper")),
        ("FOUNDATION_COUPLED_2026-09-08_VALIDATION.json", ("audits", "paper")),
        ("FOUNDATION_EVOLUTION_2026-09-07_VALIDATION.json", ("audits", "paper")),
        ("FOUNDATION_ACTION_2026-09-07_VALIDATION.json", ("audits",)),
    ]:
        path = HERE / name
        old = json.loads(path.read_text(encoding="utf-8"))
        baseline_manifests[str(path.relative_to(ROOT))] = sha(path)
        for item,digest in old["artifact_sha256"].items():
            if item.startswith(prefixes):
                p = rootpath(item)
                preserved[item] = p.exists() and sha(p) == digest
    require(len(preserved) == 68, "Historical preservation inventory changed from 68 artifacts")
    require(all(preserved.values()), "Historical audit/build artifact changed")
    original_card = HERE / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    original_card_preserved = sha(original_card) == "b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65"
    require(original_card_preserved, "Original Card changed")
    generator_package = HERE / "GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json"
    generator_package_preserved = sha(generator_package) == "453616da00700dc44b10be256d4a9e73b8cefb906dc27d699e65b9449b6c6a85"
    require(generator_package_preserved, "Original generator-coordinate package changed")

    inputs = load(BENCH / "radion_messenger_input.json")
    numerical = load(BENCH / "radion_messenger_result.json")
    require(numerical.get("status") == "PASS_DIRECTED_CLASSICAL_BENCHMARK", "Benchmark enclosure status")
    require(numerical.get("input_sha256") == sha(BENCH / "radion_messenger_input.json"), "Benchmark input provenance mismatch")
    require(numerical.get("solver_sha256") == sha(BENCH / "radion_messenger.py"), "Benchmark solver provenance mismatch")
    require(numerical.get("parameters") == inputs.get("parameters"), "Benchmark result/input parameters differ")
    for name,digest in numerical.get("proof_input_sha256", {}).items():
        require(sha(HERE / name) == digest, "Benchmark proof-input mismatch: " + name)
    numerical_main = numerical.get("main", {})
    require(numerical_main.get("maximum_mode_index") == 1024, "Reference cutoff is not 1024")
    require(numerical_main.get("positive_weight_certified") and numerical_main.get("light_below_adiabatic_certified"),
            "Certified benchmark inequalities are absent")
    for label, interval in numerical_main.items():
        if isinstance(interval, dict) and "lower" in interval:
            require(Decimal(interval["lower"]) <= Decimal(interval["upper"]), "Reversed interval: " + label)
    require(Decimal(numerical_main["full_mass_L0"]["width"]) < Decimal("1.2e-11"), "Mass enclosure exceeds reported width")
    require(Decimal(numerical_main["arithmetic_only_cutoff_bracket_width"]) < Decimal("7.7e-23"),
            "Arithmetic cutoff bracket exceeds reported width")
    require(Decimal(numerical_main["full_mass_L0"]["lower"]) >= Decimal("0.514267004452") and
            Decimal(numerical_main["full_mass_L0"]["upper"]) <= Decimal("0.514267004465"),
            "Synthesis mass table does not contain the numerical enclosure")
    require(Decimal(numerical_main["canonical_radion_spectral_weight"]["lower"]) >= Decimal("0.721238276187") and
            Decimal(numerical_main["canonical_radion_spectral_weight"]["upper"]) <= Decimal("0.721238276207"),
            "Synthesis weight table does not contain the numerical enclosure")
    artifacts.extend([BENCH / "radion_messenger.py", BENCH / "build_benchmark_pdf.py"])

    pdf_path = ROOT / "output/pdf/classical_reference_radion_benchmark.pdf"
    pdf = PdfReader(pdf_path)
    require(len(pdf.pages) == 2, "Benchmark PDF must have two pages")
    pdf_text = "\n".join(page.extract_text() or "" for page in pdf.pages)
    for token in ["0.514267", "0.721238", "0.51878838392", "Neumann", "classical"]:
        require(token in pdf_text, "Benchmark PDF is missing current content: " + token)
    benchmark_renders = [ROOT / "tmp/foundation_reference_2026-09-08/benchmark_qa" / f"page-{n}.png" for n in (1,2)]
    for image in benchmark_renders:
        require(image.exists() and image.stat().st_size > 0, "Missing benchmark rendered QA: " + str(image))
        if image.exists():
            require(image.stat().st_mtime >= pdf_path.stat().st_mtime,
                    "Benchmark render predates its current PDF: " + image.name)
    artifacts.extend([pdf_path] + benchmark_renders)

    build, manuscript = {}, {}
    if require(BUILD_PATH.exists(), "New monolith build record is pending", True):
        build = load(BUILD_PATH)
        source = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex"
        paper_pdf = ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.pdf"
        mirror = ROOT / "output/pdf/sm_from_lorentzian_metrics_standalone_clean.pdf"
        require(build.get("build_exit") == 0, "New monolith build did not succeed")
        require(build.get("source_sha256") == sha(source), "Monolith source hash differs from new build")
        source_pdf_mirror_match = build.get("source_sha256") == sha(source) and build.get("pdf_sha256") == sha(paper_pdf) == sha(mirror)
        require(source_pdf_mirror_match, "Monolith PDF/mirror hash differs from new build")
        manuscript_pages = len(PdfReader(paper_pdf).pages)
        require(build.get("pages") == manuscript_pages, "Monolith page count differs from PDF")
        require(build.get("source_self_contained"), "Monolith is not recorded as self-contained")
        require(not build.get("undefined_references_or_missing_glyphs") and not build.get("old_labels_removed"),
                "Monolith references/glyphs/old labels failed")
        require(build.get("visual_review_passed"), "Monolith visual review is not recorded")
        require(build.get("benchmark_visual_review_passed"), "Benchmark visual review is not recorded")
        render_paths = [rootpath(p) for p in build.get("rendered_qa_paths", [])]
        if not render_paths and build.get("qa_directory"):
            render_paths = sorted(rootpath(build["qa_directory"]).glob("*.png"))
        require(bool(render_paths), "Explicit current monolith rendered QA paths are absent")
        for p in render_paths:
            require(p.exists() and p.stat().st_size > 0, "Missing monolith rendered QA: " + str(p))
        recorded_benchmark_renders = {rootpath(p).resolve() for p in build.get("benchmark_rendered_qa_paths", [])}
        require(recorded_benchmark_renders == {p.resolve() for p in benchmark_renders},
                "Build record does not identify both current benchmark QA images")
        foundation_pages = build.get("foundation_pages", [])
        require(len(foundation_pages) == 2 and 1 <= foundation_pages[0] <= foundation_pages[1] <= manuscript_pages,
                "Invalid current foundation page range")
        artifacts.extend(render_paths)
        manuscript = {"pages":manuscript_pages, "foundation_pages":foundation_pages,
                      "build_record":str(BUILD_PATH.relative_to(ROOT)), "source_pdf_mirror_match":source_pdf_mirror_match,
                      "visual_review_passed":build.get("visual_review_passed", False),
                      "rendered_qa_paths":[str(p.relative_to(ROOT)) for p in render_paths]}

    status_text = canon[0].read_text(encoding="utf-8")
    require("Foundation step 10, incorporated" in status_text and "all ten foundation passes" in status_text,
            "Step-10 current canon integration is pending", True)
    correction_text = canon[1].read_text(encoding="utf-8")
    require("C75-" in correction_text, "Step-10 correction ledger integration is pending", True)
    artifacts.extend([Path(__file__), HERE / "FOUNDATION_REFERENCE_2026-09-08_CHECKS.py"])
    valid_artifacts = sorted({p for p in artifacts if p.exists()})
    final_status = "FAIL" if errors else "PENDING_INTEGRATION" if pending else "PASS"
    result = {
        "status":final_status,"generated_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "preflight":args.preflight,"exact_checks":19,"expected_negative_controls":3,
        "separate_wilson_finite_control":{"grouped_checks":8,"expected_negative_detections":1,
                                          "scope":wilson.get("scope")},
        "check_scope":exact.get("scope"),"documents":reports,"local_links":links,"errors":errors,"pending":pending,
        "prior_artifacts_preserved":preserved,"baseline_manifest_sha256":baseline_manifests,
        "original_card_preserved":original_card_preserved,"generator_coordinate_package_preserved":generator_package_preserved,
        "benchmark":{"status":numerical.get("status"),"pages":len(pdf.pages),
                     "pdf_path":str(pdf_path.relative_to(ROOT)),"full_mass_L0":numerical_main.get("full_mass_L0"),
                     "canonical_radion_spectral_weight":numerical_main.get("canonical_radion_spectral_weight"),
                     "rendered_qa_paths":[str(p.relative_to(ROOT)) for p in benchmark_renders],
                     "visual_review_passed":bool(build.get("benchmark_visual_review_passed")),
                     "visual_review_provenance":"Root's explicit new build record; file existence and timestamps alone are not visual inspection."},
        "manuscript":manuscript,
        "independent_reviews":[
            "The benchmark reviewer independently derived the coupled natural row, full secular equation, positive norm, active interlacing and Green representation. Root independently checked the derivation and directed solver; reviewer checked the solver's interval and tail logic.",
            "The synthesis reviewer checked the full kinetic/source normalization, outward numerical bounds, percentage comparisons and separation of arithmetic, tower and modeling limitations. The assembled spatial coefficient estimate is not presented as full physical-body/time tame iteration closure.",
            "The reference decoder was checked against the immutable Card and loader: short masses use 4/L0, long masses 1/L0 at the frozen reference; the supplied unified long-quark target overrides the raw coloured list.",
        ],
        "artifact_sha256":{str(p.relative_to(ROOT)):sha(p) for p in valid_artifacts},
        "scope":"Selected classical S2 reference, exact radion/real-messenger quadratic response and directed full-tower enclosure; finite exact controls and artifact/build QA are distinct from continuum estimates. Full moving physical-body spacetime tameness, nonlinear convergence/uniqueness, observed matching, radiative PQ/vacuum quality and a quantum construction remain open.",
    }
    MANIFEST.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"status":final_status,"exact_checks":19,"negative_controls":3,
                      "documents":len(docs),"links":len(links),"preserved_artifacts":len(preserved),
                      "benchmark_pages":len(pdf.pages),"manuscript_pages":manuscript.get("pages"),
                      "errors":errors,"pending":pending},indent=2))
    raise SystemExit(1 if errors or (pending and not args.preflight) else 0)


if __name__ == "__main__":
    main()
