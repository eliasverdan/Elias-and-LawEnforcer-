"""Artifact, dependency and preservation validation; no historical writes."""
from pathlib import Path
import hashlib
import json
import re
from datetime import datetime, timezone
from pypdf import PdfReader

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(n): return json.loads((HERE/n).read_text())


def main():
    aggregate=read('PREDICTION_DELIVERABLE_2026-09-08_RESULT.json')
    dependency_checks={n:sha(HERE/n)==h for n,h in aggregate['input_sha256'].items()}
    frozen={
        'audits/GATE761A_SYNTHETIC_VALIDATION_CARD.json':'b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65',
        'audits/GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json':'453616da00700dc44b10be256d4a9e73b8cefb906dc27d699e65b9449b6c6a85',
        'benchmarks/classical_reference/radion_messenger.py':'98e6dadb9cdc7d47a7b347c2e8453cecc5c6838832e174c8cf4cb05127c7ec3a',
        'benchmarks/classical_reference/radion_messenger_input.json':'8a5a45ae3089a63f30f3ad46c3bd1e3d5dca00e3ede1f899662be4f075468fa8',
        'benchmarks/classical_reference/radion_messenger_result.json':'1a989e0e75d54a73708c0485aa06dfe4ff754999ab47b746650fce88cb29205f',
    }
    previous=read('QUANTUM_CONSTRUCTION_VALIDATION_2026-09-08.json')
    frozen.update({n:h for n,h in previous['artifact_sha256'].items() if n!='canon/PROGRAMME_STATUS_2026-09-07.md'})
    previous_build=json.loads((ROOT/'paper/MONOLITH_QUANTUM_CONSTRUCTION_BUILD_2026-09-08.json').read_text())
    frozen['paper/sm_from_lorentzian_metrics_standalone_clean.tex']=previous_build['source_sha256']
    frozen['paper/sm_from_lorentzian_metrics_standalone_clean.pdf']=previous_build['pdf_sha256']
    frozen['output/pdf/sm_from_lorentzian_metrics_standalone_clean.pdf']=previous_build['pdf_sha256']
    preservation={n:sha(ROOT/n)==h for n,h in frozen.items()}
    pdf=ROOT/'output/pdf/metric_bundle_threshold_test.pdf'
    pdf_source=ROOT/'paper/metric_bundle_threshold_test.pdf'
    pages=PdfReader(pdf).pages
    visual=read('PREDICTION_DELIVERABLE_VISUAL_REVIEW_2026-09-08.json')
    visual_checks={
        'same_pdf_as_visually_reviewed':sha(pdf)==visual['pdf_sha256'],
        'all_five_pages_reviewed':visual['reviewed_pages']==[1,2,3,4,5],
        'render_hashes_match_review':all(sha(ROOT/n)==h for n,h in visual['rendered_page_sha256'].items()),
    }
    notes=list(HERE.glob('PREDICTION*_2026-09-08.md'))
    missing=[]
    target=HERE/'PREDICTION_DELIVERABLE_VALIDATION_2026-09-08.json'
    for note in notes:
        for link in re.findall(r'\]\(([^)]+)\)',note.read_text(encoding='utf-8')):
            if link.startswith(('https:','http:','#')):continue
            dest=(note.parent/link.split('#')[0]).resolve()
            if dest!=target and not dest.exists():missing.append({'file':note.name,'link':link})
    log=(ROOT/'paper/metric_bundle_threshold_test.log').read_text(errors='replace')
    all_results=[read(n) for n in aggregate['input_sha256'] if n.endswith('_RESULT.json')]
    checks={
        'calculation_and_certificate_dependencies_unchanged':all(dependency_checks.values()),
        'every_scientific_control_passes':all(all(x['checks'].values()) for x in all_results),
        'historical_inputs_results_and_monolith_preserved':all(preservation.values()),
        'five_page_paper':len(pages)==5,
        'every_page_has_substantive_text':all(len(p.extract_text())>1000 for p in pages),
        'delivery_mirror_matches_paper_pdf':sha(pdf)==sha(pdf_source),
        'no_overfull_boxes':'Overfull' not in log,
        'no_undefined_references':not re.search(r'(undefined references|Reference .* undefined)',log),
        'independent_review_accepted':'Decision: accepted' in (HERE/'PREDICTION_FINAL_REVIEW_2026-09-08.md').read_text(encoding='utf-8'),
        'local_note_links_exist':not missing,
        'visual_review_current':all(visual_checks.values()),
        'programme_status_links_standalone_deliverable':'PREDICTION_DELIVERABLE_2026-09-08.md' in (ROOT/'canon/PROGRAMME_STATUS_2026-09-07.md').read_text(encoding='utf-8'),
    }
    artifact_paths=sorted(set(list(HERE.glob('PREDICTION*2026-09-08*'))+[ROOT/'paper/metric_bundle_threshold_test.tex',ROOT/'paper/metric_bundle_threshold_test_numbers.tex',ROOT/'paper/figures/metric_bundle_threshold_test.png',pdf,pdf_source,ROOT/'canon/PROGRAMME_STATUS_2026-09-07.md']))
    artifacts={str(p.relative_to(ROOT)).replace('\\','/'):sha(p) for p in artifact_paths if p.is_file() and p!=target}
    out={
        'status':'PASS_REVIEWED_REPRODUCED_AND_VISUALLY_VERIFIED' if all(checks.values()) else 'FAIL',
        'generated_utc':datetime.now(timezone.utc).isoformat(),
        'checks':checks,'scientific_control_counts':{
            'numerical':aggregate['numerical_check_count'],
            'directed_interval_certificates':aggregate['interval_certificate_control_count'],
            'independent_review':aggregate['independent_review_control_count']},
        'dependency_checks':dependency_checks,'historical_preservation_checks':preservation,
        'visual_review_checks':visual_checks,'missing_links':missing,
        'artifact_sha256':artifacts,
        'canon_change':'Programme status records the reviewed standalone supplement; old monolith, canonical action and corrections remain unchanged.',
        'new_numbered_gate':False,'release_published':False,
        'limitations':['No constructed bound on full quantum mass or current corrections','No observed coupled quantum vacuum','No UV completion'],
    }
    target.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'status':out['status'],'checks':checks,'scientific_control_counts':out['scientific_control_counts'],'preserved_artifact_count':len(preservation),'missing_links':missing},indent=2))
    assert all(checks.values()),{k:v for k,v in checks.items() if not v}


if __name__=='__main__':main()
