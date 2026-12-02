"""Reproduce this flavour pass and validate its artifact; no historical writes."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import re
import subprocess
import sys
from pypdf import PdfReader

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
TARGET=HERE/'FLAVOUR_RESTRICTION_VALIDATION_2026-09-08.json'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(name):return json.loads((HERE/name).read_text(encoding='utf-8'))


def main():
    jobs=[
        ('FLAVOUR_SELECTION_MECHANISM_2026-09-08_CHECKS.py','FLAVOUR_SELECTION_MECHANISM_2026-09-08_RESULT.json'),
        ('FLAVOUR_QUANTUM_PROTECTION_2026-09-08_CHECKS.py','FLAVOUR_QUANTUM_PROTECTION_2026-09-08_RESULT.json'),
        ('FLAVOUR_HOLDOUT_2026-09-08_CHECKS.py','FLAVOUR_HOLDOUT_2026-09-08_RESULT.json'),
        ('FLAVOUR_GRAPH_LOCALIZATION_2026-09-08.py','FLAVOUR_GRAPH_LOCALIZATION_2026-09-08_RESULT.json'),
        ('FLAVOUR_GRAPH_LOCALIZATION_2026-09-08_REVIEW_CHECKS.py','FLAVOUR_GRAPH_LOCALIZATION_2026-09-08_REVIEW_RESULT.json'),
    ]
    runs=[]
    for script,result in jobs:
        run=subprocess.run([sys.executable,str(HERE/script)],cwd=ROOT,capture_output=True,text=True,encoding='utf-8',errors='replace')
        if run.returncode:raise RuntimeError(f'{script}\n{run.stdout}\n{run.stderr}')
        data=read(result)
        controls=data['checks']
        passed=all(controls.values()) if isinstance(controls,dict) else all(c['passed'] for c in controls)
        runs.append({'script':script,'result':result,'control_count':len(data['checks']),
                     'all_controls_pass':passed})
    # Read historical hash inventories; never execute historical workbenches.
    frozen={
        'audits/GATE761A_SYNTHETIC_VALIDATION_CARD.json':'b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65',
        'audits/GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json':'453616da00700dc44b10be256d4a9e73b8cefb906dc27d699e65b9449b6c6a85',
        'benchmarks/classical_reference/radion_messenger.py':'98e6dadb9cdc7d47a7b347c2e8453cecc5c6838832e174c8cf4cb05127c7ec3a',
        'benchmarks/classical_reference/radion_messenger_input.json':'8a5a45ae3089a63f30f3ad46c3bd1e3d5dca00e3ede1f899662be4f075468fa8',
        'benchmarks/classical_reference/radion_messenger_result.json':'1a989e0e75d54a73708c0485aa06dfe4ff754999ab47b746650fce88cb29205f',
    }
    for name in ['QUANTUM_CONSTRUCTION_VALIDATION_2026-09-08.json','PREDICTION_DELIVERABLE_VALIDATION_2026-09-08.json']:
        frozen.update({n:h for n,h in read(name)['artifact_sha256'].items() if n!='canon/PROGRAMME_STATUS_2026-09-07.md'})
    build=json.loads((ROOT/'paper/MONOLITH_QUANTUM_CONSTRUCTION_BUILD_2026-09-08.json').read_text())
    frozen['paper/sm_from_lorentzian_metrics_standalone_clean.tex']=build['source_sha256']
    for n in ['paper/sm_from_lorentzian_metrics_standalone_clean.pdf','output/pdf/sm_from_lorentzian_metrics_standalone_clean.pdf']:
        frozen[n]=build['pdf_sha256']
    amendment=read('FLAVOUR_PRIOR_PROSE_AMENDMENT_2026-09-08.json')
    amended=ROOT/amendment['path']
    current_text=amended.read_bytes().decode('utf-8')
    # Verify a specific reviewed prose replacement, never a blanket hash exception.
    prior_text=current_text.replace(amendment['new_text'],amendment['old_text'])
    amendment_ok=(current_text.count(amendment['new_text'])==1 and
                  hashlib.sha256(prior_text.encode('utf-8')).hexdigest()==amendment['prior_sha256']==frozen[amendment['path']] and
                  sha(amended)==amendment['current_sha256'])
    frozen.pop(amendment['path'])
    preservation={n:sha(ROOT/n)==h for n,h in frozen.items()}
    pdf=ROOT/'output/pdf/metric_bundle_flavour_selection.pdf'
    pages=PdfReader(pdf).pages
    visual=read('FLAVOUR_RESTRICTION_VISUAL_REVIEW_2026-09-08.json')
    log=(ROOT/'paper/metric_bundle_flavour_selection.log').read_text(errors='replace')
    numerical=read('FLAVOUR_GRAPH_LOCALIZATION_2026-09-08_RESULT.json')
    review=read('FLAVOUR_GRAPH_LOCALIZATION_2026-09-08_REVIEW_RESULT.json')
    missing=[]
    for note in HERE.glob('FLAVOUR*_2026-09-08.md'):
        for link in re.findall(r'\]\(([^)]+)\)',note.read_text(encoding='utf-8')):
            if link.startswith(('https:','http:','#')):continue
            if not (note.parent/link.split('#')[0]).resolve().exists():missing.append({'note':note.name,'link':link})
    checks={
        'all_new_scientific_controls_reproduce':all(r['all_controls_pass'] for r in runs),
        'historical_code_inputs_pdfs_and_unamended_notes_preserved':all(preservation.values()),
        'sole_prior_prose_amendment_exactly_reconstructed':amendment_ok,
        'registration_preserved':numerical['registered_input_sha256']=='7a82c9e2761779f995a6cb13792b097473e11b46984bb796058351a6b019c013',
        'review_uses_current_localization_source':review['source_sha256']==sha(HERE/jobs[3][0]),
        'five_substantive_pages':len(pages)==5 and all(len(p.extract_text())>1500 for p in pages),
        'delivery_mirror_matches':sha(pdf)==sha(ROOT/'paper/metric_bundle_flavour_selection.pdf'),
        'no_overfull_boxes_or_undefined_references':'Overfull' not in log and not re.search(r'(undefined references|Reference .* undefined)',log),
        'all_local_links_resolve':not missing,
        'final_pdf_visually_reviewed':visual['reviewed_pages']==[1,2,3,4,5] and visual['pdf_sha256']==sha(pdf),
        'visual_renders_preserved':all(sha(ROOT/n)==h for n,h in visual['rendered_page_sha256'].items()),
        'independent_consolidation_review_recorded':'consolidat' in (HERE/'FLAVOUR_PROTECTION_HOLDOUT_REVIEW_2026-09-08.md').read_text(encoding='utf-8').lower(),
        'programme_status_records_results':'FLAVOUR_RESTRICTION_RESULTS_2026-09-08.md' in (ROOT/'canon/PROGRAMME_STATUS_2026-09-07.md').read_text(encoding='utf-8'),
    }
    paths=list(HERE.glob('FLAVOUR*2026-09-08*'))+[pdf,ROOT/'paper/metric_bundle_flavour_selection.pdf',ROOT/'paper/metric_bundle_flavour_selection.tex',ROOT/'canon/PROGRAMME_STATUS_2026-09-07.md']
    out={'status':'PASS_REPRODUCED_AND_REVIEWED__NO_PHENOMENOLOGICAL_SUCCESS' if all(checks.values()) else 'FAIL',
         'generated_utc':datetime.now(timezone.utc).isoformat(),'checks':checks,'runs':runs,
         'scientific_control_count':sum(r['control_count'] for r in runs),
         'historical_preservation':preservation,'documented_prior_prose_amendment':amendment,'missing_links':missing,
         'artifact_sha256':{p.relative_to(ROOT).as_posix():sha(p) for p in sorted(set(paths)) if p.is_file() and p!=TARGET},
         'claims':{'target_free_rank1_classical_selector':True,'quantum_protection_conditional_on_full_symmetry_and_vacuum':True,
                   'nonzero_mass_hierarchy_derived':False,'successful_unused_observable':False,'full_quantum_error_constructed':False,
                   'calibration_interval_certified':False,'light_pole_count_certified_in_declared_parameter_boxes':True,
                   'coupled_quantum_vacuum_constructed':False,'UV_completion_constructed':False},
         'new_numbered_gate':False,'release_published':False}
    TARGET.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'status':out['status'],'checks':checks,'scientific_control_count':out['scientific_control_count'],
                      'historical_artifact_count':len(preservation),'changed_historical_files':[n for n,v in preservation.items() if not v],
                      'missing_links':missing},indent=2))
    assert all(checks.values()),checks


if __name__=='__main__':main()
