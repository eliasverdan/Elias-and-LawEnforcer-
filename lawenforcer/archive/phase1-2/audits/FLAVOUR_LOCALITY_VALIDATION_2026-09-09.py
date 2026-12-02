"""Reproduce the minimal locality construction; preserve historical research artifacts."""
from pathlib import Path
from datetime import datetime, timezone
from fractions import Fraction
import hashlib
import json
import re
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
TARGET=HERE/'FLAVOUR_LOCALITY_VALIDATION_2026-09-09.json'
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def read(name):return json.loads((HERE/name).read_text(encoding='utf-8'))


def main():
    pairs=[
        ('FLAVOUR_LOCALITY_MINIMALITY_2026-09-09_CHECKS.py','FLAVOUR_LOCALITY_MINIMALITY_2026-09-09_RESULT.json'),
        ('FLAVOUR_LOCALITY_RADIATIVE_MASS_2026-09-09_CHECKS.py','FLAVOUR_LOCALITY_RADIATIVE_MASS_2026-09-09_RESULT.json'),
        ('FLAVOUR_LOCALITY_GRAPH_KERNEL_2026-09-09_CHECKS.py','FLAVOUR_LOCALITY_GRAPH_KERNEL_2026-09-09_RESULT.json'),
        ('FLAVOUR_LOCALITY_INDEPENDENT_REVIEW_2026-09-09.py','FLAVOUR_LOCALITY_INDEPENDENT_REVIEW_2026-09-09_RESULT.json'),
    ]
    runs=[]
    for script,result in pairs:
        run=subprocess.run([sys.executable,str(HERE/script)],cwd=ROOT,capture_output=True,text=True,encoding='utf-8',errors='replace')
        if run.returncode:raise RuntimeError(f'{script}\n{run.stdout}\n{run.stderr}')
        data=read(result)
        runs.append({'script':script,'result':result,'count':len(data['checks']),'all_pass':all(data['checks'].values())})

    frozen={
        'audits/GATE761A_SYNTHETIC_VALIDATION_CARD.json':'b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65',
        'audits/GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json':'453616da00700dc44b10be256d4a9e73b8cefb906dc27d699e65b9449b6c6a85',
        'benchmarks/classical_reference/radion_messenger.py':'98e6dadb9cdc7d47a7b347c2e8453cecc5c6838832e174c8cf4cb05127c7ec3a',
        'benchmarks/classical_reference/radion_messenger_input.json':'8a5a45ae3089a63f30f3ad46c3bd1e3d5dca00e3ede1f899662be4f075468fa8',
        'benchmarks/classical_reference/radion_messenger_result.json':'1a989e0e75d54a73708c0485aa06dfe4ff754999ab47b746650fce88cb29205f',
    }
    for name in ['QUANTUM_CONSTRUCTION_VALIDATION_2026-09-08.json','PREDICTION_DELIVERABLE_VALIDATION_2026-09-08.json','FLAVOUR_RESTRICTION_VALIDATION_2026-09-08.json']:
        frozen.update({n:h for n,h in read(name)['artifact_sha256'].items() if n!='canon/PROGRAMME_STATUS_2026-09-07.md'})
    # This prior prose completion was already reconstructed and reviewed in the preceding pass.
    prior_amendment=read('FLAVOUR_PRIOR_PROSE_AMENDMENT_2026-09-08.json')
    frozen[prior_amendment['path']]=prior_amendment['current_sha256']
    build=json.loads((ROOT/'paper/MONOLITH_QUANTUM_CONSTRUCTION_BUILD_2026-09-08.json').read_text())
    frozen['paper/sm_from_lorentzian_metrics_standalone_clean.tex']=build['source_sha256']
    for n in ['paper/sm_from_lorentzian_metrics_standalone_clean.pdf','output/pdf/sm_from_lorentzian_metrics_standalone_clean.pdf']:
        frozen[n]=build['pdf_sha256']
    preservation={n:sha(ROOT/n)==h for n,h in frozen.items()}

    graph=read(pairs[2][1]); independent=read(pairs[3][1]); minimum=read(pairs[0][1])
    sign,mantissa,exponent,_=graph['directed_nonzero_certificate']['lower_bound_interval']['exact_binary_endpoints'][0]
    bound=Fraction((-1)**sign*mantissa)*Fraction(2)**exponent
    missing=[]
    for note in HERE.glob('FLAVOUR_LOCALITY*_2026-09-09.md'):
        for link in re.findall(r'\]\(([^)]+)\)',note.read_text(encoding='utf-8')):
            if link.startswith(('https:','http:','#')):continue
            if not (note.parent/link.split('#')[0]).resolve().exists():missing.append({'file':note.name,'link':link})
    checks={
        'all_scientific_controls_reproduce':all(r['all_pass'] for r in runs),
        'historical_inputs_code_notes_and_pdfs_preserved':all(preservation.values()),
        'candidate_registration_unchanged':graph['registration_sha256']==sha(HERE/'FLAVOUR_LOCALITY_CANDIDATE_2026-09-09.json')=='43fc5b0fe043150e08f2d863ee2a7edb146720704b508c70697911d1f10527f6',
        'graph_and_independent_source_hashes_current':graph['source_sha256']==independent['source_sha256']==sha(HERE/pairs[2][0]),
        'directed_integral_lower_bound_exceeds_five_e_minus_ten':bound>Fraction(5,10**10),
        'stated_minimality_counts_match':minimum['minimum_in_that_class']=={'active_matrix_blocks':3,'flavour_bearing_vertices':2,'retained_geometry_vertices':3},
        'all_local_note_links_exist':not missing,
        'independent_scientific_review_accepted':'Decision: accepted' in (HERE/'FLAVOUR_LOCALITY_REVIEW_2026-09-09.md').read_text(encoding='utf-8'),
        'programme_status_records_construction':'FLAVOUR_LOCALITY_RESULTS_2026-09-09.md' in (ROOT/'canon/PROGRAMME_STATUS_2026-09-07.md').read_text(encoding='utf-8'),
    }
    paths=list(HERE.glob('FLAVOUR_LOCALITY*2026-09-09*'))+[ROOT/'canon/PROGRAMME_STATUS_2026-09-07.md']
    out={'status':'PASS_MINIMAL_FINITE_CHANNEL__ORIENTATION_SELECTION_OPEN' if all(checks.values()) else 'FAIL',
         'generated_utc':datetime.now(timezone.utc).isoformat(),'checks':checks,'runs':runs,
         'scientific_control_count':sum(r['count'] for r in runs),'historical_preservation':preservation,
         'missing_links':missing,'artifact_sha256':{p.relative_to(ROOT).as_posix():sha(p) for p in sorted(set(paths)) if p.is_file() and p!=TARGET},
         'claims':{'existing_field_inventory_used':True,'new_graph_local_flavour_action_restriction':True,
             'primitive_full_graph_loop_finite':True,'leading_projected_mass_coefficient_certified_nonzero':True,
             'minimality_scoped_to_stated_charged_single_seed_class':True,'relative_orientation_selected':False,
             'complete_loop_corrected_mass_computed':False,'empirical_inputs_fitted':False,
             'coupled_quantum_vacuum_constructed':False,'all_sector_regulator_or_UV_completion':False},
         'new_numbered_gate':False,'release_published':False}
    TARGET.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'status':out['status'],'checks':checks,'scientific_control_count':out['scientific_control_count'],
                      'historical_artifact_count':len(preservation),'changed_historical_files':[n for n,v in preservation.items() if not v],
                      'missing_links':missing},indent=2))
    assert all(checks.values()),checks


if __name__=='__main__':main()
