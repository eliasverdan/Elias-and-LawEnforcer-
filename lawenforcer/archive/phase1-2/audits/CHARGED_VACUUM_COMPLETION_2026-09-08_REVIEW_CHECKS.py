"""Independent real-charge decomposition checks for the minimal EW vacuum."""
import importlib.util, json, sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
spec=importlib.util.spec_from_file_location('review_cv',HERE/'CHARGED_VACUUM_COMPLETION_2026-09-08_CHECKS.py')
cv=importlib.util.module_from_spec(spec);spec.loader.exec_module(cv)
T14=cv.gau.charge14
T=np.zeros((28,28),complex);T[:14,:14]=T14;T[14:,14:]=T14
ev,U=np.linalg.eigh(T)
plus=U[:,ev>.5];zero=U[:,abs(ev)<1e-9]
checks={}
checks['charge_plus_dimension_eight']=plus.shape==(28,8)
checks['charge_zero_dimension_twelve']=zero.shape==(28,12)
rows=[]
for b in [.7,1.,1.8]:
    for theta in [.2,1.,2.7]:
        for p in [.01,.3,3.]:
            H=cv.full_ew_boundary(p,theta,b)
            Hc=plus.conj().T@H@plus
            H0=zero.conj().T@H@zero
            direct_c=cv.gau.safe_logdet(cv.gau.boundary_matrix(p,theta,b))
            extracted_c=cv.gau.safe_logdet(Hc)
            neutral=cv.gau.safe_logdet(H0)
            full=cv.gau.safe_logdet(H)
            rows.append({'b':b,'theta':theta,'p':p,
                         'charged_logdet_error':float(extracted_c-direct_c),
                         'real_factorization_error':float(full-2*extracted_c-neutral),
                         'charge_commutator_norm':float(np.linalg.norm(H@T-T@H))})
checks['full_real_operator_commutes_charge']=max(r['charge_commutator_norm'] for r in rows)<1e-10
checks['independent_charge_block_equals_prior_complex_engine']=max(abs(r['charged_logdet_error']) for r in rows)<1e-8
checks['independent_real_factorization']=max(abs(r['real_factorization_error']) for r in rows)<1e-8
out={'status':'PASS' if all(checks.values()) else 'FAIL','control_count':len(checks),'checks':{k:bool(v) for k,v in checks.items()},
     'scope':'Independent charge eigenspace extraction; no physical selector Hessian or neutral Real fermion count supplied by these checks.',
     'sample_count':len(rows),'max_charged_logdet_error':max(abs(r['charged_logdet_error']) for r in rows),
     'max_factorization_error':max(abs(r['real_factorization_error']) for r in rows),
     'max_charge_commutator_norm':max(r['charge_commutator_norm'] for r in rows)}
(HERE/'CHARGED_VACUUM_COMPLETION_2026-09-08_REVIEW_RESULT.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(out,indent=2));assert all(checks.values())
