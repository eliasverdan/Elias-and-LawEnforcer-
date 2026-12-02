"""Execute only the preregistered angular scan and order comparisons."""
import argparse, importlib.util, json, pathlib, sys

parser=argparse.ArgumentParser()
parser.add_argument('--deps')
args=parser.parse_args()
if args.deps: sys.path.insert(0,args.deps)
HERE=pathlib.Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('branched',HERE/'BRANCHED_FAR_CAP_2026-09-09_MODEL.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
grid=[m.Potential(n,r*m.T).classify() for n in [1,2,3,4,8,16,64] for r in [1/64,1/16,1/4,1,4]]
balances=[]
for n in [2,3,4,8,16,64]:
    d=m.endpoint_balance(n)
    cases=[m.Potential(n,f*d).classify() for f in [.9,1,1.1]]
    refined_d=m.endpoint_balance(n,128)
    refined=m.Potential(n,refined_d,128).classify(dense=True)
    balances.append(dict(n=n,delta=d,cases=cases,refined_delta=refined_d,refined=refined))
refinements=[]
for r in grid:
    if r['lowest'].get('type')=='minimum':
        refinements.append(m.Potential(r['n'],r['delta'],128).classify(dense=True))
out=dict(registration='BRANCHED_FAR_CAP_2026-09-09_REGISTRATION.md',grid=grid,
    endpoint_balances=balances,grid_broken_refinements=refinements,
    scope='Finite stationary-point search, conditional on fixed graph geometry and determinant audits.')
(HERE/'BRANCHED_FAR_CAP_2026-09-09_RESULT.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(grid_cases=len(grid),grid_broken=sum(r['lowest'].get('type')=='minimum' for r in grid),
    balances=[dict(n=b['n'],delta_over_T=b['delta']/m.T,lowest=b['refined']['lowest'],
        gap=b['refined']['energy_below_lower_endpoint'],
        adjacent_lowest=[c['lowest']['theta'] for c in b['cases']]) for b in balances]),indent=2))
