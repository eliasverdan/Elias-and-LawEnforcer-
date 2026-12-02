_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, json
sys.path.insert(0, str(_REPO / "code/scripts"))
import ty_common as T
d = T.data_at(T.MR)
out = dict(mu=T.MR, vals=d['vals'].tolist(), sig=d['sig'].tolist(), names=T.OBS_NAMES, run=d['run'])
json.dump(out, open('data_mR.json','w'), indent=1)
for n,v,s in zip(T.OBS_NAMES, d['vals'], d['sig']): print(f"{n:10s} {v:.6g} +- {s:.3g}")
print('numpy', T.np.__version__, T.np.__file__)
