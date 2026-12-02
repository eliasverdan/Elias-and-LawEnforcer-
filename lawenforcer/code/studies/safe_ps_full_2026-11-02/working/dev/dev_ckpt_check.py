# checkpoint round trip on the DEV content (outside K); no test-set content
import sys, pathlib, json
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
import numpy as np
import spsf_groups as G
G.BASES['DEV'] = ['DR', 'Phi']
import spsf_run as RUN
p = pathlib.Path(__file__).resolve().parent / 'dev_ckpt.jsonl'
if p.exists(): p.unlink()
r = RUN.a2_worker(('DEV', ()))
RUN.ckpt_append(p, r)
back = RUN.ckpt_load(p)[('DEV', ())]
print('round trip keys equal:', set(back) == set(r), '| best', r['best'], back['best'], '| rho keys', sorted(back['rho']), '| max_minL rho3', r['rho'][3]['max_minL'], back['rho'][3]['max_minL'])
RUN.a2_line(back, ' (checkpoint)')
p.unlink()
