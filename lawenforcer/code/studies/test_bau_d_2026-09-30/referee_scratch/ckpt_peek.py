"""Referee scratch: read the SYNTHETIC dry-run checkpoint (non-T0 texture) and print, per job, the cell's p (repr),
whether p lies below the cell's lower m_1 edge, and the log_m1 chart coordinate of the lowest strict pass."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import json, pathlib, sys
P = pathlib.Path(str(_REPO / "scratch/bau_delta_run_run1_checkpoint.jsonl"))
M1B = ((1e-7, 1e-3), (1e-3, 2e-3), (2e-3, 3e-3), (3e-3, 4e-3), (4e-3, 4.249e-3), (4.249e-3, 5e-3), (5e-3, 6.5e-3))
n = 0
for line in P.read_text(encoding='utf-8').splitlines():
    r = json.loads(line)
    n += 1
    c = r.get('cell') or {}
    p = c.get('p')
    if r.get('failed'):
        print('FAILED job', r['idx'], r['j'], r['k'], r['history'], r['lines'][-1][:300])
        continue
    if p is None:
        continue
    lo = M1B[r['k']][0]
    strict = [e for e in r['res']['exact'] if e.get('accepted') and e.get('ml') == p]
    u0 = strict[0]['u'][0] if strict else None
    print('D%d M%d %s p=%r  below lower edge %r: %s  log_m1=%r  seed=%s' % (r['j'], r['k'], r['history'], p, lo,
          p < lo, u0, c.get('lowest', {}).get('is_seed')))
print('jobs in checkpoint:', n)
