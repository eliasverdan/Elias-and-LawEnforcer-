"""Patch e3f_summary.py (after its run 2): in the A5(a) read-off, a kappa_ref-only row (no islands) whose kappa_eff is
neither a computed kappa nor beyond the grid is 'not computed', not 'outside'; the note beyond the grid names the tree
window."""
import pathlib
W = pathlib.Path(__file__).resolve().parents[1]
p = W / 'e3f_summary.py'
s = p.read_bytes().decode('utf-8')
reps = [
    ("        return dict(kappa_eff=ke, inside=False, margin=None, note='beyond the scanned grid (> 1.20)')\n",
     "        return dict(kappa_eff=ke, inside=False, margin=None,\n"
     "                    note='beyond the scanned grid (> 1.20; the tree window ends at 8/7)')\n"
     "    if islands is None:                # a kappa_ref-only row: no band to read kappa_eff off\n"
     "        return dict(kappa_eff=ke, inside=None, margin=None, note='not computed at kappa_eff (kappa_ref only)')\n"),
    ("    f = fixed(row['rho_M'], rec.get('islands'), rec.get('points') if not rec.get('islands') else None)\n",
     "    f = fixed(row['rho_M'], rec.get('islands'), rec.get('points') if not rec.get('islands') else None)\n"
     "    if 'islands' not in rec and f['inside'] is False and 'beyond' not in f['note'] and 'point' not in f['note']:\n"
     "        f['inside'] = None\n"),
]
for o, n in reps:
    assert s.count(o) == 1, o[:70]
    s = s.replace(o, n)
p.write_bytes(s.encode('utf-8'))
print('ok')
