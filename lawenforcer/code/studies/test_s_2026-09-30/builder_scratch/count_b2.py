"""Round 1, counts and signs only: the revised set-(b) loader (count checks enforced) on the recorded Test BAU run 1 and
Test BAU-S run 1 records. No mass is printed or used."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts"))
import tss_common as T
res = T.load_set_b()
print('sizes: b (vt > 0) %d ; b-full %d ; b-neg (vt < 0) %d ; distinct spectra in b-full %d' % (
    len(res['b']), len(res['full']), len(res['neg']), res['n_distinct']))
print('b-neg sources:', sorted(set((e['source'], e['card'], e['cls']) for e in res['neg'])))
