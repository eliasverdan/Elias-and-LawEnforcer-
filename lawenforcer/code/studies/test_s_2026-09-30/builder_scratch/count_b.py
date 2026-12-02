_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts"))
import tss_common as T
lst, counts = T.load_set_b()
print('set (b) entries:', len(lst), '; all entries carry 3 masses:', all(len(e['M']) == 3 for e in lst))
print('frozen counts reproduced:', all(v['strict'] == v['frozen'] for v in counts.values()))
try:
    T.load_set_a()
except RuntimeError as e:
    print('set (a) loader (expected refusal before BAU-L):', e)
