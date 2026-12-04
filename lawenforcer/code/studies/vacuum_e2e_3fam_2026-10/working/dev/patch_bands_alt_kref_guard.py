"""Patch e3f_bands.py (E3F A5(b)): an --alt-scale --kref-only run writes no multi-start files. The alt-scale reading is
reported, not multi-started, and its MS_<treatment>_<config>_<kappa> files would carry the same names as the frozen
kappa_ref-only run's, which e3f_multistart may be reading at the time."""
import pathlib
W = pathlib.Path(__file__).resolve().parents[1]
p = W / 'e3f_bands.py'
s = p.read_bytes().decode('utf-8')
o = "    tasks = []\n    if r['RC']:\n        LH = S.LH(C.KAP_REF)\n"
n = "    tasks = []\n    if r['RC'] and not ALT:                      # A5(b): the alt-scale reading is not multi-started\n        LH = S.LH(C.KAP_REF)\n"
assert s.count(o) == 1
p.write_bytes(s.replace(o, n).encode('utf-8'))
print('ok')
