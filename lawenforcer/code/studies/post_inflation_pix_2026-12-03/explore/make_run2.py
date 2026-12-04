import pathlib
H = pathlib.Path(__file__).resolve().parents[1]
s = (H / 'pix.py').read_text(encoding='utf-8')
NL = chr(92) + 'n'
reps = [
 ("FROZEN_PREFIX = 'eed1e4e8d50b3631882c2a1c797d7e1e6c00a9572e079a1c217157b6287de35b'",
  "FROZEN_PREFIX = 'eed1e4e8d50b3631882c2a1c797d7e1e6c00a9572e079a1c217157b6287de35b'\nRUN2 = True   # DEVIATIONS_PIX.txt V1: run 2 (pix_run2.py); X, bg, ctl parts and caches reused from run 1"),
 ("def part_name(w):\n    return f'pix_{\"part\" if TAG == \"run1\" else \"selftest\"}_{w}.json'",
  "def part_name(w):\n    if w.startswith('D_') or w == 'K1':\n        return f'pix_run2_part_{w}.json'\n    return f'pix_{\"part\" if TAG == \"run1\" else \"selftest\"}_{w}.json'"),
 ("T_GUARD = 300.0 ", "T_GUARD = 120.0 "),
 ("""        if abs(y[0]) < fl['h_bar'] and E < fl['V_bar'] and (osc_bg is None or n > osc_bg['N_post'][-1]):
            status = 'safe'; break""",
  """        if abs(y[0]) < fl['h_bar'] and E < fl['V_bar'] and (osc_bg is None or n > osc_bg['N_post'][-1]):
            status = 'safe'; break
        if float(np.max(np.abs(hs))) < 0.5 * fl['h_bar'] and (osc_bg is None or n > osc_bg['N_post'][-1]):
            status = 'safe'; break          # V1: a whole chunk inside half the flat barrier (amplitude criterion)"""),
 ("""    return w


def score(W):""", """    return w


def run2_workers():
    return ['K1'] + [f'D_{nm}_{hs:g}' for nm in MATCH for hs in HSTAR]


def score(W):"""),
 ("""    for w in all_workers():
        fo = open(HERE / f'pix_{TAG}_{w}.log'""", """    for w in run2_workers():
        fo = open(HERE / f'pix_run2_{w}.log'"""),
 ("""        lines.append((HERE / f'pix_{TAG}_{w}.log').read_text(encoding='utf-8'))""",
  """        lines.append((HERE / (f'pix_run2_{w}.log' if w in run2_workers() else f'pix_run1_{w}.log')).read_text(encoding='utf-8'))"""),
 ("(HERE / 'pix_run1_output.txt')", "(HERE / 'pix_run2_output.txt')"),
]
for a, b in reps:
    assert s.count(a) == 1, a[:60]
    s = s.replace(a, b)
(H / 'pix_run2.py').write_bytes(s.encode('utf-8'))
print('ok')
