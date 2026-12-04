import pathlib
H = pathlib.Path(__file__).resolve().parents[1]
s = (H / 'pix_run2.py').read_text(encoding='utf-8')
reps = [
 ("RUN2 = True ", "RUN3 = True   # DEVIATIONS_PIX.txt V2: run 3 = run 2 with a faster evaluation of the same V_SM formulas\nRUN2 = True "),
 ("        return f'pix_run2_part_{w}.json'", "        return f'pix_run3_part_{w}.json'"),
 ("fo = open(HERE / f'pix_run2_{w}.log'", "fo = open(HERE / f'pix_run3_{w}.log'"),
 ("(f'pix_run2_{w}.log' if w in run2_workers()", "(f'pix_run3_{w}.log' if w in run2_workers()"),
 ("(HERE / 'pix_run2_output.txt')", "(HERE / 'pix_run3_output.txt')"),
 ("""    def __init__(self, prof, X=None, mode='U', off=False):
        self.p = prof; self.X = X; self.mode = mode; self.off = off; self.MR = SL.MR

    def c_at(self, mu2):
        t = 0.5 * np.log(mu2)
        return self.p.at(np.clip(t, self.p.t0, self.p.t1))
""", """    def __init__(self, prof, X=None, mode='U', off=False):
        self.p = prof; self.X = X; self.mode = mode; self.off = off; self.MR = SL.MR
        key = id(prof)
        if key not in _CTAB:      # V2: the profile tabulated once (6001 points in t, cubic), same couplings
            ts = np.linspace(prof.t0, prof.t1, 6001)
            c = prof.at(ts)
            _CTAB[key] = CubicSpline(ts, np.column_stack([c['g2s'], c['gps'], c['yt2'], c['lam'], c['xi']]))
        self.ctab = _CTAB[key]

    def c_at(self, mu2):
        t = np.clip(0.5 * np.log(mu2), self.p.t0, self.p.t1)
        v = self.ctab(t)
        return dict(g2s=v[..., 0], gps=v[..., 1], yt2=v[..., 2], lam=v[..., 3], xi=v[..., 4])
"""),
 ("""        v = 0.5 * c['xi'] * R * h2 + 0.25 * c['lam'] * h2 * h2 + SL.v1(h2, R, mu2, c, True) - SL.v1(0.0 * h2, R, mu2, c, True)""",
  """        v = 0.5 * c['xi'] * R * h2 + 0.25 * c['lam'] * h2 * h2 + v1_fast(h2, R, mu2, c) - v1_fast(0.0 * h2, R, mu2, c)"""),
 ("""class UV:""", """_CTAB = {}
_N1 = None


def v1_fast(h2, R, mu2, c):
    \"\"\"V2: SL.v1 (curved, Check IH's species list) vectorised over the nine species; identical formula.\"\"\"
    global _N1
    if _N1 is None:
        _N1 = (np.array([2, 6, -2, 1, 3, -1, -12, 1, 3], float)[:, None],
               np.array([1.5, 5 / 6, 1.5, 1.5, 5 / 6, 1.5, 1.5, 1.5, 1.5])[:, None])
    n, cc = _N1
    h2 = np.atleast_1d(np.asarray(h2, float)); mu2 = np.broadcast_to(np.asarray(mu2, float), h2.shape)
    g2s, gps, yt2, lam, xi = (np.broadcast_to(c[k], h2.shape) for k in ('g2s', 'gps', 'yt2', 'lam', 'xi'))
    G = g2s + gps
    tv, tg, tt = 1.0 / 12.0, -1.0 / 6.0, 1.0 / 12.0
    ts = xi - 1.0 / 6.0
    M2 = np.stack([g2s / 4 * h2 + tv * R, g2s / 4 * h2 + tv * R, g2s / 4 * h2 + tg * R, G / 4 * h2 + tv * R,
                   G / 4 * h2 + tv * R, G / 4 * h2 + tg * R, yt2 / 2 * h2 + tt * R, 3 * lam * h2 + ts * R, lam * h2 + ts * R])
    a = np.abs(M2)
    safe = np.where(a > 0, a, 1.0)
    return K64 * np.sum(n * np.where(a > 0, M2 * M2 * (np.log(safe / mu2) - cc), 0.0), axis=0)


class UV:"""),
]
for a, b in reps:
    assert s.count(a) == 1, a[:70]
    s = s.replace(a, b)
(H / 'pix_run3.py').write_bytes(s.encode('utf-8'))
print('ok')
