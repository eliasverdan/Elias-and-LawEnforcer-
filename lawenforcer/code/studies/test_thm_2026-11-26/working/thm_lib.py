"""Test THM: shared helpers. Imports Check IH's ih_sm_lib (and through it glh_lib) read-only.
PROTOCOL_THM.txt frozen 2026-11-26T12:50:30Z, prefix sha256 503ec21a...c373da."""
import sys
sys.dont_write_bytecode = True
import hashlib, json, math, pathlib

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
MARK = b'----- marker: everything above this line is frozen -----'
PREFIX = '503ec21a524007ad592bfeea3336aa9f6c4705bd16ff097de4b088e534c373da'
_b = (HERE.parent / 'PROTOCOL_THM.txt').read_bytes()
assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == PREFIX, 'PROTOCOL_THM prefix changed'
assert PREFIX in (HERE.parent / 'FREEZE_THM.txt').read_text(encoding='utf-8')

IHW = NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'
IHRW = NOTES / 'inflation_ri_ihr_2026-11-24' / 'working'
sys.path.insert(0, str(IHW))
import numpy as np   # noqa: E402
from scipy.optimize import brentq   # noqa: E402
import ih_sm_lib as SL   # noqa: E402
import ih_common as IC   # noqa: E402
GH = SL.GH

OUT = HERE / 'out'
OUT.mkdir(exist_ok=True)
H_K1 = IC.H_K1
MT_WA, SMT_WA = 172.57, 0.29
ALS0, SALS = 0.1180, 0.0009
MH0, SMH = 125.20, 0.11


def load(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8-sig'))


XI = load(IHRW / 'out' / 'ihr_xi.json')['k']
LDW = NOTES / 'light_direction_ld_2026-11-23' / 'working'


def ri_F(k):
    F = load(LDW / 'out' / f'ld_ri_k{k:g}.json')['F']
    return dict(x=math.exp(float(F['tau'])), lam=float(F['lam']), Mh=float(F['Mh']))


def xi_eff(k):
    return float(XI[f'{float(k):g}']['xi_eff'])


# DISPOSITIONS_IHR F2 + F3 estimated shifts of xi_eff
XI_SHIFT = {0.5: 0.0092 + 0.0067, 1.0: 0.0094 + 0.0004, 2.0: 0.0102 - 0.0004}


def prof_ii(k, Mt, als=ALS0, Mh=MH0, dxi=0.0):
    F = ri_F(k)
    return SL.Profile(F['x'], xi_eff(k) + dxi, 'ii', Mt=Mt, als=als, Mh=Mh)


def lnB(prof, kmu2=1.0, Bc=IC.B_CRIT, H=None):
    B = SL.B_of(H_K1 if H is None else H, prof, kmu2)['B']
    if math.isinf(B):
        return 50.0
    return float(np.clip(math.log(max(B, 1e-300) / Bc), -50, 50))


def mt_star(k=1.0, als=ALS0, Mh=MH0, dxi=0.0, kmu2=1.0, Bc=IC.B_CRIT, lo=168.0, hi=178.0):
    f = lambda mt: lnB(prof_ii(k, mt, als, Mh, dxi), kmu2, Bc)
    return brentq(f, lo, hi, xtol=1e-3)


def hmax_ii(k, Mt, als=ALS0, Mh=MH0, dxi=0.0, kmu2=1.0):
    sc = SL.H_scan(prof_ii(k, Mt, als, Mh, dxi), kmu2, True)
    return sc['H_max'], sc


def save(p, o):
    pathlib.Path(p).write_text(json.dumps(o, indent=1, default=float), encoding='utf-8')


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
