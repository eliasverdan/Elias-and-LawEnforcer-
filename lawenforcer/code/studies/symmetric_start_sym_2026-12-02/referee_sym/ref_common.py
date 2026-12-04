"""Referee of Scoping SYM: shared set-up (read-only import of Check VC's vc_common; G cached in referee_sym/cache)."""
import os, sys, pathlib, time, math, json
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
os.environ['VC_CACHE'] = str(HERE / 'cache')
NOTES = HERE.parents[1]
sys.path.insert(0, str(NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'))
T0 = time.time()
import numpy as np
import vc_common as VC

def log(m):
    print(f'[{time.time() - T0:7.1f} s] {m}', flush=True)

P = VC.Sub(1.0, log=log)
tun = P.retune_joint('F')
y_fv = P.y_fv.copy(); y_mir = P.y_mirror.copy(); V_fv = P.V(y_fv, 'F'); s0 = float(y_fv[0])
E = VC.E; C = VC.C; DIM = VC.DIM; N = VC.N
log(f'retune: s {tun["s"]:.8f} sL {tun["sL"]:.2e} mt2 {P.mt2:+.10f} V_fv {V_fv:+.10e}')

def VF(y): return P.V(y, 'F')
def VG(y): return P.V_and_grad(y, 'F')
def VGinf(y, h):
    v, g = P.V_and_grad(y, 'F'); return v + h * h * float(y @ y), g + 2 * h * h * y

# ---- independent parity on the full field space, from the field tensors (not C.parity)
def my_parity(phi):
    parts = {'R': C.tensor(phi, 'L'), 'L': C.tensor(phi, 'R'), 'P': C.tensor(phi, 'P').conj().T}
    S = C.tensor(phi, 'S')                       # S[i,j,al,a]
    parts['S'] = np.transpose(S.conj(), (1, 0, 3, 2))   # S'[i,j,al,a] = conj S[j,i,a,al]
    return C.assemble(parts)
Pm = np.column_stack([my_parity(np.eye(N)[:, j]) for j in range(N)])
PX = E.T @ Pm @ E
wP, UP = np.linalg.eigh(0.5 * (PX + PX.T)); Bp = UP[:, wP > 0]; Bm = UP[:, wP < 0]
Pip = Bp @ Bp.T; Pim = Bm @ Bm.T

T15 = None
from numpy.linalg import norm
def su4_t15():
    t = np.diag([1, 1, 1, -3]).astype(complex); return t / np.sqrt(2 * np.trace(t @ t).real)
T15 = su4_t15()

def tensors(y):
    phi = E @ y
    Ph = C.tensor(phi, 'P'); S = C.tensor(phi, 'S')
    s15 = np.einsum('ij,jiab->ab', T15, S)        # colour-singlet (B-L) part of Sigma as a 2x2 matrix
    return Ph, s15

def invariants(y):
    Ph, s = tensors(y)
    adj = np.array([[Ph[1, 1], -Ph[0, 1]], [-Ph[1, 0], Ph[0, 0]]])
    return dict(trPP=float(np.trace(Ph.conj().T @ Ph).real), detP=complex(np.linalg.det(Ph)),
                trSS=float(np.trace(s.conj().T @ s).real), detS=complex(np.linalg.det(s)),
                mixdet=complex(np.trace(adj @ s)), trPS=complex(np.trace(Ph.conj().T @ s)),
                A=float((y[0] ** 2 - y[1] ** 2) / s0 ** 2), d=float(norm(y[2:])), podd=float(norm(Pim @ y)),
                VF_ratio=VF(y) / V_fv)

def fmt_inv(iv):
    return (f"V/Vfv {iv['VF_ratio']:.6f} A {iv['A']:+.2e} |d| {iv['d']:.4f} |Pi-| {iv['podd']:.3e} trPP {iv['trPP']:.5f} "
            f"detP {iv['detP'].real:+.5f}{iv['detP'].imag:+.2e}i trSS {iv['trSS']:.2e} detS {iv['detS']:.1e} "
            f"mix {iv['mixdet']:.1e} trPS {iv['trPS']:.1e}")

def jdump(fn, obj):
    def cv(o):
        if isinstance(o, complex): return [o.real, o.imag]
        if isinstance(o, np.ndarray): return o.tolist()
        if isinstance(o, (np.floating,)): return float(o)
        if isinstance(o, (np.integer,)): return int(o)
        return str(o)
    (HERE / fn).write_text(json.dumps(obj, indent=1, default=cv), encoding='utf-8', newline='\n')
