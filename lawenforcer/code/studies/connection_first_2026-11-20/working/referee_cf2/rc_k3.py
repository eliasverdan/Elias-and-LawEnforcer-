"""Referee CF2, K3 item 5: centralisers and content by explicit matrices (own code; no partition formulas).
Run: py -3.11 rc_k3.py  -> out_rc_k3.txt
EXPECTATION (written before the run, by hand from W (x) W* / Lambda^2 arguments):
 so(7)[3,1^4]   : H dims [3,3]      ; J=1: 4 real (the (2,2)) + 1 neutral
 so(9)[3,1^6]   : H dims [15]       ; J=1: 6 + 1
 so(13)[3,1^10] : H dims [45]       ; J=1: 10 + 1
 so(18)[3^4,1^6]: H dims [3,3,15]   ; J=1: (1,3,3) 9 + (6,2,2) 24 + 1 ; J=2: 3 + 3 ; no (1,2,2)
 su(7)[2^2,1^3] : H dims [1,3,8]    ; J=1/2: 12 real = (3,2)+cc ; J=1: 3 + 1
 su(8)[2^3,1^2] : H dims [1,3,8]    ; J=1/2: 12 real ; J=1: 8 + 1
 su(9)[3^2,1^3] : H dims [1,3,8]    ; J=1: 12 real + 3 + 1 ; J=2: 3 + 1
 su(5)[3,1^2]   : H dims [1,3]      ; J=1: a DOUBLET (4 real, charged) + 1 ; J=2: 1   (the paper's 7.4.3 example;
                  with a spectator su(3) this is the Standard Model algebra exactly, with a Lorentz-scalar doublet)
 su(8)[2^4]     : H dims [15]       ; J=1: 15 + 1
"""
import os, numpy as np
from rc_common import *
here = os.path.dirname(os.path.abspath(__file__))
out = open(os.path.join(here, "out_rc_k3.txt"), "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.write(s + "\n")
rng = np.random.default_rng(77001)

def blockdiag(blocks):
    n = sum(b.shape[0] for b in blocks); M = np.zeros((n, n), dtype=complex); o = 0
    for b in blocks:
        k = b.shape[0]; M[o:o + k, o:o + k] = b; o += k
    return M

def emb_so(parts):
    """parts: list of (d, m) with d odd; so(3) spin (d-1)/2 real rep needed: only d = 1, 3 used here"""
    T = []
    for i in range(3):
        bl = []
        for d, m in parts:
            if d == 3: bl.append(np.kron(so3_real()[i], np.eye(m)))
            elif d == 1: bl.append(np.zeros((m, m), dtype=complex))
            else: raise ValueError
        T.append(blockdiag(bl))
    return T

def emb_su(parts):
    T = []
    for i in range(3):
        T.append(blockdiag([np.kron(spin_mats(d)[i], np.eye(m)) for d, m in parts]))
    return T

cases = [
 ("so(7)[3,1^4]", so_basis(7), emb_so([(3, 1), (1, 4)])),
 ("so(9)[3,1^6]", so_basis(9), emb_so([(3, 1), (1, 6)])),
 ("so(13)[3,1^10]", so_basis(13), emb_so([(3, 1), (1, 10)])),
 ("so(18)[3^4,1^6]", so_basis(18), emb_so([(3, 4), (1, 6)])),
 ("su(7)[2^2,1^3]", su_basis(7), emb_su([(2, 2), (1, 3)])),
 ("su(8)[2^3,1^2]", su_basis(8), emb_su([(2, 3), (1, 2)])),
 ("su(9)[3^2,1^3]", su_basis(9), emb_su([(3, 2), (1, 3)])),
 ("su(5)[3,1^2]", su_basis(5), emb_su([(3, 1), (1, 2)])),
 ("su(8)[2^4]", su_basis(8), emb_su([(2, 4)])),
]
for label, basis, T in cases:
    analyse(basis, T, rng, label, P)
    P("")
out.close()
