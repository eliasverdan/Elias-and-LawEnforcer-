"""RR5: GL-S's FastVS built linearly (protocol s.3.6, performance choice). FastVS(gls, c) sums w_k c_k T_k per slot
type, symmetrises and compresses; every step is linear in c. Here the compressed matrix of each invariant is built
once and FastVS objects are made by linear combination. Control K-lib compares with GL-S's FastVS."""
import sys
sys.dont_write_bytecode = True
import numpy as np
import rr5_lib as L
GR = L.GR


class Stack:
    def __init__(self, S):
        self.C = S.C; self.types = {}; cache = {}
        for k, (slots, spec, neps, part) in enumerate(S.M.B.terms):
            T = GR.dense_tensor(S.C, slots, spec, neps)
            T = T if part == 're' else -1j * T
            same12 = slots[0] == slots[1]; same34 = slots[2] == slots[3]
            if same12: T = 0.5 * (T + T.transpose(1, 0, 2, 3))
            if same34: T = 0.5 * (T + T.transpose(0, 1, 3, 2))
            d = T.shape
            S12 = cache.setdefault(d[0], GR.sym_iso(d[0])) if same12 else None
            S34 = cache.setdefault(d[2], GR.sym_iso(d[2])) if same34 else None
            Tm = T.reshape(d[0] * d[1], d[2] * d[3])
            if same12: Tm = S12.T @ Tm
            if same34: Tm = Tm @ S34
            t = self.types.setdefault(slots, dict(d=d, same12=same12, same34=same34, S12=S12, S34=S34, idx=[], mats=[]))
            t['idx'].append(k); t['mats'].append(np.ascontiguousarray(Tm)); del T
        self.nbytes = 0
        for t in self.types.values():
            t['mats'] = np.array(t['mats']); t['idx'] = np.array(t['idx']); self.nbytes += t['mats'].nbytes

    def fv(self, c):
        o = GR.FastVS.__new__(GR.FastVS); o.C = self.C; o.items = []
        for slots, t in self.types.items():
            cc = c[t['idx']]
            if not np.any(cc):
                continue
            Tm = np.tensordot(cc, t['mats'], axes=1)
            if np.abs(Tm).max() == 0:
                continue
            o.items.append((slots, t['d'], t['same12'], t['same34'], t['S12'], t['S34'], Tm))
        return o
