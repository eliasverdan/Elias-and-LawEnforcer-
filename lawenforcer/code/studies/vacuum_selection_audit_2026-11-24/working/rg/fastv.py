# Fast evaluation of V = sum_k c_k I_k and its gradient: each einsum monomial is factorised into two bilinears.
import numpy as np
import model as m

class FastV:
    def __init__(self, basis, c, thresh=1e-12):
        self.plans = []; self.keys = {}
        cmax = np.max(np.abs(c)) if np.max(np.abs(c)) > 0 else 1.0
        for k, I in enumerate(basis):
            if abs(c[k]) <= thresh*cmax: continue
            s = I.subs
            best = None
            for (p, q, r, t) in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]:
                sh = set(s[p]) & set(s[q])
                op = ''.join(ch for ch in s[p]+s[q] if ch not in sh)
                # an index may appear twice within one operand? not in our monomials
                sz = np.prod([4 if ch_is_colour(I, ch) else 2 for ch in op]) if op else 1
                if best is None or sz < best[0]: best = (sz, p, q, r, t, op)
            _, p, q, r, t, op = best
            keys = [(l, e) for l, e in zip(I.letters, I.epsaxes)]
            for ky in keys:
                if ky not in self.keys: self.keys[ky] = m.basis_var(*ky)
            fac = c[k] if I.part == 're' else -1j*c[k]
            self.plans.append(dict(keys=keys, p=p, q=q, r=r, t=t, part=I.part, c=c[k], fac=fac,
                                   eP='Z%s,Z%s->Z%s' % (s[p], s[q], op), eQ='Z%s,Z%s->Z%s' % (s[r], s[t], op),
                                   eV='Z%s,Z%s->Z' % (op, op),
                                   gp='Z%s,Z%s->Z%s' % (op, s[q], s[p]), gq='Z%s,Z%s->Z%s' % (op, s[p], s[q]),
                                   gr='Z%s,Z%s->Z%s' % (op, s[t], s[r]), gt='Z%s,Z%s->Z%s' % (op, s[r], s[t])))
    def __call__(self, x, grad=True):
        x = np.atleast_2d(x)
        T = {ky: np.tensordot(x, bv, axes=([-1], [0])) for ky, bv in self.keys.items()}
        acc = {ky: 0 for ky in self.keys}
        v = np.zeros(len(x))
        for pl in self.plans:
            k = pl['keys']; Tp, Tq, Tr, Tt = T[k[pl['p']]], T[k[pl['q']]], T[k[pl['r']]], T[k[pl['t']]]
            P = np.einsum(pl['eP'], Tp, Tq); Q = np.einsum(pl['eQ'], Tr, Tt)
            val = np.einsum(pl['eV'], P, Q)
            v += pl['c']*(val.real if pl['part'] == 're' else val.imag)
            if grad:
                f = pl['fac']
                acc[k[pl['p']]] = acc[k[pl['p']]] + f*np.einsum(pl['gp'], Q, Tq)
                acc[k[pl['q']]] = acc[k[pl['q']]] + f*np.einsum(pl['gq'], Q, Tp)
                acc[k[pl['r']]] = acc[k[pl['r']]] + f*np.einsum(pl['gr'], P, Tt)
                acc[k[pl['t']]] = acc[k[pl['t']]] + f*np.einsum(pl['gt'], P, Tr)
        if not grad: return v
        g = np.zeros(x.shape)
        for ky, G in acc.items():
            if isinstance(G, int): continue
            nd = G.ndim-1
            g += np.real(np.tensordot(G, self.keys[ky], axes=(list(range(1, nd+1)), list(range(1, nd+1)))))
        return v, g

def ch_is_colour(I, ch):
    for l, s in zip(I.letters, I.subs):
        for ax, c2 in enumerate(s):
            if c2 == ch: return m.SLOTS[l][ax][0] == 'c'
    raise ValueError
