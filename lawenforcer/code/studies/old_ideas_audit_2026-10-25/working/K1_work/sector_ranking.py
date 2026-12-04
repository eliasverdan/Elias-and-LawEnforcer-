"""Z3 flat-sector energies on S^3/T* under the STANDARD statistics orientation, for several bulk contents.

Audit K1, 25 Oct 2026. Weight logic re-implemented from the topology review's topo_tstar_orientation.py (same sector
labels A..D for SU(4), I/w for SU(2)_L, SU(2)_R). Per-weight shifts (units 1/R), independently recomputed in
casimir_check.py: Maxwell -2/9 per adjoint weight, Weyl fermion -7/9 per weight, real scalar +5/9 per real field
(a complex scalar weight counts twice: +10/9). Energy = sum over twisted weights. Lower is preferred.
"""
from fractions import Fraction as Fr

SU4 = {'A': (0, 0, 0, 0), 'B': (1, 1, 1, 0), 'C': (1, 1, 2, 2), 'D': (0, 0, 1, 2)}
SU2 = {'I': 0, 'w': 1}

def tw(ws): return sum(1 for x in ws if x % 3 != 0)

def gauge(a, l, r):
    return [a[i] - a[j] for i in range(4) for j in range(4) if i != j] + [0, 0, 0, 2*l, 0, -2*l, 2*r, 0, -2*r]
def w16(a, l, r):
    out = []
    for i in range(4):
        for s in (1, -1):
            out.append(a[i] + s*l); out.append(-a[i] + s*r)
    return out
def w45(a, l, r):
    out = [a[i] - a[j] for i in range(4) for j in range(4) if i != j] + [0, 0, 0]
    out += [2*l, 0, -2*l, 2*r, 0, -2*r]
    for i in range(4):
        for j in range(i+1, 4):
            for sl in (1, -1):
                for sr in (1, -1):
                    out.append(a[i] + a[j] + sl*l + sr*r)
    return out
def w_bidoublet(a, l, r):          # (1,2,2): weights +-l +-r
    return [sl*l + sr*r for sl in (1, -1) for sr in (1, -1)]
def w_10_1_3(a, l, r):             # (10,1,3): Sym^2 C^4 weights a_i + a_j (i<=j), times SU(2)_R triplet {2r,0,-2r}
    return [a[i] + a[j] + t for i in range(4) for j in range(i, 4) for t in (2*r, 0, -2*r)]

E_V, E_F, E_S = Fr(-2, 9), Fr(-7, 9), Fr(5, 9)

def energy(name, content):
    a, l, r = SU4[name[0]], SU2[name[2]], SU2[name[4]]
    E = E_V * tw(gauge(a, l, r)) if content.get('gauge', True) else Fr(0)
    E += E_F * (content.get('n16', 0) * tw(w16(a, l, r)) + content.get('n45', 0) * tw(w45(a, l, r)))
    # complex scalars: 2 real fields per complex weight
    E += 2 * E_S * (content.get('bidoublet', 0) * tw(w_bidoublet(a, l, r)) + content.get('delta', 0) * tw(w_10_1_3(a, l, r)))
    return E

sectors = [s4 + '-' + sl + '-' + sr for s4 in 'ABCD' for sl in 'Iw' for sr in 'Iw']
sm_preserving = ['A-I-I', 'A-I-w', 'B-I-I', 'B-I-w']   # commute with SU(3) x SU(2)_L

contents = {
    'monolith bulk: gauge + 3x16 + 2x45': dict(n16=3, n45=2),
    'gauge + 3x16': dict(n16=3),
    'gauge + 2x45 (families on a brane)': dict(n45=2),
    'gauge only (families on a brane)': dict(),
    'gauge + 3x16 + complex (10,1,3)': dict(n16=3, delta=1),
    'gauge + complex (10,1,3) + complex (1,2,2) (families on a brane)': dict(delta=1, bidoublet=1),
}
for label, c in contents.items():
    Es = {s: energy(s, c) for s in sectors}
    glob = min(Es, key=Es.get)
    smp = min(sm_preserving, key=lambda s: Es[s])
    order = sorted(sm_preserving, key=lambda s: Es[s])
    print('%-66s global min %-6s (%s); SM-preserving order: %s' % (
        label, glob, Es[glob], ', '.join('%s %s' % (s, Es[s]) for s in order)))
