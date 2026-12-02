"""topo_hosotani_z3.py -- can a compact dimension's one-loop (Hosotani) energy select the Z3 colour-centre holonomy
W_B = exp(2 pi i (B-L)) = diag(w, w, w, 1) over the trivial holonomy?  (exploratory, not pre-registered)

Setting. 5D theory on M4 x S^1 (radius R), Pati-Salam bulk group, holonomy along B-L: W(theta) = exp(i theta (B-L)),
W_B at theta = 2 pi. One-loop energy per on-shell degree of freedom with twist phase phi (standard Poisson form):
    boson:                V = -K sum_w cos(w phi) / w^5
    fermion, periodic:    V = +K sum_w cos(w phi) / w^5
    fermion, antiperiodic V = +K sum_w (-1)^w cos(w phi) / w^5 ,        K = 3 / (64 pi^7 R^5)
Only energy differences matter, so K = 1 below.

A component with B-L charge q has twist q*theta. At W_B every coloured component that is not colour-neutral is twisted
by 2 pi/3 or 4 pi/3 (same cosine), everything colour-neutral is untwisted. So
    V(W_B) - V(1) = Z * [ N_B^tw + N_Fa^tw * r_a - N_Fp^tw ],   Z = sum_w (1 - cos(2 pi w/3))/w^5 > 0,
    r_a = sum_w (-1)^{w+1} (1 - cos(2 pi w/3))/w^5 / Z .
It also scans theta along the whole B-L line to locate the true minimum for each content.
"""
import math

W = 400


def Zsum(phi, sign=1):
    return sum((sign ** w) * (1 - math.cos(w * phi)) / w ** 5 for w in range(1, W))


def V_line(theta, content):
    """content: list of (n_dof, q, kind) with kind in {'B','Fp','Fa'}; returns V(theta) - V(0)."""
    v = 0.0
    for n, q, kind in content:
        phi = q * theta
        s = sum((math.cos(w * phi) - 1) / w ** 5 for w in range(1, W)) if kind != 'Fa' else \
            sum(((-1) ** w) * (math.cos(w * phi) - 1) / w ** 5 for w in range(1, W))
        v += (-n * s) if kind == 'B' else (n * s)
    return v


def main():
    Z = Zsum(2 * math.pi / 3)
    Za = sum(((-1) ** (w + 1)) * (1 - math.cos(2 * math.pi * w / 3)) / w ** 5 for w in range(1, W))
    print(__doc__.split('\n')[0])
    print('Z = %.6f ; antiperiodic fermions count with weight r_a = %.4f (they act like bosons, favouring W = 1)'
          % (Z, Za / Z))
    # on-shell dof in 5D: vector 3, real scalar 1, complex scalar 2, Dirac fermion 4 (per complex component set)
    # twisted components at W_B (charge q in units of B-L):
    LQvec = (6 * 3, 4 / 3, 'B')                 # 6 real leptoquark vectors (3 + 3bar), 3 dof each
    Xcol = (6 * 2, 1 / 3, 'B')                  # X(4,1,2): 3 colours x 2 (SU(2)_R) complex components
    Xlep = (2 * 2, -1, 'B')                     # its lepton doublet (untwisted at W_B)
    LQscal = (24 * 2, 4 / 3, 'B')               # (15,2,2) leptoquark components: 6 x 4 complex
    sext = (6, 2 / 3, 'B')                      # (6,1,1) real sextet (q = +-2/3)
    base = [LQvec, Xcol, Xlep, LQscal, sext]
    NB = 18 + 12 + 48 + 6
    print('\nbosonic twisted dof at W_B (LQ vectors 18, X colour 12, (15,2,2) LQ 48, sextet 6): N_B^tw =', NB)
    print('V(W_B) - V(1) = Z * (N_B^tw + r_a N_Fa^tw - N_Fp^tw)')
    # SM fermions in the bulk as one 5D Dirac 16 per family: quark components twisted (3 colours x 4 SU(2) comps
    # x 4 dof = 48 per family), leptons untwisted -> but then quarks have NO zero modes (scan A).
    for fam in (0, 3):
        for kind in ('Fp', 'Fa'):
            NF = 48 * fam
            dV = Z * (NB + (Za / Z) * (NF if kind == 'Fa' else 0) - (NF if kind == 'Fp' else 0))
            print('  %d bulk families (%s): N_F^tw = %3d  ->  V(W_B)-V(1) = %+8.4f  (%s)' % (
                fam, 'periodic' if kind == 'Fp' else 'antiperiodic', NF, dV,
                'W_B lower' if dV < 0 else 'trivial lower'))
    print('  extra periodic bulk Dirac fermions in the 4 of SU(4) needed (12 twisted dof each): N >', NB / 12)
    # along the full B-L line (theta in [0, 6 pi)), with SM families on a brane and k extra periodic 4-plets
    print('\nminimum along theta(B-L) in [0, 6 pi) for brane SM families plus k periodic bulk 4-plets (Dirac):')
    for k in (0, 4, 7, 8, 10, 16):
        content = list(base) + [(k * 12, 1 / 3, 'Fp'), (k * 4, -1, 'Fp')]
        grid = [6 * math.pi * i / 720 for i in range(720)]
        vals = [V_line(t, content) for t in grid]
        i0 = min(range(len(vals)), key=vals.__getitem__)
        tmin = grid[i0]
        vB = V_line(2 * math.pi, content)
        print('  k=%2d : V(W_B)-V(1) = %+9.4f ; global min on the line at theta/2pi = %.4f (V = %+9.4f)' % (
            k, vB, tmin / (2 * math.pi), vals[i0]))
    print('\nReading: the extra periodic 4-plets that drive the Z3 twist are exactly the fields that the twist lifts:')
    print('their colour components get KK mass 1/(3R) and their lepton components stay massless (extra light')
    print('leptons), and the lepton components pull theta towards the points where leptons are twisted instead.')


if __name__ == '__main__':
    main()
