"""topo_projection_scan.py -- topological projection of the Pati-Salam vacuum arena (exploratory, not pre-registered).

Question. A flat connection with holonomy W around a non-contractible cycle (a Wilson line), or an orbifold pair of
parities (P, P'), keeps a constant (zero-mode) value only for the field components it leaves invariant. Which
components of the vacuum fields survive, and what does that do to the programme's vacuum walls?
  M1a  Majorana orientation (cone: X in (4,1,2), S = X X^T; linear arena: S in Sym^2(C^8) = (10,1,3)+(6,1,1))
  LQ   the colour-triplet leptoquark in (15,2,2), degenerate with the Higgs on the (1+15,2,2) arena
  M1b  doublet splitting (which of the two doublets in (1,2,2) is light)
  and whether the SM fermions keep zero modes.

Conventions. W = exp(2 pi i H), H = (a1..a4 | b | c). SU(4) phases a (sum an integer for SU(4); a half-integer sum
is allowed for orbifold parities, which only need an automorphism); SU(2)_L doublet phases (b, -b); SU(2)_R doublet
phases (c, -c). SU(4) index 4 = lepton, indices 1..3 = colour. SU(2)_R '+' = up-type (nu_R, u_R), '-' = down-type.
A component of weight mu has a holonomy zero mode iff mu is an integer. For a parity, the eigenvalue on a field is
eta_field * exp(2 pi i mu), with eta_field the intrinsic phase that makes it an involution (two choices per field).

Run: python topo_projection_scan.py   (numpy only; uses spectral_route_2026-09/scripts/_deps if present)
"""
import sys, pathlib, itertools, json
from fractions import Fraction as Fr

HERE = pathlib.Path(__file__).resolve().parent
DEPS = HERE.parents[2] / 'scripts' / '_deps'
if DEPS.exists():
    sys.path.insert(0, str(DEPS))

# ---------------------------------------------------------------- field content: lists of (label, weight function)
COL = (0, 1, 2)
LEP = 3


def name4(i):
    return 'l' if i == LEP else 'q%d' % (i + 1)


def fields():
    """Each field: list of (label, (A, sL, sR)) where the weight is sum_i A_i a_i + sL*b + sR*c."""
    F = {}
    # scalar precursor X_R in (4,1,2): the cone arena (S = X X^T)
    F['X(4,1,2)'] = [((name4(i), 'up' if s > 0 else 'dn'), (tuple(1 if k == i else 0 for k in range(4)), 0, s))
                     for i in range(4) for s in (1, -1)]
    # Majorana condensate on the linear arena: symmetric bilinear of the 8 right-handed states
    rh = [(i, s) for i in range(4) for s in (1, -1)]
    S = []
    for x in range(8):
        for y in range(x, 8):
            (i, s), (j, t) = rh[x], rh[y]
            A = [0, 0, 0, 0]
            A[i] += 1
            A[j] += 1
            S.append((((name4(i), s), (name4(j), t)), (tuple(A), 0, s + t)))
    F['S=Sym2(C8)'] = S
    # Higgs bidoublet (1,2,2)
    F['H(1,2,2)'] = [(('L' + ('+' if sl > 0 else '-'), 'R' + ('+' if sr > 0 else '-')), ((0, 0, 0, 0), sl, sr))
                     for sl in (1, -1) for sr in (1, -1)]
    # (15,2,2): adjoint of SU(4) times bidoublet (the diagonal Cartan parts are weight-zero in SU(4))
    T = []
    for i in range(4):
        for j in range(4):
            A = [0, 0, 0, 0]
            A[i] += 1
            A[j] -= 1
            kind = 'LQ' if (i == LEP) != (j == LEP) else ('diag' if i == j else 'oct')
            for sl in (1, -1):
                for sr in (1, -1):
                    T.append(((kind, name4(i), name4(j), sl, sr), (tuple(A), sl, sr)))
    F['(15,2,2)'] = T
    # sextet (6,1,1)
    F['(6,1,1)'] = [((name4(i), name4(j)), (tuple(1 if k in (i, j) else 0 for k in range(4)), 0, 0))
                    for i in range(4) for j in range(i + 1, 4)]
    # gauge fields
    G = []
    for i in range(4):
        for j in range(4):
            if i != j:
                A = [0, 0, 0, 0]
                A[i] += 1
                A[j] -= 1
                G.append((('su4', name4(i), name4(j)), (tuple(A), 0, 0)))
    for s in (2, 0, -2):
        G.append((('su2L', s), ((0, 0, 0, 0), s, 0)))
        G.append((('su2R', s), ((0, 0, 0, 0), 0, s)))
    F['gauge'] = G
    # one family of fermions: (4,2,1)_L and (4,1,2)_R
    F['psi_L(4,2,1)'] = [((name4(i), sl), (tuple(1 if k == i else 0 for k in range(4)), sl, 0))
                         for i in range(4) for sl in (1, -1)]
    F['psi_R(4,1,2)'] = [((name4(i), sr), (tuple(1 if k == i else 0 for k in range(4)), 0, sr))
                         for i in range(4) for sr in (1, -1)]
    return F


FIELDS = fields()


def weight(w, H):
    A, sl, sr = w
    a, b, c = H
    return sum(Ai * ai for Ai, ai in zip(A, a)) + sl * b + sr * c


def is_int(x):
    return Fr(x).denominator == 1


# ---------------------------------------------------------------- holonomy analysis
def holonomy_report(H):
    rep = {}
    for f, comps in FIELDS.items():
        rep[f] = [lab for lab, w in comps if is_int(weight(w, H))]
    return rep


def commutant_flags(H):
    a, b, c = H
    su3 = all(is_int(a[i] - a[j]) for i in COL for j in COL)
    su4 = su3 and all(is_int(a[i] - a[LEP]) for i in COL)
    su2L = is_int(2 * b)
    su2R = is_int(2 * c)
    return su3, su4, su2L, su2R


def analyse_holonomy(H):
    su3, su4, su2L, su2R = commutant_flags(H)
    r = holonomy_report(H)
    Xz = r['X(4,1,2)']
    Sz = r['S=Sym2(C8)']
    Hz = r['H(1,2,2)']
    LQz = [x for x in r['(15,2,2)'] if x[0] == 'LQ']
    sext = r['(6,1,1)']
    ferm = len(r['psi_L(4,2,1)']) + len(r['psi_R(4,1,2)'])
    lepS = [x for x in Sz if x[0][0] == 'l' and x[1][0] == 'l']
    colourS = [x for x in Sz if not (x[0][0] == 'l' and x[1][0] == 'l')]
    return dict(su3=su3, su4=su4, su2L=su2L, su2R=su2R,
                X=Xz, X_all_leptonic=bool(Xz) and all(x[0] == 'l' for x in Xz),
                higgs=Hz, LQ=len(LQz), sextet=len(sext), fermion_zero_modes=ferm,
                S_leptonic=lepS, S_colour=len(colourS),
                nuRnuR_isolated=(len(Sz) == 1 and Sz[0] == (('l', 1), ('l', 1))) or
                                (len(Sz) == 1 and Sz[0] == (('l', -1), ('l', -1))))


def scan_holonomies(Nmax=12):
    """All torus elements of order dividing N <= Nmax with commutant containing SU(3) x SU(2)_L and SU(4) broken.
    Up to Weyl symmetry: a = (alpha, alpha, alpha, -3 alpha) mod integers; b in {0, 1/2}; c mod the SU(2)_R Weyl flip."""
    seen = {}
    for N in range(1, Nmax + 1):
        for k in range(N):
            alpha = Fr(k, N)
            a = (alpha, alpha, alpha, -3 * alpha)
            for b in (Fr(0), Fr(1, 2)):
                for m in range(N):
                    c = Fr(m, N)
                    key = (alpha % 1, b, min(c % 1, (-c) % 1))
                    if key in seen:
                        continue
                    H = (a, b, c)
                    info = analyse_holonomy(H)
                    if not info['su3'] or not info['su2L'] or info['su4']:
                        continue
                    seen[key] = info
    return seen


# ---------------------------------------------------------------- orbifold (two commuting inner parities with intrinsic phases)
def parity_eigs(comps, H, eta):
    """eigenvalues eta * exp(2 pi i mu) represented as Fraction phases mod 1 (0 -> +1, 1/2 -> -1)."""
    return [((weight(w, H) + eta) % 1) for _, w in comps]


def intrinsic_choices(comps, H):
    """The two intrinsic phases (mod 1) that make the parity an involution on this irreducible field, or [] if none."""
    ph = set((2 * weight(w, H)) % 1 for _, w in comps)
    if len(ph) != 1:
        return []                       # P^2 not a scalar on this field: not an involution of the algebra
    p2 = ph.pop()                        # P^2 = exp(2 pi i p2) ; need (eta)^2 exp(2 pi i p2) = 1
    e0 = (-p2 / 2) % 1
    return [e0, (e0 + Fr(1, 2)) % 1]


INVOLUTIONS = {
    # name: H (SU(4) phases may sum to a half-integer: an automorphism, not an SU(4) element)
    'id': ((Fr(0),) * 4, Fr(0), Fr(0)),
    'CL': ((Fr(0), Fr(0), Fr(0), Fr(1, 2)), Fr(0), Fr(0)),          # colour-lepton parity: S(U(3)xU(1))
    'C22': ((Fr(0), Fr(0), Fr(1, 2), Fr(1, 2)), Fr(0), Fr(0)),      # S(U(2)xU(2))
    'R': ((Fr(0),) * 4, Fr(0), Fr(1, 4)),                           # SU(2)_R -> U(1)_R
    'L': ((Fr(0),) * 4, Fr(1, 4), Fr(0)),                           # SU(2)_L -> U(1)_L
    'CL.R': ((Fr(0), Fr(0), Fr(0), Fr(1, 2)), Fr(0), Fr(1, 4)),
    'C22.R': ((Fr(0), Fr(0), Fr(1, 2), Fr(1, 2)), Fr(0), Fr(1, 4)),
}

VACUUM_FIELDS = ['X(4,1,2)', 'H(1,2,2)', '(15,2,2)', '(6,1,1)', 'S=Sym2(C8)']


def orbifold_zero_modes(P, Q):
    """For parities P (at y=0) and Q (at y=pi R): gauge zero modes (intrinsic +1) and, for every vacuum field and
    every choice of its two intrinsic phases, the components even under both."""
    HP, HQ = INVOLUTIONS[P], INVOLUTIONS[Q]
    gauge = [lab for lab, w in FIELDS['gauge']
             if weight(w, HP) % 1 == 0 and weight(w, HQ) % 1 == 0]
    out = {}
    for f in VACUUM_FIELDS + ['psi_L(4,2,1)', 'psi_R(4,1,2)']:
        comps = FIELDS[f]
        opts = []
        for eP in intrinsic_choices(comps, HP):
            for eQ in intrinsic_choices(comps, HQ):
                ev = [lab for (lab, w) in comps
                      if (weight(w, HP) + eP) % 1 == 0 and (weight(w, HQ) + eQ) % 1 == 0]
                opts.append(((str(eP), str(eQ)), ev))
        out[f] = opts
    return gauge, out


def gauge_summary(gauge):
    su4 = [g for g in gauge if g[0] == 'su4']
    lq = [g for g in su4 if (g[1] == 'l') != (g[2] == 'l')]
    L = [g for g in gauge if g[0] == 'su2L']
    R = [g for g in gauge if g[0] == 'su2R']
    return dict(su4_offdiag=len(su4), leptoquark_vectors=len(lq), su2L=len(L), su2R=len(R))


def main():
    print(__doc__.split('\n')[0])
    print()
    # ---------------- A. holonomies (flat connections), abelian, finite order
    seen = scan_holonomies(12)
    print('A. Wilson lines commuting with SU(3)xSU(2)_L that break SU(4) (Weyl classes, order <= 12):', len(seen))
    n_higgs = sum(1 for v in seen.values() if v['higgs'])
    n_iso = sum(1 for v in seen.values() if v['higgs'] and v['nuRnuR_isolated'])
    n_S_lepton_split = sum(1 for v in seen.values() if v['higgs'] and 0 < len(v['S_leptonic']) < 3)
    print('   with a (1,2,2) Higgs zero mode:', n_higgs)
    print('   ... and nu_R nu_R the only invariant Majorana component (linear arena):', n_iso)
    print('   ... and the leptonic Majorana triplet split (some but not all of nuRnuR, nuReR, eReR invariant):',
          n_S_lepton_split)
    good_cone = [(k, v) for k, v in seen.items() if v['higgs'] and v['X_all_leptonic']]
    print('   with a Higgs zero mode AND every invariant X component leptonic (cone arena: SM orbit unique):',
          len(good_cone))
    for k, v in sorted(good_cone, key=lambda kv: (kv[0][0].denominator, kv[0])):
        print('     alpha=%s b=%s c=%s | SU(2)_R %s | X zero modes %s | S leptonic %d, colour %d | LQ %d | sextet %d'
              ' | fermion zero modes %d/16 | Higgs %s' % (
                  k[0], k[1], k[2], 'unbroken' if v['su2R'] else 'broken', v['X'], len(v['S_leptonic']),
                  v['S_colour'], v['LQ'], v['sextet'], v['fermion_zero_modes'], v['higgs']))
    # fermions: any Wilson line with Higgs + all 16 fermion zero modes that still projects anything?
    full_ferm = [(k, v) for k, v in seen.items() if v['higgs'] and v['fermion_zero_modes'] == 16]
    proj = [(k, v) for k, v in full_ferm if (not v['X'] or not v['X_all_leptonic']) and
            (v['LQ'] < 16 or len(v['X']) < 8)]
    print('   with Higgs AND all 16 fermion zero modes of a family:', len(full_ferm),
          '; of these, projecting any X component or leptoquark:', len(proj))
    for k, v in full_ferm:
        print('     alpha=%s b=%s c=%s : X zero modes %d/8, LQ zero modes %d/16, sextet %d/6' % (
            k[0], k[1], k[2], len(v['X']), v['LQ'], v['sextet']))
    print()
    # ---------------- B. analytic no-go restated and checked by the scan
    print('B. No-go (holonomy/flux): a (1,2,2) zero mode with SU(2)_L unbroken forces 2c in Z, so nuRnuR, nuReR, eReR')
    print('   all carry the phase exp(-12 pi i alpha): the charge-conserving Majorana line cannot be isolated.')
    print('   scan confirmation: isolated nuRnuR with a Higgs zero mode found in', n_iso, 'classes (expected 0).')
    print()
    # ---------------- C. orbifolds S^1/(Z2 x Z2')
    print('C. Orbifold S^1/(Z2 x Z2\') with commuting inner parities; zero modes need both parities +1.')
    best = []
    names = list(INVOLUTIONS)
    for P, Q in itertools.combinations_with_replacement(names, 2):
        gauge, out = orbifold_zero_modes(P, Q)
        gs = gauge_summary(gauge)
        su3 = all(('su4', name4(i), name4(j)) in gauge for i in COL for j in COL if i != j)
        su2L = gs['su2L'] == 3
        if not (su3 and su2L):
            continue
        # does some intrinsic choice give: X = exactly one leptonic component; Higgs = exactly one doublet (2 comps,
        # one R column); no LQ; no sextet ; fermions complete (both chiralities, all 16) for some choice
        def pick(f, pred):
            return [(e, ev) for e, ev in out[f] if pred(ev)]
        Xok = pick('X(4,1,2)', lambda ev: len(ev) == 1 and ev[0][0] == 'l')
        Xcone = pick('X(4,1,2)', lambda ev: len(ev) > 0 and all(x[0] == 'l' for x in ev))
        Hone = pick('H(1,2,2)', lambda ev: len(ev) == 2 and len(set(x[1] for x in ev)) == 1)
        Hany = pick('H(1,2,2)', lambda ev: len(ev) > 0)
        LQno = pick('(15,2,2)', lambda ev: not any(x[0] == 'LQ' for x in ev) and any(x[0] != 'LQ' for x in ev))
        Sx = pick('(6,1,1)', lambda ev: len(ev) == 0)
        Sone = pick('S=Sym2(C8)', lambda ev: len(ev) == 1 and ev[0][0][0] == 'l' and ev[0][1][0] == 'l'
                    and ev[0][0][1] == ev[0][1][1])
        row = dict(P=P, Q=Q, gauge=gs, SU2R_unbroken=gs['su2R'] == 3,
                   X_single_nuR_line=len(Xok) > 0, X_leptonic=len(Xcone) > 0,
                   one_doublet=len(Hone) > 0, any_higgs=len(Hany) > 0, LQ_projected=len(LQno) > 0,
                   sextet_projected=len(Sx) > 0, S_single_charge_conserving=len(Sone) > 0)
        best.append(row)
        print('   (P,P\')=(%-5s,%-5s) gauge zero modes: su4 off-diag %2d (LQ vectors %d), su2L %d, su2R %d |'
              ' X->single nu_R line %s, X leptonic %s | one doublet %s | LQ projected %s | sextet projected %s |'
              ' S isolated charge-conserving line %s' % (
                  P, Q, gs['su4_offdiag'], gs['leptoquark_vectors'], gs['su2L'], gs['su2R'],
                  row['X_single_nuR_line'], row['X_leptonic'], row['one_doublet'], row['LQ_projected'],
                  row['sextet_projected'], row['S_single_charge_conserving']))
    print()
    print('   Detail for (CL, R): intrinsic-phase options per field (eta_P, eta_Q) -> zero modes')
    gauge, out = orbifold_zero_modes('CL', 'R')
    for f in VACUUM_FIELDS + ['psi_L(4,2,1)', 'psi_R(4,1,2)']:
        for e, ev in out[f]:
            if f in ('S=Sym2(C8)', '(15,2,2)'):
                desc = '%d comps' % len(ev)
                if f == '(15,2,2)':
                    desc += ' (LQ %d, oct %d, diag %d)' % (sum(1 for x in ev if x[0] == 'LQ'),
                                                           sum(1 for x in ev if x[0] == 'oct'),
                                                           sum(1 for x in ev if x[0] == 'diag'))
                else:
                    desc += ': ' + ', '.join('%s%s.%s%s' % (x[0][0], '+' if x[0][1] > 0 else '-',
                                                          x[1][0], '+' if x[1][1] > 0 else '-') for x in ev[:12])
                print('     %-14s %s -> %s' % (f, e, desc))
            else:
                print('     %-14s %s -> %s' % (f, e, ev))
    json.dump(dict(holonomy_classes=len(seen), higgs=n_higgs, isolated=n_iso,
                   cone_good=[dict(alpha=str(k[0]), b=str(k[1]), c=str(k[2])) for k, _ in good_cone],
                   orbifold=best),
              open(HERE / 'topo_projection_scan.json', 'w'), indent=1, default=str)
    print('\nwritten', HERE / 'topo_projection_scan.json')


if __name__ == '__main__':
    main()
