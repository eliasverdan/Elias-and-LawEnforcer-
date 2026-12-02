"""Which representative of the remaining metric carries the DeWitt norm after the T-integral? (15 Oct 2026)

Follow-up to ../lms_microcanonical_constraint_2026-10-15 (NOTE.md Secs. 1, 3, 5) and ../lms_microcanonical_caps_2026-10-15.
../lms_microcanonical_constraint_2026-10-15/lms_microcanonical_constraint.py is imported unchanged, and through it the caps
script and the 15 Oct engine (also unchanged).
Run
    python lms_microcanonical_representative.py              (all sections)
    python lms_microcanonical_representative.py K H P R U   (selected sections)
Sections: K kinematics (DeWitt norms of the point covectors, linearity in the lapse, the inertia lemma); H the inertia
identities linking can, canA, V, mic and the Laplace-last construction; P the period integrated along a smooth lapse
(Carlip-Teitelboim's T_E at fixed opening angle); R Marolf-Santos' regulated T-integral; U mic as the unreduced
(cone + period) space.
Every check prints PASS or FAIL and a tag: [symbolic], [exact], [numerical].

Conventions as on 15 Oct: 32 pi G = 1; alpha = 2 lam; physical modes are the beta-independent eigenvalues of
(Hess + beta K, N); LMS count = number with Re mu < 0; index Delta = #(mu<0, N>0) - #(mu<0, N<0) - n_-(W), which equals
n_-(Q) - n_-(G) - n_-(W) on the physical slice (Sylvester; complex pairs contribute one to each).

The inertia lemma (Haynsworth). For a nondegenerate real form Q and metric G on a space X and a covector l with
q = l.Q^-1.l != 0 and g = l.G^-1.l != 0:   Delta(X cap ker l) = Delta(X) - [q < 0] + [g < 0].
Applied here (all on the physical slice, nW common):
  canA = can cap ker l_A       Delta_canA = Delta_can - [q_A < 0] + [g_A < 0]
  can  = V cap ker sigma       Delta_can  = Delta_V   - [q_s < 0] + [g_s < 0]      (sigma = a(R), the period)
  mic  = V cap ker l_A         Delta_mic  = Delta_V   - [q_AV < 0] + [g_AV < 0]
  T1(p)= can cap ker c_p       c_p = Q(p, .) for a period direction p with Q(p, p) = 0
'Laplace-last' (T last): the inverse Laplace transform of LMS's canonical Z(beta); its index is
Delta_P = Delta_can - [q < 0] for any period direction (q = classical response, sign C).
"""
import json
import os
import sys
import time

import mpmath as mp
import numpy as np
import scipy.linalg as sla
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, 'lms_microcanonical_constraint_2026-10-15'))
import lms_microcanonical_constraint as MCC     # noqa: E402  (imported unchanged)
MC, E = MCC.MC, MCC.E

RESULTS = []
SECTION_COUNTS = {}
_CURRENT = ["-"]


def report(name, ok, detail=""):
    RESULTS.append(bool(ok))
    SECTION_COUNTS.setdefault(_CURRENT[0], [0, 0])
    SECTION_COUNTS[_CURRENT[0]][0 if ok else 1] += 1
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""), flush=True)


def section(tag, title):
    _CURRENT[0] = tag
    print("\n" + "=" * 110 + f"\n{tag}. {title}\n" + "=" * 110, flush=True)


def note(text):
    print("       " + text, flush=True)


r = E.r
NG = 120                                     # grid resolution (15 Oct used 120-140)
BH4 = [(4, 'b', 1.0, y, 0, 1.0) for y in (1.2, 2.0, 3.0, 6.0)] + [(4, 'b', 1.0, y, 1, 1.0) for y in (1.5, 2.0, 4.0)]
CAP4 = [MCC.cap(R) for R in (0.1, 0.3, 0.5, 0.7, 0.9)]
D5 = [(5, 'b', 1.0, 1.2, 0, 1.0), (5, 'b', 1.0, 3.0, 0, 1.0), (5, 'b', 1.0, 2.0, 1, 1.0), MCC.cap(0.5, n=5)]
ALPHAS = (-0.6, -0.9, -1.1, -1.3)
neg = lambda x: int(x < 0)

# =============================================================================================== helpers


def dual(M, row, beta=None, C=None):
    """row.A^-1.row on ker C, A = the norm N (beta None) or Hess + beta K. For a covector that annihilates the gauge
    directions this is its value on the physical slice (the slice is N-orthogonal to the gauge directions and
    Hess + beta K is block diagonal there), so the beta-dependence measures the gauge leakage."""
    Z = sla.null_space(M['C'] if C is None else C)
    y = Z.T @ row
    A = Z.T @ (M['norm'] if beta is None else M['hess'] + beta * M['gauge']) @ Z
    return float(y @ np.linalg.solve(A, y))


def mixed(M, r1, r2, beta=1.0):
    """r1.(Hess + beta K)^-1.r2 on ker C."""
    Z = sla.null_space(M['C'])
    return float((Z.T @ r1) @ np.linalg.solve(Z.T @ (M['hess'] + beta * M['gauge']) @ Z, Z.T @ r2))


def setup_rows(case, alpha, N):
    Mc, dom, fnum, hor = MCC.build_ens(case, alpha, 'can', N)
    Mv, *_ = MCC.build_ens(case, alpha, 'V', N)
    lA = MCC.lA_row(dom, case[0], hor, fnum)
    sig = np.zeros(3 * (N + 1))
    sig[:N + 1] = dom.endpoint(0, 1 - hor)[0]                 # a(R): the period
    return Mc, Mv, lA, sig, dom


def lapse_dir(Mv, dom, case, k):
    """Smooth pure-lapse period direction (Carlip-Teitelboim's T_E at fixed opening angle): a = x^k (2 + gamma (x-1)),
    b = c = 0, x = 0 at the tip and 1 at the wall; gamma solves LMS's wall row, so p lies in V with a(R) = 2."""
    n, geom, rt, w, s, ell = case
    x = (MCC.nodes_r(dom) - rt) / (w - rt)
    N1 = dom.N + 1
    P1, P2 = np.zeros(3 * N1), np.zeros(3 * N1)
    P1[:N1], P2[:N1] = 2 * x ** k, x ** k * (x - 1)
    g = Mv['C'][2]
    return P1 - (g @ P1) / (g @ P2) * P2


def Cneg(case):
    """Thermodynamics: the reduced canonical action has a negative direction (C < 0)."""
    n, geom, rt, w, s, ell = case
    return E.d2I(n, s, geom, rt, w) < 0


def idx(res):
    return MCC.counts(res)


# =============================================================================================== K: kinematics


def run_K():
    section("K", "Kinematics: DeWitt norms of the point covectors, linearity of the static action in the lapse, the "
                 "inertia lemma")
    lam = E.lam_s
    ok, rows = True, []
    for n in (4, 5):
        F = E.spherical_forms(n)
        a, b, c = sp.symbols('a b c')
        dens = sum(coef * (a, b, c)[i] * (a, b, c)[j] for (i, p, j, q, coef) in F['norm'] if p == q == 0)
        ok &= all(p == q == 0 for (i, p, j, q, coef) in F['norm'])
        ok &= sp.simplify(dens - r ** (n - 2) * (a ** 2 + b ** 2 + (n - 2) * c ** 2 + lam * (a + b + (n - 2) * c) ** 2)) == 0
        G3 = sp.diag(1, 1, n - 2) + lam * sp.Matrix([1, 1, n - 2]) * sp.Matrix([[1, 1, n - 2]])
        Gi = sp.simplify(G3.inv())
        gA, gs, gk = Gi[2, 2], Gi[0, 0], sp.simplify((Gi[0, 0] - 2 * Gi[0, 1] + Gi[1, 1]))
        cross = sp.simplify(Gi[2, 0] - Gi[2, 1])
        ok &= sp.simplify(gA - (1 + 2 * lam) / ((n - 2) * (1 + n * lam))) == 0
        ok &= sp.simplify(gs - (1 + (n - 1) * lam) / (1 + n * lam)) == 0 and gk == 2 and cross == 0
        rows.append(f"n={n}: area c(r_t): {sp.factor(gA)}; period a(R): {sp.factor(gs)}; cone a-b: {gk}; "
                    f"<area, cone> = {cross}")
    report("K1 the engine's norm density is ultralocal, r^(n-2)[a^2 + b^2 + (n-2)c^2 + lam (a + b + (n-2)c)^2]; the inverse "
           "DeWitt metric gives the point covectors the norms below. The area covector (MS's T-constraint) has "
           "G^-1 = (1+2 lam)/((n-2)(1+n lam)): inside the window (1 + n lam < 0) it is DeWitt-TIMELIKE exactly for "
           "alpha > -1 and null at alpha = -1; it is orthogonal to the smoothness (cone) covector [symbolic]", ok,
           "; ".join(rows))
    # K2 the static action is linear in the lapse
    ok, rows = True, []
    for n in (4, 5):
        F = E.spherical_forms(n)
        m_, L_ = sp.symbols('m Lam')
        fon = 1 - m_ / r ** (n - 3) - 2 * L_ * r ** 2 / ((n - 1) * (n - 2))
        aa = [t for t in F['hess'] if t[0] == 0 and t[2] == 0]
        for (i, p, j, q, coef) in aa:
            con = coef.subs(sp.Derivative(E.fF(r), (r, 2)), sp.diff(fon, r, 2)).subs(
                sp.Derivative(E.fF(r), r), sp.diff(fon, r)).subs(E.fF(r), fon).subs(E.Lam_s, L_)
            ok &= sp.simplify(con) == 0
        rows.append(f"n={n}: lapse-lapse terms {[(t[1], t[3], str(sp.factor(t[4]))) for t in aa]} = 0 on shell")
    R3 = sp.Rational
    for (lab, n, fx, Lam, r1, r2, we, a) in (
            ("n=4 Schwarzschild [1,5/2], smooth a", 4, 1 - 1 / r, 0, sp.Integer(1), R3(5, 2), 1, (r - 1) * (1 + r / 3)),
            ("n=4 Schwarzschild [1,5/2], conical a", 4, 1 - 1 / r, 0, sp.Integer(1), R3(5, 2), 1, 1 + r ** 2 / 5),
            ("n=4 dS cap [2/5,1], smooth a", 4, 1 - r ** 2, 3, R3(2, 5), sp.Integer(1), 0, (1 - r) * (1 + r)),
            ("n=5 dS cap [1/3,1], conical a", 5, 1 - r ** 2, 6, R3(1, 3), sp.Integer(1), 0, 1 + r / 2)):
        d1, d2, form, t, lA = MCC.J_derivs(n, fx, Lam, r1, r2, we, a, 0 * r, 0 * r)
        ok &= abs(d1) < mp.mpf('1e-30') and abs(d2) < mp.mpf('1e-30')
        rows.append(f"{lab}: J' = {mp.nstr(d1, 3)}, J'' = {mp.nstr(d2, 3)} (cone angle t = {mp.nstr(t, 4)})")
    report("K2 the static Euclidean action is linear in the lapse: the Hessian's lapse-lapse coefficient is the background "
           "field equation (zero on shell), the wall term vanishes for b = c = 0, and the exact action including the "
           "tip delta-function has J' = J'' = 0 along smooth and conical non-uniform lapse directions. Every pure-lapse "
           "direction is a Lagrange-multiplier direction: T_E (wall lapse) and Theta_E (bolt slope) of Carlip-Teitelboim "
           "are two boundary values of one multiplier, and any lapse direction with a(R) != 0 can carry the period "
           "[symbolic; numerical, mpmath 40 digits]", ok, "; ".join(rows))
    # K3 the inertia lemma on random pencils
    rng = np.random.default_rng(20261015)
    ok, bad, cnt = True, 0, 0
    for trial in range(400):
        m = int(rng.integers(3, 9))
        A = rng.normal(size=(m, m))
        Q = A + A.T
        B = rng.normal(size=(m, m))
        G = B @ np.diag(rng.choice([-1.0, 1.0], m) * rng.uniform(0.5, 2, m)) @ B.T
        l = rng.normal(size=m)

        def pencil_index(Qx, Gx):
            w, V = sla.eig(Qx, Gx)
            d = 0
            for k_, mu in enumerate(w):
                if abs(mu.imag) > 1e-9 * max(1, abs(mu)) or mu.real >= 0:
                    continue
                v = np.real(V[:, k_] * np.exp(-1j * np.angle(V[np.argmax(np.abs(V[:, k_])), k_])))
                d += int(np.sign(v @ Gx @ v))
            return d
        Z = sla.null_space(l[None, :])
        lhs = pencil_index(Z.T @ Q @ Z, Z.T @ G @ Z)
        q, g = l @ np.linalg.solve(Q, l), l @ np.linalg.solve(G, l)
        rhs = pencil_index(Q, G) - neg(q) + neg(g)
        sylv = (pencil_index(Q, G) == int(np.sum(np.linalg.eigvalsh(Q) < 0) - np.sum(np.linalg.eigvalsh(G) < 0)))
        cnt += 1
        if lhs != rhs or not sylv:
            bad += 1
    ok = bad == 0
    report("K3 the inertia lemma: for random real symmetric Q, indefinite G and covector l, the pencil index on ker l equals "
           "Delta(X) - [l.Q^-1.l < 0] + [l.G^-1.l < 0], and the pencil index equals n_-(Q) - n_-(G) (Sylvester) "
           "[exact linear algebra, 400 random pencils]", ok, f"{cnt - bad}/{cnt} agree")


# =============================================================================================== H: identities


GRID = {}


def entry(case, alpha, N=NG, with_p=True):
    key = (MCC.label(case), alpha, N)
    if key in GRID:
        return GRID[key]
    Mc, Mv, lA, sig, dom = setup_rows(case, alpha, N)
    out = dict(label=key[0], alpha=alpha, N=N, Cneg=bool(Cneg(case)))
    out['qA'] = [dual(Mc, lA, b) for b in (1.0, 2.7)]
    out['gA'] = dual(Mc, lA)
    out['qs'] = [dual(Mv, sig, b) for b in (1.0, 2.7)]
    out['gs'] = dual(Mv, sig)
    out['qAV'] = [dual(Mv, lA, b) for b in (1.0, 2.7)]
    out['gAV'] = dual(Mv, lA)
    out['m'] = [mixed(Mv, sig, lA, b) for b in (1.0, 2.7)]
    for ens in ('can', 'canA', 'V', 'mic'):
        res, *_ = MCC.spec(case, alpha, ens, N)
        out[ens] = idx(res)
    if with_p:
        for k in (1, 2):
            p = lapse_dir(Mv, dom, case, k)
            cp = Mv['hess'] @ p
            M2 = dict(Mc)
            M2['C'] = np.vstack([Mc['C'], cp])
            res = MC.analyze_mc(M2)
            out[f'p{k}'] = dict(inV=float(np.max(np.abs(Mv['C'] @ p))), aR=float(dom.endpoint(0, 1 - (case[1] == 'c'))[0] @ p[:N + 1]),
                                Qpp=float(p @ Mv['hess'] @ p), scale=float(np.linalg.norm(cp) * np.linalg.norm(p)),
                                q=[dual(Mc, cp, b) for b in (1.0, 2.7)], g=dual(Mc, cp), T1=idx(res),
                                neg=[(round(m['mu'].real, 4), round(m['mu'].imag, 4), m['ns']) for m in res['phys']
                                     if m['mu'].real < 0])
    GRID[key] = out
    return out


def fmt_entry(e):
    s = (f"a{e['alpha']:+.2f} {e['label']:14s} can {e['can'][0]}/{e['can'][1]:+d} canA {e['canA'][0]}/{e['canA'][1]:+d} "
         f"V {e['V'][0]}/{e['V'][1]:+d} mic {e['mic'][0]}/{e['mic'][1]:+d} | qA {e['qA'][0]:+.4g} gA {e['gA']:+.3g} | "
         f"qs {e['qs'][0]:+.4g} gs {e['gs']:+.3g} | qAV {e['qAV'][0]:+.2e} gAV {e['gAV']:+.3g}")
    if 'p1' in e:
        s += " | " + " ".join(f"T1(p{k}) {e[f'p{k}']['T1'][0]}/{e[f'p{k}']['T1'][1]:+d} g {e[f'p{k}']['g']:+.3g}" for k in (1, 2))
    return s


def run_H():
    section("H", "The inertia identities: can, canA (fixed-period representative), V, mic (smooth representative) and the "
                 "Laplace-last construction")
    note("entries: LMS count/index per ensemble; q = l.(Hess + K)^-1.l (response), g = l.N^-1.l (DeWitt norm of the dual) "
         "for the area covector l_A on the canonical space (qA, gA) and on V (qAV, gAV), and for the period covector "
         "sigma = a(R) on V (qs, gs); T1(p_k): the period carried by the smooth lapse p_k (Sec. P)")
    cases = [(c, a) for a in ALPHAS for c in BH4 + CAP4] + [(c, a) for a in (-0.9, -1.1) for c in D5]
    for (case, al) in cases:
        note(fmt_entry(entry(case, al)))
    E_ = [GRID[(MCC.label(c), a, NG)] for (c, a) in cases]
    lamf = lambda e: e['alpha'] / 2
    nn = lambda e: 5 if 'n=5' in e['label'] else 4
    # H1 response
    ok1 = all(abs(e['qA'][0] / e['qA'][1] - 1) < 1e-3 for e in E_) and all(neg(e['qA'][0]) == e['Cneg'] for e in E_)
    spread = {}
    for e in E_:
        spread.setdefault(e['label'], []).append(e['qA'][0])
    sp_ = max((max(v) - min(v)) / abs(np.mean(v)) for v in spread.values())
    ok1 &= sp_ < 2e-3
    report("H1 the area response q_A = l_A.Q^-1.l_A on the canonical space is gauge-parameter independent (rel < 1e-3), "
           "independent of alpha (rel spread < 2e-3: a classical response) and has the sign of the heat capacity: "
           "[q_A < 0] = [C < 0] from the reduced action, for every black hole and cap [numerical]", ok1,
           f"max alpha-spread {sp_:.1e}; " + "; ".join(f"{k}: {np.mean(v):+.5g}" for k, v in spread.items()))
    # H1b exact thermodynamic content: York's heat capacity, and Legendre reciprocity of the area and period responses
    york = [(e['label'], e['alpha'], e['qA'][0], 8 * (1 - 1 / y) / (3 / y - 2)) for e in E_
            if e['label'].startswith('BH flat') and nn(e) == 4 for y in [float(e['label'].split('=')[1])]]
    oky = bool(york) and all(abs(a / b - 1) < 1e-3 for (_, _, a, b) in york)
    york = sorted({l: (l, a, b) for (l, al_, a, b) in york}.values())
    prod = {}
    for e in E_:
        prod.setdefault(nn(e), []).append(e['qA'][0] * e['qs'][0])
    okp = all(abs(x / -4 - 1) < 5e-3 for v in prod.values() for x in v)
    schur = max(abs(e['qA'][0] - (e['qAV'][0] - e['m'][0] ** 2 / e['qs'][0])) / abs(e['qA'][0]) for e in E_)
    mdev = max(abs(e['m'][0] / 2 - 1) for e in E_)
    okp &= schur < 1e-6 and mdev < 2e-3
    report("H1b the responses are thermodynamic: for flat d = 4 cavities q_A equals York's heat capacity, "
           "8(1 - x)/(3x - 2) with x = r_h/R (= C/(Omega_2 Delta tau) in engine units), within 1e-3; and q_A q_s = -4 for "
           "every geometry, alpha and dimension, within 5e-3. Reason: Schur, q_A = q_AV - m^2/q_s with m = sigma.Q_V^-1.l_A "
           "(exact to roundoff), and Q_V^-1 l_A is MS's T-direction kappa_c (X2b), whose period is a(R) = 2, so m = 2 "
           "and q_A q_s = -4 + q_AV q_s -> -4: the area source on the free-period space excites exactly T "
           "[numerical]", oky and okp,
           "York: " + "; ".join(f"{l}: {a:+.6g} vs {b:+.6g}" for (l, a, b) in york) + " | q_A q_s: "
           + "; ".join(f"n={k}: mean {np.mean(v):+.5f}, range [{min(v):+.5f}, {max(v):+.5f}]" for k, v in prod.items())
           + f" | Schur identity max rel dev {schur:.1e}; max |m/2 - 1| = {mdev:.1e}")
    # H2 sign of g_A
    ok2 = all(np.sign(e['gA']) == np.sign((1 + 2 * lamf(e)) / ((nn(e) - 2) * (1 + nn(e) * lamf(e)))) for e in E_)
    sc = []
    for (case, al) in ((MCC.FLAT3, -0.9), (MCC.cap(0.3), -1.1)):
        g100, g140 = entry(case, al, 100, False)['gA'], entry(case, al, 140, False)['gA']
        sc.append(g140 / g100 / (140 / 100) ** 2)
    ok2 &= all(abs(x - 1) < 0.1 for x in sc)
    report("H2 the DeWitt norm of the area covector's dual has the ultralocal sign (1+2 lam)/((n-2)(1+n lam)) = -sign(1+2 lam) "
           "in the window for every entry, and grows like N^2 (a point covector, delta(0)): g_A(N=140)/g_A(N=100)/(1.4)^2 = "
           + ", ".join(f"{x:.3f}" for x in sc) + " [numerical]", ok2)
    # H3 canA
    bad3 = [e['label'] + f" a{e['alpha']}" for e in E_
            if e['canA'][1] != e['can'][1] - neg(e['qA'][0]) + neg(e['gA'])]
    report("H3 inertia identity for the fixed-period representative: Delta_canA = Delta_can - [q_A < 0] + [g_A < 0] for every "
           "entry (d = 4 black holes and caps at alpha = -0.6, -0.9, -1.1, -1.3; d = 5 at -0.9, -1.1) [numerical]",
           not bad3, f"deviations: {bad3}")
    # H4 period
    bad4 = [e['label'] + f" a{e['alpha']}" for e in E_ if e['can'][1] != e['V'][1] - neg(e['qs'][0]) + neg(e['gs'])]
    ok4b = all(neg(e['qs'][0]) == (not e['Cneg']) for e in E_)
    ok4c = all(np.sign(e['gs']) == np.sign(1 + 2 * lamf(e)) for e in E_)
    sg = []
    for (case, al) in ((MCC.FLAT3, -1.1), (MCC.cap(0.3), -0.9)):
        sg.append(entry(case, al, 140, False)['gs'] / entry(case, al, 100, False)['gs'])
    report("H4 the same identity for the period covector sigma = a(R) on the free-period space V: Delta_can = Delta_V - "
           "[q_s < 0] + [g_s < 0] for every entry; [q_s < 0] = [C > 0] (q_s = Q_V^-1(dbeta, dbeta) ~ -1/C); and the "
           "period covector is DeWitt-timelike exactly for alpha < -1, for black holes and caps alike (sign g_s = "
           "sign(1 + 2 lam)); g_s(N=140)/g_s(N=100) = " + ", ".join(f"{x:.3f}" for x in sg) + " [numerical]",
           not bad4 and ok4b and ok4c, f"deviations: {bad4}")
    # H5 mic
    bad5 = [e['label'] + f" a{e['alpha']}" for e in E_ if e['mic'][1] != e['V'][1] - neg(e['qAV'][0]) + neg(e['gAV'])]
    ratios = []
    for (case, al) in ((MCC.FLAT3, -0.9), (MCC.ADS4, -1.1), (MCC.cap(0.3), -0.9)):
        q1, q2 = entry(case, al, 100, False)['qAV'][0], entry(case, al, 140, False)['qAV'][0]
        ratios.append(q2 / q1 * (140 / 100) ** 2)
    sgn_ok = all(np.sign(e['qAV'][0]) == (1 if e['label'].startswith('cap') else -1) for e in E_)
    small = max(abs(e['qAV'][0] / e['qA'][0]) for e in E_)
    ok5 = not bad5 and all(abs(x - 1) < 0.15 for x in ratios) and sgn_ok and small < 1e-2
    report("H5 the smooth representative (mic) obeys Delta_mic = Delta_V - [q_AV < 0] + [g_AV < 0] for every entry, but its "
           "area response q_AV vanishes like N^-2 (q_AV(140)/q_AV(100) x 1.4^2 = " + ", ".join(f"{x:.3f}" for x in ratios)
           + f"; |q_AV/q_A| <= {small:.1e}): on V the area constraint has an exact zero mode in the continuum, the period "
           "direction integrated a second time. One unit of mic's index is the sign of this vanishing number: negative for "
           "every black hole, positive for every cap [numerical]", ok5, f"deviations: {bad5}")
    # H6 the Laplace-last index and the decomposition
    bad6 = []
    for e in E_:
        dP = e['can'][1] - neg(e['qA'][0])
        isbh = not e['label'].startswith('cap')
        if dP != (0 if isbh else -1):
            bad6.append(('P', e['label'], e['alpha']))
        if e['canA'][1] != dP + int(e['alpha'] > -1):
            bad6.append(('canA', e['label'], e['alpha']))
        if e['mic'][1] != dP + int(e['alpha'] > -1) - int(e['alpha'] < -1) + int(e['qAV'][0] > 0):
            bad6.append(('mic', e['label'], e['alpha']))
    report("H6 the Laplace-last index Delta_P = Delta_can - [C < 0] (inverse Laplace transform of LMS's canonical Z(beta)) is 0 "
           "for every black hole and -1 for every cap, at every alpha; and the two T-first constructions are "
           "Delta_canA = Delta_P + [alpha > -1] (area covector timelike) and Delta_mic = Delta_P + [alpha > -1] - "
           "[alpha < -1] + [q_AV > 0] (area and period covectors, plus the zero mode's sign) [numerical]", not bad6,
           f"deviations: {bad6}")
    # H7 Laplace-last over the whole window, black holes
    ok, rows = True, []
    bhs = BH4 + [(5, 'b', 1.0, y, 0, 1.0) for y in (1.2, 1.5, 4.0)] + [(5, 'b', 1.0, y, 1, 1.0) for y in (2.0,)]
    for al in (-1.38, -1.3, -1.2, -1.1, -1.05, -1.0, -0.95, -0.9, -0.8, -0.7, -0.6, -0.52):
        got = []
        for case in bhs:
            res, *_ = MCC.spec(case, al, 'can', 100)
            d = idx(res)[1] - int(Cneg(case))
            ok &= d == 0
            got.append(f"{d:+d}")
        rows.append(f"a{al:+.2f}: " + " ".join(got))
    report("H7 over the whole 15 Oct window (alpha = -1.38 .. -0.52) the canonical LMS index of every black hole equals the "
           "thermodynamic count [C < 0] (d = 4 flat y0 = 1.2..6, AdS y0 = 1.5..4; d = 5 flat y0 = 1.2..4, AdS), so the "
           "Laplace-last index Delta_P vanishes for every black hole at every alpha [numerical, N = 100]", ok,
           " | ".join(rows))


# =============================================================================================== P: smooth lapse


def run_P():
    section("P", "The period carried by a smooth lapse (Carlip-Teitelboim's T_E at fixed opening angle Theta_E = 2 pi)")
    cases = [(c, a) for a in ALPHAS for c in BH4 + CAP4] + [(c, a) for a in (-0.9, -1.1) for c in D5]
    E_ = [entry(c, a) for (c, a) in cases]
    ok1 = all(e[f'p{k}']['inV'] < 1e-8 and abs(e[f'p{k}']['aR'] - 2) < 1e-9 and abs(e[f'p{k}']['Qpp']) < 1e-10 * e[f'p{k}']['scale']
              for e in E_ for k in (1, 2))
    worst = max(abs(e[f'p{k}']['Qpp']) / e[f'p{k}']['scale'] for e in E_ for k in (1, 2))
    report("P1 p_k = x^k(2 + gamma(x-1)) lapse, k = 1, 2, lies in V (smooth tip, c(R) = 0, LMS wall row; residual < 1e-8), "
           "changes the period (a(R) = 2) and is Q-null (|Q(p,p)| <= " + f"{worst:.1e}" + " x |Qp||p|): V = V0 + <p> exactly, "
           "so (T, g~ in V0) -> T p + g~ is a chart of the smooth integration space with no cone and no closure argument; "
           "the T-integral along p is an exact delta(c_p), c_p = Q(p, .) [numerical]", ok1)
    ok2, rows = True, []
    for (case, al) in ((MCC.FLAT3, -0.9), (MCC.ADS4, -1.1), (MCC.cap(0.3), -0.9)):
        dv = []
        for N in (100, 140):
            Mc, Mv, lA, sig, dom = setup_rows(case, al, N)
            qa = dual(Mc, lA, 1.0)
            qp = [dual(Mc, Mv['hess'] @ lapse_dir(Mv, dom, case, k), 1.0) for k in (1, 2)]
            dv.append(max(abs(x / qa - 1) for x in qp))
        ok2 &= dv[1] < dv[0] and dv[1] < 1e-3
        rows.append(f"{MCC.label(case)} a{al}: max |q_p/q_A - 1| = {dv[0]:.1e} (N=100), {dv[1]:.1e} (N=140)")
    ok2 &= all(neg(e[f'p{k}']['q'][0]) == e['Cneg'] for e in E_ for k in (1, 2))
    report("P2 the response q_p = c_p.Q^-1.c_p equals q_A in the continuum and has the sign of C for both profiles and every "
           "entry: the Laplace-last index Delta_can - [q < 0] does not depend on which direction carries the period "
           "[numerical]", ok2, "; ".join(rows))
    ok3, rows = True, []
    for (case, al) in ((MCC.FLAT3, -0.9), (MCC.FLAT3, -1.1), (MCC.cap(0.3), -0.9)):
        gv = []
        for N in (100, 140):
            Mc, Mv, lA, sig, dom = setup_rows(case, al, N)
            gv.append(dual(Mc, Mv['hess'] @ lapse_dir(Mv, dom, case, 1)))
        ok3 &= abs(gv[1] / gv[0] - 1) < 1e-2
        rows.append(f"{MCC.label(case)} a{al}: g_p1 = {gv[0]:+.6g} (N=100), {gv[1]:+.6g} (N=140)")
    report("P3 c_p is a smooth covector: its DeWitt dual norm converges with N (rel < 1e-2), unlike the area covector "
           "(H2, ~N^2). Fixing T_E at fixed opening angle does not fix the horizon area; it fixes the off-shell energy "
           "with lapse profile p [numerical]", ok3, "; ".join(rows))
    bad = [(e['label'], e['alpha'], k) for e in E_ for k in (1, 2)
           if e[f'p{k}']['T1'][1] != e['can'][1] - neg(e[f'p{k}']['q'][0]) + neg(e[f'p{k}']['g'])]
    report("P4 inertia identity for the smooth-lapse T-first construction: Delta_T1(p) = Delta_can - [q_p < 0] + [g_p < 0] = "
           "Delta_P + [g_p < 0] for both profiles and every entry [numerical]", not bad, f"deviations: {bad}")
    diff = [f"{e['label']} a{e['alpha']}: p1 {e['p1']['T1'][0]}/{e['p1']['T1'][1]:+d} (g {e['p1']['g']:+.3g}), "
            f"p2 {e['p2']['T1'][0]}/{e['p2']['T1'][1]:+d} (g {e['p2']['g']:+.3g})"
            for e in E_ if e['p1']['T1'][1] != e['p2']['T1'][1]]
    bh_low = [f"{e['label']} a{e['alpha']} p{k}: {e[f'p{k}']['T1'][0]}/{e[f'p{k}']['T1'][1]:+d} {e[f'p{k}']['neg']}"
              for e in E_ for k in (1, 2) if not e['label'].startswith('cap') and e['alpha'] < -1 and e[f'p{k}']['T1'][1] != 0]
    bh_high = [f"{e['label']} a{e['alpha']} p{k}" for e in E_ for k in (1, 2)
               if not e['label'].startswith('cap') and e['alpha'] > -1 and e[f'p{k}']['T1'][1] == 0]
    report("P5 T-first is not a property of the ensemble: with the period on a smooth lapse the black-hole index depends on "
           "the lapse profile through the sign of g_p, and differs between p1 and p2 in some entries; some black holes "
           "acquire an LMS-negative mode below alpha = -1. Only Laplace-last (H6, P2) is independent of how the period is "
           "carried [numerical]", bool(diff) and bool(bh_low),
           f"profile-dependent entries: {diff} | black holes alpha < -1 with index != 0: {bh_low} | black holes alpha > -1 "
           f"with index 0: {bh_high}")


# =============================================================================================== U: mic is unreduced


def U_pencil(case, al, N):
    """The unreduced space: cone angle and period both free, area fixed, with the exact bordered form of X2b,
    Q_U(u) = 2 t(u) l_A(u) + Q_V(u - t(u) kappa_c), t(u) = (a - b)(r_t)/2, kappa_c = (2, 0, 0)."""
    Mv, dom, fnum, hor = MCC.build_ens(case, al, 'V', N)
    N1 = N + 1
    lA = MCC.lA_row(dom, case[0], hor, fnum)
    kap = np.zeros(3 * N1)
    kap[:N1] = 2.0
    ep = dom.endpoint(0, hor)[0]
    et = np.zeros(3 * N1)
    et[:N1], et[N1:2 * N1] = ep / 2, -ep / 2
    P = np.eye(3 * N1) - np.outer(kap, et)
    QU = np.outer(et, lA) + np.outer(lA, et) + P.T @ Mv['hess'] @ P
    arow = np.zeros(3 * N1)
    arow[2 * N1:] = ep
    return MC.analyze_mc(dict(Mv, hess=QU, C=np.vstack([Mv['C'][1:], arow])))


def run_U():
    section("U", "mic is not a choice of section: it is the unreduced space in which the period is integrated twice")
    ok, rows = True, []
    for (case, al) in ((MCC.FLAT3, -0.9), (MCC.FLAT3, -1.1), (MCC.ADS4, -1.1), (MCC.cap(0.3), -0.9), (MCC.cap(0.9), -1.1)):
        rU = U_pencil(case, al, 120)
        rM, *_ = MCC.spec(case, al, 'mic', 120)
        zu = np.array([m['mu'] for m in rU['phys']][:12])
        zm = np.array([m['mu'] for m in rM['phys']][:12])
        dev = max(np.min(np.abs(zm - z)) / max(1.0, abs(z)) for z in zu) if len(zu) == len(zm) else np.inf
        small = min(abs(z) for z in zu)
        ok &= dev < 1e-6 and idx(rU) == idx(rM) and small < 0.01
        rows.append(f"{MCC.label(case)} a{al}: lowest 12 rel dev {dev:.1e}; counts U {idx(rU)} mic {idx(rM)}; smallest |mu| "
                    f"{small:.2e}")
    report("U1 the unreduced pencil (cone angle and period both free, area fixed, exact bordered action Q_U, ultralocal norm) "
           "has the same physical spectrum and counts as mic, including its near-zero mode: the smooth representative "
           "is not a section of the T-orbit but the whole cone + period space, with T's smooth shadow as a zero mode and "
           "the DeWitt-orthogonal (quotient) metric on the rest [numerical, N = 120]", ok, "; ".join(rows))


# =============================================================================================== R: MS's regulator


def run_R():
    section("R", "Marolf-Santos' regulated T-integral keeps the Laplace-last index; the tip mode needs its runaway set aside")
    note("f_E(T) = exp(-i E T - sigma^2 T^2/2G) makes the T-integral Gaussian: penalty k l_A (x) l_A on V0, k = G/sigma^2 "
         "(constraint note T3). Entries: index of the regulated pencil (all physical modes kept), the runaway (|mu| > 1e3) "
         "and the index with it set aside.")
    ok, rows = True, []
    for (case, al) in ((MCC.FLAT3, -0.9), (MCC.FLAT3, -1.1), (MCC.ADS4, -0.9), (MCC.ADS4, -1.1), (MCC.cap(0.3), -0.9),
                       (MCC.cap(0.3), -1.1), (MCC.cap(0.9), -0.9), (MCC.cap(0.9), -1.1)):
        e = entry(case, al)
        dP = e['can'][1] - neg(e['qA'][0])
        for k in (1e2, 1e3):            # k |g_A| must stay below the 1e9 set-aside threshold; k* = 1/|q_A| ~ 0.1-1
            res, *_ = MCC.spec(case, al, 'canA', NG, k=k)
            cnt, d = idx(res)
            run = [m for m in res['phys'] if m['mu'].real < -1e3]
            d_wo = d - sum(int(m['ns']) for m in run)
            good = d == dP and d_wo == e['canA'][1] and res['inf_neg'] == 0
            good &= (len(run) == 1 and run[0]['ns'] < 0) if al > -1 else not run
            ok &= good
            rows.append(f"{MCC.label(case)} a{al} k={k:g}: index {d:+d} (Delta_P {dP:+d}); runaway "
                        f"{[('%.3g' % m['mu'].real, m['ns']) for m in run]}; without it {d_wo:+d} (canA {e['canA'][1]:+d})")
    for row in rows:
        note(row)
    report("R1 with Marolf-Santos' own regulator the microcanonical index is the Laplace-last index Delta_P at every finite "
           "k. For alpha > -1 the regulated pencil has one runaway eigenvalue (~ -k N^2) of NEGATIVE norm: LMS's rule "
           "rotates the regulated area direction, because it is DeWitt-timelike (H2). Setting the runaway aside, as the "
           "constraint note's T3 did, turns Delta_P into Delta_canA = Delta_P + 1: the tip mode is that bookkeeping. For "
           "alpha < -1 there is no runaway and all three agree [numerical]", ok)


# =============================================================================================== main


def main(argv):
    t0 = time.time()
    print(f"lms_microcanonical_representative.py  python {sys.version.split()[0]}  numpy {np.__version__}  "
          f"scipy {__import__('scipy').__version__}  sympy {sp.__version__}  mpmath {mp.__version__}")
    mp.mp.dps = 40
    sections = [a.upper() for a in argv] or ['K', 'H', 'P', 'R', 'U']
    for s in sections:
        {'K': run_K, 'H': run_H, 'P': run_P, 'R': run_R, 'U': run_U}[s]()
    if GRID:
        json.dump({f"{k[0]}|{k[1]}|{k[2]}": v for k, v in GRID.items()}, open(os.path.join(HERE, 'grid.json'), 'w'),
                  indent=0, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
    print()
    for k, (p, f) in SECTION_COUNTS.items():
        print(f"section {k}: {p} passed, {f} failed")
    print(f"TOTAL: {sum(RESULTS)}/{len(RESULTS)} checks passed   ({time.time() - t0:.1f} s)")
    return 0 if all(RESULTS) else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
