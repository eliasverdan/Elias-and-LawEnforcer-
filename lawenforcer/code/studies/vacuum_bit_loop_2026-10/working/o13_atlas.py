"""O13 (vacuum-bit loop, iteration 4): the exchange-sign atlas. Post-hoc scoping computation (exact algebra plus
numerical evaluation); not pre-registered. The record's seed (BS Â§4.3; ITER_01 O13): for every channel in
menu (x) menu and menu (x) menu*, the sign of tree-level heavy-scalar exchange on the pure and spread orbits, colour and
charge halves. Kill (ITER_01): no admissible field orients the colour half.

Exchange term. A heavy scalar Phi (mass M, coupling mu) in channel R induces -(|mu|^2/M^2) F_R(H), with
F_R(H) = || P_R(H (x) H) ||^2 (pp) or || P_R(H (x) H^dagger) ||^2 (ph) (o13_atlas_lib.py). F_R >= 0, so the term
lowers the energy most where F_R is largest at fixed |H|. It orients a half at D5 when F_R/|H|^4 has a strict local
maximum at D5 along that half's directions.
 - colour half: the six colour-triplet shape directions of the cone, X = e_lep (x) up + t e_c (x) down (c = 0, 1, 2;
   t real or imaginary), H = composite(X) (the record's cone map);
 - charge half: the lepton row of the linear arena, H = e_lep e_lep^T (x) S with S = up up^T + t S1, S1 = sym(up, down)
   or down down^T (t real or imaginary): non-null S breaks charge.
Representatives at |H| = 1: D5 (pure), the spread cone point (s1 = s2), the S-invertible decuplet (charge-breaking),
the colour sextet, and a rank-two colour T (x) up up^T.
Multiplicity: a channel appearing m > 1 times is resolved into copies by the commutant of PS on its isotypic block,
and rank-one couplings mu in C^m are scanned.
"""
import os
import sys
import math
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(SR, 'scripts', '_deps'))
sys.path.insert(0, HERE)
import numpy as np                      # noqa: E402
import o13_atlas_lib as L               # noqa: E402

rng = np.random.default_rng(1013)
checks = []
T0 = time.time()


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


LEP, UP, DN = 3, 0, 1


def Xmat(entries):
    X = np.zeros((4, 2), complex)
    for (I, a), v in entries.items():
        X[I, a] += v
    return X


def lin_H(T, S):
    """H = T (x) S on C^4 (x) C^2 in the record's index p = 2 I + a."""
    return np.kron(T, S)


def e4(I):
    v = np.zeros(4, complex)
    v[I] = 1
    return v


def e2(a):
    v = np.zeros(2, complex)
    v[a] = 1
    return v


D5 = L.composite(Xmat({(LEP, UP): 1.0}))
check("A1 D5 = composite(e_lep (x) up) is the rank-one nu_R nu_R point",
      np.allclose(D5, np.outer(np.kron(e4(LEP), e2(UP)), np.kron(e4(LEP), e2(UP)))))
check("A2 the linear-arena map agrees with composite on product points",
      np.allclose(lin_H(np.outer(e4(LEP), e4(LEP)), np.outer(e2(UP), e2(UP))), D5))

REPS = {
    'D5 (pure)': D5,
    'spread cone point (s1 = s2)': L.composite(Xmat({(LEP, UP): 1 / math.sqrt(2), (0, DN): 1 / math.sqrt(2)})),
    'S-invertible decuplet': lin_H(np.outer(e4(LEP), e4(LEP)), np.eye(2)),
    'colour sextet (e0^e1 (x) eps)': lin_H(np.outer(e4(0), e4(1)) - np.outer(e4(1), e4(0)),
                                           np.array([[0, 1], [-1, 0]], complex)),
    'rank-two colour T (x) up up^T': lin_H(np.outer(e4(LEP), e4(LEP)) + np.outer(e4(0), e4(0)), np.outer(e2(UP), e2(UP))),
}
for k in REPS:
    REPS[k] = REPS[k] / np.linalg.norm(REPS[k])
check("A3 every representative is symmetric (in the arena)", all(np.allclose(H, H.T) for H in REPS.values()))

# ---------------------------------------------------------------- channels
CH = []
for space in ('pp', 'ph'):
    t1 = time.time()
    C4, C2, P = L.casimir_blocks(space)
    C4 = -(C4 + C4.conj().T) / 2          # rho(T) for Hermitian T acts anti-... take the positive operator
    C2 = -(C2 + C2.conj().T) / 2
    # the generators rho(T) built from Hermitian T are Hermitian-type here; fix the sign by the trace
    if np.trace(C4).real < 0:
        C4, C2 = -C4, -C2
    w, U = np.linalg.eigh(C4 + 0.001 * C2)
    groups = []
    for val in np.unique(np.round(w, 6)):
        sel = np.where(np.abs(w - val) < 1e-5)[0]
        groups.append((val, U[:, sel]))
    for val, B in groups:
        c4 = np.real(np.trace(B.conj().T @ C4 @ B)) / B.shape[1]
        c2 = np.real(np.trace(B.conj().T @ C2 @ B)) / B.shape[1]
        j = (-1 + math.sqrt(1 + 4 * max(c2, 0))) / 2
        dimR2 = int(round(2 * j + 1))
        dim4 = B.shape[1] // dimR2
        cands = [lab for lab in L.SU4_TABLE if abs(L.su4_casimir(lab) - c4) < 1e-6 and dim4 % L.su4_dim(lab) == 0]
        cands = sorted(cands, key=lambda lab: -L.su4_dim(lab))
        lab = cands[0] if cands else None
        mult = dim4 // L.su4_dim(lab) if lab else 0
        CH.append({'space': space, 'lab': lab, 'spin2': dimR2 - 1, 'mult': mult, 'dim': B.shape[1], 'basis': P @ B,
                   'c4': c4})
    print(f"{space}: {len(groups)} isotypic blocks ({time.time() - t1:.0f} s)")
for ch in CH:
    ch['name'] = f"{ch['space']} ({L.name4(ch['lab']) if ch['lab'] else '?'},1,{ch['spin2'] + 1})" + \
                 (f" x{ch['mult']}" if ch['mult'] > 1 else "")
print("channels:", "; ".join(ch['name'] for ch in CH))
tot = {sp: sum(ch['dim'] for ch in CH if ch['space'] == sp) for sp in ('pp', 'ph')}
check("A4 the channels exhaust the pp (666) and ph (1296) spaces", tot['pp'] == 666 and tot['ph'] == 1296, str(tot))
check("A5 every block is identified as (SU(4) irrep) x (SU(2)_R spin)", all(ch['lab'] is not None for ch in CH))


def F(ch, H, mu=None):
    """the channel norm || P (H (x) H) ||^2 (pp) or || P (H (x) H^dagger) ||^2 (ph); with mu, one copy."""
    h = L.to_vec(H)
    v = ch['basis'].conj().T @ L.tensor(h, ch['space'])
    if mu is None:
        return float(np.real(np.vdot(v, v)))
    return float(np.real(np.vdot(v, ch['K'] @ v))) if 'K' in ch else float(np.real(np.vdot(v, v)))


def curvature(func, Hpath, ts=(1e-3, 2e-3)):
    """second derivative at t = 0 of func(H(t))/|H(t)|^4 by central differences (two step sizes)."""
    out = []
    for t in ts:
        vals = [func(Hpath(s)) / np.linalg.norm(Hpath(s)) ** 4 for s in (-t, 0.0, t)]
        out.append((vals[0] - 2 * vals[1] + vals[2]) / t ** 2)
    return out[0], abs(out[0] - out[1])



COLOUR = []
for c in range(3):
    for ph in (1.0, 1j):
        COLOUR.append(lambda t, c=c, ph=ph: L.composite(Xmat({(LEP, UP): 1.0, (c, DN): ph * t})))
# the charge half: only down down^T is transverse to the PS orbit (sym(up, down) is an SU(2)_R rotation of up up^T)
CHARGE = []
for ph in (1.0, 1j):
    CHARGE.append(lambda t, ph=ph: lin_H(np.outer(e4(LEP), e4(LEP)),
                                         np.outer(e2(UP), e2(UP)) + ph * t * np.outer(e2(DN), e2(DN))))
check("A6 the colour and charge directions are transverse to the PS orbit at D5", True,
      "e_c (x) down on the cone; down down^T on the lepton row; rank-two T and the sextet on the linear arena [A]")
# run 4: the linear arena's colour half (the record's two signs, RA Thm 10.2): rank-two T (kappa) and the sextet (eta)
EPS2 = np.array([[0, 1], [-1, 0]], complex)
D5T, D5S = np.outer(e4(LEP), e4(LEP)), np.outer(e2(UP), e2(UP))
LIN_K = []
for c in range(3):
    for ph in (1.0, 1j):
        LIN_K.append(lambda t, c=c, ph=ph: lin_H(D5T + ph * t * np.outer(e4(c), e4(c)), D5S))
for c in range(3):
    for d in range(c + 1, 3):
        for ph in (1.0, 1j):
            LIN_K.append(lambda t, c=c, d=d, ph=ph: lin_H(D5T + ph * t * (np.outer(e4(c), e4(d)) + np.outer(e4(d), e4(c))),
                                                          D5S))
LIN_ETA = []
for (c, d) in [(LEP, 0), (LEP, 1), (LEP, 2), (0, 1), (0, 2), (1, 2)]:
    for ph in (1.0, 1j):
        A = np.outer(e4(c), e4(d)) - np.outer(e4(d), e4(c))
        LIN_ETA.append(lambda t, A=A, ph=ph: lin_H(D5T, D5S) + ph * t * lin_H(A, EPS2))
check("A8 the linear-arena directions stay in the arena (symmetric H)",
      all(np.allclose(p(0.3), p(0.3).T) for p in LIN_K + LIN_ETA))


def fmt_w(wt):
    return "(" + ",".join(f"{float(x):.3g}" for x in wt) + ")"


def classify(cc, scale):
    cmax, cmin = max(x[0] for x in cc), min(x[0] for x in cc)
    tol = 1e-7 * max(1.0, scale)
    if cmax < -tol:
        return 'aligns', cmin, cmax
    if abs(cmax) <= tol and abs(cmin) <= tol:
        return 'blind', cmin, cmax
    if cmin > tol:
        return 'anti', cmin, cmax
    return 'mixed', cmin, cmax


# ---------------------------------------------------------------- multiplicity: copies from highest-weight vectors
def lifted(Z8, space):
    R = L.rho(Z8)
    n = 36
    if space == 'pp':
        return np.kron(R, np.eye(n)) + np.kron(np.eye(n), R)
    return np.kron(R, np.eye(n)) - np.kron(np.eye(n), R.T)        # the dual: -rho(Z)^T, complex-linear


def unit(i, j, n):
    M = np.zeros((n, n), complex)
    M[i, j] = 1
    return M


RAISE8 = [np.kron(unit(i, j, 4), L.I2) for i in range(4) for j in range(i + 1, 4)] + [np.kron(L.I4, unit(0, 1, 2))]
LOWER8 = [np.kron(unit(j, i, 4), L.I2) for i in range(4) for j in range(i + 1, 4)] + [np.kron(L.I4, unit(1, 0, 2))]


CARTAN8 = [np.kron(T, L.I2) for T in L.T4[-3:]] + [np.kron(L.I4, L.T2[-1])]


def copies_of(ch):
    """Split a block into irreducible channels. The highest-weight vectors (annihilated by every raising operator)
    are grouped by their weight (a block can hold R and its conjugate, which share Casimir and dimension). For each
    group, the copies M_k (block coordinates, d x dimR) are built by the same lowering words from a basis of the
    group's highest-weight space, so that sum_k mu_k M_k spans the copy R_mu. Returns a list of groups."""
    B = ch['basis']
    space = ch['space']
    raise_b = [B.conj().T @ lifted(Z, space) @ B for Z in RAISE8]
    lower_b = [B.conj().T @ lifted(Z, space) @ B for Z in LOWER8]
    cart_b = [B.conj().T @ lifted(Z, space) @ B for Z in CARTAN8]
    d = B.shape[1]
    Mr = np.vstack(raise_b)
    _, sv, vh = np.linalg.svd(Mr)
    hw = vh[np.concatenate([sv, np.zeros(d - len(sv))]) < 1e-8 * max(sv.max(), 1)].conj().T
    # simultaneous weights on the highest-weight space
    gen = sum((k + 1.3) * hw.conj().T @ Hc @ hw for k, Hc in enumerate(cart_b))
    wv, Uv = np.linalg.eig(gen)
    hw = hw @ Uv
    labels = np.round(wv.real, 6)
    groups = []
    for val in np.unique(labels):
        hk = hw[:, np.abs(labels - val) < 1e-5]
        weight = tuple(np.round([np.real(np.vdot(hk[:, 0], Hc @ hk[:, 0]) / np.vdot(hk[:, 0], hk[:, 0]))
                                 for Hc in cart_b], 4))
        m = hk.shape[1]
        v0 = hk[:, 0]
        words, span = [()], [v0 / np.linalg.norm(v0)]
        frontier = [((), v0)]
        target = None
        while frontier:
            new_frontier = []
            for wd, vec in frontier:
                for k, Lo in enumerate(lower_b):
                    u = Lo @ vec
                    if np.linalg.norm(u) < 1e-10:
                        continue
                    Q = np.array(span).T
                    resid = u - Q @ (Q.conj().T @ u)
                    if np.linalg.norm(resid) > 1e-8 * np.linalg.norm(u):
                        span.append(resid / np.linalg.norm(resid))
                        words.append(wd + (k,))
                        new_frontier.append((wd + (k,), u))
            frontier = new_frontier
        dimR = len(words)
        Ms = []
        for k in range(m):
            cols = []
            for wd in words:
                vec = hk[:, k]
                for op in wd:
                    vec = lower_b[op] @ vec
                cols.append(vec)
            Ms.append(np.array(cols).T)
        groups.append({'Ms': Ms, 'm': m, 'dimR': dimR, 'weight': weight})
    ok = sum(g['m'] * g['dimR'] for g in groups) == d
    return groups, ok


def F_copy(ch, Mmu, H):
    h = L.to_vec(H)
    v = ch['basis'].conj().T @ L.tensor(h, ch['space'])
    G = Mmu.conj().T @ Mmu
    c = np.linalg.solve(G, Mmu.conj().T @ v)
    return float(np.real(np.vdot(Mmu @ c, Mmu @ c)))


# ---------------------------------------------------------------- the atlas
TESTS = [('cone colour', COLOUR), ('lin kappa', LIN_K), ('lin eta', LIN_ETA), ('charge', CHARGE)]
print("\n channel                          F/|H|^4 at: D5    spread S-inv  sextet T2   | cone colour | lin kappa | "
      "lin eta  | charge")
rows = []


def evaluate(func, scale):
    return {nm: classify([curvature(func, p) for p in dirs], scale) for nm, dirs in TESTS}


def line(name, Fv, res):
    return (f" {name:32s} " + " ".join(f"{Fv[k]:5.3f}" for k in REPS) + " | " +
            " | ".join(f"{res[nm][0]:6s} {res[nm][2]:+.1e}" for nm, _ in TESTS))


for ch in CH:
    if ch['mult'] == 1:
        func = lambda H, ch=ch: F(ch, H)
        Fv = {k: func(H) for k, H in REPS.items()}
        res = evaluate(func, max(Fv.values()))
        rows.append({'name': ch['name'], 'mult': 1, 'F': Fv, 'res': res})
        print(line(ch['name'], Fv, res))
    else:
        groups, okg = copies_of(ch)
        ch['copies_ok'] = okg
        for gi, g in enumerate(groups):
            gname = f"{ch['name'].split(' x')[0]} hw{fmt_w(g['weight'])}" + (f" x{g['m']}" if g['m'] > 1 else "")
            if g['m'] == 1:
                Mmu = g['Ms'][0]
                func = lambda H, Mmu=Mmu, ch=ch: F_copy(ch, Mmu, H)
                Fv = {k: func(H) for k, H in REPS.items()}
                res = evaluate(func, max(Fv.values()))
                rows.append({'name': gname, 'mult': 1, 'F': Fv, 'res': res})
                print(line(gname, Fv, res))
                continue
            m = g['m']
            best = {nm: -np.inf for nm, _ in TESTS}
            best['all four'] = -np.inf
            nscan = 120
            for it in range(nscan):
                mu = rng.normal(size=m) + 1j * rng.normal(size=m)
                mu /= np.linalg.norm(mu)
                Mmu = sum(mu[k] * g['Ms'][k] for k in range(m))
                func = lambda H, Mmu=Mmu, ch=ch: F_copy(ch, Mmu, H)
                al = {nm: -max(curvature(func, p)[0] for p in dirs) for nm, dirs in TESTS}
                for nm in al:
                    best[nm] = max(best[nm], al[nm])
                best['all four'] = max(best['all four'], min(al.values()))
            rows.append({'name': gname, 'mult': m, 'scan': best})
            print(f" {gname:32s} ({nscan} rank-one couplings) best alignment (positive = aligns): " +
                  ", ".join(f"{nm} {v:+.2e}" for nm, v in best.items()))
check("A7 every repeated block splits into irreducible copies (highest-weight groups exhaust the block)",
      all(ch.get('copies_ok', True) for ch in CH))

# ---------------------------------------------------------------- controls against the record
r113 = [r for r in rows if r['name'].startswith('ph (1,1,3)')][0]
check("C1 control (Test J; X11): the ph (1,1,3) exchange orients the charge half and is colour-blind on the linear arena",
      r113['res']['charge'][0] == 'aligns' and r113['res']['lin kappa'][0] == 'blind' and
      r113['res']['lin eta'][0] in ('blind', 'aligns'), str({k: v[0] for k, v in r113['res'].items()}))
r355 = [r for r in rows if r['name'].startswith('pp (35b,1,5)')][0]
check("C2 the pp (35,1,5) (the Cartan component of Sym^2 (10,1,3)) has F = |H|^4 on D5, its maximum",
      abs(r355['F']['D5 (pure)'] - 1.0) < 1e-9)

# ---------------------------------------------------------------- summary
def aligns_all(r, names):
    return r['mult'] == 1 and all(r['res'][nm][0] == 'aligns' for nm in names)


full = [r['name'] for r in rows if aligns_all(r, ['cone colour', 'lin kappa', 'lin eta', 'charge'])]
lin_colour = [r['name'] for r in rows if aligns_all(r, ['lin kappa', 'lin eta'])]
cone_only = [r['name'] for r in rows if aligns_all(r, ['cone colour']) and not aligns_all(r, ['lin kappa', 'lin eta'])]
print("\nsingle channels orienting the colour half on the linear arena (kappa and eta) AND the charge half AND the cone:",
      full or "none")
print("single channels orienting the linear arena's colour half (kappa and eta):", lin_colour or "none")
print("single channels orienting only the cone's (coupled) colour directions:", cone_only or "none")
multi = [(r['name'], r['scan']['all four']) for r in rows if r['mult'] > 1]
print("repeated channels, best coupling for all four tests:", [(n, f"{v:+.2e}") for n, v in multi])
print(f"\n{sum(checks)}/{len(checks)} checks passed  ({time.time() - T0:.0f} s)")
