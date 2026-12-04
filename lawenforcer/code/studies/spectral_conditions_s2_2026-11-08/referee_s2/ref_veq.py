"""ref_veq.py -- referee recomputation of the reading V-EQ and of the post-hoc real variant (own code; no s2_lib).
Part 1: 14 orbits, A = commutant of D_M(H) in A_PS (= first-order equalizer, F5, checked in ref_k0);
        draws: S2's Y-SM draws 0-2 and the referee's own draws 0-2; f = 0.1, 0.7, 5.0 for D5, CB, CB(1/2), f = 0.7 else.
        complex Hodge (structure from the centre + direct commutant), second order, real closure dim_R.
Part 2: is Cl(CB) = Cl(D5) = DDS's B = C + M3(C) + M4(C) + M4(C) (as complex subspaces)? two draws.
Part 3: CB's missing real direction: the real orthogonal complement of Cl_R inside Cl, and its overlap with i P.
Part 4: the antiparticle image of A_EQ (real algebra), and the antiparticle block of [D_Y, A_EQ].
Usage (from referee_s2/): python ref_veq.py > ref_veq_run1_output.txt
"""
import sys, time, json
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R

T0 = time.time()
say = lambda *a: print(*a, flush=True)
say('ref_veq started (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
n = R.N1
O = R.orbits14()
AEQ = {k: R.commutant_in_A(R.majorana_L(H / np.linalg.norm(H)), R.A_PS) for k, H in O.items()}
DRAWS = [('s2', k, R.ysm_draw_s2(k)) for k in range(3)] + [('ref', k, R.ysm_draw_ref(k)) for k in range(3)]
out = []
say('\n== Part 1: V-EQ, complex and real Hodge ==')
for name, H in O.items():
    fs = (0.1, 0.7, 5.0) if name in ('D5', 'CB', 'CB(1/2)') else (0.7,)
    tally = {}
    for f in fs:
        for (src, k, yk) in DRAWS:
            D = R.D_full(H, f, yk)
            h = R.hodge_ref(D, AEQ[name], rng=np.random.default_rng(1000 + k))
            Qr, inf = R.real_closure(h['gens'], n)
            dR = Qr.shape[0]
            real_holds = h['holds'] and dR == 2 * h['dimCl']
            key = (h['dimClp'], h['dimCl'], h['dimClp_direct'], dR, h['holds'], real_holds, h['bprime'] < 1e-9,
                   h['r2'] < 1e-9 or h['r2abs'] < 1e-20)
            tally[key] = tally.get(key, 0) + 1
            out.append(dict(orbit=name, f=f, src=src, draw=k, dimClp=h['dimClp'], dimCl=h['dimCl'],
                            dimClp_direct=h['dimClp_direct'], dimR=dR, complex_a=h['holds'], real_a=real_holds,
                            bprime=h['bprime'], r1=h['r1'], r2=h['r2'], ok=h['ok'],
                            gap_cl=h['gap_closure'], gap_real=inf, gap_comm=h['gap_comm']))
    for key, cnt in tally.items():
        say('  %-11s (dim Cl\', dim Cl, dim Cl\' direct, dim_R Cl_R) = (%d, %d, %d, %d) complex (a) %s real (a) %s '
            '(b\') %s (b) %s : %d cases' % ((name,) + key + (cnt,)))
say('  worst gaps: closure acc_min %.2e rej_max %.2e ; real acc_min %.2e rej_max %.2e ; commutant gap min %.1e' % (
    min(x['gap_cl']['acc_min'] for x in out), max(x['gap_cl']['rej_max'] for x in out),
    min(x['gap_real']['acc_min'] for x in out), max(x['gap_real']['rej_max'] for x in out),
    min(x['gap_comm'] for x in out)))
say('  time %.0f s' % (time.time() - T0))

# ---------------------------------------------------------------------------------------------------- Part 2
say('\n== Part 2: Cl(D5), Cl(CB), Cl(CB(1/2)) and DDS\'s B ==')
# DDS's B (their eq. (12)-(13)) in the record's basis
Bm = []
Bm.append(R.P_lep_anti)                                                       # C on the lepton antiparticles
for c in range(3):
    for d in range(3):                                                        # M3(C) on quark antiparticles (x) 1_weak
        Bm.append(sum(np.outer(R.Jv(st(c, w)), R.Jv(st(d, w)).conj()) for st in (R.psiL, R.psiR) for w in range(2)))
lep = [R.psiL(3, 0), R.psiL(3, 1), R.psiR(3, 0), R.psiR(3, 1)]
for u in lep:
    for v in lep:                                                             # M4(C) on lepton particles
        Bm.append(np.outer(u, v.conj()))
for i_ in range(4):
    for j_ in range(4):                                                       # M4(C) on quark particles (x) 1_3
        def q(c, idx):
            return [R.psiL(c, 0), R.psiL(c, 1), R.psiR(c, 0), R.psiR(c, 1)][idx]
        Bm.append(sum(np.outer(q(c, i_), q(c, j_).conj()) for c in range(3)))
QB = np.array([b.ravel() for b in Bm])
u, s, vt = np.linalg.svd(QB, full_matrices=False)
QB = vt[:int(np.sum(s > 1e-10 * s[0]))]
say('  dim_C B = %d' % QB.shape[0])
for (src, k, yk) in (DRAWS[0], DRAWS[3]):
    Qs = {}
    for name in ('D5', 'CB', 'CB(1/2)'):
        D = R.D_full(O[name], 0.7, yk)
        h = R.hodge_ref(D, AEQ[name])
        Qs[name] = h['Q']
    for a_, b_ in (('D5', 'CB'), ('D5', 'CB(1/2)')):
        r, d1, d2 = R.same_complex_span(Qs[a_], Qs[b_])
        say('  draw %s %d: rank[Cl(%s); Cl(%s)] = %d (dims %d, %d) -> equal: %s' % (src, k, a_, b_, r, d1, d2,
                                                                                    r == d1 == d2))
    for name in Qs:
        r, d1, d2 = R.same_complex_span(Qs[name], QB)
        say('  draw %s %d: rank[Cl(%s); B] = %d (dims %d, %d) -> Cl = B: %s' % (src, k, name, r, d1, d2, r == d1 == d2))

# ---------------------------------------------------------------------------------------------------- Part 3
say('\n== Part 3: where the real algebra falls short (draw s2 0, f = 0.7) ==')
for name in ('D5', 'CB', 'CB(1/2)'):
    D = R.D_full(O[name], 0.7, DRAWS[0][2])
    h = R.hodge_ref(D, AEQ[name])
    Qr, inf = R.real_closure(h['gens'], n)
    # Cl as a real space: rows of vr(q), vr(i q)
    QcR = np.array([R.vr(qq.reshape(n, n)) for qq in h['Q']] + [R.vr(1j * qq.reshape(n, n)) for qq in h['Q']])
    u, s, vt = np.linalg.svd(QcR, full_matrices=False)
    QcR = vt[:int(np.sum(s > 1e-10 * s[0]))]
    # orthogonal complement of Cl_R inside Cl
    Proj = QcR - (QcR @ Qr.T) @ Qr
    u, s, vt = np.linalg.svd(Proj, full_matrices=False)
    kdef = int(np.sum(s > 1e-6))
    msg = '  %-8s dim_R Cl = %d, dim_R Cl_R = %d, complement dim %d' % (name, QcR.shape[0], Qr.shape[0], kdef)
    iP = 1j * R.P_lep_anti
    msg += ' ; dist(P_lep_anti, Cl_R) %.1e, dist(i P_lep_anti, Cl_R) %.1e, dist(i 1, Cl_R) %.1e, dist(i P_part, Cl_R) %.1e' % (
        R.dist_to_span_real(R.P_lep_anti, Qr), R.dist_to_span_real(iP, Qr), R.dist_to_span_real(1j * np.eye(n), Qr),
        R.dist_to_span_real(1j * R.P_part, Qr))
    say(msg)
    if kdef:
        X = R.unvr(vt[0], n)
        ov = abs(np.real(np.vdot(R.vr(X), R.vr(iP)))) / (np.linalg.norm(R.vr(iP)))
        say('           the missing direction X (unit): |<X, iP/|iP|>| = %.12f ; |X - P_la X P_la| = %.1e' % (
            ov, np.linalg.norm(X - R.P_lep_anti @ X @ R.P_lep_anti)))

# ---------------------------------------------------------------------------------------------------- Part 4
say('\n== Part 4: antiparticle images ==')
for name in ('D5', 'CB', 'CB(1/2)', 'E', 'T(23)', 'T(01)'):
    A = AEQ[name]
    imgs = [R.P_anti @ a @ R.P_anti for a in A]
    Qa, _ = R.real_closure(imgs, n)
    Qac, _ = R.complex_closure(imgs, n)
    worst = 0.0
    for yk in (DRAWS[0][2], DRAWS[3][2]):
        DY = R.dirac_E(*yk)
        worst = max(worst, max(np.linalg.norm(R.P_anti @ (DY @ a - a @ DY) @ R.P_anti) for a in A))
    # the closures are unital (they add 1 = P_anti + P_part), so subtract the R P_part (C P_part) direction
    say('  %-8s real algebra of P_anti A_EQ P_anti: dim_R %d (its complex span: dim_C %d; i P_anti inside: %s) ; '
        'max |P_anti [D_Y, a] P_anti| over A_EQ = %.1e' % (name, Qa.shape[0] - 1, Qac.shape[0] - 1,
                                                           R.dist_to_span_real(1j * R.P_anti, Qa) < 1e-8, worst))
json.dump(out, open('ref_veq_part1.json', 'w'), indent=0, default=float)
say('\ndone %.0f s ; finished (UTC) %s' % (time.time() - T0, time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())))
