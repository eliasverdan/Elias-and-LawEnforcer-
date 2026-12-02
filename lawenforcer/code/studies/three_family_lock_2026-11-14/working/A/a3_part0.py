"""a3_part0.py -- Test L3F, Agent A, A3 preliminaries.
 (i)   Takagi values of the three-family D5 vacuum H = w kron(outer(z,z), F) and of the family-factorised uniform
       spread w kron(1_8/sqrt8, F), for the brief's three F and a rotated (non-diagonal) seesaw.
 (ii)  invariance of the Takagi values and of V under family rotations H -> (1_8 (x) U) H (1_8 (x) U)^T.
 (iii) V(H_D5) - V(H_fact) from the 24 matrix Takagi values = sum of the three one-family lock differences.
 (iv)  three-family lem:density: at phi = 0, spec D_E^2 = Takagi^2 twice + 48 zeros; control with Dirac blocks on.
 (v)   per-family norms are basis-dependent for non-diagonal F: original-basis diagonal blocks vs F's Takagi basis vs
       the basis-independent family marginal tr_slot(H^dag H)."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import l3f_lib as L

out_lines = []; res = {}


def P(*a):
    s = " ".join(str(x) for x in a); print(s); out_lines.append(s)


def marginal_family(H):
    """tr over the 8 slots of H^dag H (index slot*3 + family) -> 3x3."""
    A = H.conj().T @ H
    A4 = A.reshape(8, 3, 8, 3)
    return np.einsum('ifig->fg', A4)


rng = np.random.default_rng(51114)
cuts = [L.Cutoff([L.DampOsc(1, 1, 3)], "e^-u cos3u"), L.Cutoff([L.Exp(2, 2), L.Exp(-1, 1)], "2e^-2u-e^-u"),
        L.Cutoff([L.Bump(20, .1, .14), L.Bump(-1, .425, .17)], "20bump-bump")]
P("=" * 110); P("(i)-(iii) Takagi values, family rotations, V from matrices"); P("=" * 110)
rows = []
for name, F in L.F_matrices():
    s = L.takagi_vals(F)
    for w in [0.3, 1.0]:
        tD = L.takagi_vals(L.H_D5(F, w)); tS = L.takagi_vals(L.H_fact(F, w))
        predD = np.r_[w * s, np.zeros(21)]
        predS = np.sort(np.repeat(w * s / math.sqrt(8), 8))[::-1]
        devD = np.max(np.abs(tD - predD)) / tD[0]; devS = np.max(np.abs(tS - predS)) / tS[0]
        rot = 0.0; dVrot = 0.0
        for _ in range(5):
            U = L.haar_unitary(rng, 3); W = np.kron(np.eye(8), U)
            HD2 = W @ L.H_D5(F, w) @ W.T; HS2 = W @ L.H_fact(F, w) @ W.T
            rot = max(rot, np.max(np.abs(L.takagi_vals(HD2) - tD)) / tD[0], np.max(np.abs(L.takagi_vals(HS2) - tS)) / tS[0])
            for C in cuts:
                v1 = L.V_t(C, tD ** 2) - L.V_t(C, tS ** 2)
                v2 = L.V_t(C, L.takagi_vals(HD2) ** 2) - L.V_t(C, L.takagi_vals(HS2) ** 2)
                dVrot = max(dVrot, abs(v1 - v2) / max(abs(v1), 1e-300))
        # (iii) matrix V difference vs sum of one-family lock differences
        Ms = (w * s) ** 2
        dev3 = 0.0
        for C in cuts:
            vmat = L.V_t(C, tD ** 2) - L.V_t(C, tS ** 2)
            vsum = sum(L.dV_kernel(C, np.r_[M, np.zeros(7)], np.full(8, M / 8)) for M in Ms)
            dev3 = max(dev3, abs(vmat - vsum) / max(abs(vsum), 1e-300))
        rows.append(dict(F=name, w=w, takagi_F=s.tolist(), devD5=devD, devFact=devS, rot_dev=rot, dV_rot_dev=dVrot, dev_sum=dev3))
        P("%-40s w=%.1f Takagi(F)=(%.3g,%.3g,%.3g): D5 dev %.1e, fact dev %.1e; rotations: Takagi dev %.1e, V dev %.1e; V(mat) vs sum of 1-family locks %.1e"
          % (name, w, s[0], s[1], s[2], devD, devS, rot, dVrot, dev3))
res["takagi_rotation"] = rows

P(""); P("=" * 110); P("(iv) three-family lem:density: spec D_E^2 at phi = 0"); P("=" * 110)
worst = 0.0
Hs = []
for _ in range(10):
    Hr = rng.normal(size=(24, 24)) + 1j * rng.normal(size=(24, 24)); Hs.append(Hr + Hr.T)
for name, F in L.F_matrices():
    Hs.append(L.H_D5(F, 0.7)); Hs.append(L.H_fact(F, 0.7))
for H in Hs:
    ev = np.sort(np.linalg.eigvalsh(L.DE3(H)) ** 2)
    sg = L.takagi_vals(H)
    pred = np.sort(np.concatenate([sg ** 2, sg ** 2, np.zeros(48)]))
    worst = max(worst, np.max(np.abs(ev - pred)) / pred.max())
Phi = [0.3 * (rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))) for _ in range(4)]
H = Hs[0]
ev = np.sort(np.linalg.eigvalsh(L.DE3(H, Phi)) ** 2); sg = L.takagi_vals(H)
pred = np.sort(np.concatenate([sg ** 2, sg ** 2, np.zeros(48)]))
ctrl = np.max(np.abs(ev - pred)) / pred.max()
tr_dev = abs(np.trace(L.DE3(H, Phi) @ L.DE3(H, Phi)).real - 2 * sum(np.trace(p @ p.conj().T).real for p in Phi) * 2
             - 2 * np.trace(H @ H.conj().T).real)
P("phi = 0: max rel dev over %d matrices (10 random, D5 and fact for 4 F) = %.1e ; control with Dirac blocks on: %.1e (must be O(1e-2..1))"
  % (len(Hs), worst, ctrl))
P("Tr D_E^2 = 4 sum_I ||Phi_I||^2 + 2 ||H||^2 with Dirac blocks on: dev %.1e (equal-norm comparisons keep Tr fixed)" % tr_dev)
res["density"] = dict(worst=worst, control=ctrl, trace_dev=tr_dev)

P(""); P("=" * 110); P("(v) per-family norms: original basis vs F's Takagi basis vs family marginal (D5, w = 1)"); P("=" * 110)
rows = []
for name, F in L.F_matrices():
    H = L.H_D5(F, 1.0)
    blocks = [np.linalg.norm(H.reshape(8, 3, 8, 3)[:, f, :, f]) ** 2 for f in range(3)]
    offd = sum(np.linalg.norm(H.reshape(8, 3, 8, 3)[:, f, :, g]) ** 2 for f in range(3) for g in range(3) if f != g)
    marg = np.sort(np.linalg.eigvalsh(marginal_family(H)))[::-1]
    s = L.takagi_vals(F)
    P("%-40s diag-block norms (orig. basis) %s, off-diag weight %.3g; Takagi-basis norms %s; marginal spectrum %s"
      % (name, np.round(blocks, 5), offd, np.round(s ** 2, 5), np.round(marg, 5)))
    rows.append(dict(F=name, diag_blocks=blocks, offdiag=offd, takagi_norms=(s ** 2).tolist(), marginal=marg.tolist()))
res["per_family_norms"] = rows
(HERE / "a3_part0_output.txt").write_text("\n".join(out_lines) + "\n", encoding="utf-8")
(HERE / "a3_part0.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
