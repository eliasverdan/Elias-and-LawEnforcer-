"""a3r_marginal.py -- Test L3F, Agent A, DV3: the basis-independent reading of "per-family norms".
Explicit 24x24 complex symmetric H (index slot*3 + family, F's Takagi basis) whose family marginal tr_slot(H^dag H)
has the D5 spectrum (M_1, M_2, M_3), but whose Takagi vectors differ from m_SM:
  R1 rank-one entangled  H = v v^T, v = sum_i s_i e_{slot_i} (x) e_i          -> m = (M_tot, 0^23)
  R2 merge               H = sum_k sqrt(lam_k) psi_k psi_k^T, psi_1 entangled over families 1,2 -> m = (M_1+M_2, M_3, 0^22)
  R3 transpose-type      psi_k = e_{slot_k} (x) y_k, y_k non-orthogonal unit vectors (Schur-Horn) -> m majorised by m_SM
  R0 D5 itself
For three cutoffs that are ghost-free on [0, 4 M_1] (positive and sign-changing) and the three F: sign of
V(m_SM) - V(H), tail domination, majorisation.  Output: a3r_marginal_output.txt, a3r_marginal.json."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import l3f_lib as L
import a3_common as A

out_lines = []; res = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s); out_lines.append(s)


def marginal(H):
    Am = H.conj().T @ H
    return np.einsum('ifig->fg', Am.reshape(8, 3, 8, 3))


def e(slot, fam):
    v = np.zeros(24); v[slot * 3 + fam] = 1.0; return v


def H_from(psis, lams):
    H = np.zeros((24, 24), complex)
    for p, l in zip(psis, lams):
        H += math.sqrt(l) * np.outer(p, p)
    return H


def constructions(Ms):
    M1, M2, M3 = Ms; Mt = Ms.sum()
    out = {}
    out["R0 D5"] = H_from([e(6, 0), e(6, 1), e(6, 2)], [M1, M2, M3])   # = sum_i sqrt(M_i) (z z^T) (x) e_i e_i^T
    # R1: v = sum_i s_i e(slot_i, i), |v|^4 = Mt, |v|^2 s_i^2 = M_i
    nv2 = math.sqrt(Mt)
    v = sum(math.sqrt(M / nv2) * e(sl, i) for i, (M, sl) in enumerate(zip(Ms, (6, 0, 2))))
    out["R1 rank-one entangled"] = np.outer(v, v)
    # R2: psi_1 = (sqrt M1 e(6,0) + sqrt M2 e(0,1))/sqrt(M1+M2), psi_2 = e(2,2)
    p1 = (math.sqrt(M1) * e(6, 0) + math.sqrt(M2) * e(0, 1)) / math.sqrt(M1 + M2)
    out["R2 merge 1+2 (entangled)"] = H_from([p1, e(2, 2)], [M1 + M2, M3])
    # R3: Schur-Horn: lam = diag(Q^T diag(M) Q), y_k = columns ... marginal sum_k lam_k y_k y_k^T = diag(M)
    th = 0.7
    c, s = math.cos(th), math.sin(th)
    Q = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]]) @ np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    G = np.diag(np.sqrt(Ms)) @ Q                     # G G^T = diag(M); columns g_k, |g_k|^2 = lam_k
    lam = np.sum(G ** 2, axis=0)
    psis = []
    for k, sl in enumerate((6, 0, 2)):
        y = G[:, k] / math.sqrt(lam[k])
        psis.append(sum(y[f] * e(sl, f) for f in range(3)))
    out["R3 transpose-type (slot-spread)"] = H_from(psis, lam)
    return out


cuts = [c for c in A.named_cutoffs() if c.label[:3] in ("N01", "N02", "N19", "N22", "N12", "N05")]
for fname, F in L.F_matrices()[:3]:
    for M1 in (0.1, 1.0):
        Ms = A.family_norms(F, M1); mSM = np.r_[Ms, np.zeros(21)]
        P("-- %s, M_1 = %g, per-family norms %s" % (fname, M1, np.round(Ms, 6).tolist()))
        for lab, H in constructions(Ms).items():
            assert np.allclose(H, H.T)
            marg = np.sort(np.linalg.eigvalsh(marginal(H)))[::-1]
            m = L.takagi_vals(H) ** 2
            td = L.tail_dominated(m, mSM); mj = L.majorises(m, mSM); mjd = L.majorises(mSM, m)
            line = []
            for C in cuts:
                qs, ps = A.pi_grid(C, 4 * Ms[0])
                pm, _ = A.min_on(qs, ps, 4 * Ms[0], C)
                st, _ = A.ghost_status(pm, float(ps[0]))
                d = L.V_t(C, mSM) - L.V_t(C, m)
                line.append("%s:%s%+.2e" % (C.label[:3], "" if st == "ghost-free" else "(ghost)", d))
                res.append(dict(F=fname, M1=M1, H=lab, cut=C.label, status=st, d=d, tail=td, maj=mj, majd=mjd,
                                marg_dev=float(np.max(np.abs(marg - Ms)) / Ms[0]), m=np.round(m[:4] / Ms.sum(), 6).tolist()))
            P("   %-32s marginal dev %.1e ; Takagi m/M_tot %s ; tail-dom %s, m' > m_SM %s, m' < m_SM %s"
              % (lab, np.max(np.abs(marg - Ms)) / Ms[0], np.round(m[:4] / Ms.sum(), 4).tolist(), td, mj, mjd))
            P("      V(m_SM) - V(H): %s" % "  ".join(line))
gfpref = [r for r in res if r["status"] == "ghost-free" and r["d"] < -1e-12 * abs(r["d"] + 1e-300)]
P("")
P("ghost-free pairs with m_SM preferred over a same-MARGINAL configuration: %d ; tail-dominated among them: %d ; their H types: %s"
  % (len(gfpref), sum(r["tail"] for r in gfpref), sorted(set(r["H"] for r in gfpref))))
(HERE / "a3r_marginal_output.txt").write_text("\n".join(out_lines) + "\n", encoding="utf-8")
(HERE / "a3r_marginal.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
