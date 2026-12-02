"""Two-region boundary calculation -- orchestrator's referee checks (run after the three compute agents; the
workflow referee agent was lost to a usage cut-off).

(A) Independent algebraic check of the symmetry theorem behind the T2 failure (modes 3.1, xcheck 3.4, galerkin 1.8):
    V(U) = diag(U_16, conj(U_16)) with U_16 = T_L U T_L^T + T_R U T_R^T (U in U(8) acting on colour x slot, the same on
    the L and R slots) commutes with J_F and gamma_F, maps D_E(0,H) to D_E(0, U H U^T), fixes P_b for all U(8) and
    P_a, P_c for U in O(8).  Since V is x-independent it commutes with -i sigma_x d_x (x) 1, so W is invariant.
(B) INFORMATIVE, beyond the frozen protocol: a generic full-rank Majorana outside P_g = D_E(0, H_out) (distinct
    Takagi values, so no enlarged U(8)/O(8) symmetry).  Does W then prefer product (SM-type) lines over entangled
    ones independently of H_out, or does it hand H_out's orientation to the inside (vacuum transfer)?
Uses the exact matrix engine of scripts/two_region_modes_lib.py (validated by C1-C4 in the modes/xcheck reports).
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "_deps"))
sys.path.insert(0, HERE)
import numpy as np


def main():
    import two_region_modes_lib as L
    bc = L.bc
    print("provenance:", L.provenance(os.path.abspath(__file__), os.path.join(HERE, "two_region_modes_lib.py")))
    rng = np.random.default_rng(20260923)

    # ---------------- (A) symmetry theorem, algebra ----------------
    TL = np.zeros((16, 8), complex); TR = np.zeros((16, 8), complex)
    for i in range(4):
        for a in range(2):
            TL[4*i + a, 2*i + a] = 1
            TR[4*i + 2 + a, 2*i + a] = 1
    assert np.allclose(TR, bc.T)

    def V_of(U):
        U16 = TL @ U @ TL.T + TR @ U @ TR.T
        return np.block([[U16, np.zeros((16, 16))], [np.zeros((16, 16)), U16.conj()]])

    def haar(n):
        Z = (rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)))/np.sqrt(2)
        Q, R = np.linalg.qr(Z); return Q @ np.diag(np.diag(R)/np.abs(np.diag(R)))
    def orth(n):
        Q, R = np.linalg.qr(rng.normal(size=(n, n))); return Q @ np.diag(np.sign(np.diag(R)))

    print("\n(A) symmetry theorem (max abs residuals over 5 random draws)")
    res = {k: 0.0 for k in ("J_F", "gamma_F", "D_E(0,H) -> D_E(0,UHU^T)", "P_b under U(8)", "P_a under O(8)",
                             "P_c under O(8)", "P_a under U(8) [control, should be O(1)]")}
    for _ in range(5):
        U = haar(8); O = orth(8)
        H = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); H = H + H.T
        V = V_of(U); VO = V_of(O)
        res["J_F"] = max(res["J_F"], np.abs(V @ bc.PSWAP - bc.PSWAP @ V.conj()).max())  # V J = J V  <=> V PSWAP = PSWAP conj(V)
        res["gamma_F"] = max(res["gamma_F"], np.abs(V @ bc.GAMMA_F - bc.GAMMA_F @ V).max())
        lhs = V @ bc.DE(np.zeros((2, 2)), H) @ V.conj().T
        res["D_E(0,H) -> D_E(0,UHU^T)"] = max(res["D_E(0,H) -> D_E(0,UHU^T)"], np.abs(lhs - bc.DE(np.zeros((2, 2)), U @ H @ U.T)).max())
        res["P_b under U(8)"] = max(res["P_b under U(8)"], np.abs(V @ L.P_b @ V.conj().T - L.P_b).max())
        res["P_a under O(8)"] = max(res["P_a under O(8)"], np.abs(VO @ L.P_a @ VO.conj().T - L.P_a).max())
        res["P_c under O(8)"] = max(res["P_c under O(8)"], np.abs(VO @ L.P_c @ VO.conj().T - L.P_c).max())
        res["P_a under U(8) [control, should be O(1)]"] = max(res["P_a under U(8) [control, should be O(1)]"], np.abs(V @ L.P_a @ V.conj().T - L.P_a).max())
    for k, v in res.items():
        print(f"   {k:45s} {v:.2e}")
    # a U(8) (resp. O(8)) element mapping the product nu_R line to an entangled line exists (transitivity on unit vectors)
    e = np.zeros(8, complex); e[6] = 1.0          # 2i+a with i = 3 (lepton colour), a = 0 : nu_R (b_common cone_X X[3,0])
    w = np.zeros(8, complex); w[6] = w[1] = 1/np.sqrt(2)   # real entangled (lepton,up) + (colour 0, down)
    print("   product line index 6 = (colour 3, slot 0) = nu_R; entangled test vector (e6+e1)/sqrt2 (O(8)-conjugate to e6)")

    # ---------------- (B) generic outside: informative ----------------
    print("\n(B) INFORMATIVE: generic full-rank Majorana outside H_out (distinct Takagi values), M = infinity bag and M = 10 (O1), heat, t = 1, N = Tr D_in^2 = 2")
    N = 2.0; t = 1.0

    def seg(c, r):
        return np.kron(c, r)          # index 2i+a  <->  kron(colour, slot)
    def line(v):
        v = v/np.linalg.norm(v); return L.normalise(np.outer(v, v), N)
    def rand_unit(n):
        z = rng.normal(size=n) + 1j*rng.normal(size=n); return z/np.linalg.norm(z)

    for trial in range(3):
        A = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); Hout = A @ A.T     # generic complex symmetric
        # Takagi: Hout = Q diag(s) Q^T
        Uh, s, Vh = np.linalg.svd(Hout)
        Hout = Hout/np.max(s)
        Uh, s, Vh = np.linalg.svd(Hout)
        # leading Takagi vector: column of Q with Hout = Q S Q^T; for symmetric Hout, Q = Uh * phase
        ph = np.sqrt((Uh.conj().T @ Hout @ Uh.conj()).diagonal()/s)
        Q = Uh @ np.diag(ph)
        assert np.allclose(Q @ np.diag(s) @ Q.T, Hout, atol=1e-8)
        Pg = bc.DE(np.zeros((2, 2)), Hout)
        cands = {}
        cands["SM product nu_R (fixed frame)"] = line(e)
        # run2 used Q[:,0].conj(), which is NOT aligned: the Josephson term Re Tr(conj(H_out) w w^T) = w^T conj(H_out) w
        # is maximised by w = Q[:,0] (H_out = Q S Q^T).  run3 uses Q[:,0].
        cands["aligned: leading Takagi vector of H_out (generically entangled)"] = line(Q[:, 0])
        # best of random product lines and random entangled lines
        prods = [line(seg(rand_unit(4), rand_unit(2))) for _ in range(12)]
        ents = [line(rand_unit(8)) for _ in range(12)]
        def W(H, M):
            Din = L.D_in_of(H)
            if M == np.inf:
                IB, _ = L.interface_moments(Din, None, t, 'heat', bag_P=Pg)
            else:
                IB, _ = L.interface_moments(Din, Din + M*Pg, t, 'heat')
            return np.trace(IB).real
        # run1 used M = inf via the bag routine, which requires an invertible P; a Majorana-only outside leaves the
        # L sector ungapped, so run2 uses finite M only (O1).
        for M in (10.0, 30.0):
            vals = {k: W(H, M) for k, H in cands.items()}
            wp = [W(H, M) for H in prods]; we = [W(H, M) for H in ents]
            print(f"   trial {trial}, M = {M}: Takagi values of H_out = {np.round(s, 3)}")
            for k, v in vals.items():
                print(f"      {k:62s} W = {v:+.6f}")
            print(f"      random product lines (12):   min {min(wp):+.6f}  mean {np.mean(wp):+.6f}  max {max(wp):+.6f}")
            print(f"      random entangled lines (12): min {min(we):+.6f}  mean {np.mean(we):+.6f}  max {max(we):+.6f}")
            # Schmidt rank of the aligned vector
            v0 = Q[:, 0]; sv = np.linalg.svd(v0.reshape(4, 2), compute_uv=False)
            print(f"      aligned vector Schmidt values (colour x slot): {np.round(sv/np.linalg.norm(sv), 4)}")
            if M == 10.0 and trial < 2:
                # short local search over unit w (16 real parameters), started from the aligned vector and from the
                # best random product line: where does the rank-one minimiser go, and is it a product (Schmidt rank 1)?
                from scipy.optimize import minimize
                def Wline(p):
                    v = p[:8] + 1j*p[8:]; return W(line(v), M)
                for label, v_start in (("from aligned", Q[:, 0]), ("from best random product", None)):
                    if v_start is None:
                        Hb = prods[int(np.argmin(wp))]
                        ev, evec = np.linalg.eigh(Hb @ Hb.conj().T); u = evec[:, -1]
                        ph0 = np.sqrt((u.conj() @ Hb @ u.conj())/abs(u.conj() @ Hb @ u.conj())); v_start = u*ph0
                    p0 = np.concatenate([v_start.real, v_start.imag])
                    r = minimize(Wline, p0, method="Powell", options={"maxfev": 150, "xtol": 1e-3, "ftol": 1e-7})
                    vopt = r.x[:8] + 1j*r.x[8:]; vopt = vopt/np.linalg.norm(vopt)
                    svo = np.linalg.svd(vopt.reshape(4, 2), compute_uv=False)
                    ov = abs(np.vdot(Q[:, 0], vopt))
                    print(f"      local search {label:26s}: W = {r.fun:+.6f} (nfev {r.nfev}); Schmidt values {np.round(svo, 4)}; |<aligned, w_opt>| = {ov:.4f}")


if __name__ == "__main__":
    main()
