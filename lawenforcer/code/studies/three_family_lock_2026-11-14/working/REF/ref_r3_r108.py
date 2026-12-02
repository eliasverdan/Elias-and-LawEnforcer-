"""ref_r3_r108.py -- REFEREE, Test L3F: the two cases Agent A lists against its reading (task 3), with own code.
 (R3)  quasi-degenerate F, M_1 = 1, cutoff e^-u cos 2u: build an explicit 24 x 24 'slot-spread' H (three slots, a
       rank-one family matrix per slot) whose family marginal tr_slot(H^dag H) has D5's spectrum (M_1, M_2, M_3);
       compare V with D5; show that the same Takagi spectrum is carried by a D5-type product zz^T (x) F' with a
       more democratic F' (so V cannot tell R3 from 'D5 with another F'); scan the democratisation; check that
       m'_fact lies in the marginal class (D5 is not that class's minimum either); R1 (rank-one entangled).
 (R108) quasi-degenerate F, M_1 = 1, cutoff (1-u/.3618)^3_+ - .6514 bump(1.373,.2196) (A's rounded parameters):
       the fixed-total-norm minimum, its windows W1 = [0,4M_1] and W2 = [0,4 a_1], corollary (d).
 (LOC) local statement: for ghost-free cutoffs int_0^{M_i} f > 0, so D5 is not even a local minimum of the
       per-family class (first-order variation -delta int_0^{M_i} f).
Output: ref_r3_r108_output.txt"""
import sys, math, time
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R
import ref_cutoffs as RC

out = []
def P(s=""):
    print(s, flush=True); out.append(s)

t0 = time.time()
P("ref_r3_r108.py -- referee checks of R3 and R108 (Test L3F); %s" % time.strftime("%Y-%m-%d %H:%M"))
F = R.QDEG
M1 = 1.0
Ms = R.mSM(F, M1)
Mt = Ms.sum()
mSM = R.pad(Ms)
w = math.sqrt(M1) / R.takagi(F)[0]
P("quasi-degenerate F = diag(0.8,0.9,1), M_1 = 1: (M_1,M_2,M_3) = %s, M_tot = %.4f" % (np.array2string(Ms, precision=4), Mt))
named = {c.name[:3]: c for c in RC.named()}

# ------------------------------------------------------------------------------------------------ R3
P("")
P("=" * 110)
P("(R3) slot-spread configuration with D5's family marginal")


def orthostochastic_frame(M, m, seed=0):
    """real orthogonal O with sum_i M_i O_ia^2 = m_a (exists iff m is majorised by M; Horn). Least squares over
    Euler angles, many starts."""
    rng = np.random.default_rng(seed)
    def rot(a, b, c):
        def Rz(t):
            return np.array([[math.cos(t), -math.sin(t), 0], [math.sin(t), math.cos(t), 0], [0, 0, 1]])
        def Ry(t):
            return np.array([[math.cos(t), 0, math.sin(t)], [0, 1, 0], [-math.sin(t), 0, math.cos(t)]])
        return Rz(a) @ Ry(b) @ Rz(c)
    best = (np.inf, None)
    for _ in range(400):
        x = rng.uniform(0, 2 * math.pi, 3)
        for it in range(200):
            O = rot(*x)
            r = (np.asarray(M) @ (O ** 2)) - m
            val = float(r @ r)
            if val < 1e-30:
                break
            # numerical gradient step (Gauss-Newton)
            J = np.zeros((3, 3))
            for k in range(3):
                dx = np.zeros(3); dx[k] = 1e-7
                J[:, k] = ((np.asarray(M) @ (rot(*(x + dx)) ** 2)) - m - r) / 1e-7
            step = np.linalg.lstsq(J, -r, rcond=None)[0]
            x = x + step
        if val < best[0]:
            best = (val, rot(*x))
        if best[0] < 1e-28:
            break
    return best[1], best[0]


m_r3 = np.array([0.375978, 0.320643, 0.303379])
m_r3 = m_r3 / m_r3.sum() * Mt
P("   target Takagi m-values (A's R3, renormalised): %s ; majorised by (M_i): %s"
  % (np.array2string(m_r3, precision=5), R.majorises(Ms, m_r3)))
O, res = orthostochastic_frame(Ms, m_r3)
G = np.diag(np.sqrt(Ms)) @ O @ np.diag(1 / np.sqrt(m_r3))          # columns g_a, unit norm
P("   frame found: residual %.1e ; column norms %s" % (res, np.array2string(np.linalg.norm(G, axis=0), precision=12)))
slots = [6, 7, 0]           # three orthonormal slots (nu_R, e_R, one quark slot) -- any three
H_r3 = np.zeros((24, 24), complex)
for a in range(3):
    z = np.zeros(8); z[slots[a]] = 1.0
    g = G[:, a]
    H_r3 += math.sqrt(m_r3[a]) * np.kron(np.outer(z, z), np.outer(g, g))
tk = R.takagi(H_r3) ** 2
rho_f = np.einsum('sfsg->fg', (H_r3.conj().T @ H_r3).reshape(8, 3, 8, 3))
rho_s = np.einsum('sftf->st', (H_r3.conj().T @ H_r3).reshape(8, 3, 8, 3))
P("   H_R3: symmetric %.1e ; Takagi m-values %s (dev %.1e)" % (np.abs(H_r3 - H_r3.T).max(), np.array2string(tk[:4], precision=5),
                                                                np.abs(tk[:3] - np.sort(m_r3)[::-1]).max()))
P("   family marginal spectrum %s (D5: %s) ; slot-marginal rank %d (D5: 1)"
  % (np.array2string(np.sort(np.linalg.eigvalsh(rho_f))[::-1], precision=6), np.array2string(Ms, precision=6),
     int(np.sum(np.linalg.eigvalsh(rho_s) > 1e-12))))
HD = R.H_D5(F, w)
rho_fD = np.einsum('sfsg->fg', (HD.conj().T @ HD).reshape(8, 3, 8, 3))
P("   D5 family marginal spectrum %s" % np.array2string(np.sort(np.linalg.eigvalsh(rho_fD))[::-1], precision=6))
Fp = np.diag(np.sqrt(m_r3)).astype(complex)
Hp = R.H_D5(Fp, 1.0)
P("   D5-type product zz^T (x) F', F' = diag(sqrt m_R3): Takagi m-values %s -> identical spectrum to H_R3 (dev %.1e),"
  % (np.array2string((R.takagi(Hp) ** 2)[:3], precision=5), np.abs(R.takagi(Hp) - R.takagi(H_r3)).max()))
P("   so V(H_R3) = V(zz^T (x) F') EXACTLY for every cutoff: 'D5 preferred over R3' = 'F preferred over F''.")
C = named["C04"]
d = R.dV(C, mSM, R.pad(m_r3))
pmW1, qW1 = C.min_pi(4 * Ms[0])
pmR, qR = C.min_pi(4 * m_r3.max())
P("   %s: V(m_SM) - V(R3) = %+.6e (kernel %+.6e) ; min pi_f on [0,4M_1] = %+.5e at q = %.4f ; on R3's own window %+.5e"
  % (C.name, d, R.dV_kernel(C, mSM, R.pad(m_r3)), pmW1, qW1, pmR))
P("   tail-dominated by m_SM: %s ; majorised by m_SM: %s" % (R.tail_dominated(R.pad(m_r3), mSM), R.majorises(mSM, R.pad(m_r3))))
P("   democratisation scan m(lam) = (1-lam) M + lam M_bar (all majorised by M, all reachable as slot-spreads):")
for lam in [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0]:
    mm = (1 - lam) * Ms + lam * np.full(3, Mt / 3)
    P("      lam = %.2f  m = %s  V(m_SM) - V(m(lam)) = %+.5e" % (lam, np.array2string(mm, precision=4), R.dV(C, mSM, R.pad(mm))))
# m'_fact is in the marginal class
HF = R.H_spread(F, np.eye(8) / math.sqrt(8), w)
rho_fF = np.einsum('sfsg->fg', (HF.conj().T @ HF).reshape(8, 3, 8, 3))
P("   H_fact = (w/sqrt8) 1_8 (x) F: family marginal spectrum %s (= D5's) -> m'_fact is in the MARGINAL class too;"
  % np.array2string(np.sort(np.linalg.eigvalsh(rho_fF))[::-1], precision=6))
P("   %s: V(m_SM) - V(m'_fact) = %+.6e > 0: D5 is not the minimum of the marginal class either." % (C.name, R.dV(C, mSM, R.m_fact(Ms))))
# R1: rank-one entangled
cvec = np.sqrt(Ms / math.sqrt(Mt))
u = sum(cvec[i] * np.kron(np.eye(8)[slots[i]], np.eye(3)[i]) for i in range(3))
H_r1 = np.outer(u, u).astype(complex)
rho_f1 = np.einsum('sfsg->fg', (H_r1.conj().T @ H_r1).reshape(8, 3, 8, 3))
P("   R1 = u u^T (entangled): Takagi m-values %s ; family marginal %s"
  % (np.array2string((R.takagi(H_r1) ** 2)[:2], precision=5), np.array2string(np.sort(np.linalg.eigvalsh(rho_f1))[::-1], precision=5)))
for k in ("C01", "C02", "C03"):
    Ck = named[k]
    P("      %-34s V(m_SM) - V(R1) = %+.5e (positive cutoffs: always < 0, Schur convexity)" % (Ck.name, R.dV(Ck, mSM, R.pad([Mt]))))

# ------------------------------------------------------------------------------------------------ R108
P("")
P("=" * 110)
P("(R108) fixed-total-norm minimum for A's R108 cutoff (rounded parameters), quasi-degenerate F, M_1 = 1")
C = named["C12"]
conc = R.pad([Mt])
P("   cutoff %s" % C.name)
P("   V(conc) - V(m_SM) = %+.6e ; V(m_SM) - V(m'_fact) = %+.6e ; V(conc) - V((M_tot/8)^8,0^16) = %+.6e"
  % (R.dV(C, conc, mSM), R.dV(C, mSM, R.m_fact(Ms)), R.dV(C, conc, R.pad(np.full(8, Mt / 8)))))
pm1, q1 = C.min_pi(4 * Ms[0])
pm2, q2 = C.min_pi(4 * Mt)
P("   min pi_f on W1 = [0,4M_1] = [0,4]: %+.5e at q = %.4f ; on W2 = [0,4M_tot] = [0,%.2f]: %+.5e at q = %.4f (p = %.3f Lambda)"
  % (pm1, q1, 4 * Mt, pm2, q2, math.sqrt(q2)))
qs = np.linspace(0, 4 * Mt, 1961)
ps = C.pi(qs)
neg = qs[ps < 0]
P("   pi_f < 0 on q in [%.3f, %.3f] (first ghost at p = %.3f Lambda; 2 m_R,max(D5) = 2 Lambda; 2 m_R(conc) = %.3f Lambda)"
  % (neg.min(), neg.max(), math.sqrt(neg.min()), 2 * math.sqrt(Mt)))
xs, Gg = C.Ft_grid(Mt, 2000)
v24, idx = R.dp_min(Gg, 24)
m24 = xs[np.array(idx)]
v3, idx3 = R.dp_min(Gg, 3)
P("   DP (N = 2000) total-norm minimum: value %+.6e, nonzero entries %s ; V(conc) = %+.6e ; min over rank <= 3 = %+.6e"
  % (v24, np.array2string(np.sort(m24[m24 > 1e-9])[::-1], precision=4), float(np.sum(C.Ft(conc))), v3))
# per-family class minimum for the same cutoff
vB = 0.0
for M in Ms:
    xsb, Gb = C.Ft_grid(M, 1200)
    vb, ib = R.dp_min(Gb, 8)
    vB += vb
P("   per-family class (block reading): min V = %+.6e < V(m_SM) = %+.6e (D5 not that class's minimum)"
  % (vB, float(np.sum(C.Ft(mSM)))))
P("   corollary (d): minimiser rank <= 3 with a_1 = M_tot -> a ghost below 2 sqrt(M_tot) Lambda is REQUIRED: found at p = %.3f." % math.sqrt(neg.min()))
P("   seesaw comparison: there M_tot = 1.0101 M_1, so W2 = [0, 4.04 M_1] and W1 = [0, 4 M_1] nearly coincide.")

# ------------------------------------------------------------------------------------------------ LOC
P("")
P("=" * 110)
P("(LOC) first-order variation at D5 inside the per-family class: dV = -delta int_0^{M_i} f + O(delta^2)")
for Fm, lab in ((R.SEESAW, "seesaw"), (R.QDEG, "quasi-deg")):
    for k in ("C01", "C04", "C07", "C08", "C09", "C13", "C14"):
        Ck = named[k]
        for M1_ in (0.1, 1.0):
            Ms_ = R.mSM(Fm, M1_)
            pm = Ck.min_pi(4 * Ms_[0])[0]
            ints = [Ck.int_f(0, M) for M in Ms_]
            d = 1e-6 * Ms_[2]
            fd = [(float(Ck.Ft(M - d) + Ck.Ft(d) - Ck.Ft(M))) / d for M in Ms_]
            P("   %-9s %-40s M_1 = %-4g W1 %-5s int_0^Mi f = %s ; (V(spread by d)-V)/d = %s"
              % (lab, Ck.name[:40], M1_, "free" if pm >= 0 else "ghost", np.array2string(np.array(ints), precision=4),
                 np.array2string(np.array(fd), precision=4)))
P("   ghost-free on [0,4M_i] implies int_0^{M_i} f >= 0 (the lock identity for the infinitesimal spread), with")
P("   equality only if f = 0 on [0,M_i]; so for such cutoffs D5 is not even a local minimum of the per-family class.")
P("")
P("runtime %.1f s" % (time.time() - t0))
open(__file__.replace(".py", "_output.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
