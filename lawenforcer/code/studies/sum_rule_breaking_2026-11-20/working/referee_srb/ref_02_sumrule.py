"""ref_02_sumrule.py -- referee derivation of the light-Higgs sum rule (REPORT_SRB R1, R2) and of what readings P, Q, Qp
mean in terms of the spectral action's a_2/a_4 structure.

Setting (one family, third-family dominant).  Fluctuation fields of the Dirac block are complex SU(2)_L doublets phi_X,
each with a coupling matrix C_X: R^c-slot -> Q_L-slot (colour x column).  The spectral action gives, for constant fields,
   kinetic metric   K_XY = Tr(C_X C_Y^+)/(4 g^2)          (the a_4 term Tr(D_mu Phi D^mu Phi^+), f_0 = pi^2/(2 g^2))
   quartic          V4 = Tr((M M^+)^2)/(4 g^2),  M = sum_X phi_X C_X   (Dirac part; Majorana part as in Test A)
   mass term        -f_2 Lambda^2 Tr(M M^+)/... (a_2; tuned: the declared doublet splitting)
The full span of the bidoublet channel used here: all 4x4 colour matrices in both columns = (1,2,2) + (15,2,2), complex.

What is computed:
 A. random canonically normalised light directions h = sum_X c_X phi_X (sum |c_X|^2 = 1 in the K-orthonormal basis), in
    the full span: sum_f y_f(h)^2 (multiplicity-weighted singular values of h's coupling matrix) and V4 restricted to h
    against sum_f y_f(h)^4/(4 g^2)   -> R2;
 B. the bidoublet (h_u, h_d) with physical couplings (y_t, y_nu; y_b, y_tau): the trace's kinetic metric, the quartic
    coefficients lu, ld, l3, l4 (R1), the vanishing of h_u^+ h_d on the light direction, and lambda(h) on it;
 C. reading Q at the reported Q* point: the kinetic coefficients the trace actually gives h_u and h_d, the extra
    (non-spectral) kinetic term Q needs, and the light Higgs's sum of squares in Q;
 D. reading P: sin(beta) from m_b, with y_b run from M_t to m_R in the SM (engine's two-loop sm_rhs with y_b, y_tau) and
    y_b(h_d at m_R) = 0.5112 (REPORT P1).

EXPECTED OUTCOME (written before the first run):
 A. sum_f y_f(h)^2 = 4 g^2 and lambda(h) = sum y^4/(4 g^2) to round-off for every direction (R2 holds);
 B. K = diag(1, 1) exactly when 3 y_t^2 + y_nu^2 = 3 y_b^2 + y_tau^2 = 4 g^2 (reading P); l3 = 0; l4 = 2(3 y_t^2 y_b^2 +
    y_nu^2 y_tau^2)/(4 g^2); h_u^+ h_d = 0 on the light direction and lambda(h) = lu c^4 + ld s^4;
 C. at Q*: K_uu = 1 - 6.5e-4, K_dd = 6.5e-4 (so about 99.9 % of h_d's kinetic term is not from the trace), and the light
    Higgs's sum is about 0.75 x 4 g^2 (R2 violated by about 25 %);
 D. y_b(m_R) about 0.0066 and sin(beta) about 0.013 (REPORT: 0.0129).
Usage: py -3.11 -u ref_02_sumrule.py > ref_02_sumrule_output.txt
"""
import math
import numpy as np
import ref_lib as R
E = R.E
I = R.I
say = R.say
R.header(__file__)
rng = np.random.default_rng(20261120)
# (run 1 crashed in part D with a NameError for I; this line was added; parts A-C were unchanged)
g = 0.53132
G4 = 4 * g * g
rec = {}

# basis of the span: complex components (alpha, beta, adot) with coupling matrix C (8 x 8 block: rows Q_L slot of
# colour alpha for ONE SU(2)_L component, columns R^c slots (beta, adot)); physical coupling 2g each -> K = 1
basis = []
for al in range(4):
    for be in range(4):
        for ad in range(2):
            C = np.zeros((4, 8), complex)
            C[al, 2 * be + ad] = 2 * g
            basis.append(C)
basis = np.array(basis)                                   # 32 x 4 x 8
K = np.einsum('xij,yij->xy', basis, basis.conj()).real / G4
say('A. span basis: 32 complex directions per SU(2)_L component; max |K - 1| = %.1e' % np.max(np.abs(K - np.eye(32))))

worst2 = worst4 = 0.0
for trial in range(8):
    c = rng.normal(size=32) + 1j * rng.normal(size=32)
    c /= np.linalg.norm(c)
    Ch = np.einsum('x,xij->ij', c, basis)                # h's coupling matrix (4 L colours x 8 R slots)
    sv = np.linalg.svd(Ch, compute_uv=False)              # physical Yukawas of h (singular values)
    s2 = float(np.sum(sv ** 2)); s4 = float(np.sum(sv ** 4))
    # V4 restricted: full doublet M = h_vec (x) Ch ; take h = (v, 0): M M^+ = |v|^2 Ch Ch^+ (on the a = 0 rows)
    M = np.zeros((8, 8), complex)
    for al in range(4):
        M[2 * al + 0, :] = Ch[al, :]
    V4 = np.trace(M @ M.conj().T @ M @ M.conj().T).real / G4
    worst2 = max(worst2, abs(s2 - G4)); worst4 = max(worst4, abs(V4 - s4 / G4))
    say('   trial %d: sum_f y_f^2 = %.12f (4g^2 = %.12f) ; V4/|h|^4 = %.9f ; sum y^4/(4g^2) = %.9f' % (trial, s2, G4, V4, s4 / G4))
say('   worst |sum y^2 - 4g^2| = %.1e ; worst |lambda(h) - sum y^4/(4g^2)| = %.1e' % (worst2, worst4))
rec['A'] = dict(worst_sum=worst2, worst_quartic=worst4)

# ---------------------------------------------------------------------------------------------------------------
say('\nB. bidoublet (h_u, h_d), reading P couplings at Lambda (n = 1.92939, nd = n as REPORT P1)')
n = nd = 1.92939
yt = 2 * g / math.sqrt(3 + n); ynu = math.sqrt(n) * yt
yb = 2 * g / math.sqrt(3 + nd); ytau = math.sqrt(nd) * yb


def Cu(yq, yl):
    C = np.zeros((4, 8), complex)
    for al in range(4):
        C[al, 2 * al + 0] = yq if al < 3 else yl
    return C


def Cd(yq, yl):
    C = np.zeros((4, 8), complex)
    for al in range(4):
        C[al, 2 * al + 1] = yq if al < 3 else yl
    return C


def Mfull(hu, hd, cu, cd):
    """Dirac block (8 L slots (alpha, a) x 8 R slots) for doublets hu = (hu_0, hu_1), hd = (hd_0, hd_1)."""
    M = np.zeros((8, 8), complex)
    for al in range(4):
        for a in range(2):
            M[2 * al + a, :] += hu[a] * cu[al, :] + hd[a] * cd[al, :]
    return M


cu, cd = Cu(yt, ynu), Cd(yb, ytau)
Kud = np.array([[np.trace(cu @ cu.conj().T).real, np.trace(cu @ cd.conj().T).real],
                [np.trace(cd @ cu.conj().T).real, np.trace(cd @ cd.conj().T).real]]) / G4
say('   kinetic metric from the trace (P couplings): %s' % np.round(Kud, 12).tolist())


def V4(hu, hd, cu_, cd_):
    M = Mfull(hu, hd, cu_, cd_)
    return np.trace(M @ M.conj().T @ M @ M.conj().T).real / G4


lu = (3 * yt ** 4 + ynu ** 4) / G4; ld = (3 * yb ** 4 + ytau ** 4) / G4
l4 = 2 * (3 * yt ** 2 * yb ** 2 + ynu ** 2 * ytau ** 2) / G4
# extract lu, ld, l3, l4 from the trace: V4 = lu|hu|^4 + ld|hd|^4 + l3|hu|^2|hd|^2 + l4|hu^+ hd|^2
v_uu = V4(np.array([1, 0]), np.array([0, 0]), cu, cd)
v_dd = V4(np.array([0, 0]), np.array([1, 0]), cu, cd)
v_par = V4(np.array([1, 0]), np.array([1, 0]), cu, cd)      # |hu|=|hd|=1, |hu^+hd|^2 = 1
v_perp = V4(np.array([1, 0]), np.array([0, 1]), cu, cd)     # |hu^+hd|^2 = 0
l3_t = v_perp - v_uu - v_dd
l4_t = v_par - v_perp
say('   from the trace: lu %.6f (R1 %.6f)  ld %.6f (R1 %.6f)  l3 %.2e (R1 0)  l4 %.6f (R1 %.6f)'
    % (v_uu, lu, v_dd, ld, l3_t, l4_t, l4))
# light direction: h_u = c H~, h_d = s H with H = (0, 1): H~ = (1, 0) (eps H^*) -> hu = c (1,0), hd = s (0,1)
for sb in (0.0129, 0.2, 0.5):
    cb = math.sqrt(1 - sb * sb)
    hu, hd = cb * np.array([1.0, 0.0]), sb * np.array([0.0, 1.0])
    ov = abs(np.vdot(hu, hd))
    lam_h = V4(hu, hd, cu, cd)
    Ch = np.vstack([cb * cu, sb * cd])                     # all couplings of the light field
    sv2 = cb ** 2 * np.trace(cu @ cu.conj().T).real + sb ** 2 * np.trace(cd @ cd.conj().T).real
    s4 = (cb ** 4 * (3 * yt ** 4 + ynu ** 4) + sb ** 4 * (3 * yb ** 4 + ytau ** 4))
    say('   sin(beta) %.4f: |h_u^+ h_d| = %.1e ; lambda(h) trace %.6f = lu c^4 + ld s^4 = %.6f = sum y^4/(4g^2) %.6f ; '
        'sum y^2/(4g^2) = %.12f' % (sb, ov, lam_h, lu * cb ** 4 + ld * sb ** 4, s4 / G4, sv2 / G4))
rec['B'] = dict(K=Kud.tolist(), lu=v_uu, ld=v_dd, l3=l3_t, l4=l4_t, l4_R1=l4)

# ---------------------------------------------------------------------------------------------------------------
say('\nC. reading Q at the reported Q* point (cos(beta) = 0.86607, n = 1.58748, y_b = 0.01173, y_tau = 0.01789 at Lambda)')
gq = 0.53132                                              # Q* Lambda, g as reported (m_R, Lambda unchanged)
cbQ, nQ, ybQ, ytaQ = 0.86607, 1.58748, 0.01173, 0.01789
eps = 3 * ybQ ** 2 + ytaQ ** 2
ytQ = math.sqrt((4 * gq * gq - eps) / (3 + nQ)); ynQ = math.sqrt(nQ) * ytQ
cuQ, cdQ = Cu(ytQ, ynQ), Cd(ybQ, ytaQ)
Kuu = np.trace(cuQ @ cuQ.conj().T).real / (4 * gq * gq); Kdd = np.trace(cdQ @ cdQ.conj().T).real / (4 * gq * gq)
sQ = math.sqrt(1 - cbQ ** 2)
sum_light = cbQ ** 2 * Kuu + sQ ** 2 * Kdd
say('   trace kinetic coefficients with Q couplings: K_uu = %.6f, K_dd = %.3e (canonical needs 1, 1)' % (Kuu, Kdd))
say('   -> Q needs an added non-spectral term (1 - K_dd)|D h_d|^2 + (1 - K_uu)|D h_u|^2 = %.6f |D h_d|^2 + %.2e |D h_u|^2'
    % (1 - Kdd, 1 - Kuu))
say('   light Higgs in Q: sum_f y_f(h)^2 / (4 g^2) = c^2 K_uu + s^2 K_dd = %.4f (R2 requires 1)' % sum_light)
say('   for comparison, y_t(h) at Lambda: Q* %.5f vs Test A (n* = 1.971) %.5f : ratio %.4f'
    % (cbQ * ytQ, 2 * gq / math.sqrt(3 + 1.971), cbQ * ytQ / (2 * gq / math.sqrt(3 + 1.971))))
rec['C'] = dict(Kuu=Kuu, Kdd=Kdd, sum_light=sum_light)

# ---------------------------------------------------------------------------------------------------------------
say('\nD. reading P: sin(beta) from m_b (SM two-loop running with y_b, y_tau from M_t to m_R)')
c0 = E.buttazzo_couplings(I['Mt'], I['Mh'], I['alphas'], I['MW'])
yb_Mt, ytau_Mt = 0.0158, 0.01005
tMt, tR = math.log(I['Mt']), math.log(3.8212e13)
y0 = [c0['g1'], c0['g2'], c0['g3'], c0['yt'], c0['lam'], yb_Mt, ytau_Mt]
sol = R.solve_ivp(lambda t, y: E.sm_rhs(t, y, 2, False, True), (tMt, tR), y0, method='DOP853', rtol=1e-10, atol=1e-12)
yb_mR, ytau_mR = sol.y[5, -1], sol.y[6, -1]
yb_hd_mR = 0.5112
say('   y_b(m_R) = %.5f, y_tau(m_R) = %.5f (SM with the measured couplings; the SM y_t trajectory is used, an approximation)'
    % (yb_mR, ytau_mR))
say('   sin(beta) = y_b(m_R)/y_b(h_d, m_R) = %.5f / %.4f = %.4f (REPORT P1: 0.01290)' % (yb_mR, yb_hd_mR, yb_mR / yb_hd_mR))
say('   with that sin(beta), the predicted tau coupling at m_R: s * y_tau(h_d, m_R = 0.7032) = %.5f vs SM %.5f (ratio %.3f)'
    % ((yb_mR / yb_hd_mR) * 0.7032, ytau_mR, (yb_mR / yb_hd_mR) * 0.7032 / ytau_mR))
rec['D'] = dict(yb_mR=yb_mR, ytau_mR=ytau_mR, sinb=yb_mR / yb_hd_mR)
R.save('ref_02_sumrule.json', rec)
say('DONE')
