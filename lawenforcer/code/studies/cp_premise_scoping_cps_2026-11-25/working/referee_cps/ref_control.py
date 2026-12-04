"""Referee of Scoping CPS: own re-run of the control, with additions. Read-only imports of GL-JN4's engine and of the
theta-bar scoping's parity / CP matrices (s1_Pm_Cm.npz). Writes only next to this file.
  A. K1's boundary (real, tied partners): CP-odd ('im') content of c at Lambda_b and at m_R, parity residual of the
     boundary, Im and anti-Hermitian parts of the doublet blocks BEFORE any hermitisation, the light doublet.
  B. Positive control: element 87 / 88 alone (the note's rows), parity-completed (e + e.Pm) and parity-odd; the
     response of Re E00 to element 84, for comparison with Im E00 from element 87.
  C. Desk estimate: the third-family b / tau equations with a relative phase phi between the Phi_d and Sigma_d
     components of the light doublet (K1's moduli held). How far the needed product y |h2| moves with phi.
  D. Toy check of step 5 and of the PT-H loophole in this model's Yukawa structure (3 families, random matrices).
py -3.11 ref_control.py"""
import json, pathlib, sys
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
J1 = NOTES / 'gl_joint_nt_2026-11-10'; J2 = NOTES / 'gl_joint_nt2_2026-11-11'
J3 = NOTES / 'gl_joint_nt3_2026-11-11'; J4 = NOTES / 'gl_joint_nt4_2026-11-11'
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
for p in (J1 / 'working' / 'referee_gljn', J1 / 'gljn', J2 / 'gljn2', J2 / 'working' / 'referee_gljn2',
          J3 / 'working' / 'referee_gljn3', GLMF / 'glhe', J4 / 'gljn4'):
    sys.path.insert(0, str(p))
import numpy as np
import glhe_lib as HE
R = HE.make_HR('191')
import gljn4_common as C4
import gljn4_eng as E4
EN = E4.EN
K1 = C4.load(J4 / 'gljn4' / 'out' / 'S2_c1_it1.json')
FIN = E4._base_of(K1['final_boundary']); F_IN = [float(x) for x in K1['f_in']]
EN.restore_setting(); EN.set_majorana(F_IN); HE.LN = 1.0
fb = dict(FIN); fb['p'] = dict(FIN['p'])
c0 = np.array(E4.c0_of(R, fb), dtype=float)
Z = np.load(NOTES / 'theta_bar_scoping_2026-11-11' / 'working' / 's1_Pm_Cm.npz')
Pm = Z['Pm']; parts = Z['parts']; names = Z['names']
IM = np.array([p == 'im' for p in parts]); assert IM.sum() == 69 and len(c0) == 191
out = {}


def P(*a):
    print(*a, flush=True)


def block(c):
    r = HE.evaluate(R, c, fb['y'], fb['s'], want_gw=False)
    Mu = np.asarray(r['Mu']); Md = np.asarray(r['Md']); E = np.asarray(r['E']); cm = np.asarray(r['c_m'], float)
    M4 = np.block([[Mu, np.conj(E)], [E.T, Md.T]]).astype(complex)       # the scoping's convention
    herm = float(np.abs(M4 - M4.conj().T).max())
    w, v = np.linalg.eigh((M4 + M4.conj().T) / 2)
    h = v[:, 0]; h = h * np.exp(-1j * np.angle(h[0]))
    return dict(adm=bool(r.get('adm')), Mu=Mu, Md=Md, E=E, cm=cm, w=w, h=h, herm=herm,
                antiH_Mu=float(np.abs(Mu - Mu.conj().T).max()), antiH_Md=float(np.abs(Md - Md.conj().T).max()),
                holinfo=r.get('holinfo'))


# ------------------------------------------------------------------------------------------------------------- A
P('A. K1, real boundary with tied partners')
b0 = block(c0)
pres = float(np.linalg.norm(c0 @ Pm - c0) / np.linalg.norm(c0))
P(f'  boundary: max |im elements of c0| {np.abs(c0[IM]).max():.2e}; parity residual |c0 Pm - c0| / |c0| {pres:.2e}')
P(f'  at m_R:   max |im elements of c(m_R)| {np.abs(b0["cm"][IM]).max():.2e}  (largest re element '
  f'{np.abs(b0["cm"][~IM]).max():.3f})')
P(f'  blocks (no hermitisation): max |Im Mu| {np.abs(b0["Mu"].imag).max():.2e}'
  f'  |Im Md| {np.abs(b0["Md"].imag).max():.2e}  |Im E| {np.abs(b0["E"].imag).max():.2e}')
P(f'  |Mu - Mu^dag| {b0["antiH_Mu"]:.2e}  |Md - Md^dag| {b0["antiH_Md"]:.2e}  |M4 - M4^dag| {b0["herm"]:.2e}')
P(f'  holinfo {b0["holinfo"]}')
P(f'  eigenvalues {np.round(b0["w"], 6).tolist()}  gap {b0["w"][1] - b0["w"][0]:.5f}')
P(f'  h re {np.round(b0["h"].real, 6).tolist()}  max |Im h| {np.abs(b0["h"].imag).max():.2e}')
P(f'  E (real part) {np.round(b0["E"].real, 8).tolist()}')
out['A'] = dict(c0_im_max=float(np.abs(c0[IM]).max()), cm_im_max=float(np.abs(b0['cm'][IM]).max()), parity_res=pres,
                ImMu=float(np.abs(b0['Mu'].imag).max()), ImMd=float(np.abs(b0['Md'].imag).max()),
                ImE=float(np.abs(b0['E'].imag).max()), herm=b0['herm'], eig=b0['w'].tolist(),
                h_re=b0['h'].real.tolist(), h_im_max=float(np.abs(b0['h'].imag).max()), E_re=b0['E'].real.tolist())

# ------------------------------------------------------------------------------------------------------------- B
P('B. positive control')
out['B'] = {}
eps = 1e-6
for k in (87, 88):
    e = np.zeros(191); e[k] = 1.0
    img = e @ Pm
    nz = [(int(j), str(names[j]), str(parts[j]), round(float(img[j]), 6)) for j in np.where(np.abs(img) > 1e-8)[0]]
    P(f'  element {k} ({names[k]} {parts[k]}): parity image of the coefficient vector = {nz}')
    for tag, v in (('alone', e), ('parity-even (e + e.Pm)', e + img), ('parity-odd (e - e.Pm)', e - img)):
        b = block(c0 + eps * v)
        dE = (b['E'] - b0['E']) / eps
        ph = np.angle(b['h'][2] / b['h'][3]) - np.angle(b0['h'][2] / b0['h'][3])
        ph = (ph + np.pi) % (2 * np.pi) - np.pi
        P(f'    {tag:24s} max |Im E|/eps {np.abs(b["E"].imag).max() / eps:.4f}   Im dE/eps '
          f'{np.round(dE.imag, 4).tolist()}   max |Im h|/eps {np.abs(b["h"].imag).max() / eps:.3f}   '
          f'd arg(h2/h3)/eps {ph / eps:+.1f}   max im c(m_R)/eps {np.abs(b["cm"][IM]).max() / eps:.3f}')
        out['B'][f'el{k} {tag}'] = dict(ImE_per_eps=float(np.abs(b['E'].imag).max() / eps),
                                        ImdE=dE.imag.tolist(), Imh_per_eps=float(np.abs(b['h'].imag).max() / eps),
                                        dphase_per_eps=float(ph / eps))
e84 = np.zeros(191); e84[84] = 1.0
b = block(c0 + eps * e84); dE = (b['E'] - b0['E']) / eps
P(f'  element 84 alone (re): Re dE/eps {np.round(dE.real, 4).tolist()}  (compare Im dE00 from element 87 alone)')
out['B']['el84 alone'] = dict(RedE=dE.real.tolist())
b = block(c0 + eps * (e84 + e84 @ Pm)); dE = (b['E'] - b0['E']) / eps
P(f'  element 84 parity-even:  Re dE/eps {np.round(dE.real, 4).tolist()}')
out['B']['el84 parity-even'] = dict(RedE=dE.real.tolist())

# ------------------------------------------------------------------------------------------------------------- C
P('C. desk estimate: b / tau equations with a relative phase phi = arg(h2/h3) - pi  [referee]')
KQ, KL = float(HE.KQ), float(HE.KL)
h = b0['h'].real; y, s = float(fb['y']), float(fb['s'])
A0 = y * h[2]; B0 = KQ * s * h[3]; rr = KL / KQ
yb = A0 + B0; yta = A0 + rr * B0
P(f'  KQ {KQ:.5f} KL {KL:.5f} (ratio {rr:+.3f});  y {y:.6f} s {s:.6f};  A0 = y h2 {A0:.6e}  B0 = KQ s h3 {B0:.6e}')
P(f'  y_b {yb:.6e}  y_tau {yta:.6e}  (engine targets YB {float(HE.YB):.6e} YTAU {float(HE.YTAU):.6e})')


def solve(phi, x):
    c = np.cos(phi)
    for _ in range(60):
        A, B = x
        F = np.array([A * A + B * B + 2 * A * B * c - yb * yb,
                      A * A + rr * rr * B * B + 2 * rr * A * B * c - yta * yta])
        Jm = np.array([[2 * A + 2 * B * c, 2 * B + 2 * A * c],
                       [2 * A + 2 * rr * B * c, 2 * rr * rr * B + 2 * rr * A * c]])
        dx = np.linalg.solve(Jm, -F); x = x + dx
        if np.abs(dx).max() < 1e-16:
            break
    return x


x = np.array([A0, B0]); rows = []
for phi in (0.0, 1e-3, 0.01, 0.03, 0.1, 0.2, 0.3, 0.5, 0.8, 1.0, np.pi / 2, 2.0, 2.5, 3.0, np.pi):
    x = solve(phi, x)
    rows.append((phi, x[0] / A0, x[1] / B0))
    P(f'  phi {phi:7.4f}: A/A0 {x[0] / A0:.6f}  ln {np.log(abs(x[0] / A0)):+.5f}   B/B0 {x[1] / B0:.5f}')
q = [np.log(rw[1]) / rw[0] ** 2 for rw in rows if 0 < rw[0] <= 0.1]
P(f'  small-phi coefficient d ln(A)/d phi^2: {np.round(q, 5).tolist()}')
out['C'] = dict(KQ=KQ, KL=KL, A0=A0, B0=B0, yb=yb, ytau=yta, rows=rows, quad=q)

# ------------------------------------------------------------------------------------------------------------- D
P('D. toy: CP invariant det[Hu, Hd] (Hu = Mu Mu^dag), 3 families, random matrices, K1-like vev moduli  [referee]')
rng = np.random.default_rng(20261125)
kq = 1 / np.sqrt(12)


def rs():
    a = rng.normal(size=(3, 3)); return (a + a.T) / 2


def ra():
    a = rng.normal(size=(3, 3)); return (a - a.T) / 2


def inv(Mu, Md):
    Hu = Mu @ Mu.conj().T; Hd = Md @ Md.conj().T
    d = np.linalg.det(Hu @ Hd - Hd @ Hu)
    return abs(d.imag) / (np.linalg.norm(Hu) * np.linalg.norm(Hd)) ** 1.5


def masses(hv, Y, Yt, S, St):
    h0, h1, h2, h3 = hv
    Mu = np.conj(h0) * Y + np.conj(h2) * Yt + kq * (np.conj(h1) * S + np.conj(h3) * St)
    Md = h2 * Y + h0 * Yt + kq * (h3 * S + h1 * St)
    return Mu, Md


res = dict(real=[], cpprime=[], pth=[], pth_src=[], real_src=[], cpprime_src=[])
hr = np.array([0.87, 0.05, 0.12, -0.47])
for _ in range(200):
    Y, Yt, S, St = rs(), rs(), rs(), rs()
    F = rs(); H = F.T @ F                                          # real symmetric Majorana matrix, H = F^dag F
    res['real'].append(inv(*masses(hr, Y, Yt, S, St)))
    res['real_src'].append(abs(np.trace(H @ Y @ S).imag))
    Sa, Sta = 1j * ra(), 1j * ra()                                 # Hermitian, imaginary antisymmetric
    hc = hr * np.array([1, 1j, 1, 1j])                             # Sigma components imaginary: the CP' vacuum
    res['cpprime'].append(inv(*masses(hc, Y, Yt, Sa, Sta)))
    res['pth'].append(inv(*masses(hr, Y, Yt, Sa, Sta)))            # real h with the same matrices: PT-H's point
    res['pth_src'].append(abs(np.trace(H @ Y @ Sa).imag))          # the theta-bar scoping's one-loop source
P(f'  all real (CP):                         max invariant {max(res["real"]):.2e}   max |Im Tr(H Y S)| '
  f'{max(res["real_src"]):.2e}')
P(f'  CP x (Sigma -> -Sigma), invariant vac: max invariant {max(res["cpprime"]):.2e}')
P(f'  Y real sym, S imag antisym, real h:    median invariant {np.median(res["pth"]):.2e}   median |Im Tr(H Y S)| '
  f'{np.median(res["pth_src"]):.2e}  (not CP-symmetric: the scalar CP-odd couplings are sourced)')
out['D'] = {k: [float(np.min(v)), float(np.median(v)), float(np.max(v))] for k, v in res.items() if v}
(HERE / 'ref_control_output.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8',
                                              newline='\n')
P('done')
