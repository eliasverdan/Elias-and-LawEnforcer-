"""Referee: the aligned (+,+,-) fit rebuilt from its parameter values with NO engine code for the matrices or the
observables (only the engine's data vector, constants m_R-scale w, and R_kappa are read)."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_models as R
import numpy as np
T = R.T
data = T.data_at(T.MR, 'NO', 'SK', None, True)
CONJ = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0   # -1: the complex-conjugate point (G' -> -G')
print('G-prime sign factor', CONJ)
q = [json.loads(l) for l in open(HERE / 'ref8_polish_jobs.jsonl')][0]
model = R.SignModel(premise='HA', form='V2', signs=q['signs'], scales=q['scales'])
mm = model.matrices(np.asarray(q['x'])[None, :])
# parameter values (16 numbers) read off; everything below is rebuilt from them
h = np.diag(mm['H'][0]).real; f = np.diag(mm['F'][0]).real
g01, g02, g12 = (CONJ * mm['G'][0].imag[i, j] for i, j in ((0, 1), (0, 2), (1, 2)))
r, s, tu, te, tD = (float(mm[k][0].real) for k in ('r', 's', 'tu', 'te', 'tD'))
cI, cII = float(mm['cI'][0]), float(mm['cII'][0])
print('16 parameters:', dict(h=h.tolist(), f=f.tolist(), g=[g01, g02, g12], r=r, s=s, tu=tu, te=te, tD=tD, cI=cI, cII=cII))
H, F = np.diag(h), np.diag(f)
Gp = np.array([[0, g01, g02], [-g01, 0, g12], [-g02, -g12, 0.0]])
Md = H + F + 1j * Gp
Mu = r * (H + s * F + 1j * tu * Gp)
Me = H - 3 * F + 1j * te * Gp
MD = r * (H - 3 * s * F + 1j * tD * Gp)
mnu = cII * F - cI * MD @ np.linalg.inv(F) @ MD.T
for nm, M in (('Md', Md), ('Mu', Mu), ('Me', Me), ('MD', MD)):
    assert np.allclose(M, M.conj().T)
print('all four Dirac matrices Hermitian; [H,F] = 0; arg det(Mu Md) =', float(np.angle(np.linalg.det(Mu) * np.linalg.det(Md))))


def left(M):
    w, U = np.linalg.eigh(M @ M.conj().T)
    return np.sqrt(np.abs(w)), U


def angles(V):
    s13 = abs(V[0, 2]); c13 = math.sqrt(1 - s13 ** 2)
    s12 = abs(V[0, 1]) / c13; s23 = abs(V[1, 2]) / c13
    c12, c23 = math.sqrt(1 - s12 ** 2), math.sqrt(1 - s23 ** 2)
    J = float(np.imag(V[0, 0] * V[1, 1] * np.conj(V[0, 1]) * np.conj(V[1, 0])))
    sd = J / (s12 * c12 * s23 * c23 * s13 * c13 ** 2)
    # cos delta from |V_10|^2 = |-s12 c23 - c12 s23 s13 e^{i d}|^2
    cd = (abs(V[1, 0]) ** 2 - s12 ** 2 * c23 ** 2 - c12 ** 2 * s23 ** 2 * s13 ** 2) / (2 * s12 * c23 * c12 * s23 * s13)
    return s12, s23, s13, math.atan2(sd, cd)


mu_, Uu = left(Mu); md_, Ud = left(Md); me_, Ue = left(Me)
V = Uu.conj().T @ Ud
c = angles(V)
w2, Un = np.linalg.eigh(mnu.conj().T @ mnu)            # m^dag m = U* d^2 U^T  for m = U* d U^dag ... use the left basis
w2b, UL = np.linalg.eigh(mnu @ mnu.conj().T)           # m m^dag = U d^2 U^dag with m = U d U^T
mn = np.sqrt(np.abs(w2b))
Up = Ue.conj().T @ UL
p = angles(Up)
mine = list(mu_) + list(md_) + list(me_) + [c[0], c[1], c[2], c[3] % (2 * math.pi)] + [p[0] ** 2, p[2] ** 2, p[1] ** 2,
        mn[1] ** 2 - mn[0] ** 2, mn[2] ** 2 - mn[0] ** 2]
chi2 = 0.0
print(f"{'obs':10s} {'from scratch':>14s} {'data':>14s} {'pull':>8s}")
for n, v, d0, sg in zip(T.OBS_NAMES, mine, data['vals'], data['sig']):
    pull = (v - d0) / sg
    if n == 'ckm_delta':
        pull = ((v - d0 + math.pi) % (2 * math.pi) - math.pi) / sg
    chi2 += pull ** 2
    print(f"{n:10s} {v:14.6e} {d0:14.6e} {pull:8.3f}")
RK = data['run']['R_kappa']
print(f"chi2 from scratch {chi2:.4f} (engine {q['chi2']:.4f}); delta_PMNS {math.degrees(p[3]) % 360:.1f} deg; "
      f"m_lightest {mn[0] / RK * 1e9:.3e} eV; R_kappa {RK:.4f}")
