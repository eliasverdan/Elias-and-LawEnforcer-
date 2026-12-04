"""E3F addition A1 (reported, not deciding): the leading-log budget of the D5 and C4 quartics per texture, from the
one-loop RG identity (referee r3 of the one-family test), and its cross-check against the engine's one-step tensor.

On a unit-T direction X at kappa (canonical units, mu0 = Lambda, phi = 0):
  16pi^2 dQ_X/dt = (1/2)[tr K_X^2 + sum mu_X^2 + 3 sum v_X^2 - 2 sum f_X^2] + 4 gamma_X Q_X,
with K_X the tree quartic's Hessian, mu the 8 bidoublet portal masses^2, v the vector masses^2, f the 24 Majorana masses^2
(all per unit T), gamma_X = 4 g^2 (the Yukawa weight, F1) - 3 g^2 [C2(SU(4)) + C2(SU(2)_R)] (19.5 g^2 on the 10 x 3).
Pieces: H self (1/2 tr K^2), bidoublet (1/2 sum mu^2), vector (3/2 sum v^2), fermion (-sum f^2), Yukawa legs
(16 g^2 Q), gauge legs (4 gamma_g Q). Cross-check: Q_tree + t (16pi^2 dQ/dt)/16pi^2 against the engine's one-step
Q_D5(1.07), Q_C4(1.07) in e3f_bands_N1_R_run<id>.json.
Usage: python e3f_budget.py <run_id> <bands_json> <texture> [...]
"""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e3f_deps  # noqa: E402,F401  (numpy 2.5.3, scipy 1.18.1 from scripts/_deps; before numpy)
import numpy as np  # noqa: E402
import e3f_common as C  # noqa: E402
import e2e_common as EC  # noqa: E402

RUN = sys.argv[1]
BANDS = json.loads((HERE / sys.argv[2]).read_text(encoding='utf-8'))['textures']
NAMES = sys.argv[3:]
OUT = dict(protocol_sha256=C.protocol_sha(), bands=sys.argv[2], rows={})
named = EC.named_points()
g2 = C.GSQ
cp = C.cfg('R')
t = cp['t']


def casimir(H, gens):
    s = 0.0
    for T in gens:
        X = T @ H + H @ T.T
        s += 2*np.real(np.trace(X.conj().T @ X))
    return s/(2*np.real(np.trace(H.conj().T @ H)))


# own orthonormal generators (tr T^a T^b = delta/2) acting as H -> T H + H T^T
def herm_basis(n):
    out = []
    for T in C.RC.su(n):
        out.append(T)
    return out


GEN4 = [np.kron(T, np.eye(2)) for T in herm_basis(4)]
GEN2 = [np.kron(np.eye(4), T) for T in herm_basis(2)]
for name in NAMES:
    d = C.tdir(name)
    fd = C.family_data(name)
    spec = np.load(d / 'spec_H.npy')
    X = np.load(d / 'X_H.npy')
    portal = np.load(d / 'portal.npy')
    yh2 = np.array(fd['yhat'])**2
    if name == 'X3':
        yh2 = np.full(3, 8*g2)
    row = {}
    for Xn in ('D5', 'C4_decuplet'):
        Hh = named[Xn]
        qh = EC.q_of_H(Hh)
        qq = np.kron(qh, qh)
        A = spec + C.KAP_REF*X
        Aq = A @ qq
        Q = float(qq @ Aq)/24
        K = Aq.reshape(72, 72)/2
        v = np.einsum('xab,b->xa', C.THH, qh)
        ev = np.linalg.eigvalsh(g2*(v @ v.T))
        eg = np.linalg.eigvalsh(Hh @ Hh.conj().T)
        f = (yh2[:, None]*eg[None, :]).ravel()
        mu = np.linalg.eigvalsh((portal.reshape(64, 5184) @ qq).reshape(8, 8)/2)
        cas = casimir(Hh, GEN4) + casimir(Hh, GEN2)
        gamY = float(np.sum(yh2))/2                      # 4 g^2 for the record class, 12 g^2 for X3
        pieces = dict(H_self=0.5*float(np.sum(np.linalg.eigvalsh(K)**2)), bidoublet=0.5*float(np.sum(mu**2)),
                      vector=1.5*float(np.sum(ev**2)), fermion=-float(np.sum(f**2)), legs_yukawa=4*gamY*Q,
                      legs_gauge=-12*g2*cas*Q)
        tot = sum(pieces.values())
        QLL = Q + t*tot/C.P16
        eng = BANDS[name]['Q_at_kref']['Q_D5' if Xn == 'D5' else 'Q_C4']
        row[Xn] = dict(Q_tree=Q, casimir_over_g2=cas, pieces=pieces, total=tot, Q_LL_identity=QLL, Q_LL_engine=eng,
                       rel_dev=abs(QLL - eng)/abs(eng), total_over_Qtree=tot/Q)
        print(f"{name:10s} {Xn:12s}: Q_tree {Q:.5f}; 16pi^2 dQ/dt {tot:+.4f} = " + ', '.join(f'{k} {v:+.3f}' for k, v in pieces.items())
              + f"; per unit Q_tree {tot/Q:+.2f}; one-step Q identity {QLL:+.6f} vs engine {eng:+.6f} (rel {abs(QLL - eng)/abs(eng):.1e})",
              flush=True)
    # the size of the one RG step on the H block at kappa_ref (as the one-family referee's r4(b))
    if name != 'X3':
        L0 = spec + C.KAP_REF*X
        dL = t*(np.load(d / 'P_H.npy') + C.KAP_REF*np.load(d / 'Q_H.npy') + C.KAP_REF**2*np.load(d / 'R_H.npy'))/C.P16
        row['step_frobenius_ratio'] = float(np.linalg.norm(dL)/np.linalg.norm(L0))
        row['step_maxentry_ratio'] = float(np.max(np.abs(dL))/np.max(np.abs(L0)))
        print(f"{name:10s} one-step size on the H block at 1.07: Frobenius {row['step_frobenius_ratio']:.3f}, "
              f"max entry {row['step_maxentry_ratio']:.3f}", flush=True)
        del L0, dL
    OUT['rows'][name] = row
    del spec, X
C.jdump(HERE / f'e3f_budget_run{RUN}.json', OUT)
