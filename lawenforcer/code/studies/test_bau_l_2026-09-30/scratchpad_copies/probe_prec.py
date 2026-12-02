_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math
sys.path.insert(0, str(_REPO / "code/scripts"))
import bau_common as B
import bau_controls as K
np, mp = B.np, B.mp
rng = np.random.default_rng(3)
W = B.IN['w']
for t in range(8):
    V = B.haar_unitary(rng)
    D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * rng.standard_normal(3))
    ml = 10 ** rng.uniform(-3, math.log10(0.023))
    mh, U, m = B.mhat_batch('NO', np.array([ml]), np.array([rng.uniform(0, math.pi)]), np.array([rng.uniform(0, math.pi)]),
                            np.array([0.47]), np.array([math.radians(212)]), B.OSC['NO'], 0.77)
    avt = 10 ** rng.uniform(-12, math.log10(2.56e-10))
    bits = tuple(int(x) for x in rng.integers(0, 2, 3))
    G, ok, vtu, cm = B.reconstruct_mp(mh[0], V, D, ('fixed', -avt), W, bits)
    r_k2 = K.phys_residual_mp(G, mh[0], V, D, -avt, W)
    with mp.workdps(40):
        mD = B.dirac_mp(V, D)
        lhs = mp.mpf(-avt) * G.conjugate() + mD * mp.inverse(G * mp.mpf(W)) * mD.T
        tgt = B.mp_mat(mh[0])
        r2 = float(mp.mnorm(lhs - tgt, 'F') / mp.mnorm(tgt, 'F'))
        t2 = float(mp.mnorm(mp.mpf(avt) * G.conjugate(), 'F') / mp.mnorm(tgt, 'F'))
    print('bits', bits, 'Delta %.3g' % max(cm), 'K2 residual %.2e' % r_k2, 'mine %.2e' % r2, 'typeII/mhat %.2e' % t2)
