"""Main-session check of GL-M referee MUST-FIX 1 with GL-M's own code (glm_rg, read-only).
P_A (S1s = S2s, class N step at M_b), F(0.5), lambda_N = 1e4, mu* window, Majorana f above W1's grid."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, math, json, pathlib, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
GLM_DIR = pathlib.Path(str(_REPO / "code/studies/gl_mechanisms_2026-11-06/glm"))
sys.path.insert(0, str(GLM_DIR))
import glm_rg as G

SC = json.load(open(GLM_DIR / 'glm_scales_output.json'))
Mb = SC['S1s']['M_b']; fsc = SC['S1s']['f']
R = (G.W6F['full'] * fsc, G.W6F['gold'] * fsc)
print(f"P_A: M_b {Mb:.6e}, f {fsc:.6e}, R [{R[0]:.4e}, {R[1]:.4e}]", flush=True)
S = G.GLM('sigma')
F05 = G.gr.fit_F(0.5)
for fm, pat in [(0.5681, 'D'), (0.8, 'D'), (0.97, 'D'), (0.97, 'S')]:
    t0 = time.time()
    fam = G.fam_for(fm, pat, F05, S.names)
    su = S.run_up_thr(fam, 1.0e17, Mb=Mb, db=G.C_CLASSN * G.T_IDX, loops=1)
    W = S.window(su, lN=1.0e4, lo=1.0e14, hi=3.0e16, ngrid=13, mufacs=(1.0,))
    wv = W['per_mu'][1.0]
    lo, hi = wv.get('L_lo'), wv.get('L_hi')
    word = G.compare(lo, hi, fsc)
    print(f"f {fm} {pat}: admissible {su.admissible}, top {math.exp(su.t_top):.3e}, window "
          f"[{lo if not isinstance(lo, float) else f'{lo:.5e}'}, {hi if not isinstance(hi, float) else f'{hi:.5e}'}], "
          f"word {word}, {time.time() - t0:.0f} s", flush=True)
