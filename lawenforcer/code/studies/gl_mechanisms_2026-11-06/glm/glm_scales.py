"""GL-M C1 (M-1): scenario A's scales with Sigma in the running (protocol working/GLM_PROTOCOL.txt s.2 P6, s.3 C1).
S1s/S2s: W3's involutive relation g4 = gL at M_b (two-loop PS running from m_R with Sigma in the content, W3's formula
and Yukawa term); S3s/S4s: W4 N3's relation at the cutoff 4 pi f (S3s) or 4 pi f/sqrt24 (S4s), one loop above M_b with
the step c T plus Sigma, for c = -5/2 (class N, primary) and the variants c = -3.1, -1.9, +3.5, 0.
Sensitivity (reported): one loop; Yukawa term zero; the F(0.5) fit's Y4 = 4 y^2 + 15 s^2 held at its m_R value.
Also the B2 controls (no Sigma) and the record's B2 points. Output: glm_scales_output.json."""
import sys, math, json, hashlib, pathlib, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
PROTO = HERE.parent / 'working' / 'GLM_PROTOCOL.txt'
WIT = HERE.parent / 'working' / 'GLM_FREEZE_WITNESS.txt'
_b = PROTO.read_bytes(); _mk = b'----- marker: everything above this line is frozen -----'
H = hashlib.sha256(_b[:_b.index(_mk) + len(_mk)]).hexdigest()
assert H in WIT.read_text(encoding='utf-8'), 'GLM protocol prefix does not match the freeze witness'
import glm_rg as G

PI = math.pi
OUT = dict(protocol_sha256=H)
print('frozen protocol prefix sha256', H, flush=True)

def strong(f):
    return dict(R=(G.W6F['full'] * f, G.W6F['gold'] * f), Rs=(G.W6F['full_soft'] * f, G.W6F['gold_soft'] * f))

def point_A(ps, loops=2):
    MU, gU = ps.MU(loops)
    f = math.sqrt(2) * MU / gU
    return dict(M_b=MU, g=gU, f=f, Lambda_4pif=4 * PI * f, Lambda_NDA=4 * PI * f / math.sqrt(24), **strong(f))

# ---------------- controls (B2): the record's values
psB2 = G.PSRun(with_sigma=False)
A_B2 = point_A(psB2)
print(f"control B2: M_U = {A_B2['M_b']:.5e} (W3 8.6312e14), g_U = {A_B2['g']:.5f}, f = {A_B2['f']:.4e} (W3 m1 2.197e15)", flush=True)
OUT['B2_control_A'] = A_B2

# ---------------- S1s / S2s with Sigma
ps = G.PSRun(with_sigma=True)
A = point_A(ps)
OUT['S1s'] = dict(A, Lambda_star=A['Lambda_4pif']); OUT['S2s'] = dict(A, Lambda_star=A['Lambda_NDA'])
print(f"S1s/S2s (two loop, W3 form, Sigma): M_b = {A['M_b']:.5e} GeV, g_U = {A['g']:.5f}, f = {A['f']:.5e}; "
      f"4 pi f = {A['Lambda_4pif']:.4e}, NDA = {A['Lambda_NDA']:.4e}; R = [{A['R'][0]:.4e}, {A['R'][1]:.4e}], "
      f"Rs = [{A['Rs'][0]:.4e}, {A['Rs'][1]:.4e}]", flush=True)
sens = {}
sens['one_loop'] = point_A(ps, loops=1)
sens['yukawa_zero'] = point_A(G.PSRun(with_sigma=True, ymode='none'))
F05 = G.gr.fit_F(0.5)
y4 = 4 * F05['y'] ** 2 + 15 * F05['s'] ** 2
sens['yukawa_F05_fixed'] = point_A(G.PSRun(with_sigma=True, ymode='fixed', y4fixed=(y4, y4, y4)))
sens['yukawa_F05_fixed']['Y4'] = y4
for k, v in sens.items():
    print(f"   sensitivity {k:18s}: M_b = {v['M_b']:.5e}, g = {v['g']:.5f}, f = {v['f']:.5e} "
          f"(x{v['f'] / A['f']:.4f} of the primary f)", flush=True)
OUT['S1s_sensitivity'] = sens

# ---------------- S3s / S4s with Sigma, per threshold c
OUT['N3'] = {}
for c in (G.C_CLASSN, -3.1, -1.9, G.C_COMPACT, 0.0):
    for nda in (False, True):
        name = ('S4s' if nda else 'S3s')
        roots, mn, v0 = G.n3_roots(ps, c, nda, True)
        rows = [dict(r, **strong(r['f'])) for r in roots]
        ba = G.b_above(True, c)
        OUT['N3'][f'{name}|c={c}'] = dict(c=c, nda=nda, b_above=[float(ba[0]), float(ba[1])], roots=rows,
                                          min_abs_mismatch=mn, mismatch_at_mR=v0)
        rs = '; '.join(f"M_b {r['M_b']:.5e} ({r['M_b'] / G.MR:.3f} m_R), g {r['g']:.5f}, f {r['f']:.5e}, "
                       f"Lambda_* {r['Lambda']:.4e}, R [{r['R'][0]:.4e}, {r['R'][1]:.4e}]" for r in rows) or 'NO-POINT'
        print(f"{name} c = {c:+.2f} (b_above = ({float(ba[0]):+.3f}, {float(ba[1]):+.3f})): mismatch at m_R {v0:+.4f}, "
              f"min |mismatch| {mn:.4f}: {rs}", flush=True)
# B2 controls of N3 (record): compact 5.0417e14 / 6.4512e14; class N none / 4.6885e13
for c, nda in ((G.C_COMPACT, False), (G.C_COMPACT, True), (G.C_CLASSN, False), (G.C_CLASSN, True)):
    roots, mn, v0 = G.n3_roots(psB2, c, nda, False)
    print(f"control B2 N3 c = {c:+.2f} {'NDA' if nda else '4pif'}: {[('%.5e' % r['M_b']) for r in roots] or 'none'}", flush=True)
    OUT.setdefault('B2_control_N3', {})[f'c={c}|{"NDA" if nda else "4pif"}'] = [r['M_b'] for r in roots]

# ---------------- the record's B2 points (variant)
B2P = {'S1': (8.6312e14, 2.197e15), 'S3': (5.0417e14, 1.284e15), 'S4': (6.4512e14, 1.643e15)}
OUT['B2_points'] = {k: dict(M_b=m, f=f, **strong(f)) for k, (m, f) in B2P.items()}
for k, v in OUT['B2_points'].items():
    print(f"B2 point {k}: M_b {v['M_b']:.4e}, f {v['f']:.4e}, R [{v['R'][0]:.4e}, {v['R'][1]:.4e}], "
          f"Rs [{v['Rs'][0]:.4e}, {v['Rs'][1]:.4e}]", flush=True)

json.dump(OUT, open(HERE / 'glm_scales_output.json', 'w'), indent=1, default=float)
print('done', flush=True)
