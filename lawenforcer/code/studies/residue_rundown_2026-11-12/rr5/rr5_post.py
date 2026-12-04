"""RR5 post-analysis of the certificates (after the main job; light: no flow, no search).
For each first failure with a certificate vector xi: its field content, the invariants I(xi), the M-overlap between
the direction run (e) and the certificate's own face normal -d(xi), and the linear estimate of the distance along
that normal, eps_fail x overlap and eps* x overlap (protocol s.3.4 (a): the face of xi has normal close to d(xi)).
Usage: python rr5_post.py > rr5_post_run<N>_output.txt"""
import sys, json, glob
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import rr5_lib as L
b = L.RR5(); S = b.S
d = np.load(L.HERE / 'rr5_setup.npz', allow_pickle=True)
b.M = d['M']; b.basis_un = d['basis_un']; b.nNM = float(np.sqrt(b.cN @ b.M @ b.cN))
E = {str(n): e for n, e in zip(d['named_names'], d['named'])}; E.update({f'r{j + 1}': e for j, e in enumerate(d['rand'])})
print(f'|cN|_M {b.nNM:.6g}')
for f in sorted(glob.glob(str(L.HERE / 'tol_*.jsonl'))):
    for l in open(f, encoding='utf-8'):
        r = json.loads(l)
        if not r.get('cert'):
            continue
        xi = np.array(r['cert']); I = S.M.B.val(xi); e = E[r['dir']]; dd, s = b.dual_un(I)
        cosv = float(-(dd @ b.M @ e)); lab, sig, info = b.label(xi)
        print(f"{r['set']} {r['dir']:16s} cert {lab} {sig}: norms R {info['normR']:.3f} L {info['normL']:.3f} P {info['normP']:.3f} S {info['normS']:.3f}; "
              f"sensitivity s(xi) {s / (I @ b.cN):.3f}; M-overlap of the run direction with the certificate's normal {cosv:+.3f}; "
              f"linear estimate along that normal: last pass {r['eps_star'] * abs(cosv):.3e}, first failure {r['first_fail']['eps'] * abs(cosv):.3e}")
