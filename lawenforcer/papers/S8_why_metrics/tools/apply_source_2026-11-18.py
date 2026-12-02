# 18 Nov 2026. Applies blocks A-D of spectral_route_2026-09/notes/source_form_2026-11-18/working/REFEREE_SF.txt to
# S8_src.tex (the source side of (P); Remark rem:lambda; the source form of assumption (iv); a sentence on
# irreducibility), adds one paragraph on helicity two to block C (mine, not refereed), and adds seven references.
import io, os, re, shutil, sys
here = os.path.dirname(os.path.abspath(__file__))
repo = os.path.abspath(os.path.join(here, '..', '..', '..'))
rep = io.open(os.path.join(repo, "code/studies/source_form_2026-11-18/working/REFEREE_SF.txt"),
              encoding='utf-8').read().replace('\r\n', '\n')
def block(name):
    m = re.search(r'^----- BEGIN LATEX ' + name + r'\n(.*?)\n----- END LATEX ' + name + r'$', rep, re.M | re.S)
    assert m, name
    return m.group(1)
A, B, C, D = block('A'), block('B'), block('C'), block('D')

helicity = r"""The same holds for a premise on the helicity. Among the eleven modules only \(Y\oplus\mathbf1\) has a vector of
helicity two and boost weight zero, since in \((j_1,j_2)\) that needs \(m_1=m_2=\pm1\). So by
Lemma~\ref{wn:lem:weights}(i) the requirement that the internal field have physical modes of helicity two selects the
module at once, for gauge planes of any origin. By Theorem~\ref{wn:thm:six} it leaves every \(\lambda<-1/4\), and it is
(N3a) for the planes \(k\odot V_1\) that fixes \(-1/2\). An equivalence principle for the internal field, read as
helicity two, is therefore again the graviton under another name.

A count of currents does not replace the premise."""
a0 = "A count of currents does not replace the premise."
assert C.count(a0) == 1
C = C.replace(a0, helicity, 1)

src = os.path.join(here, 'S8_src.tex')
pre = os.path.join(here, 'S8_src_pre_source_2026-11-18.tex')
if not os.path.exists(pre):
    shutil.copyfile(src, pre)
s = io.open(src, encoding='utf-8', newline='').read()
nl = '\r\n' if '\r\n' in s else '\n'
s = s.replace('\r\n', '\n')
def once(a):
    if s.count(a) != 1:
        print('anchor count', s.count(a), ':', a[:70]); sys.exit(1)
a = r"\subsection{What (P) identifies, and what it assumes}\label{fib:sub:status}"
once(a); s = s.replace(a, A + '\n\n' + a, 1)
a = "%%BIG 803-859%%"
once(a); s = s.replace(a, B, 1)
a = r"\begin{remark}[Scope]\label{wn:rem:scope}"
once(a); s = s.replace(a, C.rstrip('\n') + '\n\n' + a, 1)
a = r"quantisation needs ghosts for ghosts, so \(B\) on \(T\) is not the whole inner product of its unphysical sector. A"
once(a); s = s.replace(a, a[:-2] + '\n' + D + '\nA', 1)
io.open(src, 'w', encoding='utf-8', newline='').write(s.replace('\n', nl))

asm = os.path.join(here, 'assemble.py')
t = io.open(asm, encoding='utf-8', newline='').read()
lines = [l.strip() for l in rep.split('\n') if re.match(r"\s+'(Weinberg1964b|Deser1970|BoulwareDeser1975|vanDamVeltman1970|Zakharov1970|Belinfante1940|Rosenfeld1940)': r\"", l)]
assert len(lines) == 7, len(lines)
anchor = " 'Witten1988':"
if 'Weinberg1964b' not in t:
    assert anchor in t
    add = ''.join(' ' + l + ('\r\n' if '\r\n' in t else '\n') for l in lines)
    io.open(asm, 'w', encoding='utf-8', newline='').write(t.replace(anchor, add + anchor, 1))
print('ok')
