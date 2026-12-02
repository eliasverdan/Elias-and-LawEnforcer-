"""One-time working-manuscript correction and immutable results append."""
from pathlib import Path
import shutil,hashlib,json
R=Path('..');P=R/'../archive/papers/reading_A';O=R/'results';backup=O/'correlated_before'
if backup.exists():raise SystemExit('Existing snapshot: do not rerun this one-time authoring script')
backup.mkdir()
for p in P.glob('*.tex'):
 if p.name!='sec3b_correlated.tex':shutil.copy2(p,backup/p.name)
for p in [P/'main.pdf',R/'finite_geometry_reading_A_draft.pdf']:shutil.copy2(p,backup/p.name)

def edit(name,replacements):
 p=P/name;v=p.read_text(encoding='utf-8-sig')
 for old,new in replacements:
  if v.count(old)!=1:raise ValueError((name,'expected unique replacement',old[:100],v.count(old)))
  v=v.replace(old,new)
 p.write_text(v,encoding='utf-8')

edit('sec3_triple.tex',[
 ('\\subsection{Inner fluctuations and the Higgs content}',r'\subsection{Linear fluctuation spans}'),
 ('[Higgs content]','[Complex spans and projected representations]'),
 ('rank-one slice. A nonlinear composite ansatz requires an additional\nrestriction and does not follow from this linear-span calculation.',
  'rank-one linear slice. This calculation does not determine the nonlinear\nimage of correlated fluctuations. Proposition~\\ref{prop:correlated-image}\nderives that image for the real algebra and this precise seed; its\ncomposite relations require no additional imposed restriction.')])

edit('main.tex',[
 (r'\input{sec3_triple}',r'\input{sec3_triple}'+'\n'+r'\input{sec3b_correlated}'),
 ('21 September 2026 (stable portal and full-field running revision)','21 September 2026 (correlated fluctuation revision)'),
 ('Weyl Grassmann bilinear. Composite scalar restrictions, the shear-map\nidentification and its frame prescription are separate hypotheses; none\nfollows from the fluctuation dimensions.',
  'Weyl Grassmann bilinear. For the precise quaternionic/Segre seed the\ncorrelated fluctuation map derives twenty scalar coordinates and composite\nrelations. Enlarging them to eighty independent EFT coordinates is a new\ninput. The shear-map identification and its frame prescription remain\nseparate hypotheses.'),
 ('inputs families, Yukawa values, cutoff moments, two vacuum choices and a\nEuclidean spacetime spectral action.',
  'inputs families, Yukawa values, cutoff moments, a vacuum prescription\nand a Euclidean spacetime spectral action.'),
 ('proofs establish the stated algebra reduction, fluctuation space and\nclassical fermionic prescription.',
  'proofs establish the algebra reduction, linear spans and classical\nfermionic prescription. The actual correlated image of the stated seed\nhas twenty scalar coordinates; its induced action still selects the wrong\nvacuum and requires additional quantum counterterms.'),
 (r'\bibitem{CCvS2015}',r'\bibitem{CCvSPert} A.~Chamseddine, A.~Connes, W.~van Suijlekom, \emph{Inner Fluctuations in Noncommutative Geometry without the first order condition}, \href{https://arxiv.org/abs/1304.7583}{arXiv:1304.7583}.'+'\n'+r'\bibitem{CCvS2015}')])

edit('sec1_intro.tex',[
 ('algebra is Pati--Salam; the inner fluctuations of the Chamseddine--Connes-form\nDirac operator close on \\((1,2,2)\\oplus(10,1,3)\\oplus(6,1,1)\\) and nothing\nelse;',
  'algebra is Pati--Salam. The complex-span projection has eighty real\ncoordinates, but the actual real-algebra fluctuation image of the stated\nseed has twenty, with a quaternionic Higgs and a composite Majorana block\n(Proposition~\\ref{prop:correlated-image});'),
 ('reproduces the gauge-unification boundary calculation of \\cite{CCvS2015}.',
  'reproduces a gauge-unification boundary calculation of \\cite{CCvS2015};\nit is not the running of the corrected twenty-coordinate image.')])

edit('sec9_dynamics.tex',[
 ('All \\(8+72=80\\) real scalar coordinates are independent. Rank one will',
  'All \\(8+72=80\\) real scalar coordinates are independent. This is an\nexplicit enlargement of the twenty-coordinate correlated image in\nProposition~\\ref{prop:correlated-image}, not its derived action. Rank one will')])

edit('sec7_spectral.tex',[
 ('retained as tests of this spectral branch.',
  'retained as tests of those declared scenarios. They are not RG or\nmatching results for the actual twenty-coordinate image in\nSection~\\ref{sec:correlated}, whose induced action is derived there.'),
 ('physical fluctuation space (bidoublet \\(8\\) plus \\(H\\) \\(72\\), real fields',
  'independent ambient scalar space (bidoublet \\(8\\) plus \\(H\\) \\(72\\), real fields'),
 ('With the additional composite restriction (not implied by the linear\nfluctuation calculation), the one-loop coefficients of the composite\nscenario (bidoublet plus the rank-one \\(\\Sigma\\)) are',
  'For the historically adopted composite spectrum and canonical kinetic\nterms, the one-loop coefficients are'),
 ('and a Higgs estimate of roughly \\(177\\)--\\(178\\) GeV without singlet\nmixing. At tree level,',
  'and a Higgs estimate of roughly \\(177\\)--\\(178\\) GeV without singlet\nmixing. In the independent complex-bidoublet treatment at tree level,'),
 ('Finally, the geometry cannot yet inherit these SM controls. In the strict\ntrace potential the portal couples to the heavier doublet, and the\nrank-one Majorana configuration has transverse negative directions',
  'Finally, the geometry cannot yet inherit these SM controls. In the\nindependent complex-bidoublet treatment the portal couples to the heavier\ndoublet, and the unrestricted rank-one Majorana block has negative directions'),
 ('(Proposition~\\ref{prop:spectral-saddle}). A valid application requires a',
  '(Proposition~\\ref{prop:spectral-saddle}). For the actual quaternionic\nimage there is one Higgs doublet with a surviving portal, but\nProposition~\\ref{prop:correlated-vacuum} proves a separate vacuum\nobstruction. A valid application requires a'),
 ('The universal mass term \\(-\\mu^2\\Tr\\Phi^2\\) of the spectral action does not',
  'In the independent ambient-field treatment, the universal mass term\n\\(-\\mu^2\\Tr\\Phi^2\\) of the spectral action does not'),
 ('condition is the purity of \\(\\ell\\) (Proposition~\\ref{prop:pure}).',
  'condition is the purity of \\(\\ell\\) (Proposition~\\ref{prop:pure}).\nThese ambient vacuum choices are not all coordinates of the precise\nquaternionic seed. Its actual image, global minimum and surviving\ninstabilities are derived in Section~\\ref{sec:correlated-action}.')])

edit('sec8_status.tex',[
 ('algebra results, the stated fluctuation space, and the corrected',
  'algebra results, the linear spans and actual correlated fluctuation\nimage, and the corrected'),
 ('The quantum calculations establish the restricted Higgs--',
  'For the original quaternionic/Segre seed, Proposition~\\ref{prop:correlated-image}\nderives twenty scalar coordinates and their induced kinetic metric.\nProposition~\\ref{prop:correlated-vacuum} proves that the strict trace\npotential still fails: the high-scale candidate has ten negative physical\ndirections and the global minimum preserves the wrong symmetry. Its\nHiggs portal survives. The gauge-loop functional in\nSection~\\ref{sec:correlated-quantum} generates interactions outside the\ntree trace potential; the later eighty-field beta functions do not apply\nto this curved image. No physical light-singlet fit is established there.\n\nThe quantum calculations establish the restricted Higgs--'),
 ('The strict fundamental-\\(H\\) spectral potential has \\(56\\) real negative',
  'The previous implication that nonlinear composite fields required an\nextra imposed restriction is superseded for this precise seed. The\nlinear-span dimensions remain valid; they were not a physical field count.\nThe separate enlarged EFT is retained with that distinction explicit.\n\nThe strict fundamental-\\(H\\) spectral potential has \\(56\\) real negative')])

edit('appA_numerics.tex',[
 ('has rank two, refuting the earlier rank-one-slice interpretation.',
  'has rank two, refuting an ordinary rank-one linear-slice interpretation.\nIt does not refute a nonlinear correlated image; A.22 derives that image.')])
with (P/'appA_numerics.tex').open('a',encoding='utf-8') as f:f.write(r'''

\paragraph{A.22: correlated real-algebra fluctuations (2026-09-21).}\mbox{}\par
The immutable protocol is
\path{RESULTS_2026-09-21_correlated_fluctuations.md}; proofs and complete
scope are in \path{CORRELATED_FLUCTUATIONS_2026-09-21.md}.
\path{scripts/correlated_exact.py} gives \(42\) exact checks of
normalization, tensor self-adjointness, the direct and expanded map,
composition, covariance, traces and kinetic metric. The actual image
has \(20\) real coordinates off the cone vertex; the vertex metric
rank is \(4\). See \path{results/correlated_exact_run3_output.txt}.
\path{scripts/correlated_vacuum.py} gives \(10\) checks, the global
square certificate, and exact generalized Hessians, with sixty separate
directional second-derivative checks. At \(c_2=2,c_4=1\) the high-scale
saddle has masses squared \((-7/2)^{[4]},(-4)^{[6]},0^{[9]},8^{[1]}\).
See \path{results/correlated_vacuum_run3_output.txt}.
\path{scripts/correlated_quantum.py} gives \(13\) checks of the gauge
logarithmic polynomial, its independent Dirac-metric construction, the
SM \(9/8\) gauge coefficient, nonclosure of spectral relations, a
sectional curvature \(-1/4\), and the stationary-saddle supertrace
\(209+99-2=306\). See
\path{results/correlated_quantum_run4_output.txt}.
The quantum result is a general vector diagnostic plus determinant
counts at an unstable saddle, not a full quantum action or pole fit.
Initial square-versus-rectangular matrix units, symbolic assumptions,
structural eigenvalue comparison and JSON key serialization defects
were corrected and rerun. An expensive polynomial expansion was
interrupted and replaced by a checked invariant Hessian. All initial
logs and relevant sources are retained; no frozen criterion was changed.
''')

note=R/'RESULTS_2026-09-21_correlated_fluctuations.md';frozen=note.read_text(encoding='utf-8')
marker='(Results follow below; nothing above this line was edited after the run.)'
assert frozen.rstrip().endswith(marker)
digest=hashlib.sha256(frozen.encode('utf-8')).hexdigest()
with note.open('a',encoding='utf-8') as f:f.write('\n\n## Results recorded after the runs\n\n'+(R/'CORRELATED_FLUCTUATIONS_2026-09-21.md').read_text(encoding='utf-8'))
(O/'correlated_frozen_sha256.json').write_text(json.dumps(dict(prefix_sha256=digest,prefix_length=len(frozen)),indent=2),encoding='utf-8')
print('MANUSCRIPT_SCOPE_CORRECTIONS_COMPLETE',flush=True)
print('FROZEN_PREFIX_SHA256',digest,flush=True)
