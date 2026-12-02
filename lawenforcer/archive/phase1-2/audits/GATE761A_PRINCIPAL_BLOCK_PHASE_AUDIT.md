# Gate 761A principal-block phase audit

**Status:** diagnostic calculation passed; **no global interior Wilson-line
vacuum** was found for the frozen one-block benchmark.

This audit is subordinate to Gate 761.  It does not alter any canonical gate
and it is not a Card-A engine pass.

## Question and no-fit scope

The coupled principal-response prototype adds one positive two-channel
boundary response to the already frozen Gate-761 continuum core.  The question
is whether changing the overall strength of that response can stabilize

\[
0<\theta_\star<\pi,
\]

or whether the vacuum only jumps between the two endpoints.  The bulk masses
and response card were kept exactly as written in
`GATE761A_COUPLED_PRINCIPAL_RESPONSE_PROTOTYPE.py`:

\[
m_Q=(0.30,0.60,0.90),\qquad m_L=(0.20,0.50,0.80),
\]

\[
(\mu,h_L,h_R,\lambda_L,\lambda_R)=(0.6,1.0,1.2,0.10,0.50).
\]

No measured quantity, fit target or optimizer was used.  The overall response
weight \(w\geq0\) is treated only as a control coordinate for mapping the phase
structure.  Its numerical size is normalization-dependent and is not a
physical multiplicity.

## Exact one-variable reduction

Set

\[
s=\sin^2(\theta/2),\qquad 0\leq s\leq1.
\]

For the frozen hypercharge angle \(\beta_Y=\pi/4\), the exact 11-dimensional
gauge determinant reduces pointwise in Euclidean momentum to

\[
2\log\!\left(1+\frac{\sin^2\theta}{2\sinh^2q}\right)
+\log\!\left(1+\frac{3\sin^2\theta}{4\sinh^2q}\right).
\]

Its maximum discrepancy from the direct 11-by-11 determinant on the audit
grid is \(7.46\times10^{-14}\).  Every frozen opposite-projector fermion factor
is of the form \(\log(1-r(q)s)\), with \(0<r(q)<1\) for \(q>0\) and the
integrable endpoint value \(r(0)=1\).

For the principal bridge, the exact determinant lemma gives

\[
\frac{D(q,s)}{D(q,0)}=1+c(q)s,
\]

where, writing \(x=\lambda_L^2/(q+h_L)\) and
\(y=\lambda_R^2/(q+h_R)\),

\[
c(q)=\frac{(k_N-k_D)(x-y)}{(k_D-x)(k_N-y)}>0.
\]

Consequently the complete benchmark potential is exactly

\[
V_w(s)=C(s)-wB(s),
\]

with \(B(s)=\int dq\,q^3\log(1+c(q)s)/(8\pi^2)\) strictly increasing.

## Global endpoint test

There is no need to scan arbitrary values of \(w\).  Define the endpoint
coexistence value

\[
w_\times=\frac{C(1)}{B(1)}.
\]

If

\[
G(s)=C(s)-w_\times B(s)>0\quad(0<s<1),
\]

then the conclusion follows for every nonnegative \(w\):

- for \(w<w_\times\), \(V_w(s)=G(s)+(w_\times-w)B(s)>V_w(0)\);
- for \(w>w_\times\),
  \(V_w(s)-V_w(1)=G(s)+(w-w_\times)[B(1)-B(s)]>0\);
- at \(w=w_\times\), only the two endpoints are degenerate.

The endpoint-resolved numerical test used
\(H(s)=G(s)/[s(1-s)]\), so that zeros forced at \(s=0,1\) do not hide the
interior margin.

| cutoff / order | open Chebyshev nodes | \(w_\times\) | minimum \(H(s)\) |
|---:|---:|---:|---:|
| 12 / 72 | 2,047 | 998.6860138 | 0.06753956 |
| 16 / 112 | 4,095 | 998.6861152 | 0.06753936 |
| 20 / 160 | 8,191 | 998.6861153 | 0.06753930 |

The analytic endpoint limits of \(H\) are also positive:

\[
H(0^+)=0.13509662,\qquad H(1^-)=0.06753928.
\]

The maximum change in the reported phase quantities between the last two
resolution levels is \(9.47\times10^{-8}\).  This is a strong converged
numerical certificate, though not an interval-arithmetic proof over the
continuum.

## Local versus global minima

The endpoint local-stability thresholds and the global coexistence value are

\[
w_{\pi,\mathrm{loc}}=915.9865513
<w_\times=998.6861153
<w_{0,\mathrm{loc}}=1155.3955050.
\]

This ordering is the signature of a first-order endpoint transition with a
bistable interval.  There is one small nuance: a narrow **metastable** interior
local-minimum branch exists for

\[
914.7931307<w<915.9865513.
\]

At the representative midpoint \(w=915.3898410\), it lies at
\(s=0.99746546\), or \(\theta=3.04086166\), and its energy is
\(0.06979625\) above the \(\theta=0\) vacuum.  It therefore never becomes the
vacuum and disappears into the \(\theta=\pi\) endpoint well before the global
transition.

## Decision

For this frozen one-principal-block benchmark, increasing the boundary
response does not produce the required partially activated Wilson line.  It
eventually causes a first-order jump

\[
\theta_\star:0\longrightarrow\pi.
\]

Thus the block can compete with and even reverse the Wilson potential, but it
does not yield the desired electroweak-breaking interior vacuum.  The next
meaningful test is the complete chiral, multichannel and neutral-Nambu Card-A
response.  Those sectors can supply independent angular form factors; merely
retuning the normalization of this single response cannot.

This conclusion is deliberately limited to the frozen synthetic card and its
second-order principal response.  It is not a proof that every mathematically
possible one-block card has endpoint-only behavior, and it does not replace
the missing first-order fermion/Pfaffian construction.

## Reproduction

Run:

```powershell
python audits/GATE761A_PRINCIPAL_BLOCK_PHASE_AUDIT.py
```

The script fails closed if the exact gauge factorization, coexistence
inequality, threshold ordering, stationary-branch classification or numerical
convergence checks fail.
