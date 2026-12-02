# Absolute normalization of the forced \(D_2\) carrier (SC279)

## Outcome

The normalization gap left by SC278 closes internally in the SC226
convention.  The complete \(2+1+1\) contribution is

\[
 \boxed{
 \tau_{211}\!\left(h(D_{F_0}^2)\right)
 =\frac1{(2\pi)^3}
 \int_{\mathfrak a_{211}^*}
 h(|\nu|^2)\,p_{211}^{\mathrm{red}}(\nu)\,d\nu
 }
\]

where

\[
 p_{211}^{\mathrm{red}}(x,y)
 =\frac{x^2+\tfrac14}{4}
  \frac{y^2+\tfrac14}{4}
  \frac{y-x}{2}\coth\!\left(\frac{\pi(y-x)}2\right)
\]

and \(d\nu\) is Euclidean measure on

\[
 \mathfrak a_{211}^*
 =\{(t_0,t_0,t_3,t_4):2t_0+t_3+t_4=0\}.
\]

There is no arbitrary coefficient.  The factors are

\[
 \underbrace{(2\pi)^{-2}}_{\text{continuous Fourier measure}}
 \underbrace{\frac1{2\pi}}_{D_2\text{ orbit degree}}
 \underbrace{\frac{2}{2}}_{S_9\text{ multiplicity}/W_{211}}
 =\boxed{(2\pi)^{-3}}.
\]

No monolith edit has been made.

## 1. The normalization is already encoded in SC226

SC226 fixes the minimal-series trace as

\[
 \tau_{\min}(h)
 =\frac4{(2\pi)^3|S_4|}
 \sum_{a=1}^4\int_{\mathfrak a^*}
 h(|\lambda|^2+\tfrac12)\rho_a(\lambda)\,d\lambda.
\]

Thus each continuous spectral coordinate uses Fourier measure
\(d\lambda/(2\pi)\), and integration over a full parameter space is divided
by the appropriate Weyl group.

The \(2+1+1\) carrier has only two continuous coordinates.  Its continuous
factor is therefore \((2\pi)^{-2}\).  The missing third inverse \(2\pi\) is
not optional: it is the formal degree of the collapsed rank-one discrete
orbit in precisely the same normalization.

## 2. Deriving the \(D_2\) orbit degree by residue

The SC226 even rank-one factor is

\[
 q_{\mathrm e}(u)=\frac u2\tanh\frac{\pi u}{2}.
\]

Its first discrete-series pole is at \(u=i\), and

\[
 \operatorname*{Res}_{u=i}q_{\mathrm e}(u)
 =\frac{i}{\pi}.
\]

Rank-one inversion over the full line carries the SC226 coefficient

\[
 \frac1{(2\pi)|W(A_1)|}=\frac1{4\pi},
 \qquad |W(A_1)|=2.
\]

Taking the contour residue therefore gives the positive discrete mass

\[
 \begin{aligned}
 d_{\mathrm{SC226}}(D_2^+\cup D_2^-)
 &=\frac1{4\pi}\,(2\pi)
   \left|\operatorname*{Res}_{u=i}q_{\mathrm e}(u)\right|\\
 &=\frac1{4\pi}\,(2\pi)\frac1\pi\\
 &=\boxed{\frac1{2\pi}}.
 \end{aligned}
\]

This is the degree of the full reflection orbit.  A reflection in the
disconnected \(O(2)\) block interchanges the connected \(D_2^+\) and
\(D_2^-\) representations, so they must not be counted once more as two
independent full-Levi carriers.

This residue mechanism is the rank-one instance of the general fact that
discrete series enter the Plancherel formula as discrete masses while
generalized principal series are induced from them.  Harish--Chandra's
rank-one formula displays the principal and discrete terms together; see
[Herb--Sally, Section 2](https://arxiv.org/pdf/1101.3753).  Camporesi's general
vector-bundle inversion then induces these discrete Levi data along the
remaining split coordinates; see
[Camporesi, Theorem 4.3](https://msp.org/pjm/1997/179-2/pjm-v179-n2-p04-s.pdf).

## 3. Independent adjoint-gamma check

Let

\[
 \rho_1=\operatorname{Ind}_{W_{\mathbb C}}^{W_{\mathbb R}}
 (z/|z|)
\]

be the weight-two discrete parameter.  Its trace-free adjoint parameter is

\[
 \operatorname{Ad}^0\rho_1
 =\operatorname{sgn}\oplus
 \operatorname{Ind}_{W_{\mathbb C}}^{W_{\mathbb R}}(z/|z|)^2.
\]

Using

\[
 \Gamma_{\mathbb R}(1)=1,\quad
 \Gamma_{\mathbb R}(2)=\frac1\pi,\quad
 \Gamma_{\mathbb C}(1)=\frac1\pi,\quad
 \Gamma_{\mathbb C}(2)=\frac1{2\pi^2},
\]

the SC226-normalized adjoint factor is

\[
 \pi
 \frac{\Gamma_{\mathbb R}(2)}{\Gamma_{\mathbb R}(1)}
 \frac{\Gamma_{\mathbb C}(2)}{\Gamma_{\mathbb C}(1)}
 =\pi\left(\frac1\pi\right)\left(\frac1{2\pi}\right)
 =\frac1{2\pi}.
\]

Thus the gamma-factor and residue calculations agree exactly.

## 4. The relative Weyl group has order two

A generic point of \(\mathfrak a_{211}^*\) has eigenvalue pattern

\[
 (a,a,b,c),\qquad a,b,c\text{ distinct}.
\]

The permutations normalizing this block pattern form

\[
 S_2^{\rm block}\times S_2^{\rm singleton},
\]

of order four.  The first factor already lies in the disconnected Levi.
Therefore

\[
 W_{211}
 =N_K(A_{211})/(K\cap M_{211}),
 \qquad |W_{211}|=\frac4{2}=2.
\]

The nontrivial element exchanges the two singleton blocks.  The six possible
placements of the two-dimensional block are conjugate standard parabolics;
they are not six separate spectral carriers.

## 5. The full-Levi multiplicity is two

The extremal \(S_9\) weights for the block-plane rotation are

\[
 (n_{12},n_{34})=(2,1),(2,-1),(-2,1),(-2,-1).
\]

The central singleton flip
\(\operatorname{diag}(1,1,-1,-1)\) acts by \(-1\) on all four, selecting
the unique odd extension.  The \(O(2)\) reflection pairs the \(+2\) and
\(-2\) weight spaces.  Hence the resulting irreducible full-Levi orbit occurs
with multiplicity

\[
 m_{211}=\dim S_9[n_{12}=2]=2.
\]

Consequently

\[
 \frac{m_{211}}{|W_{211}|}=\frac22=1.
\]

This cancellation is why the final coefficient is especially simple.

## 6. Absolute heat coefficients

SC278 derived the reduced asymptotics

\[
 \int e^{-t|\nu|^2}p_{211}^{\rm red}(\nu)d\nu
 \sim\frac{3\sqrt\pi}{64\sqrt2}t^{-7/2}
 \qquad(t\downarrow0)
\]

and

\[
 \int e^{-t|\nu|^2}p_{211}^{\rm red}(\nu)d\nu
 \sim\frac1{256}t^{-1}
 \qquad(t\to\infty).
\]

The absolute contribution is therefore

\[
 \boxed{
 \Theta_{211}(t)
 \sim\frac{3\sqrt\pi}{64\sqrt2(2\pi)^3}t^{-7/2}
 \quad(t\downarrow0)
 }
\]

and

\[
 \boxed{
 \Theta_{211}(t)
 \sim\frac1{256(2\pi)^3}t^{-1}
 \quad(t\to\infty).
 }
\]

Numerically,

\[
 \frac{3\sqrt\pi}{64\sqrt2(2\pi)^3}
 \simeq2.3684\times10^{-4},
 \qquad
 \frac1{256(2\pi)^3}
 \simeq1.5747\times10^{-5}.
\]

## 7. What is and is not closed

The following are now fixed without a new postulate:

- the full \(2+1+1\) density;
- its finite-component parity;
- the \(D_2^+\cup D_2^-\) orbit degree;
- the relative Weyl quotient;
- the \(S_9\) multiplicity;
- the absolute trace and heat coefficients in SC226 units.

What remains is no longer a normalization problem.  The physical programme
must replace the four-channel minimal carrier by the direct sum of the minimal
and \(2+1+1\) carriers everywhere: the weak-generator kernel, modular weight,
off-vacuum common domain, and relative spectral action all have to be rebuilt
on that complete carrier.

## Reproduction

Run:

```powershell
python scripts/279_d2_absolute_plancherel_normalization.py
```
