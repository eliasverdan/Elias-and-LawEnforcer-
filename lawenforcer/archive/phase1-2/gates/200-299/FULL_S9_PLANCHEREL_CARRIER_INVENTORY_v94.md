# Full (S_9) Plancherel-carrier inventory (SC277)

## Outcome

The four SC226 (M)-character channels are **not** the full Plancherel carrier
of the homogeneous (S_9) spin bundle on

\[
 SL(4,\mathbb R)/SO(4).
\]

They are the minimal-principal-series sector. Camporesi's general inversion
formula also includes generalized principal series induced from discrete
series of cuspidal Levi subgroups. The (S_9) (K)-type forces a nonzero
sector of parabolic type

\[
 2+1+1.
\]

More precisely:

\[
 \boxed{
 \operatorname{Ind}_{P_{2,1,1}}^{SL(4,\mathbb R)}
 (D_2^+\otimes e^{i\nu})
 \quad\text{and}\quad
 \operatorname{Ind}_{P_{2,1,1}}^{SL(4,\mathbb R)}
 (D_2^-\otimes e^{i\nu})
 }
\]

occur for (\nu\in\mathbb R^2), with total (S_9)-multiplicity two for each
sign after summing compatible finite-component extensions.

The (2+2) cuspidal family does not occur, and (SL(4,\mathbb R)) itself has
no discrete series.

The exact Casimir calculation is even more consequential. On the two forced
(D_2^pm) sectors,

\[
 \boxed{D_{F_0}^2=|\nu|^2.}
\]

Thus the full spin Dirac operator has no (+\tfrac12) spectral gap. The
SC226 formula

\[
 D_{F_0}^2=|\lambda|^2+\frac12
\]

is valid only on its four minimal-principal-series channels.

The theorem therefore changes the programme status materially:

\[
 \boxed{\text{SC226 is a correct sector calculation, not the full physical spin trace}.}
\]

No monolith edit has been made.

## 1. Why the minimal inversion theorem does not apply

Camporesi's vector-bundle Fourier theory distinguishes two cases:

1. in special split-rank or rank-one situations, the minimal principal series
   is sufficient;
2. in general, inversion sums over all cuspidal parabolics (P_0=M_0A_0N_0)
   and all discrete-series representations of (M_0) containing the chosen
   (K)-type.

(SL(4,\mathbb R)/SO(4)) is not covered by the special minimal-only theorem
used in the SC226 interpretation. The general theorem must be applied. See
[Camporesi, Theorems 3.4 and 4.3](https://msp.org/pjm/1997/179-2/pjm-v179-n2-p04-s.pdf).

The real tempered dual of (GL(n,\mathbb R)) is assembled from Levi blocks of
size one and two, because only the (GL(2,\mathbb R)) blocks have nontrivial
relative discrete series. For (n=4), the possible cuspidal partitions are

\[
 1+1+1+1,\qquad2+1+1,\qquad2+2.
\]

The determinant-one restriction from (GL(4)) to (SL(4)) reduces the
continuous central parameter by one but does not remove these carrier types.
See [Mendes--Plymen, *Base change and K-theory for (GL(n,\mathbb R))*](https://arxiv.org/abs/math/0607522).

## 2. Exact (SO(4)) torus weights of (S_9)

SC226 gives

\[
 S_9|_{\operatorname{Spin}(4)}
 =(\mathbf4,\mathbf2)\oplus(\mathbf2,\mathbf4).
\]

Let (m_L,m_R) be the usual half-integral weights of the two (SU(2))
factors. For rotations in the (12) and (34) planes, the integral weights
are

\[
 n_{12}=m_L+m_R,
 \qquad n_{34}=m_L-m_R.
\]

Direct enumeration gives the one-plane multiplicities

| weight | (-2) | (-1) | (0) | (1) | (2) |
|---:|---:|---:|---:|---:|---:|
| multiplicity | 2 | 4 | 4 | 4 | 2 |

for either coordinate plane.

This is independently consistent with the exact SC275 matrices, whose plane
generator has absolute weights (0,1,2).

## 3. The (2+1+1) family is forced

For the cuspidal Levi of type (2+1+1), the connected compact part is
(SO(2)). The holomorphic and antiholomorphic (SL(2,\mathbb R)) discrete
series have compact weights

\[
 D_l^+:l,l+2,l+4,\ldots,
 \qquad
 D_l^-:-l,-l-2,-l-4,\ldots,
 \qquad l\ge2.
\]

Because (S_9) contains weight (+2) twice and weight (-2) twice,
Frobenius reciprocity gives

\[
 \sum_{\text{compatible extensions}}
 \dim\operatorname{Hom}_{K\cap M_0}(S_9,D_2^+)=2,
\]

\[
 \sum_{\text{compatible extensions}}
 \dim\operatorname{Hom}_{K\cap M_0}(S_9,D_2^-)=2.
\]

The disconnected finite part of (K\cap M_0) may split these two-dimensional
spaces among extensions of (D_2^pm), but cannot remove them: the finite
representation on each weight space decomposes into compatible characters.

No (D_l^pm) with (l\ge3) occurs because (S_9) has no weight of absolute
value greater than two.

The split component has dimension two, so each forced sector is a genuine
positive-measure continuous family parametrized by (\nu\in\mathbb R^2), not
an exceptional measure-zero representation.

## 4. Why the (2+2) family is absent

For the (2+2) Levi, the compact part is (SO(2)\times SO(2)). A tensor of two
genuine discrete series requires a torus weight satisfying

\[
 |n_{12}|\ge2,
 \qquad |n_{34}|\ge2.
\]

The exact (S_9) weight list contains no such pair. Its extremal weights are
of the form

\[
 (\pm2,\pm1)\quad\text{or}\quad(\pm1,\pm2),
\]

never ((\pm2,\pm2)). Hence

\[
 \operatorname{Hom}_{SO(2)\times SO(2)}
 (S_9,D_l^{\epsilon}\boxtimes D_m^{\eta})=0
\]

for every genuine discrete-series pair.

Finally (SL(4,\mathbb R)) has no group discrete series because

\[
 \operatorname{rank}SL(4,\mathbb R)=3
 \ne2=\operatorname{rank}SO(4).
\]

Thus the carrier inventory is complete at the level of cuspidal types:

- four minimal (M)-character families;
- the forced (D_2^+) and (D_2^-) (2+1+1) families;
- no (2+2) family;
- no group discrete series.

## 5. Exact Casimir and loss of the gap

In the manuscript normalization,

\[
 \rho_G=\left(\frac32,\frac12,-\frac12,-\frac32\right),
 \qquad |\rho_G|^2=5,
 \qquad |\rho_K|^2=\frac12.
\]

The (D_2) Levi discrete series has infinitesimal-character shift

\[
 \delta=\left(\frac12,-\frac12,0,0\right),
 \qquad |\delta|^2=\frac12.
\]

The two-dimensional unitary induction parameter (\nu) is constant on the
two-dimensional Levi block, so

\[
 \langle\delta,\nu\rangle=0.
\]

The (G)-Casimir is therefore

\[
 \Omega_G
 =\langle\delta+i\nu,\delta+i\nu\rangle-|\rho_G|^2
 =-|\nu|^2-\frac92.
\]

Parthasarathy's formula gives

\[
 \begin{aligned}
 D_{F_0}^2
 &=-\Omega_G+|\rho_K|^2-|\rho_G|^2\\
 &=|\nu|^2+\frac92+\frac12-5\\
 &=\boxed{|\nu|^2}.
 \end{aligned}
\]

The full spectrum consequently reaches zero continuously.

This does not by itself decide semifinite Fredholmness: that depends on the
new Plancherel density near (\nu=0). It does invalidate every argument that
uses a uniform (1/2) gap for the complete spin bundle.

## 6. Consequences for SC226--SC276

The following remain valid **within the minimal principal sector**:

- the four exact densities (\rho_a);
- their Weyl covariance;
- the SC228 (K_4) graph;
- the SC275 full-multiplicity weak matrices and conditional (H)-normalization;
- the SC276 descent obstruction.

The following are not established for the full physical spin Hilbert space:

- the four-channel trace as the complete spin trace;
- the (+1/2) uniform Dirac gap;
- heat moments computed solely from the four (\rho_a);
- spectral dimension and trace-class thresholds inferred without the
  (D_2^pm) carrier;
- any claim that the four-channel Weyl crossed product contains the complete
  interacting family.

In particular, the proposed “full vector-valued Plancherel transform” cannot
be obtained by finishing a four-channel Knapp--Stein matrix calculation. Its
carrier space was incomplete before that calculation began.

## 7. Exact next calculation

The next theorem is now:

> **(D_2^pm) Plancherel-measure theorem.** Compute the Harish--Chandra
> densities (p_{D_2^pm}(\nu)) for the (2+1+1) cuspidal parabolic in the
> normalization of SC226, including compatible finite-component extensions.
> Determine their behavior at (\nu=0) and infinity, then recompute the full
> spin heat trace, semifinite Fredholm criterion, spectral dimension, and
> relative trace thresholds.

Only after adding these sectors should the weak-operator kernel calculation be
resumed on the full carrier.

## Reproduction

Run:

```powershell
python scripts/277_full_s9_plancherel_inventory.py
```

Result: **31 PASS, 0 FAIL**.
