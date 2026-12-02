# Full-carrier geometric weak action (SC280)

## Outcome

The next structural gap closes after correcting which operator is being
transformed.  The constant spin matrix \(T_{ij}\) is not a global bundle
endomorphism.  It is the isotropy value of the canonical **left \(K\)-action**
on the homogeneous spin bundle

\[
 E_{S_9}=G\times_K S_9,
 \qquad G=SL(4,\mathbb R),\quad K=SO(4).
\]

Let

\[
 \mathcal H_{S_9}=L^2(G\times_KS_9)
 =\operatorname{Ind}_K^G(S_9).
\]

For \(k\in K\), define

\[
 [U(k)f](g)=f(k^{-1}g),
 \qquad f(gk')=S_9(k')^{-1}f(g).
\]

The six geometric generators are

\[
 \boxed{J_{ij}=dU(X_{ij}),\qquad X_{ij}=E_{ij}-E_{ji}.}
\]

They are orbital derivatives plus their spin-isotropy term.  At the base
point,

\[
 (J_{ij}f)(e)=T_{ij}f(e),
\]

but away from the base point the orbital part is essential for descent.

On the complete Plancherel transform they satisfy

\[
 \boxed{
 \mathcal FJ_{ij}\mathcal F^{-1}
 =\int_{\widehat G(S_9)}^{\oplus}
 d\pi(X_{ij})\otimes1_{\mathcal M_{\pi,S_9}}\,d\mu(\pi).
 }
\]

Consequently:

1. every \(J_{ij}\) preserves the irreducible representation label;
2. the minimal and \(2+1+1\) cuspidal families are never mixed;
3. in redundant induced coordinates the only possible off-diagonal support is
   a normalized Weyl graph representing the same irreducible \(\pi\);
4. there is no genuine two-frequency weak-generator kernel;
5. the generators have a common **algebraic** smooth core, but are not
   relatively bounded by the vertical Dirac;
6. the finite homogeneous heat trace lives on Plancherel multiplicity spaces,
   while the generators act on infinite representation spaces, so no common
   tracial fixed-domain algebra results.

Thus the SC275/SC276 kernel fork is resolved, but negatively for the physical
programme: the fixed fibre matrix failed because it omitted the orbital term;
restoring that term produces the correct descended generator but destroys the
bounded fixed-domain and finite-trace properties that motivated SC275.

No monolith edit has been made.

## 1. Why the fibre matrix alone fails

Represent a section by a right-equivariant function

\[
 f(gk)=\tau(k)^{-1}f(g),\qquad \tau=S_9.
\]

Pointwise multiplication by a constant matrix \(T\) gives

\[
 (Tf)(gk)=T\tau(k)^{-1}f(g).
\]

This is again equivariant only if

\[
 T\tau(k)=\tau(k)T\quad\forall k\in K.
\]

SC276 correctly found

\[
 \operatorname{End}_K(S_9)=\mathbb C1\oplus\mathbb CJ_{LR},
\]

so none of the six \(T_{ij}\) descends by itself.

The left action does descend:

\[
 [U(h)f](gk)
 =f(h^{-1}gk)
 =\tau(k)^{-1}f(h^{-1}g).
\]

At \(g=e\), for \(X\in\mathfrak k\),

\[
 \begin{aligned}
 [dU(X)f](e)
 &=\left.\frac d{dt}\right|_0 f(e^{-tX})\\
 &=\left.\frac d{dt}\right|_0
   \tau(e^{-tX})^{-1}f(e)\\
 &=d\tau(X)f(e).
 \end{aligned}
\]

Hence \(T_{ij}=d\tau(X_{ij})\) was the correct local spin term but not the
complete operator.

## 2. The complete carrier

The full induced representation decomposes as

\[
 \mathcal H_{S_9}
 \cong
 \bigoplus_{[P,\sigma]}
 \int_{\mathfrak a_P^*/W_\sigma}^{\oplus}
 \mathcal H_{\pi_{P,\sigma,\nu}}
 \otimes\mathcal M_{\pi_{P,\sigma,\nu},S_9}\,
 d\mu_{P,\sigma}(\nu),
\]

where

\[
 \mathcal M_{\pi,S_9}
 =\operatorname{Hom}_K(\mathcal H_\pi,S_9)^*.
\]

For this \(K\)-type the nonzero cuspidal data are:

- the four minimal-principal \(M\)-characters, each of multiplicity four;
- the full reflected \(D_2^+\cup D_2^-\) \(2+1+1\) orbit, of multiplicity
  two.

There is no \(2+2\) carrier and no group discrete series.

The earlier finite “four-channel carrier” retained only the multiplicity data
needed to evaluate invariant radial multipliers.  It was not the full Hilbert
space on which the represented group acts: each direct-integral fibre also
contains the representation Hilbert space \(\mathcal H_\pi\).  The orbital
part of \(J_{ij}\) acts there.

Camporesi identifies \(L^2(G,S_9)\) with the induced representation and gives
its direct-integral decomposition over the complete tempered support; see
[Corollary 2.2 and Theorem 4.3](https://msp.org/pjm/1997/179-2/pjm-v179-n2-p04-s.pdf).
The range and normalized-Weyl compatibility of homogeneous-bundle Fourier
transforms are also the setting of
[Olbrich--Palmirotta](https://arxiv.org/abs/2202.06905).

## 3. Exact spectral support of the generators

The Plancherel transform is an intertwiner for the represented left
\(G\)-action:

\[
 \mathcal FU(h)\mathcal F^{-1}
 =\int_{\widehat G(S_9)}^\oplus
 \pi(h)\otimes1_{\mathcal M_{\pi,S_9}}\,d\mu(\pi).
\]

Differentiating at \(h=e^{tX}\) gives

\[
 \mathcal FJ_X\mathcal F^{-1}
 =\int^\oplus d\pi(X)\otimes1\,d\mu(\pi).
\]

This is decomposable over the **irreducible tempered dual**, which is the
coordinate-free spectral base.  Cuspidal support is therefore conserved:

\[
 P_{211}J_XP_{\min}=P_{\min}J_XP_{211}=0.
\]

If one lifts the formula back to the redundant SC226 labels
\((\chi_a,\lambda)\), equivalent induced data are related by normalized
standard intertwiners

\[
 (\chi_a,\lambda)\sim(w\chi_a,w\lambda).
\]

Accordingly, the lifted kernel may contain Weyl graphs, but only graphs of
unitarily equivalent realizations of the same \(\pi\).  It cannot have support
on an open subset of two independent frequency variables.

This distinction resolves the apparent conflict between SC275 and SC276:

- a genuine coefficient \(V(y)\) has a two-frequency Poisson kernel;
- the geometric group generator \(J_X\) is decomposable modulo Weyl
  identifications;
- the frozen \(T_X\) alone is not an operator on the bundle.

## 4. The two operator factors must not be conflated

For invariant functions of the vertical Dirac square, the finite homogeneous
heat density is

\[
 \begin{aligned}
 \tau_{\rm rad}(h(D_{F_0}^2))
 ={}&\frac4{(2\pi)^3|S_4|}
 \sum_{a=1}^4\int_{\mathfrak a^*}
 h(|\lambda|^2+\tfrac12)\rho_a(\lambda)\,d\lambda\\
 &+\frac1{(2\pi)^3}
 \int_{\mathfrak a_{211}^*}
 h(|\nu|^2)p_{211}^{\rm red}(\nu)\,d\nu.
 \end{aligned}
\]

In the full direct integral,

\[
 \mathcal H_{S_9}
 =\int^\oplus \mathcal H_\pi\otimes\mathcal M_{\pi,S_9}\,d\mu(\pi),
\]

the two relevant factors are different:

\[
 D_{F_0}^2
 =\int^\oplus1_{\mathcal H_\pi}\otimes B_\pi\,d\mu(\pi),
\]

\[
 J_X
 =\int^\oplus d\pi(X)\otimes1_{\mathcal M_{\pi,S_9}}\,d\mu(\pi).
\]

The radial trace is finite because it traces the finite multiplicity operator
\(B_\pi\).  It is not a trace on the algebra generated by the opposite
\(B(\mathcal H_\pi)\) factor.  Although \(G\) is unimodular and the group
Plancherel weight is tracial on the group von Neumann algebra, that group trace
is not the finite homogeneous heat trace above.  Extending to both factors
requires ordinary trace on the infinite \(\mathcal H_\pi\) fibres, under which
the vertical heat multiplier has infinite trace.

This is precisely why the unequal channel densities could not be extended to
arbitrary pointwise matrix units.  Unimodularity does not remove the
representation-factor divergence.  For the general distinction between a
group Plancherel weight and its modular behavior, see
[Miyamoto](https://arxiv.org/abs/2505.21253).

## 5. Exact fixed-domain obstruction

Every \(J_X\) is essentially skew-adjoint on

\[
 \mathscr C=C_c^\infty(G\times_KS_9),
\]

and the homogeneous Dirac is \(G\)-equivariant.  Hence the unitary groups
\(U(e^{tX})\) preserve \(\operatorname{Dom}D_{F_0}\).  This does **not** imply
that the unbounded generator \(J_X\) is defined on all of that domain or is
relatively bounded by \(D_{F_0}\).

At fixed \(\pi\), the invariant square \(D_{F_0}^2\) acts only on the finite
multiplicity factor and has fixed Casimir eigenvalue.  By contrast, every
principal or generalized-principal \(\mathcal H_\pi\) contains arbitrarily
high \(K\)-types.  There exist unit vectors \(v_n\) in a fixed \(\pi\) with

\[
 \|D_{F_0}v_n\|\le C,
 \qquad
 \|J_Xv_n\|\longrightarrow\infty.
\]

Therefore no constants \(a,b\) can satisfy

\[
 \|J_Xv\|\le a\|D_{F_0}v\|+b\|v\|.
\]

The proposed gauged family

\[
 \mathscr D_A
 =D_X\otimes1+\gamma^\mu\otimes A_\mu^rJ_r
  +\gamma_*\otimes D_{F_0}
\]

does not inherit the vacuum graph domain.  One can impose the stronger common
domain

\[
 \operatorname{Dom}D_{F_0}\cap
 \bigcap_r\operatorname{Dom}J_r,
\]

or add the compact \(K\)-Casimir to the control operator, but either choice is
new operator input and is not the fixed-domain Breuer--Fredholm family sought
by the programme.

## 6. Algebraic BRST closure is not analytic closure

On \(\mathscr C\), the represented generators obey

\[
 [J_X,J_Y]=J_{[X,Y]}.
\]

Thus the formal rules

\[
 sA=-dc-[A,c],\qquad
 sc=-\frac12[c,c],\qquad
 s\Psi=-c^rJ_r\Psi
\]

satisfy \(s^2=0\) algebraically by Jacobi.  This is not yet a closed BRST
operator on the physical graph Hilbert space: the ghost action contains the
same uncontrolled \(J_r\), and local transformations need not preserve a
self-adjoint vacuum-domain realization of \(\mathscr D_A\).

## 7. The quadratic heat insertion diverges in the required trace

The tempting expression

\[
 Q_t(X,Y)
 =-\tau_{\rm rad}(J_XJ_Ye^{-tD_{F_0}^2})
\]

is not defined by \(\tau_{\rm rad}\), because \(J_XJ_Y\) acts on
\(\mathcal H_\pi\), outside the multiplicity algebra on which that trace is
finite.  Extending to the ordinary fibre trace gives, already for the heat
multiplier,

\[
 \operatorname{Tr}_{\mathcal H_\pi}
 (e^{-tB_\pi}1_{\mathcal H_\pi})=\infty.
\]

The finite local spin index is positive: the branching

\[
 S_9=(\mathbf4,\mathbf2)\oplus(\mathbf2,\mathbf4)
\]

gives equal index \(12\) for the two \(SU(2)\) factors.  But that finite number
does not regularize the infinite orbital \(K\)-type tower.

The exact structural verdict is therefore

\[
 \boxed{
 \begin{array}{c}
 \text{bounded fibre }T_X:\ \text{fixed-domain but does not descend},\\
 \text{descended }J_X:\ \text{correct kernel but unbounded transverse to }D_{F_0},\\
 \text{common algebra}:\ \text{no finite extension of the radial heat trace}.
 \end{array}}
\]

So the next structural gap is closed as a **no-go theorem**: the canonical
homogeneous \(K\)-action cannot supply the required descended, fixed-domain,
trace-compatible six weak fluctuations.  Locally gauging it would require a
new \(K\)-Sobolev control operator and a new relative trace/renormalization
prescription.  Those additions cannot be presented as consequences of the
current vertical spectral data.

## Reproduction

Run:

```powershell
python scripts/280_full_carrier_weak_action.py
```
