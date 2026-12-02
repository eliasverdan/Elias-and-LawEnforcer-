# The forced \(D_2\) Plancherel measure (SC278)

## Outcome

The missing \(2+1+1\) density can be reduced exactly to the SC226 rank-one
normalization.  Let the continuous parameter be

\[
 \nu=(t_0,t_0,t_3,t_4),\qquad 2t_0+t_3+t_4=0,
\]

and put

\[
 x=t_0-t_3,\qquad y=t_0-t_4,\qquad z=t_3-t_4=y-x.
\]

Then, for each compatible full-Levi carrier, the reduced Harish--Chandra
density is

\[
 \boxed{
 p_{211}^{\mathrm{red}}(x,y)
 =q_{21}(x)q_{21}(y)q_{11}^{\mathrm{odd}}(y-x)
 }
\]

with

\[
 q_{21}(x)=\frac{x^2+\tfrac14}{4},
 \qquad
 q_{11}^{\mathrm{odd}}(z)
 =\frac z2\coth\!\left(\frac{\pi z}{2}\right).
\]

The finite-component calculation selects the **odd** singleton-pair
extension.  Consequently

\[
 \boxed{p_{211}^{\mathrm{red}}(0,0)=\frac1{256\pi}>0.}
\]

Thus the new zero-energy continuum is not suppressed by its Plancherel
measure.  The full spin Dirac operator has no uniform gap, but it remains
Breuer--Fredholm: bounded low-energy spectral projections have finite
semifinite trace and the exact zero set has measure zero.

No monolith edit has been made.

## 1. The block metric

Solving the trace constraint gives

\[
 t_0=\frac{x+y}{4},\qquad
 t_3=\frac{y-3x}{4},\qquad
 t_4=\frac{x-3y}{4}.
\]

Therefore

\[
 |\nu|^2
 =2t_0^2+t_3^2+t_4^2
 =\frac34(x^2+y^2)-\frac12xy.
\]

It is useful to introduce

\[
 m=\frac{x+y}{2},\qquad z=y-x.
\]

Then

\[
 |\nu|^2=m^2+\frac{z^2}{2},
 \qquad
 d\nu=\frac1{\sqrt2}\,dm\,dz,
\]

where \(d\nu\) is Euclidean measure on the two-dimensional parameter plane.

## 2. Why the block factor is quadratic

Write

\[
 \Gamma_{\mathbb R}(s)=\pi^{-s/2}\Gamma(s/2),
 \qquad
 \Gamma_{\mathbb C}(s)=2(2\pi)^{-s}\Gamma(s).
\]

SC226's two rank-one branches are equivalently

\[
 \pi\left|
 \frac{\Gamma_{\mathbb R}(1+iu)}{\Gamma_{\mathbb R}(iu)}
 \right|^2
 =\frac u2\tanh\frac{\pi u}{2},
\]

\[
 \pi\left|
 \frac{\Gamma_{\mathbb R}(2+iu)}{\Gamma_{\mathbb R}(1+iu)}
 \right|^2
 =\frac u2\coth\frac{\pi u}{2}.
\]

The weight-two discrete series has archimedean factor

\[
 L(s,D_2\otimes |\det|^{ix})
 =\Gamma_{\mathbb C}\!\left(s+\frac12+ix\right).
\]

The interaction of this two-dimensional block with a real character hence
contains two SC226 roots.  Their product is

\[
 \begin{aligned}
 q_{21}(x)
 &=\pi^2\left|
 \frac{\Gamma_{\mathbb C}(\tfrac32+ix)}
      {\Gamma_{\mathbb C}(\tfrac12+ix)}
 \right|^2\\
 &=\pi^2\left|\frac{\tfrac12+ix}{2\pi}\right|^2
 =\boxed{\frac{x^2+\tfrac14}{4}}.
 \end{aligned}
\]

This also fixes the factor of four: at infinity two SC226 roots must have
leading product \((|x|/2)^2=x^2/4\).

The gamma-factor identification is consistent with the standard
archimedean local factors, and Camporesi's general inversion theorem explains
why this cuspidal-parabolic density must be added to the minimal series.  See
[Camporesi, Theorem 4.3](https://msp.org/pjm/1997/179-2/pjm-v179-n2-p04-s.pdf)
and [Martin--Whitehouse, archimedean factors for discrete-series
\(GL(2)\)](https://kimballmartin.github.io/papers/mw-rev.pdf).

## 3. The compatible finite extension

For

\[
 H=K\cap M_{211}=S(O(2)\times O(1)\times O(1)),
\]

the element

\[
 z_0=\operatorname{diag}(1,1,-1,-1)
\]

is central modulo the connected \(SO(2)\).  On an \(S_9\) weight vector with
plane weights \((n_{12},n_{34})\), it acts by \((-1)^{n_{34}}\).

The exact extremal weights are

\[
 (n_{12},n_{34})=(2,1),(2,-1),(-2,1),(-2,-1).
\]

Hence \(z_0=-1\) on all four vectors capable of coupling to \(D_2\).  The
even extension is absent and the odd extension survives, with multiplicity
two on either connected extremal weight space.  Equivalently, the two
singleton characters have odd relative parity, so their interaction is the
\(\coth\) branch.

A reflection in the \(O(2)\) block interchanges the holomorphic and
antiholomorphic connected discrete series.  Thus \(D_2^+\) and \(D_2^-\)
are separate connected-Levi labels but one reflection orbit for the full
disconnected Levi.  To avoid double counting, the full trace should be
written with a single total multiplicity \(m_{211}\) after a definite Weyl
and component convention has been selected.

## 4. Infrared behavior and Fredholmness

Both quadratic block factors are nonzero at the origin and

\[
 q_{11}^{\mathrm{odd}}(0)=\frac1\pi.
\]

Therefore

\[
 p_{211}^{\mathrm{red}}(x,y)
 =\frac1{256\pi}+O(|\nu|^2).
\]

For \(D^2=|\nu|^2\), this implies

\[
 \tau_{211}(\mathbf 1_{[0,\varepsilon]}(|D|))=O(\varepsilon^2),
\]

while the exact kernel projection has trace zero.  Hence the bounded
transform

\[
 F=D(1+D^2)^{-1/2}
\]

is Breuer--Fredholm: \(1-F^2=(1+D^2)^{-1}\) is \(\tau\)-compact because all
bounded spectral windows have finite trace.  A uniform inverse does not
exist.  More sharply,

\[
 \tau_{211}(|D|^{-s}\mathbf 1_{|D|<1})<\infty
 \quad\Longleftrightarrow\quad s<2.
\]

Thus \(|D|^{-2}\) has a logarithmic infrared divergence.

The large-proper-time heat tail is

\[
 \boxed{
 \Theta_{211}^{\mathrm{red}}(t)
 =\frac1{256}\,t^{-1}+O(t^{-2})
 \qquad(t\to\infty).
 }
\]

This replaces the exponential decay that a positive gap would have supplied.

## 5. Ultraviolet order and exact leading heat coefficient

At infinity,

\[
 p_{211}^{\mathrm{red}}(x,y)
 \sim\frac{|x|^2|y|^2|y-x|}{32}.
\]

The density has degree five on a two-dimensional parameter space, so this
sector has spectral order

\[
 \boxed{d_{211}=2+5=7.}
\]

Using \(m=(x+y)/2\), \(z=y-x\), one obtains exactly

\[
 \int_{\mathbb R^2}e^{-t|\nu|^2}
 p_{211}^{\mathrm{red}}(\nu)\,d\nu
 \sim
 \boxed{
 \frac{3\sqrt\pi}{64\sqrt2}\,t^{-7/2}
 }
 \qquad(t\downarrow0).
\]

Indeed, the leading Gaussian moment reduces to

\[
 \frac1{32\sqrt2}
 \int_{\mathbb R^2}e^{-(m^2+z^2/2)}
 \left(m^2-\frac{z^2}{4}\right)^2|z|\,dm\,dz
 =\frac{3\sqrt\pi}{64\sqrt2}.
\]

The minimal-principal sector still has order nine.  Consequently the full
fibre spectral dimension remains nine and, after the four-dimensional compact
base is included, the total order remains thirteen.  What changes is the
presence of a genuine subleading \(t^{-7/2}\) fibre contribution and the
gapless \(t^{-1}\) infrared tail.

## 6. Relative ideals and thresholds

For the \(2+1+1\) sector alone:

| quantity | fibre only | with four-dimensional base |
|---|---:|---:|
| spectral order | \(7\) | \(11\) |
| \((1+D^2)^{-s/2}\) trace threshold | \(s>7\) | \(s>11\) |
| order-\(-3\) relative difference | \(L^p,\ p>7/3\) | \(L^p,\ p>11/3\) |
| first trace-class resolvent-power difference | \(m=4\), \(m=3\) logarithmic | \(m=6\), \(m=5\) logarithmic |

Since the minimal sector remains present, the **global** ultraviolet
thresholds are unchanged: order nine on the fibre and thirteen with the base,
giving the previously found \(p>3\), \(p>13/3\), and first trace-class powers
\(m=5\), \(m=7\).  These global statements must no longer be justified by a
uniform gap.

## 7. Absolute normalization (closed by SC279)

The calculation above fixes the complete functional shape, parity, infrared
order, ultraviolet order, and reduced heat coefficients.  The actual full
Plancherel contribution is

\[
 \Theta_{211}(t)
 =C_{211}\,m_{211}
 \int e^{-t|\nu|^2}p_{211}^{\mathrm{red}}(\nu)\,d\nu.
\]

SC279 derives all of these factors from the SC226 convention itself:

\[
 C_{211}=\frac{1}{2(2\pi)^3},\qquad
 m_{211}=2,
\]

so that

\[
 \boxed{C_{211}m_{211}=\frac1{(2\pi)^3}.}
\]

The derivation uses the SC226 rank-one pole to obtain the full
\(D_2^+\cup D_2^-\) orbit degree \(1/(2\pi)\), the relative Weyl order two,
and the full-Levi \(S_9\) multiplicity two.  See
`D2_ABSOLUTE_PLANCHEREL_NORMALIZATION_v94.md`.  Thus the normalization gap
identified in this note is closed without introducing a new Haar convention.

## Reproduction

Run:

```powershell
python scripts/278_d2_plancherel_measure.py
```

The script checks the coordinate metric, finite parity, gamma identities,
origin value, ultraviolet and infrared heat coefficients, Fredholm criterion,
and relative thresholds.
