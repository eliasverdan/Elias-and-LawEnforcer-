# Gate 609: abstract \(E_6\) plumbing/collar benchmark (v94)

**Status:** REGISTERED BEFORE THE CERTIFICATE.  
**Registration date:** 2026-08-15.  
**Certificate:** `scripts/609_plumbing_collar_benchmark.py`.

This gate consumes the exact six-curve topology and coefficient-line data of
Gate 607.  It supplies one deterministic **abstract** plumbing and collar
benchmark.  It does not construct a tubular embedding in the fixed K3, a
global K3 metric, a Wilson-complement mesh, a round boundary, a Dirac matrix,
an APS projector, a Calderon projector, or an overlap.

The only files in scope are this note and the certificate named above.  The
certificate is read-only: it serializes its result canonically to standard
output and writes no artifact file or cache.

## 1. Frozen plumbing graph

Use the published curve order \((C_1,\ldots,C_6)\), Euler weight \(-2\) at
every vertex, and edges

\[
 \{14,15,16,53,62\}.
\]

Thus the intersection matrix is

\[
 Q=
 \begin{pmatrix}
 -2&0&0&1&1&1\\
 0&-2&0&0&0&1\\
 0&0&-2&0&1&0\\
 1&0&0&-2&0&0\\
 1&0&1&0&-2&0\\
 1&1&0&0&0&-2
 \end{pmatrix}.
\]

The certificate must derive \(\det Q=3\), negative definiteness, Smith
invariants \((1,1,1,1,1,3)\), and hence the order-three boundary torsion.  The
identification of the oriented boundary with the binary-tetrahedral spherical
space form is a separately sourced topology statement; the certificate does
not infer a metric from that diffeomorphism.

## 2. Standard disk bundles and plumbing points

For every vertex take the oriented complex disk bundle

\[
 N_i=D\bigl(\mathcal O_{\mathbb P^1}(-2)\bigr).
\]

Normalize the base Fubini--Study form by
\(\int_{\mathbb P^1}\omega_{\rm FS}=1\).  A model unitary connection on a
degree-\(m\) line is

\[
 A_m=\frac m2(\partial-\bar\partial)\log(1+|z|^2),
 \qquad F_{A_m}=2\pi i\,m\,\omega_{\rm FS}.
\]

Freeze the dimensionless normal radius and chart scales

\[
 R=2^{-6},\qquad r_{\rm flat}=4R,
 \qquad r_{\rm patch}=6R,
 \qquad r_{\rm chart}=8R.
\]

Choose the following distinct plumbing points in independent affine
coordinates on each core:

\[
\begin{array}{c|ccc}
C_1&C_4:0&C_5:1&C_6:-1\\
C_5&C_1:0&C_3:\infty&&\\
C_6&C_1:0&C_2:\infty&&\\
C_2&C_6:0&&\\
C_3&C_5:0&&\\
C_4&C_1:0&&
\end{array}
\]

The base and normal metrics are flattened, using the smooth step below, on
each crossing bidisk of radius \(r_{\rm flat}\).  The edge plumbing map is the
complex swap

\[
 (z_i,w_i)\longmapsto(z_j,w_j)=(w_i,z_i).
\]

It is its own inverse and preserves real orientation.  The gate verifies only
this abstract plumbing.  A diffeomorphism from it onto a chosen neighbourhood
inside Gate 607's resolved K3 remains additional data.

## 3. Smooth union radius

On the positive-radius part of a crossing bidisk put

\[
 r_\cup(x,y)=\left(x^{-8}+y^{-8}\right)^{-1/8},
 \qquad x=|z|,\quad y=|w|.
\]

This is a smooth radius near its level \(r_\cup=R\); no smooth extension across
the divisor axes is asserted or needed because the axes are in the interior.
It obeys

\[
 2^{-1/8}\min(x,y)\le r_\cup(x,y)\le\min(x,y),
\]

is symmetric and homogeneous, and has nonzero differential on every positive
level.

Use the flat step

\[
 \rho(s)=\begin{cases}0&s\le0,\\e^{-1/s}&s>0,\end{cases}
 \qquad
 q(s)=\frac{\rho(s)}{\rho(s)+\rho(1-s)}.
\]

On the \(i\)-arm of a crossing define

\[
 \chi_R(x)=q\!\left(\frac{x-4R}{2R}\right),
 \qquad
 r_i(x,y)=r_\cup(x,y)^{1-\chi_R(x)}y^{\chi_R(x)}.
\]

Thus \(r_i=r_\cup\) for \(x\le4R\), while \(r_i=y\) for \(x\ge6R\).
Moreover

\[
 \partial_y\log r_i
 =(1-\chi_R)\frac{y^{-9}}{x^{-8}+y^{-8}}
 +\frac{\chi_R}{y}>0,
\]

so the patched level \(r_i=R\) remains regular.  The swapped formula is used
on the other arm.  The plumbing neighbourhood \(P_R\) is the sublevel
\(r_i\le R\) in these crossing/arm charts and the ordinary disk sublevel
\(|w_i|\le R\) elsewhere.

## 4. Normalized-gradient collar germ

Near \(M_R=\partial P_R\), let

\[
 b=\log(r/R).
\]

For the frozen abstract connection metric define

\[
 V=\frac{\nabla b}{|\nabla b|^2}.
\]

Then \(V(b)=1\), so the flow of \(V\) supplies a collar with coordinate
\(t=b\).  Freeze the benchmark collar germ to

\[
 |t|<t_0,\qquad t_0=2^{-4}.
\]

The radial levels \(Re^{\pm t_0}\) remain strictly between \(R/2\) and
\(2R\), well inside the four-to-eight-\(R\) chart buffer.  This certifies an
abstract collar germ.  It is **not** a numerical injectivity-radius bound for
an embedding in the K3.

If a later operator gate productizes a metric or connection in this collar,
that productization defines a new operator.  Gate 609 neither performs it nor
transfers the Kahler spin--Dolbeault kernel theorem to it.

## 5. Coefficient-line topology retained

On the six cores retain

\[
 d_0=0,\qquad d_1=e_2,\qquad d_2=e_3.
\]

The certificate must derive that the two charged classes have order three and
are inverse in \(\operatorname{coker}(-Q)\).  It records coefficient boundary
characters \(a=(0,1,-1)\) and spin\({}^c\)-determinant characters
\(2a=(0,2,1)\) modulo three.  These data specify topological line bundles and
their flat boundary classes.  They do not provide the global HYM connection,
a matched Wilson-side gauge, or a boundary connection matrix.

## 6. Registered tests

### P -- provenance and scope

- this preregistration and exact script name exist;
- only the note and script are in scope;
- the no-K3-embedding, no-round-boundary, no-APS-equivalence and no-overlap
  limitations are present.

### G -- graph and topology

- six vertices, five distinct edges and the registered valences;
- symmetric \(-E_6\) matrix with diagonal \(-2\);
- determinant, negative definiteness and Smith invariants;
- plumbing-point multiplicities agree with valences;
- the complex swap is involutive and real-orientation preserving.

### R -- radius and rounding

- exact scale ordering \(R<2R<4R<6R<8R\);
- symmetry, homogeneity, diagonal value and min bounds of \(r_\cup\);
- the smooth-step complement identity and monotonicity on a fixed grid;
- core and outer-arm limits of \(r_i\);
- positivity of \(\partial_y\log r_i\) on a fixed positive grid;
- the rounded \(R\)-level remains inside the chart buffer.

### C -- collar

- \(db\ne0\) on the benchmark boundary;
- the normalized-gradient identity \(V(b)=1\);
- the frozen \(t_0\) radial range stays within \((R/2,2R)\);
- the certificate states that no embedded or productized collar is supplied.

### L -- coefficient lines

- the degree vectors are \(0,e_2,e_3\);
- their discriminant orders are \(1,3,3\);
- the primitive pair sums to zero in the discriminant group;
- coefficient and determinant character ledgers are distinct and correct.

### S -- serialization and hard stops

- canonical JSON round-trips byte-stably and has a SHA-256 identifier;
- all downstream readiness flags are false;
- no file is written;
- there is no claim of a round boundary, boundary spectrum, APS/Calderon
  equality, numerical kernel, profile or overlap.

## 7. Registered exits

1. **EXIT A -- ABSTRACT BENCHMARK:** every exact/static test passes; the
   abstract plumbing, smooth radius, collar germ and line topology serialize,
   while every downstream geometric/operator flag remains false.
2. **EXIT C -- CONSTRUCTION FAILURE:** a graph, matrix, radius, regularity,
   collar or line-discriminant test fails.
3. **EXIT P -- PROVENANCE/SCOPE FAILURE:** preregistration, file scope or a
   hard-stop assertion fails.

Everything above this line is frozen before the certificate is created or
run.

## Evaluation record (post-freeze)

The registered script was run on 2026-08-15 with Python 3.13.  It returned

```text
39/39 PASS
EXIT A -- ABSTRACT BENCHMARK
COMMON_ID=sc609-f4b3ba672574799d07ba
PAYLOAD_SHA256=f4b3ba672574799d07bab7445098add6f071e2d9e22d6c6736c5d058967c8e8a
SERIALIZED_BYTES=2527
```

Thus Gate 609 certifies only the abstract six-bundle plumbing, its smooth
rounded radius, the normalized-gradient collar germ and the coefficient-line
topology registered above.  All downstream readiness flags remain false:
there is no embedding into the fixed K3, global metric or HYM connection,
round boundary metric, tangential or APS operator, numerical kernel, charged
profile, or overlap integral.
