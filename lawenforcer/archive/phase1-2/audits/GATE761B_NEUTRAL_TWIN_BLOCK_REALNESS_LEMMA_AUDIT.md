# Gate 761B neutral twin-block realness lemma audit

Date: 2026-09-02  
Status: **NONCANONICAL, LEMMA PROVED; the residual-strip double-zero theorem is
now unconditional**  
Result:
`PASS_TWIN_BLOCK_DETERMINANT_REAL_BY_EXACT_FACTORIZATION__DOUBLE_ZERO_THEOREM_UNCONDITIONAL`  
Companions:
`GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_CERTIFICATE.py` and
`GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_RESULT.json`  
Canonical/frozen files changed: none.

## 1. Statement

Let `A(q)` be the twin `6 x 6` block of the native `24 x 24` neutral block at an
exact Wilson endpoint (rows `{A:nu_hL, B:L_lR}`; columns `{B:nu_hL, B:N_lL}` at
`theta = pi`, `{A:L_lR, B:nu_hL}` at `theta = 0`).  Then `det A(q)` is real for
every `q > 0`.

This is the lemma that the residual-strip double-zero certificate left
explicitly conditional.  With it, the certified opposite real signs of
`det A` at the frozen endpoints of every residual strip force a zero of
`det A`, hence a zero of order at least two of the neutral characteristic,
inside each open strip: nine zeros on `theta = pi` and three on `theta = 0`.

## 2. Exact factorization

Write `N`, `D` for the `12 x 12` edge Neumann/Dirichlet blocks, `K = q Z_J`
for the Hermitian junction kinetic form, `M` for the symmetric junction mass
and `lambda` for the neutral Yukawa bridge (`M[nu, L_lR] = conj(lambda)`).
Sub-blocks are indexed by species: `nu = nu_hL`, `L = L_lR`, `N = N_lL`.
Reading the native formula
`X = S_1^T [[0, N^T], [-N, 0]] S_2 + R_1^T [[M, -K^T], [K, conj M]] R_2`
block by block at the endpoint gives, with
`W_nu = -D_nu^-1 N_nu`, `W_NL = -D_NL^-1 N_NL`, `W_LL = -D_LL^-1 N_LL`:

`theta = pi`:

\[
 A^T=\begin{pmatrix}D_\nu&0\\0&D_{NL}\end{pmatrix}
 \begin{pmatrix}-(W_\nu+K_\nu)&\lambda\\-\lambda^\dagger&-(W_{NL}+\bar K_L)\end{pmatrix},
\]

`theta = 0`:

\[
 A^T=\begin{pmatrix}D_{LL}&0\\0&D_\nu\end{pmatrix}
 \begin{pmatrix}\lambda^\dagger&W_{LL}+\bar K_L\\-(W_\nu+K_\nu)&\lambda\end{pmatrix}.
\]

Here `D_NL = D[N_lL, L_lR]` is the Wilson-swapped Dirichlet sub-block (the
`theta = pi` rotation is the exact swap `[[0, I], [-I, 0]]`), and `D_LL` the
direct one.  Hence

\[
 \det A=-\det D_\nu\,\det D_{NL}\,
 \det\begin{pmatrix}-(W_\nu+K_\nu)&\lambda\\ \lambda^\dagger&W_{NL}+\bar K_L\end{pmatrix}
 \quad(\theta=\pi),
\]

\[
 \det A=-\det D_{LL}\,\det D_\nu\,
 \det\begin{pmatrix}W_{LL}+\bar K_L&\lambda^\dagger\\ \lambda&-(W_\nu+K_\nu)\end{pmatrix}
 \quad(\theta=0),
\]

the `-1` being `det diag(I,-I)` and the determinant of the half swap
respectively.

## 3. Why every factor is real

1. **`det D_*` is real.**  Each Dirichlet block is `D = q Z t_12 + t_22 =
   (q Z + t_22 t_12^{-1}) t_12`.  The transfer blocks `t_ij` are real: the
   bulk masses are real and diagonal, the polarizations are signed
   permutations, and the endpoint Wilson rotation has entries `0, +-1`.  The
   ratio `t_22 t_12^{-1}` is real symmetric because the per-family transfer is
   block diagonal (direct channel) or block anti-diagonal (swapped channel).
   `Z` is Hermitian (Card).  So `det D = det(Hermitian) det(real)`.
2. **`W_* + K_*` is Hermitian.**  With `W = -(qZt_12+t_22)^{-1}(qZt_11+t_21)`
   and real commuting per-family blocks, `W` is Hermitian iff
   `q^2 Z(t_12t_11-t_11t_12)Z + q[Z(t_12t_21-t_11t_22)+(t_22t_11-t_21t_12)Z]
   + (t_22t_21-t_21t_22) = 0`; the first and last brackets vanish because the
   blocks commute, and the middle one is `q[Z(-I)+(I)Z]=0` by the per-family
   unimodularity `t_11t_22-t_12t_21=I` (`cosh^2-sinh^2=1`).  `K = qZ_J` and
   `conj K_L = K_L^T` are Hermitian.
3. **The second factor** is `diag(I,-I)` (or the half swap) times a Hermitian
   matrix, hence has real determinant.

Therefore `det A` is real wherever `D_nu` and the channel block are
invertible, and by continuity everywhere.  The argument is exact algebra; no
sampling enters the proof.

## 4. Executable drift guards

The certificate evaluates the factorization identity, the Hermiticity of the
pencil blocks, the realness of `det D_*` and `det A`, and the transfer-level
facts (real `t_12`, `t_22`; symmetric `t_22 t_12^{-1}`; per-family
unimodularity of the high transfer) at 41 points in each of the nine strips
and at 160 points of a coarse global grid, for both endpoints.  It also checks
that every Card kinetic form is Hermitian and every bulk mass real.

| quantity | worst observed | guard |
|---|---:|---:|
| factorization / reconstruction relative defect | `2.0e-10` | `1e-8` |
| Hermitian defect of the pencil blocks | `8.0e-13` | `1e-9` |
| relative imaginary part of `det A`, `det D_*` | `3.0e-12` | `1e-9` |

The worst values sit at `q ~ 8`, where entries reach `1e6`--`1e7` and binary64
roundoff on 24-fold products is of that order; a derivation slip would give
`O(1)` defects.

## 5. Spectra along the way

The pencil blocks have a clean sign structure that the classification audit
uses: `W_nu + K_nu` is positive definite at every sampled `q` (smallest
eigenvalue `0.011` on the grid), whereas the long-edge channel block
`W_ch + conj K_L` is negative definite up to `q ~ 6.26` at both endpoints and
its eigenvalues cross zero one family at a time above that.

## 6. Consequence

The double-zero certificate's result
`PASS_NINE_WILSON_PI_TWIN_BLOCK_SIGN_CHANGES__ZERO_EXISTENCE_CONDITIONAL_ON_REALNESS_LEMMA`
is upgraded: the neutral characteristic of the frozen synthetic Card has
genuine zeros at `theta = pi` inside all nine residual strips and at
`theta = 0` inside strips 7--9, each with a two-dimensional kernel.  The
classification of these zeros is in
`GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_AUDIT.md`; the interior
behaviour of the strips is in
`GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_AUDIT.md`.

## 7. Provenance

| file | SHA-256 |
|---|---|
| `GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_CERTIFICATE.py` | `E25A254C979C09807C21A90DDFFF74D91DF20D5E55091A705ED1E7E5E6F06040` |
| `GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_RESULT.json` | `3552E8AF84041B83D21849E29B0CA324E37020A4F8A625A886314626A67AF601` |
| pinned double-zero certificate | `474F8BECFFA4B3FFD4DDD6F18A2BD112A2E592F5882DD629EF889ADBEBF62763` |
| pinned double-zero result | `3AE51DAAF287E56EBD57481F04D3549AA910D520C89BB3F8EE831F77DADBA64E` |

Runtime: Python 3.12.13, numpy 2.3.5, vendored mpmath 1.3.0.  The audit's own
hash is intentionally not embedded in itself.
