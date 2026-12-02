# Up-Sector Inverse A4 Cell Closure Attempt

## Verdict

The residual-up rule

```tex
\theta_u = \theta_d e^{-1/12}/12
```

survives the first closure attempt as a strong target, but not as a closed
theorem.

What is established:

- the local `Y14` heat-kernel sign rule: direct cells give `+1/12`, inverse
  Schur/resolvent cells give `-1/12`;
- the primitive `A4=T*/{+/-1}` stabilizer and weight `1/12`;
- the direct mixed up/down CKM13 cell;
- the general Schur-saturation proof pattern from the rho support scripts.

What is missing:

- an actual up-sector inverse `12` Schur/resolvent projector acting linearly on
  `theta_d`;
- a proof that this projector sees the full primitive cell, not a `1/3` row or
  second-moment projection;
- the positive CKM12 orientation sign.

So the target is now sharply formulated:

```text
Construct or rule out the up-sector inverse primitive A4 projector.
```

## Numerical Consequence

Using the leading Schur/A4 value

```tex
\theta_d=0.211280308442,
```

the candidate gives

```tex
\theta_u=0.016198938975,
```

and therefore

```tex
|V_{us}|=\sin(\theta_d+\theta_u)=0.225522429748.
```

It also makes the CKM13 ledger target-independent:

```tex
|V_{ub}|=\theta_d\theta_u e^{1/12}
       =\theta_d^2/12
       =0.003719947395.
```

The Jarlskog remains in range:

```tex
J_{\rm CKM}=3.162056141213\times 10^{-5}.
```

## Projection Sensitivity

The closure is sensitive to projection.  The candidate requires a full
primitive cell, not an orbit-averaged row component.

| placement | multiplier on `theta_d e^{-1/12}/12` | `V_us` | `V_ub` | status |
|---|---:|---:|---:|---|
| no projection | `1` | `0.225522` | `0.003720` | viable |
| row/second moment | `1/3` | `0.214988` | `0.001240` | fails |
| half-cell | `1/2` | `0.217624` | `0.001860` | fails |
| two-row | `2/3` | `0.220259` | `0.002480` | fails |
| rho support trace substitution | `8/3` | `0.251740` | `0.009920` | fails |

This tells us exactly what the theorem must show: the residual-up cell is not a
row deformation and not an `A4` second-moment average.  It is a primitive
orientation cell acting on the up-sector `12` support.

## Transferable Machinery

The local sign is already proven by the v94 sub-leading heat-kernel block:

```tex
D_s(\lambda,n)=
\begin{pmatrix}
\lambda P_s & C_s(n)^\dagger\\
C_s(n) & -\lambda P_s
\end{pmatrix},
\qquad
D_s^2=\lambda^2P_s+C_s^\dagger C_s.
```

Thus:

```tex
\text{direct cell} \mapsto +1/12,
\qquad
\text{inverse Schur/resolvent cell} \mapsto -1/12.
```

The rho-support scripts `80-83` also provide the abstract proof pattern:
positivity gives a contraction, and a no-free-parameter endpoint arises at the
partial-isometry boundary where the Schur residual vanishes.

But that proof pattern is not enough by itself.  It must be instantiated in the
up-sector `12` flavour support.

## Required Theorem

The needed theorem can be stated as:

```tex
\Pi_{u,12}\,\Delta_{\rm inv}^{A_4}\,\Pi_{d,12}
 =
 {e^{-1/12}\over 12}\,R_{12}^{(d)}
```

where:

- `Pi_{u,12}` is the residual up-sector `12` support projector;
- `Delta_inv^{A4}` is an inverse Schur/resolvent primitive `A4` cell;
- the primitive stabilizer is trivial, giving `1/12`;
- the inverse placement contributes `e^{-1/12}`;
- the orientation sign is positive in `V_CKM = V_uL^\dagger V_dL`;
- no `A4` row projection or `I_3/3` second-moment averaging appears.

Equivalent operational statement:

```tex
\theta_u^{12}
 =
 {e^{-1/12}\over 12}\theta_d^{12}.
```

## Possible Obstructions

1. **No up inverse cell exists.**  
   The only established mixed up/down placement in v94 is CKM13, and it is
   direct, not inverse.

2. **The cell is orbit averaged.**  
   If the up support sees `I_3/3`, the prediction becomes
   `V_us=0.214988`, far too small.

3. **The sign is opposite.**  
   If the up rotation subtracts rather than adds, Cabibbo drops below the
   down-only value and fails.

4. **The support trace is inherited from the rho proof.**  
   Substituting the rho `2/9` support trace for the primitive `1/12` wildly
   overshoots.  The rho proof pattern may transfer, but its coefficient does
   not.

## Next Move

The next productive script should not scan numbers.  It should construct the
actual sector projector:

```text
Pi_{u,12} C(n)^dagger C(n) Pi_{d,12}
```

or the corresponding inverse Schur/resolvent kernel, using the same `T*`
basis as scripts `49-57`.

Pass condition:

```tex
\text{primitive orbit size}=12,\quad
\text{inverse placement},\quad
\text{linear action on }\theta_d,\quad
\text{positive CKM12 sign}.
```

Fail condition:

```tex
\text{zero projector, row projection }1/3,\text{ wrong sign, or only direct mixed CKM13 support}.
```

## Reproducibility

New audit script:

```text
work/169_up_inverse_a4_cell_closure_attempt.py
```

Result:

```text
RESULT: PASS - up inverse A4 closure attempt classified
```
