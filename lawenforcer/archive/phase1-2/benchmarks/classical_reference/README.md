# Selected S2 classical workbench: radion and sourced messenger

This is a runnable calculation in the programme's selected two-derivative classical action. It computes the light radion/amplitude pole with the **entire interval tower included through a rigorous omitted-tail bound**. The primitive messenger field remains dynamical; the static profile approximation is reported separately.

The [input file](radion_messenger_input.json) supplies the exact example values M L0=1, m L0=2, m_r L0=0.6 and J0 L0^(5/2)=J1 L0^(5/2)=1. L0 is an unspecified physical length. The other admitted stationary Card sectors are retained in the full model and decouple from this quadratic block. This file is not a numerical specification or fit of the entire theory.

Run with Python 3.10 or later:

```text
python radion_messenger.py
```

The main calculation needs only the standard library. If NumPy is available, an independent finite symmetric-matrix calculation and direct profile quadrature run as diagnostics. They do not establish the full-tower bound. Use --input and --output for alternative files; inputs for this light-branch solver must satisfy 0<m_r<m, M>0 and nonnegative real endpoint sources. The supplied cutoff and source-sensitivity settings are reproducible.

The [result file](radion_messenger_result.json) separates selected inputs, directed arithmetic, omitted-tower error, low-frequency approximation and modeling limitations. Its certified intervals use Decimal interval arithmetic with outward rounding, exact rational Machin bounds for pi, and an explicit N^-3 bound for the omitted profile norm. All displayed decimal inputs are exact rational selections; there is no measured-input uncertainty distribution.

At the default inputs the full light mass is approximately **0.51426700446/L0**, while the potential-curvature input is **0.6/L0**. Including only the leading adiabatic profile kinetic term gives approximately **0.51878838393/L0**. The light mode carries approximately **0.7212382762** of the canonical radion spectral weight. These are classical response outputs of the supplied model.

The benchmark's complete derivation is in [the response note](../../audits/FOUNDATION_REFERENCE_BENCHMARK_2026-09-08.md), and the full action/domain/parameter specification is in [the classical reference model](../../canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md).

The natural boundary condition applies to z=q−beta times the derivative of the stationary profile. Assigning homogeneous Neumann conditions directly to q changes the problem. The pole coefficient is positive in the convention G(s)=R/(lambda−s); the complex-analysis residue at s=lambda has the opposite sign. In the JSON, the dimensionful beta pole coefficient is divided by L0², while masses are multiplied by L0 and mass squares by L0².

This is not an observed radion mass, a quantum pole calculation, global vacuum stability, or a derivation of the action from metric geometry. No numerical error bound is used to cover omitted physical effects such as loops or higher-derivative operators.
