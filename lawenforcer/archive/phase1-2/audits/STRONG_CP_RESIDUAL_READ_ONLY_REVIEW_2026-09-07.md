# Residual strong-CP review — 2026-09-07

**Read-only review of the root-integrated monolith. Patch prepared, NOT EXECUTED.**
The central conditional theorem `thm:theta-phys`, its proof, `rem:CKM` and
`rem:nEDM` correctly distinguish sufficient branch premises from physical closure.
No active forward `9e-22` claim was found in the searched current text; the remaining
number is explicitly historical/unproved. The real-coupling `prop:e6-cubic`
consumer and the revised residual-up target have also been narrowed correctly.

The following active consumers remain inconsistent with those repairs:

1. `rem:CKM-split`'s sharpened-no-go paragraph still equates zero strong CP with
   every relevant CP-odd flavour selector vanishing, and derives a second-order
   suppression. A shorter copy persists in the flavour summary near the discussion
   of scripts 168–171. Neither conclusion follows from the strong-CP theorem.
2. The script-385 resolution bracket still upgrades physical Hermiticity to an
   unconditional consequence and says that retaining `arg det M in {0,pi}` preserves
   strong CP after order-one flavour parity breaking. The sign branch and matching
   remain necessary premises of the sufficient zero-branch result.
3. `rem:bulk-kappa-scope` still says Hermiticity keeps theta-bar zero and makes a
   second-order orientation suppression derived. Both claims require additional
   physical vacuum/operator analysis.
4. The same remark infers that equal matter norms fix the independent holomorphic
   Yukawa coefficient `kappa=1`. Equal normalization preserves an input mixing; it
   does not choose it. An exact witness is `Z=(2/3)I` and
   `Y(a)=[[1,a],[a,2]]`: `tan(2 theta)=2a`. Values `a=1/10` and `a=1/5` have the
   same kinetic metric, positive Hermitian Yukawas and different mixing angles.
   Even an applicable non-renormalisation theorem protects an input coefficient;
   it does not select its initial value. The current residual-up target already
   acknowledges this, so the old closure is a direct internal contradiction.

Prepared integration files:

* `audits/STRONG_CP_RESIDUAL_PATCH_2026-09-07.py`
* `audits/STRONG_CP_RESIDUAL_PATCH_DATA_2026-09-07.json`

The 18 exact replacements cover those claims and their direct summary/table
consumers. They preserve the `kappa=1` numerical ansatz, displayed numerical values,
equations and labels; they change claims of derivation into conditional status.
They do not generally invalidate the separate diagonal bridge or the named
boundary numerical tests. The `rem:bulk-kappa-scope` replacement includes the exact
normalization counterexample and makes the independent coefficient premise clear.

The reviewer checked each old anchor occurs exactly once while preparing the
data, without changing the monolith. The patch itself has **not been run**, including
check mode. Root may run it with `--check` and then `--apply`; it fails closed if an
anchor, label inventory or environment balance differs and saves the original
source before applying. Root remains owner of the monolith.
