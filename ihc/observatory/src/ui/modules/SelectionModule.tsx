/**
 * Module 2 – No-Boundary Selection
 *
 * Mathematical basis: Paper 1 (Principle O, Theorem 1), Paper 2 (Theorem 1, Prop. 3, Table 3)
 * - I[S4] = −384π²β, I[RP4] = −192π²β. e^{−I} FAVOURS S4 by e^{192π²β}.
 * - Principle O restricts the sum to non-orientable saddles; among those I ≥ −192π²β,
 *   with equality only for the round RP4, so RP4 dominates within that class.
 */

import { Panel, Badge } from "../shared/Panel";
import { Equation } from "../shared/Equation";
import { ACTION_S4_COEFF, ACTION_RP4_COEFF, ZETA_SCALAR_TABLE } from "../../data/constants";
import { useStore } from "../../store/useStore";

function ActionBar({ label, coeff, beta, color, note }: {
  label: string; coeff: number; beta: number; color: string; note: string;
}) {
  const value = coeff * beta;
  const maxAbs = Math.abs(ACTION_S4_COEFF * beta);
  const frac = Math.abs(value) / maxAbs;
  return (
    <div className="space-y-1">
      <div className="flex justify-between text-xs">
        <span style={{ color }}>{label}</span>
        <span className="font-mono text-gray-300">
          {value.toExponential(3)}
        </span>
      </div>
      <div className="h-4 rounded bg-gray-800 overflow-hidden">
        <div
          className="h-full rounded transition-all duration-300"
          style={{ width: `${frac * 100}%`, backgroundColor: color, opacity: 0.7 }}
        />
      </div>
      <p className="text-[10px] text-gray-500">{note}</p>
    </div>
  );
}

export function SelectionModule() {
  const betaExp    = useStore((s) => s.betaExp);
  const setBetaExp = useStore((s) => s.setBetaExp);
  const beta = Math.pow(10, betaExp);

  const IS4 = ACTION_S4_COEFF * beta;
  const IRP4 = ACTION_RP4_COEFF * beta;
  // log of the weight ratio e^{-I[S4]} / e^{-I[RP4]} = e^{192π²β}
  const logWeightRatio = IRP4 - IS4;

  return (
    <div className="flex flex-col h-full gap-4 overflow-auto p-4">
      <div>
        <h2 className="text-lg font-semibold text-gray-100">No-Boundary Saddle Selection</h2>
        <p className="text-xs text-gray-500 mt-1">
          Paper 1, §5–6 · Paper 2, Theorem 1 and Proposition 3
        </p>
      </div>

      <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
        {/* Principles */}
        <div className="space-y-3">
          <Panel title="Principle S — No Preferred Scale" subtitle="Paper 2 — scale instance of Principle N" accent="#f59e0b">
            <p className="text-xs text-gray-300 leading-relaxed">
              Principle N: the no-boundary ground state, and the action that defines it, make
              no choice among alternatives related by a symmetry of the theory. Its scale
              instance (Principle S) forbids any dimensionful constant in the action. Quantum
              gravity admits no exact global symmetries, so scale invariance must be
              <em> gauged</em> (Weyl), and the Planck mass becomes a choice of gauge.
            </p>
            <div className="mt-2 space-y-1">
              <Equation tex="S_E = \int \! \sqrt{g}\left[-\beta\,\tilde{R}^2 + \frac{1}{4q^2}W_{\mu\nu}W^{\mu\nu}\right]" display />
              <p className="text-[11px] text-gray-500 text-center">
                No M_Pl in the action — only dimensionless β and q.
              </p>
            </div>
            <Badge label="Principle S (adopted)" variant="claim" />
          </Panel>

          <Panel title="Principle O — No Orientation" subtitle="Paper 1, §5 — restricts the sum to non-orientable saddles" accent="#6366f1">
            <p className="text-xs text-gray-300 leading-relaxed">
              The no-boundary ground state carries no orientation, so only non-orientable
              geometries are summed. S⁴ is orientable and is excluded; among complete
              non-orientable Einstein saddles the round RP⁴ = S⁴/Z₂ has the least action
              (Paper 1, Theorem 1). Without this principle S⁴ would dominate.
            </p>
            <Badge label="Principle O" variant="claim" />
          </Panel>
        </div>

        {/* Action comparison */}
        <Panel title="de Sitter Saddle Actions" subtitle="Paper 2, Theorem 1(ii) = Proposition 3" accent="#10b981">
          <div className="space-y-4">
            <div>
              <p className="text-[11px] text-gray-500 mb-2">
                Drag to explore β dependence (both actions scale linearly in β). The bars keep their
                ratio; in the 3D scene only the action labels change: the selection is β-independent.
              </p>
              <div className="flex items-center gap-3 text-xs">
                <span className="text-gray-400 w-16">log₁₀ β</span>
                <input
                  type="range" min={7} max={10} step={0.05}
                  value={betaExp}
                  onChange={(e) => setBetaExp(parseFloat(e.target.value))}
                  className="flex-1"
                />
                <span className="font-mono text-gray-300 w-20">{beta.toExponential(2)}</span>
              </div>
            </div>

            <ActionBar
              label="I[S4] = −384π²β"
              coeff={ACTION_S4_COEFF} beta={beta}
              color="#6366f1"
              note="S4 saddle — full 4-sphere, orientable"
            />
            <ActionBar
              label="I[RP4] = −192π²β"
              coeff={ACTION_RP4_COEFF} beta={beta}
              color="#10b981"
              note="RP4 saddle — half the volume, non-orientable"
            />

            <div className="rounded bg-gray-800/80 p-3 space-y-2 text-xs">
              <p className="text-gray-400">
                No-boundary partition function: each saddle contributes <Equation tex="e^{-I}" /> (for RP⁴ this is the trace of a density matrix, not a wave function; Paper 1, §2)
              </p>
              <p className="text-gray-300">
                I[S⁴] is more negative, so on its own the weight favours S⁴:{" "}
                <Equation tex="\frac{e^{-I[S^4]}}{e^{-I[\mathrm{RP}^4]}} = e^{192\pi^2\beta}" />
              </p>
              <p className="text-gray-400">
                At this β the exponent is{" "}
                <span className="text-indigo-300 font-mono">{logWeightRatio.toExponential(2)}</span>
                {" "}(Paper 2: “the companion paper's e^(3π/2GΛ)”).
              </p>
              <p className="text-gray-300">
                Principle O removes S⁴ from the sum. Among complete, connected, non-orientable
                saddles <Equation tex="I \ge -192\pi^2\beta" />, with equality only for the
                round RP⁴, so RP⁴ is the dominant saddle that remains.
              </p>
              <p className="text-[10px] text-gray-600">
                Both actions scale linearly in β, so the ordering does not depend on β. One-loop
                terms grow at most like ln β and cannot reverse it (Paper 2, Prop. 7(iii)).
              </p>
            </div>
          </div>
        </Panel>
      </div>

      {/* Theorem 1 */}
      <Panel title="Theorem 1 — Induced Planck Mass" subtitle="Paper 2, Theorem 1(i) and Prop. 2" accent="#f59e0b">
        <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
          <div className="space-y-3 text-xs text-gray-300">
            <p>
              Linearising βR̃² with an auxiliary field χ, the coefficient of −½R̃ is{" "}
              <Equation tex="F = 4\beta\chi" /> (plus <Equation tex="\eta\Phi^2" /> once the
              twisted scalar is added, Paper 3). The Einstein gauge{" "}
              <Equation tex="F = M^2" /> sets M_Pl = M: the Planck mass is a choice of gauge,
              and the would-be dilaton becomes the longitudinal mode of the Weyl vector.
            </p>
            <Equation
              tex="\frac{\Lambda}{M_{\mathrm{Pl}}^2} = \frac{1}{16\beta}"
              display
            />
            <p className="text-gray-500">
              The only physical datum of the vacuum is this <strong className="text-amber-300">pure
              number</strong>. In Paper 3 the saddle is the inflationary one, and the CMB
              amplitude measures it (β ≈ 4.6×10⁸). Today's Λ is a separate, observed input.
            </p>
          </div>
          <div className="space-y-3">
            <div className="rounded bg-gray-800 p-3 text-xs space-y-2">
              <p className="text-gray-500">At fiducial β ≈ 4.6×10⁸:</p>
              <div className="flex justify-between">
                <span className="text-gray-400">Λ/M²_Pl</span>
                <span className="font-mono text-amber-300">
                  {(1/(16*4.6e8)).toExponential(3)}
                </span>
              </div>
              <div className="flex justify-between">
                <span className="text-gray-400">H_inf = √(Λ/3) · M_Pl</span>
                <span className="font-mono text-amber-300">
                  {(Math.sqrt(1/(16*4.6e8)/3) * 2.435e18).toExponential(2)} GeV
                </span>
              </div>
              <Badge label="Paper 2 result" variant="derived" />
            </div>
            <div className="rounded bg-gray-800/60 p-3 text-[11px] text-gray-500 space-y-1">
              <p>Scalar ζ(0) on the saddles (Paper 2, Table 3; spectral sum = heat kernel):</p>
              {ZETA_SCALAR_TABLE.map((z) => (
                <p key={z.op} className="font-mono text-gray-400 flex justify-between gap-2">
                  <span>{z.op}</span><span>{z.value}</span>
                </p>
              ))}
              <p className="pt-1">Every local heat-kernel term halves on RP⁴ (Prop. 7(i)).</p>
            </div>
          </div>
        </div>
      </Panel>
    </div>
  );
}
