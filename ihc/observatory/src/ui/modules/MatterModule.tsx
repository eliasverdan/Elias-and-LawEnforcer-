/**
 * Module 6 – Matter & CP
 *
 * Mathematical basis: Paper 4 (Zenodo v1, 11 Oct 2026, doi:10.5281/zenodo.23300856), "Fermions and CP on Elliptic de Sitter Space"
 * - Prop. 1: RP⁴ is Pin⁺ (not Pin⁻), with exactly two structures s±, related by the orientation twist
 * - Prop. 2: Dirac spectrum ∓(−1)^k (k+2) with multiplicity d_k; η(RP⁴, s±) = ∓¼
 * - Props. 3–4: the gauge-invariant weight is ½(Z₊+Z₋) ∝ cos(π(ν+2n+2k)/16)
 * - Prop. 5: with SM content, ∝ cos(π(ν−2K)/16), ν = 45 + ℓ
 * - Prop. 6: the Pin⁺ lift continues to elliptic dS and acts as CPT on currents
 * - Prop. 7: Principle O requires a CP-invariant action: θ ∈ {0, π}, real Yukawas, spontaneous CP violation
 * - Prop. 8: when CP breaks — 5×10¹⁴ GeV ≲ v_CP ≪ (4U₀/λ)^¼
 */

import { useState } from "react";
import { Panel, Badge } from "../shared/Panel";
import { Equation } from "../shared/Equation";
import { useStore, type PinView } from "../../store/useStore";
import { H_INF_GEV } from "../../data/constants";
import {
  SM_WEYL, diracMultiplicity, pinWeight, PIN_WEIGHT_FLOOR, vcpLower, vcpUpper, kappaOverLambda,
  cSigmaBound, cPhiBound, T_MAX_GEV, SEESAW_MN_GEV, J_MEASURED, LEPTOGENESIS_TABLE, PAPER4_INPUTS, CONFORMAL_LEPTO,
} from "../../data/paper4";

const C_SPLUS = "#fbbf24";
const C_SMINUS = "#2dd4bf";

function fmtGeV(x: number) {
  const e = Math.floor(Math.log10(x));
  const m = x / Math.pow(10, e);
  return `${m.toFixed(1)}×10^${e}`;
}

// ─── Weight explorer (Props. 4–5) ────────────────────────────────────────────

function WeightExplorer() {
  const ell = useStore((s) => s.pinEll);
  const setEll = useStore((s) => s.setPinEll);
  const K = useStore((s) => s.pinK);
  const setK = useStore((s) => s.setPinK);

  const nu = SM_WEYL + ell;
  const w = pinWeight(ell, K);
  const vanishes = Math.abs(w) < 1e-9;
  const zeroKs = Array.from({ length: 16 }, (_, k) => k).filter((k) => Math.abs(pinWeight(ell, k)) < 1e-9);

  return (
    <div className="space-y-4">
      <Equation tex="\tfrac12(Z_++Z_-)=X\cos\frac{\pi(\nu-2K)}{16},\qquad \nu=45+\ell" display />

      <div className="flex flex-wrap gap-6 text-xs">
        <div>
          <p className="text-gray-400 mb-1">ℓ: light right-handed neutrinos</p>
          <div className="flex gap-1">
            {[0, 1, 2, 3].map((l) => (
              <button key={l} onClick={() => setEll(l)}
                className={`w-8 py-1 rounded border font-mono ${l === ell ? "border-lime-400 text-lime-300 bg-lime-500/10" : "border-gray-700 text-gray-400 hover:border-gray-500"}`}>
                {l}
              </button>
            ))}
          </div>
        </div>
        <div className="flex-1 min-w-[180px]">
          <div className="flex justify-between text-gray-400 mb-1">
            <span>K: Pin⁺ counterterm class (mod 16)</span>
            <span className="font-mono text-lime-300">{K}</span>
          </div>
          <input type="range" min={0} max={15} step={1} value={K}
            onChange={(e) => setK(parseInt(e.target.value))} className="w-full" />
        </div>
      </div>

      {/* All 16 classes of K, current one outlined */}
      <div>
        <svg viewBox="0 0 480 110" className="w-full">
          <rect width="480" height="110" fill="#111827" rx="6" />
          <line x1="16" y1="55" x2="464" y2="55" stroke="#374151" />
          {Array.from({ length: 16 }, (_, k) => {
            const v = pinWeight(ell, k);
            const x = 20 + k * 28;
            const h = Math.abs(v) * 42;
            const zero = Math.abs(v) < 1e-9;
            return (
              <g key={k} onClick={() => setK(k)} style={{ cursor: "pointer" }}>
                <rect x={x} y={v >= 0 ? 55 - h : 55} width={20} height={Math.max(h, 1)}
                  fill={zero ? "#f87171" : "#a3e635"} opacity={k === K ? 1 : 0.45} rx="2" />
                {zero && <text x={x + 10} y={60} textAnchor="middle" fill="#f87171" fontSize={11}>×</text>}
                {k === K && <rect x={x - 2} y={9} width={24} height={92} fill="none" stroke="#e5e7eb" strokeWidth={1} rx="3" />}
                <text x={x + 10} y={106} textAnchor="middle" fill="#6b7280" fontSize={9}>{k}</text>
              </g>
            );
          })}
          <text x={18} y={14} fill="#6b7280" fontSize={9}>cos(π(ν−2K)/16)</text>
        </svg>
      </div>

      <div className="grid grid-cols-3 gap-2 text-xs font-mono">
        <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">ν</p><p className="text-gray-200">{nu}</p></div>
        <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">phase π(ν−2K)/16</p><p className="text-gray-200">{(nu - 2 * K)}π/16</p></div>
        <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">cos</p><p className={vanishes ? "text-red-400" : "text-lime-300"}>{vanishes ? "0" : w.toFixed(3)}</p></div>
      </div>

      <div className={`rounded border p-2 text-[11px] ${vanishes ? "bg-red-900/20 border-red-800 text-red-300" : "bg-lime-900/20 border-lime-800 text-lime-300"}`}>
        {vanishes
          ? <>RP⁴'s contribution cancels for this counterterm class. With ℓ odd this happens only for K ≡ {zeroKs[0] % 8} (mod 8), i.e. K = {zeroKs.join(", ")}.</>
          : ell % 2 === 0
            ? <>RP⁴ survives. With ℓ even it survives for every admissible counterterm, |cos| ≥ cos(7π/16) ≈ {PIN_WEIGHT_FLOOR.toFixed(3)} (Prop. 5(i)).</>
            : <>RP⁴ survives for this K. With ℓ odd it fails for one class, K ≡ {zeroKs[0] % 8} (mod 8) (Prop. 5(ii)).</>}
      </div>

      <p className="text-[10px] text-gray-500">
        A ν_R counts as light when its Majorana mass is well below the saddle's Hubble rate. Masses from twisted
        vacuum values (Φ_v or v_CP) vanish on the saddle, so those ν_R count as light whatever their mass today; a
        mass y√F equals yM on the saddle and is heavy there if yM ≫ H_inf. A mass comparable to H puts the phase off
        this lattice, and the weight then vanishes only for a tuned mass (Prop. 5(iii)). The sign of the weight
        depends on K and is not fixed.
      </p>
      <p className="text-[10px] text-gray-500">
        Counting each Weyl fermion as a light Majorana is not gauge invariant: it gives cos(πν/16) in one frame of
        the Higgs doublet's flat sector and −cos(πν/16) in the other, the same bundle. The result above is the
        gauge-invariant one, using that gauging CP adds no global anomaly (Yonekura, via SU(5) or Spin(10)).
      </p>
    </div>
  );
}

// ─── Dirac spectrum (Prop. 2) ────────────────────────────────────────────────

function SpectrumTable({ view }: { view: PinView }) {
  const rows = Array.from({ length: 6 }, (_, k) => k);
  const sPlus = (k: number) => -Math.pow(-1, k) * (k + 2);
  const show = (s: "s+" | "s-") => view === "sum" || view === s;
  return (
    <table className="w-full text-xs">
      <thead>
        <tr className="text-gray-500 border-b border-gray-800">
          <th className="text-left py-1">k</th>
          <th className="text-left py-1">S⁴: ±(k+2)</th>
          <th className="text-left py-1">d_k</th>
          {show("s+") && <th className="text-left py-1" style={{ color: C_SPLUS }}>on s₊</th>}
          {show("s-") && <th className="text-left py-1" style={{ color: C_SMINUS }}>on s₋</th>}
        </tr>
      </thead>
      <tbody>
        {rows.map((k) => (
          <tr key={k} className="border-b border-gray-800/40 font-mono">
            <td className="py-1 text-gray-400">{k}</td>
            <td className="py-1 text-gray-300">±{k + 2}</td>
            <td className="py-1 text-gray-400">{diracMultiplicity(k)}</td>
            {show("s+") && <td className="py-1" style={{ color: C_SPLUS }}>{sPlus(k) > 0 ? "+" : "−"}{k + 2}</td>}
            {show("s-") && <td className="py-1" style={{ color: C_SMINUS }}>{-sPlus(k) > 0 ? "+" : "−"}{k + 2}</td>}
          </tr>
        ))}
      </tbody>
    </table>
  );
}

// ─── When CP breaks (Prop. 8) ────────────────────────────────────────────────

function VcpWindow() {
  const eta = useStore((s) => s.eta);
  const [logLambda, setLogLambda] = useState(-1);
  const [logV, setLogV] = useState(15);
  const lambda = Math.pow(10, logLambda);
  const vcp = Math.pow(10, logV);
  const lo = vcpLower(eta);
  const hi = vcpUpper(lambda);
  const status = vcp < lo ? "walls" : vcp > hi ? "plateau" : "ok";

  const x0 = 12, x1 = 17.5, W = 500, pad = 20;
  const toX = (v: number) => pad + ((Math.log10(v) - x0) / (x1 - x0)) * (W - 2 * pad);
  const marks: [number, string, string][] = [
    [T_MAX_GEV, "T_max ≲", "#f97316"],
    [H_INF_GEV, "H_inf", "#ec4899"],
    [SEESAW_MN_GEV, "seesaw M_N", "#a78bfa"],
  ];

  return (
    <div className="space-y-3">
      <svg viewBox={`0 0 ${W} 120`} className="w-full">
        <rect width={W} height="120" fill="#111827" rx="6" />
        <rect x={toX(lo)} y={30} width={Math.max(0, toX(hi) - toX(lo))} height={40} fill="#a3e63530" stroke="#a3e635" />
        <line x1={pad} y1={50} x2={W - pad} y2={50} stroke="#374151" />
        {marks.map(([v, label, c], i) => (
          <g key={label}>
            <line x1={toX(v)} y1={24} x2={toX(v)} y2={76} stroke={c} strokeDasharray="3,3" />
            <text x={toX(v) + 3} y={20 - (i % 2) * 0} fill={c} fontSize={9}>{label}</text>
          </g>
        ))}
        <circle cx={toX(vcp)} cy={50} r={6} fill={status === "ok" ? "#a3e635" : "#f87171"} stroke="#111827" strokeWidth={2} />
        <text x={toX(lo)} y={88} fill="#a3e635" fontSize={9} textAnchor="middle">{fmtGeV(lo)}</text>
        <text x={toX(hi)} y={88} fill="#a3e635" fontSize={9} textAnchor="middle">{fmtGeV(hi)}</text>
        {[12, 13, 14, 15, 16, 17].map((e) => (
          <text key={e} x={toX(Math.pow(10, e))} y={110} fill="#6b7280" fontSize={9} textAnchor="middle">10^{e}</text>
        ))}
      </svg>

      <div className="grid grid-cols-1 md:grid-cols-2 gap-3 text-xs">
        <div>
          <div className="flex justify-between text-gray-400 mb-1"><span>v_CP</span><span className="font-mono text-lime-300">{fmtGeV(vcp)} GeV</span></div>
          <input type="range" min={13} max={17.3} step={0.02} value={logV} onChange={(e) => setLogV(parseFloat(e.target.value))} className="w-full" />
        </div>
        <div>
          <div className="flex justify-between text-gray-400 mb-1"><span>quartic λ of σ</span><span className="font-mono text-lime-300">{lambda.toPrecision(2)}</span></div>
          <input type="range" min={-2} max={0} step={0.02} value={logLambda} onChange={(e) => setLogLambda(parseFloat(e.target.value))} className="w-full" />
        </div>
      </div>

      <div className={`rounded border p-2 text-[11px] ${status === "ok" ? "bg-lime-900/20 border-lime-800 text-lime-300" : "bg-red-900/20 border-red-800 text-red-300"}`}>
        {status === "walls" && <>Below the lower edge: σ is not classically broken from N* + 10 e-folds before the end, so stable CP domain walls lie inside our horizon.</>}
        {status === "plateau" && <>Above the upper edge: integrating σ out adds −κ²Φ⁴/4λ, which spoils paper 3's plateau (λv⁴/4 is not ≪ U₀).</>}
        {status === "ok" && <>In the window: CP breaks during inflation, before the observable e-folds, and the plateau is untouched.</>}
      </div>

      <div className="grid grid-cols-1 md:grid-cols-3 gap-2 text-xs font-mono">
        <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">|κ|/λ needed (η = {eta.toExponential(0)})</p><p className="text-gray-200">{kappaOverLambda(vcp, eta).toExponential(1)}</p></div>
        <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">|c_σ| ≲ 10⁻¹⁰ M/v_CP</p><p className="text-gray-200">{cSigmaBound(vcp).toExponential(1)}</p></div>
        <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">|c_Φ| ≲ 10⁻¹⁰ √η</p><p className="text-gray-200">{cPhiBound(eta).toExponential(1)}</p></div>
      </div>

      <p className="text-[10px] text-gray-500">
        The lower edge comes from integrating paper 3's slow-roll background (4.9–6.5×10¹⁴ GeV for η = 10⁻⁵ to 2×10⁻³;
        it follows the shared η slider). The upper edge is (4U₀/λ)^¼. The whole window lies far above T_max, so CP is
        not restored by reheating. The c bounds come from |θ̄| ≲ 10⁻¹⁰: gauged CP forbids explicit phases but not the
        CP-invariant operator c(X/√F)GG̃ for a twisted X, so strong CP is reduced to a bound on one coupling, not solved.
        Breaking also adds −λv⁴/4 to the late vacuum energy — the cosmological-constant problem again, not a new one.
      </p>
    </div>
  );
}

// ─── Module ──────────────────────────────────────────────────────────────────

export function MatterModule() {
  const view = useStore((s) => s.pinView);
  const setView = useStore((s) => s.setPinView);

  return (
    <div className="flex flex-col h-full gap-4 overflow-auto p-4">
      <div>
        <div className="flex items-center gap-2">
          <h2 className="text-lg font-semibold text-gray-100">Matter &amp; CP</h2>
          <a href="https://doi.org/10.5281/zenodo.23300856" target="_blank" rel="noreferrer"><Badge label="Paper 4 · Zenodo v1" variant="derived" /></a>
        </div>
        <p className="text-xs text-gray-500 mt-1">
          Paper 4 (Zenodo v1, 11 Oct 2026; doi:10.5281/zenodo.23300856), Fermions and CP on Elliptic de Sitter Space — Props. 1–8.
        </p>
      </div>

      <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
        <Panel title="Pin⁺ Structures on RP⁴" subtitle="Paper 4, Prop. 1" accent="#a3e635">
          <div className="space-y-3 text-xs text-gray-300">
            <Equation tex="w(\mathbb{RP}^4)=(1+a)^5=1+a+a^4\ (\mathrm{mod}\ 2)" display />
            <p>
              w₂ = 0, so RP⁴ is Pin⁺; w₂ + w₁² = a² ≠ 0, so it is not Pin⁻. Pin⁺ structures form a torsor over
              H¹(RP⁴; ℤ₂) = ℤ₂: there are exactly two, <span style={{ color: C_SPLUS }}>s₊</span> and <span style={{ color: C_SMINUS }}>s₋</span>.
            </p>
            <p>
              They differ by tensoring with the orientation line bundle, whose sections are the twisted functions of
              Paper 2, Lemma 1: the same twist that splits the scalar sectors. Unlike a scalar, a spinor has no
              untwisted default, and Principle N forbids choosing one.
            </p>
            <div className="flex gap-1 pt-1">
              {(["sum", "s+", "s-"] as PinView[]).map((v) => (
                <button key={v} onClick={() => setView(v)}
                  className={`px-3 py-1 rounded border text-[11px] ${view === v ? "border-lime-400 text-lime-300 bg-lime-500/10" : "border-gray-700 text-gray-400 hover:border-gray-500"}`}>
                  {v === "sum" ? "½(Z₊ + Z₋)" : v === "s+" ? "s₊ only" : "s₋ only"}
                </button>
              ))}
            </div>
            <p className="text-[10px] text-gray-500">
              Scene: Z₊ (amber) and Z₋ (teal) are conjugate phases on the wheel of allowed values; with "½(Z₊ + Z₋)"
              the green arrow is their average, the weight, and it shrinks to zero when the two cancel. The Möbius
              band is the orientation bundle that relates s₊ and s₋.
            </p>
            <Badge label="Paper 4 result" variant="derived" />
          </div>
        </Panel>

        <Panel title="Dirac Spectrum and η Invariant" subtitle="Paper 4, Prop. 2" accent="#fbbf24">
          <div className="space-y-3 text-xs text-gray-300">
            <p>
              The antipodal map lifts as Tψ(x) = x̸ ψ(−x), T² = +1, and the two structures are ±T. T commutes with D
              and acts on each eigenspace as a sign, so every S⁴ eigenvalue survives on RP⁴ with <em>one sign only</em>:
              the spectrum is maximally asymmetric.
            </p>
            <SpectrumTable view={view} />
            <Equation tex="\eta(s)=\tfrac23\big[\eta_{\rm D}(s-3)-\eta_{\rm D}(s-1)\big]\;\to\;\tfrac23\big(-\tfrac18-\tfrac14\big)=-\tfrac14" display />
            <p className="text-gray-400">
              η(RP⁴, s±) = ∓¼. Per Majorana fermion the phase is e^(∓iπ/16) for a light fermion and e^(∓iπ/8) for a
              heavy one of opposite sign to the regulator: a primitive 16th root of unity, matching Ω₄^Pin⁺ ≅ ℤ₁₆
              (generated by RP⁴) — a check of the set-up.
            </p>
            <Badge label="Paper 4 result" variant="derived" />
          </div>
        </Panel>
      </div>

      <Panel title="The Weight of RP⁴ with Standard Model Fermions" subtitle="Paper 4, Props. 3–5" accent="#a3e635">
        <div className="grid grid-cols-1 lg:grid-cols-[1fr_1.3fr] gap-4">
          <div className="space-y-2 text-xs text-gray-300">
            <p>
              <strong className="text-gray-100">Both structures must be summed.</strong> They are the two lifts Θ and
              Θ(−1)^F of the gluing map, differing by the lift of a 2π rotation. A 2π rotation is a gauge transformation
              in gravity, so the weight projects onto (−1)^F-even states: ½(Z₊ + Z₋), with a plus sign (Prop. 3).
            </p>
            <p>
              With ν light Majorana fermions, n heavy ones of opposite sign and a Pin⁺ term of ℤ₁₆ label k, the weight is
              ∝ cos(π(ν+2n+2k)/16): it vanishes iff ν+2n+2k ≡ 8 (mod 16) (Prop. 4). The regulator sign needs no
              choice, so Principle N is met.
            </p>
            <p>
              With SM content (Prop. 5), each generation has 15 Weyl fermions, or 16 with ν_R. The heavy states and the
              explicit term collect into one integer K, fixed only up to counterterms.
            </p>
            <div className="rounded bg-gray-800/80 p-2 text-[11px] text-gray-400">
              Paper 1 (Remark 5) used the heavy-fermion phase and found cancellation for ν ≡ 4 (mod 8). For light
              fermions the weight is cos(πν/16), cancelling for ν ≡ 8 (mod 16). Paper 4 records this as a correction
              for paper 1's revision, and answers paper 1's open question: the 16-fermion generation is not required.
            </div>
          </div>
          <WeightExplorer />
        </div>
      </Panel>

      <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
        <Panel title="The Identification on Elliptic de Sitter" subtitle="Paper 4, Prop. 6" accent="#6366f1">
          <ul className="list-disc pl-4 space-y-1 text-xs text-gray-300">
            <li>On dS₄ ⊂ ℝ^(1,4), Tψ(X) = X̸ ψ(−X) still has T² = +1: the Pin⁺ lift continues to the Lorentzian section.</li>
            <li>T commutes with the Dirac operator and maps Majorana fields to Majorana fields.</li>
            <li>On currents, J(−X) = −dA J(X): the identification acts on bilinears as <strong>CPT, not P</strong>.</li>
            <li>±T differ by (−1)^F, so fermion-parity-even observables do not tell them apart.</li>
          </ul>
          <p className="text-[10px] text-gray-500 mt-2">
            No global vacuum is fixed: elliptic dS has no time orientation, so the state is described per observer patch.
          </p>
        </Panel>

        <Panel title="What Principle O Requires of Matter" subtitle="Paper 4, Prop. 7" accent="#ec4899">
          <div className="space-y-2 text-xs text-gray-300">
            <p>
              A theory is placed on an unorientable manifold through a reflection symmetry, and allowing unoriented
              manifolds gauges that reflection. CRT is not one: in Euclidean signature it is a rotation by π. The SM is
              chiral, so its reflection must exchange left-handed fields with conjugates of left-handed fields: CP.
            </p>
            <div className="grid grid-cols-3 gap-2 font-mono text-[11px]">
              <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">θ_QCD</p><p className="text-pink-300">∈ {"{0, π}"}</p></div>
              <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">Yukawas</p><p className="text-pink-300">real basis</p></div>
              <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">measured J</p><p className="text-pink-300">{J_MEASURED.toExponential(1)}</p></div>
            </div>
            <p>
              So the measured CP violation must be <strong>spontaneous</strong> — the starting point of Nelson–Barr
              models, here required rather than chosen. The inflaton is twisted, so its vacuum Φ_v = ±M/√η (≥ 22M)
              already breaks the gauged reflection; a separate CP-odd scalar σ is also twisted, and vanishes on the
              identification throat.
            </p>
            <Badge label="Paper 4 result" variant="derived" />
          </div>
        </Panel>
      </div>

      <Panel title="When CP Breaks" subtitle="Paper 4, Prop. 8 — U(Φ,σ) = (M² − ηΦ² − ξσ²)²/16β + λσ⁴/4 + κΦ²σ²/2" accent="#a3e635">
        <VcpWindow />
      </Panel>

      <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
        <Panel title="Baryogenesis" subtitle="Paper 4, §8 — at the conformal Higgs coupling, reheating is leptogenesis" accent="#f59e0b">
          <p className="text-xs text-gray-300 mb-2">
            At ξ_H = −1/6 the Higgs channel is closed and φ → N₁N₁ is the inflaton's main decay; N₁ → ℓH then makes the
            asymmetry. The observed value fixes M₁, and with it the width, T_rh and N*:
          </p>
          <table className="w-full text-xs mb-3">
            <thead>
              <tr className="text-gray-500 border-b border-gray-800">
                <th className="text-left py-1">case</th><th className="text-left py-1">M₁ (GeV)</th>
                <th className="text-left py-1">T_rh (GeV)</th><th className="text-left py-1">N*</th>
              </tr>
            </thead>
            <tbody>
              {CONFORMAL_LEPTO.map((r) => (
                <tr key={r.case} className="border-b border-gray-800/40">
                  <td className="py-1 text-gray-300">{r.case}</td>
                  <td className="py-1 font-mono text-emerald-300">{r.M1}</td>
                  <td className="py-1 font-mono text-gray-400">{r.Trh}</td>
                  <td className="py-1 font-mono text-gray-300">{r.Nstar}</td>
                </tr>
              ))}
            </tbody>
          </table>
          <p className="text-xs text-gray-400 mb-1">Thermal margins away from −1/6 (v1's ξ_H = 0 and the window):</p>
          <table className="w-full text-xs">
            <thead>
              <tr className="text-gray-500 border-b border-gray-800">
                <th className="text-left py-1">ξ_H</th><th className="text-left py-1">T_rh (GeV)</th>
                <th className="text-left py-1">margin</th><th className="text-left py-1">note</th>
              </tr>
            </thead>
            <tbody>
              {LEPTOGENESIS_TABLE.map((r) => (
                <tr key={r.xiH} className="border-b border-gray-800/40">
                  <td className="py-1 font-mono text-gray-300">{r.xiH}</td>
                  <td className="py-1 font-mono text-gray-400">{r.Trh}</td>
                  <td className={`py-1 font-mono ${r.margin >= 1 ? "text-emerald-300" : "text-red-300"}`}>{r.margin}</td>
                  <td className="py-1 text-gray-500">{r.note}</td>
                </tr>
              ))}
            </tbody>
          </table>
          <p className="text-[10px] text-gray-500 mt-2">
            At −1/6 washout is negligible (M₁/T_rh ~ 5–9×10³) and the thermal route is closed at these temperatures. A mass
            from Φ_v vanishes on the saddle, so N₁ counts as light there: ℓ is odd, and RP⁴ survives for every K only if a
            second right-handed neutrino is light too. Margin = produced / observed asymmetry at the maximal CP asymmetry;
            scatterings and spectators move these by tens of per cent. The baryon density stays an input, traded for M₁ and a
            CP phase.
          </p>
        </Panel>

        <Panel title="Inputs" subtitle="Paper 4, Table 1 (condensed)" accent="#10b981">
          <table className="w-full text-xs">
            <tbody>
              {PAPER4_INPUTS.map((r) => (
                <tr key={r.status} className="border-b border-gray-800/40 align-top">
                  <td className="py-1 pr-2 text-gray-400 whitespace-nowrap">{r.status}</td>
                  <td className="py-1 text-gray-300">{r.item}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </Panel>
      </div>
    </div>
  );
}
