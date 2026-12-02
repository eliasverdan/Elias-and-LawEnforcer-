/**
 * Module 7 – Vacuum Energy & Data
 *
 * Mathematical basis: Paper 5 (Zenodo v1, 11 Oct 2026, doi:10.5281/zenodo.23300994)
 * - Prop. 1: Weyl-invariant unimodular term — the late vacuum energy is a constant of integration, w = −1
 * - Prop. 2: flat prior — the twist removes Hawking's peak at Λ = 0
 * - Prop. 3: no time function, so only observer-local (causal-patch) measures
 * - Table 1: log10 ρ_Λ/M_P⁴ = −121.2 (+1.1, −1.4) given Λ > 0, observed −120.2
 * - Tables 4–11: the framework against Planck PR4, ACT DR6, DESI DR2, SDSS/eBOSS and four SN samples
 */

import { Panel, Badge } from "../shared/Panel";
import { Equation } from "../shared/Equation";
import { useStore } from "../../store/useStore";
import { CMB_TENSION_TABLE } from "../../data/constants";
import {
  RHO_PREDICTION, RHO_OBSERVED_LOG, rhoScalingLog, nsOfN, rOfN, asOfN, NSTAR_MARKS, NS_BANDS,
  LATE_TABLE, THAW_TABLE, NS_COST_TABLE, SPLIT_TABLE, LEVERS, ROUTES, PREDICTIONS, JOINT_TABLE, NSTAR_PREFERRED,
  HIGGS_ROUTES,
} from "../../data/paper5";

const th = "text-left py-1 pr-2 font-normal";
const td = "py-1 pr-2";

// ─── N* explorer: n_s(N*) against the data bands ─────────────────────────────

function NsExplorer() {
  const N = useStore((s) => s.nStar);
  const setN = useStore((s) => s.setNStar);
  const ns = nsOfN(N), r = rOfN(N), as = asOfN(N);

  const W = 500, H = 230, px = 46, py = 18;
  const n0 = 38, n1 = 82, y0 = 0.950, y1 = 0.982;
  const X = (n: number) => px + ((n - n0) / (n1 - n0)) * (W - 2 * px);
  const Y = (v: number) => py + ((y1 - v) / (y1 - y0)) * (H - 2 * py);
  const curve = Array.from({ length: 120 }, (_, i) => {
    const n = n0 + ((n1 - n0) * i) / 119;
    return `${i ? "L" : "M"}${X(n).toFixed(1)},${Y(nsOfN(n)).toFixed(1)}`;
  }).join(" ");

  return (
    <div className="space-y-3">
      <Equation tex="n_s=1-\frac{2}{N_*+1.95},\qquad r=\frac{12}{(N_*+3.15)^2}" display />
      <svg viewBox={`0 0 ${W} ${H}`} className="w-full">
        <rect width={W} height={H} fill="#111827" rx="6" />
        {NS_BANDS.map((b) => (
          <g key={b.label}>
            <rect x={px} y={Y(b.ns + b.sigma)} width={W - 2 * px} height={Y(b.ns - b.sigma) - Y(b.ns + b.sigma)} fill={b.color} opacity={0.14} />
            <line x1={px} x2={W - px} y1={Y(b.ns)} y2={Y(b.ns)} stroke={b.color} strokeWidth={1} strokeDasharray="4,3" />
            <text x={W - px - 4} y={Y(b.ns) - 3} textAnchor="end" fill={b.color} fontSize={10}>{b.label} {b.ns}</text>
          </g>
        ))}
        <rect x={X(66.5)} y={py} width={X(77.9) - X(66.5)} height={H - 2 * py} fill="#f87171" opacity={0.08} />
        <text x={(X(66.5) + X(77.9)) / 2} y={py + 12} textAnchor="middle" fill="#fca5a5" fontSize={9}>needed by P-ACT(+DESI)</text>
        {NSTAR_MARKS.map((m, i) => (
          <g key={m.N}>
            <line x1={X(m.N)} x2={X(m.N)} y1={py} y2={H - py} stroke={m.color} strokeDasharray="3,3" />
            <text x={X(m.N) + 3} y={H - py - 6 - i * 12} fill={m.color} fontSize={9}>{m.label}</text>
          </g>
        ))}
        <path d={curve} fill="none" stroke="#a5b4fc" strokeWidth={2.2} />
        <circle cx={X(N)} cy={Y(ns)} r={5} fill="#fbbf24" stroke="#111827" strokeWidth={2} />
        {[40, 50, 60, 70, 80].map((n) => <text key={n} x={X(n)} y={H - 3} textAnchor="middle" fill="#6b7280" fontSize={10}>{n}</text>)}
        {[0.955, 0.965, 0.975].map((v) => <text key={v} x={px - 4} y={Y(v) + 3} textAnchor="end" fill="#6b7280" fontSize={10}>{v.toFixed(3)}</text>)}
      </svg>
      <div>
        <div className="flex justify-between text-xs text-gray-400 mb-1"><span>N* (e-folds before the end at k* = 0.05 Mpc⁻¹)</span><span className="font-mono text-amber-300">{N.toFixed(1)}</span></div>
        <input type="range" min={40} max={80} step={0.1} value={N} onChange={(e) => setN(parseFloat(e.target.value))} className="w-full" />
      </div>
      <div className="grid grid-cols-4 gap-2 text-xs font-mono">
        <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">n_s</p><p className="text-gray-200">{ns.toFixed(4)}</p></div>
        <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">r</p><p className="text-gray-200">{r.toExponential(2)}</p></div>
        <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">α_s</p><p className="text-gray-200">{as.toExponential(1)}</p></div>
        <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">vs P-ACT</p><p className="text-gray-200">{((ns - 0.9709) / 0.0037).toFixed(1)}σ</p></div>
      </div>
      <p className="text-[10px] text-gray-500">
        The model fixes N* ≈ 50.0 through reheating via N₁ at the conformal Higgs coupling (49.8–50.3; the Higgs
        window gives 51.1–51.4); no history of it exceeds instantaneous reheating, N* ≈ 55.6. Fitted freely, the data
        want N* = 51.6 (Planck), 59.7 (PR4 + DESI), 66.5 (P-ACT) and 77.9 (P-ACT + DESI). Pull is a naive
        (n_s − 0.9709)/0.0037 for orientation; the profile-likelihood values are in the tables below.
      </p>
    </div>
  );
}

// ─── Module ──────────────────────────────────────────────────────────────────

export function VacuumModule() {
  const row = useStore((s) => s.vacDelay);
  const setRow = useStore((s) => s.setVacDelay);
  const tObs = useStore((s) => s.tObs);
  const setTObs = useStore((s) => s.setTObs);
  const P = RHO_PREDICTION[row];

  return (
    <div className="flex flex-col h-full gap-4 overflow-auto p-4">
      <div>
        <div className="flex items-center gap-2">
          <h2 className="text-lg font-semibold text-gray-100">Vacuum Energy &amp; Data</h2>
          <a href="https://doi.org/10.5281/zenodo.23300994" target="_blank" rel="noreferrer"><Badge label="Paper 5 · Zenodo v1" variant="derived" /></a>
        </div>
        <p className="text-xs text-gray-500 mt-1">
          Paper 5 (Zenodo v1, 11 Oct 2026; doi:10.5281/zenodo.23300994), The Vacuum Energy of Elliptic de Sitter Space and the Framework Against Cosmological Data.
        </p>
      </div>

      <div className="grid grid-cols-1 lg:grid-cols-3 gap-4">
        <Panel title="A Constant of Integration" subtitle="Paper 5, Prop. 1" accent="#f97316">
          <Equation tex="S_\lambda=-\!\int\! d^4x\,\lambda\big(\sqrt g\,F^2-\partial_\mu\tau^\mu\big)" display />
          <p className="text-xs text-gray-300 mt-2">
            Weyl invariant with λ dimensionless; varying τ^μ gives ∂λ = 0, so λ is a constant of integration, not a
            parameter. In the Einstein gauge it adds ρ_λ = λM⁴. A constant, not a field, so <strong>w = −1 exactly</strong>.
            Each way dark energy could evolve is closed: no light field (every scalar is heavy after inflation; a rolling one
            would need a coupling ~10⁻⁶⁰), no Goldstone boson, no axion (θ ∈ {"{0, π}"}), a conserved stress tensor (λ cannot
            drift), a constant induced Planck mass, and no energy exchange with the Weyl-vector dark matter
            (dark_energy_inventory_test). The one free late-universe quantity is Σm_ν (0.059–0.43 eV allowed; the fits use 0.06).
          </p>
          <div className="mt-2"><Badge label="Paper 5 result" variant="derived" /></div>
        </Panel>
        <Panel title="Flat Prior" subtitle="Paper 5, Prop. 2" accent="#f97316">
          <p className="text-xs text-gray-300">
            Without the twist, the saddle at the late vacuum dominates with weight exp(12π²M⁴/Λ), infinitely peaked at
            Λ = 0⁺ — Hawking's prediction that Λ vanishes. The twist removes that saddle. The only constant saddle left
            is the hilltop RP⁴, whose weight changes by ~10⁻⁹⁶ across the range where observers can exist: the prior on
            the integration constant is flat.
          </p>
          <div className="mt-2"><Badge label="Paper 5 result" variant="derived" /></div>
        </Panel>
        <Panel title="Only Observer-Local Measures" subtitle="Paper 5, Prop. 3" accent="#f97316">
          <p className="text-xs text-gray-300">
            The elliptic history has no time function (its gradient would be a global time orientation, which the
            antipodal map reverses). Cut-offs on a global time are undefined; what remains is counting observations in
            one observer's causal patch — the setting already used for the quantum state in papers 2–3.
          </p>
          <div className="mt-2"><Badge label="Paper 5 result" variant="derived" /></div>
        </Panel>
      </div>

      <Panel title="The Predicted Vacuum Energy" subtitle="Paper 5, Table 1 and eq. (scaling) — shown in the 3D scene" accent="#fbbf24">
        <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
          <div className="space-y-2">
            <p className="text-xs text-gray-400">Delay from star formation to observers:</p>
            <div className="flex flex-wrap gap-1">
              {RHO_PREDICTION.map((r, i) => (
                <button key={r.delay} onClick={() => setRow(i)}
                  className={`px-2 py-1 rounded border text-[11px] ${i === row ? "border-amber-400 text-amber-300 bg-amber-500/10" : "border-gray-700 text-gray-400 hover:border-gray-500"}`}>
                  {r.delay}
                </button>
              ))}
            </div>
            <div className="grid grid-cols-3 gap-2 text-xs font-mono">
              <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">median</p><p className="text-amber-300">{P.median.toFixed(1)}</p></div>
              <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">68%</p><p className="text-gray-200">[{P.lo}, {P.hi}]</p></div>
              <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">observed at quantile</p><p className="text-gray-200">{P.quantile}</p></div>
            </div>
            <p className="text-[11px] text-gray-400">
              Best single estimate: <span className="font-mono text-amber-300">−121.2 (+1.1, −1.4)</span> against the observed{" "}
              <span className="font-mono">{RHO_OBSERVED_LOG}</span>, at the 83% quantile. Weighting by observers per comoving
              volume instead puts it at 3–7%.
            </p>
          </div>
          <div className="space-y-2">
            <Equation tex="\frac{\rho_\Lambda}{M_P^4}=3h^2\Big(\frac{t_P}{t_{\rm obs}}\Big)^2,\quad h=0.148" display />
            <div className="flex justify-between text-xs text-gray-400"><span>observer epoch t_obs</span><span className="font-mono text-amber-300">{tObs.toFixed(1)} Gyr → {rhoScalingLog(tObs).toFixed(2)}</span></div>
            <input type="range" min={0.5} max={50} step={0.1} value={tObs} onChange={(e) => setTObs(parseFloat(e.target.value))} className="w-full" />
            <p className="text-[11px] text-gray-400">
              The epoch of observers is set by stellar lifetimes, t* ~ α²(M_Pl/m_p)²(m_p/m_e)²/m_p, so the 120 orders of
              magnitude are, up to 3h² ≈ 0.07, the square of the number of Planck times in a stellar lifetime
              (−121.3 for the Sun's 10 Gyr).
            </p>
          </div>
        </div>
        <div className="mt-3 rounded bg-gray-800/80 p-2 text-[11px] text-gray-400">
          <strong className="text-gray-300">Not derived: the sign and the exact value.</strong> The prior is flat through
          zero, and under the same measure ~94% of observers see Λ &lt; 0; the prediction holds given Λ &gt; 0. Quantising
          the constant needs charged membranes the framework does not contain.
        </div>
      </Panel>

      <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
        <Panel title="What Fixes N*, and What It Costs" subtitle="Paper 5, eq. (spectra), Tables 4 and 10" accent="#a5b4fc">
          <NsExplorer />
        </Panel>

        <Panel title="The Late Universe with No Free Parameters" subtitle="Paper 5, Table 5 — pulls, framework / ΛCDM, calibrated on each CMB set" accent="#10b981">
          <table className="w-full text-xs">
            <thead><tr className="text-gray-500 border-b border-gray-800"><th className={th}>Data</th><th className={th}>PR4</th><th className={th}>PR4L</th><th className={th}>P-ACT</th></tr></thead>
            <tbody>
              {LATE_TABLE.map((r) => (
                <tr key={r.data} className="border-b border-gray-800/40 font-mono">
                  <td className={`${td} text-gray-300 font-sans`}>{r.data}</td>
                  {[r.PR4, r.PR4L, r.PACT].map((c, i) => (
                    <td key={i} className={td}><span className="text-gray-200">{c[0]}</span><span className="text-gray-500"> / {c[1]}σ</span></td>
                  ))}
                </tr>
              ))}
            </tbody>
          </table>
          <p className="text-[10px] text-gray-500 mt-2">
            Every supernova sample and SDSS/eBOSS BAO are predicted as well as by ΛCDM. DESI is the exception: it prefers
            Ω_m ≈ 0.297, below every CMB calibration, and fixing n_s moves the CMB fit away from it, most with P-ACT
            (0.321 against ΛCDM's 0.312), so the framework does 0.4–1.6σ worse than ΛCDM there.
          </p>
          <p className="text-xs text-gray-400 mt-3 mb-1">CMB alone (Table 4): benchmark / alternative</p>
          <div className="flex flex-wrap gap-1">
            {CMB_TENSION_TABLE.filter((r) => ["Planck PR4", "ACT DR6 alone", "P-ACT", "PR4 CamSpec + ACT"].includes(r.dataset)).map((r) => (
              <span key={r.dataset} className="rounded bg-gray-800 px-2 py-1 text-[11px] font-mono text-gray-300">{r.dataset}: {Math.abs(r.pull_sigma).toFixed(1)}σ / {r.alt}</span>
            ))}
          </div>
        </Panel>
      </div>

      <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
        <Panel title="Dark Energy: Physically Realisable or Not" subtitle="Paper 5, Table 7 — thawing quintessence (w ≥ −1)" accent="#f97316">
          <table className="w-full text-xs">
            <thead><tr className="text-gray-500 border-b border-gray-800"><th className={th}>Data</th><th className={th}>thawing vs ΛCDM</th><th className={th}>w₀</th><th className={th}>w₀w_a vs ΛCDM</th></tr></thead>
            <tbody>
              {THAW_TABLE.map((r) => (
                <tr key={r.data} className="border-b border-gray-800/40 font-mono">
                  <td className={`${td} text-gray-300 font-sans`}>{r.data}</td><td className={td}>{r.thaw}</td><td className={`${td} text-gray-400`}>{r.w0}</td><td className={`${td} text-gray-400`}>{r.w0wa}</td>
                </tr>
              ))}
            </tbody>
          </table>
          <p className="text-[10px] text-gray-500 mt-2">
            Every w₀w_a best fit crosses w = −1 at z ≈ 0.4–0.5, which no minimally coupled scalar can do. Without
            supernovae thawing gains nothing and returns w₀ = −1; with them it reaches 1.1–1.5σ, and 2.8–2.9σ only with
            DES-Y5 (1.5σ after its recalibration, Dovekie). The w₀w_a preference applies to ΛCDM exactly as to the framework.
          </p>
        </Panel>

        <Panel title="Anatomy of the n_s Tension" subtitle="Paper 5, Tables 8 and 9" accent="#f87171">
          <p className="text-xs text-gray-400 mb-1">Cost of the fixed n_s (Δχ²), w = −1 vs w₀, w_a free:</p>
          <table className="w-full text-xs mb-3">
            <tbody>
              {NS_COST_TABLE.map((r) => (
                <tr key={r.data} className="border-b border-gray-800/40 font-mono">
                  <td className={`${td} text-gray-300 font-sans`}>{r.data}</td><td className={td}>{r.fixed}</td><td className={`${td} text-emerald-300`}>{r.free}</td>
                </tr>
              ))}
            </tbody>
          </table>
          <p className="text-xs text-gray-400 mb-1">By likelihood (P-ACT / P4ACT / PR4):</p>
          <table className="w-full text-xs">
            <tbody>
              {SPLIT_TABLE.map((r) => (
                <tr key={r.lik} className={`border-b border-gray-800/40 font-mono ${r.lik === "Total" ? "text-gray-100" : ""}`}>
                  <td className={`${td} text-gray-300 font-sans`}>{r.lik}</td><td className={td}>{r.pact}</td><td className={td}>{r.p4act}</td><td className={td}>{r.pr4}</td>
                </tr>
              ))}
            </tbody>
          </table>
          <p className="text-[10px] text-gray-500 mt-2">
            The DESI part is the CMB–DESI matter-density difference behind the w₀w_a signal, shared with ΛCDM. What
            remains is the Planck–ACT combination, which prefers a higher n_s than either alone (0.964, 0.968 → 0.971);
            Planck's ℓ &lt; 30 TT deficit supplies more than a quarter (2.2σ without it, a diagnostic only). SPT-3G alone
            points the other way (0.948 ± 0.012); SPT + Planck + ACT gives 0.9693 ± 0.0029, about 2.7σ from the
            prediction. No single experiment rejects the framework; the Planck–ACT combinations disfavour it at 2.6–2.9σ.
          </p>
        </Panel>
      </div>

      <Panel title="Joint Fits" subtitle="Paper 5, Table 6 — framework (n_s fixed, w = −1) against ΛCDM; last column against w₀w_aCDM" accent="#38bdf8">
        <div className="overflow-x-auto">
          <table className="w-full text-xs">
            <thead><tr className="text-gray-500 border-b border-gray-800">
              <th className={th}>Data</th><th className={th}>n_s (ΛCDM)</th><th className={th}>Δχ²</th><th className={th}>pull</th><th className={th}>alt.</th><th className={th}>vs w₀w_a</th>
            </tr></thead>
            <tbody>
              {JOINT_TABLE.map((r) => (
                <tr key={r.data} className="border-b border-gray-800/40 font-mono">
                  <td className={`${td} text-gray-300 font-sans`}>{r.data}</td><td className={`${td} text-gray-400`}>{r.ns}</td>
                  <td className={td}>{r.dchi2}</td><td className={`${td} text-gray-100`}>{r.pull}</td><td className={`${td} text-gray-400`}>{r.alt}</td><td className={`${td} text-gray-400`}>{r.w0wa}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        <p className="text-[10px] text-gray-500 mt-2">
          With Planck, adding DESI and a supernova sample leaves the framework within 1.1–1.8σ of ΛCDM; with P-ACT the pull
          rises to 3.9–4.2σ, because DESI lowers Ω_m and, within ΛCDM, raises n_s further (0.964 → 0.967 with Planck,
          0.971 → 0.975 with P-ACT). The w₀w_a column is mostly ΛCDM's own tension: ΛCDM itself sits 2.4–4.1σ from w₀w_aCDM.
        </p>
      </Panel>

      <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
        <Panel title="The Two Higgs Couplings" subtitle="Paper 5, §8.3; fresh-run note of 11 Oct" accent="#c084fc">
          <p className="text-xs text-gray-300">
            The benchmark and the alternative differ only in the primordial spectrum (Δn_s = −0.0009, Δr = +2×10⁻⁴). The
            data prefer the alternative mildly where they prefer a high n_s — Δχ² 0.7–1.2 with DESI, supernovae or P-ACT,
            2.0–2.2 with P-ACT + DESI (0.1–0.4σ in pull) — while Planck alone prefers the benchmark by 0.7, within the
            scatter. The difference reaches the data by three routes, each a debated feature of current data:
          </p>
          <table className="w-full text-xs mt-2">
            <tbody>
              {HIGGS_ROUTES.map((r) => (
                <tr key={r.route} className="border-b border-gray-800/40 align-top">
                  <td className={`${td} text-gray-200`}>{r.route}</td><td className={`${td} text-gray-400`}>{r.eff}</td>
                </tr>
              ))}
            </tbody>
          </table>
          <p className="text-[10px] text-gray-500 mt-2">
            The choice rests on the theory of paper 4, not the data; the gravitational-wave break (2–8 Hz against 110–270 Hz)
            can decide it.
          </p>
        </Panel>

        <Panel title="The N* the Data Want" subtitle="Fresh run — the framework with any reheating history (N* free)" accent="#f472b6">
          <table className="w-full text-xs">
            <tbody>
              {NSTAR_PREFERRED.map((r) => (
                <tr key={r.data} className="border-b border-gray-800/40 font-mono">
                  <td className={`${td} text-gray-300 font-sans`}>{r.data}</td>
                  <td className={`${td} ${r.N > 55.6 ? "text-red-300" : "text-emerald-300"}`}>N* = {r.N}</td>
                  <td className={`${td} text-gray-500 font-sans`}>{r.N > 55.6 ? "beyond instantaneous reheating (55.6)" : "within physical histories"}</td>
                </tr>
              ))}
            </tbody>
          </table>
          <p className="text-[10px] text-gray-500 mt-2">
            Planck alone wants the derived point. Every reheating history of the model lies between the BBN limit (42.0) and
            instantaneous reheating (55.6), so P-ACT's and P-ACT + DESI's preferred N* are out of its reach. Curvature and
            topology carry no signal: at least 1,200 (η = 2×10⁻³) to 110,000 (η = 10⁻⁵) e-folds separate the hilltop start from
            the observable ones, so |Ω_K| &lt; e⁻²³⁰⁰; the slices are S³ and the identification acts only at the throat
            (total_efolds_test). The twist does not explain the low-ℓ deficit.
          </p>
        </Panel>
      </div>

      <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
        <Panel title="Nothing in the Framework Moves n_s" subtitle="Paper 5, Table 10" accent="#a5b4fc">
          <table className="w-full text-xs">
            <tbody>
              {LEVERS.map((r) => (
                <tr key={r.el} className="border-b border-gray-800/40 align-top">
                  <td className={`${td} text-gray-300 whitespace-nowrap`}>{r.el}</td><td className={`${td} text-gray-400`}>{r.eff}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </Panel>
        <Panel title="Other Routes to the Vacuum Energy" subtitle="Paper 5, Table 2" accent="#94a3b8">
          <table className="w-full text-xs">
            <tbody>
              {ROUTES.map((r) => (
                <tr key={r.route} className="border-b border-gray-800/40 align-top">
                  <td className={`${td} text-gray-300 whitespace-nowrap`}>{r.route}</td><td className={`${td} text-gray-400`}>{r.out}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </Panel>
      </div>

      <Panel title="Predictions and Falsification" subtitle="Paper 5, Table 11" accent="#ec4899">
        <table className="w-full text-xs">
          <thead><tr className="text-gray-500 border-b border-gray-800"><th className={th}>Quantity</th><th className={th}>Prediction</th><th className={th}>Test</th></tr></thead>
          <tbody>
            {PREDICTIONS.map((r) => (
              <tr key={r.q} className="border-b border-gray-800/40 align-top">
                <td className={`${td} text-gray-200`}>{r.q}</td><td className={`${td} font-mono text-pink-300`}>{r.p}</td><td className={`${td} text-gray-400`}>{r.t}</td>
              </tr>
            ))}
          </tbody>
        </table>
        <div className="mt-3 grid grid-cols-1 md:grid-cols-2 gap-2 text-[11px]">
          <div className="rounded border border-red-800 bg-red-900/20 p-2 text-red-300">If CMB measurements converge on n_s ≈ 0.971 with σ ≲ 0.002, the benchmark and the alternative are both ruled out at more than 4σ, and even instantaneous reheating (N* = 55.6) is disfavoured at about 3σ.</div>
          <div className="rounded border border-red-800 bg-red-900/20 p-2 text-red-300">If evolving dark energy is confirmed at 5σ in a physically realisable model (DESI final data, recalibrated SNe), the late-universe sector is ruled out.</div>
        </div>
      </Panel>
    </div>
  );
}
