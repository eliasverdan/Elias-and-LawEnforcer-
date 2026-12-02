/**
 * Module 8 – Derivation Chain
 *
 * Every link from Principle O to the data, with where it is proved, the script that checks it and its status.
 * Data: src/data/derivationChain.ts, generated from audit/derivation_chain.md by scripts/build_chain.py.
 */

import { useEffect, useRef } from "react";
import { Panel } from "../shared/Panel";
import { useStore, type Module } from "../../store/useStore";
import { CHAIN } from "../../data/derivationChain";
import { STATUS_COLOUR, STATUS_ORDER } from "../../data/chainStatus";

const TAB_NAME: Record<Module, string> = {
  rp4: "RP4 Geometry", selection: "Saddle", weyl: "Weyl", inflaton: "Inflaton & CMB",
  darkmatter: "Dark Matter", matter: "Matter & CP", vacuum: "Vacuum & Data", chain: "Chain",
};

export function ChainModule() {
  const sel = useStore((s) => s.chainSel);
  const setSel = useStore((s) => s.setChainSel);
  const filter = useStore((s) => s.chainFilter);
  const setFilter = useStore((s) => s.setChainFilter);
  const go = useStore((s) => s.setActiveModule);
  const refs = useRef<Record<number, HTMLDivElement | null>>({});

  // keep the selected link in view (selection can come from the 3D scene)
  useEffect(() => {
    if (sel != null) refs.current[sel]?.scrollIntoView({ block: "nearest", behavior: "smooth" });
  }, [sel]);

  const counts = STATUS_ORDER.map((s) => [s, CHAIN.links.filter((l) => l.status === s).length] as const);

  return (
    <div className="flex flex-col h-full gap-4 overflow-auto p-4">
      <div>
        <h2 className="text-lg font-semibold text-gray-100">From One Principle to the Sky</h2>
        <p className="text-xs text-gray-500 mt-1">Derivation chain across papers 1–5 · {CHAIN.date} · from audit/derivation_chain.md</p>
        <p className="text-xs text-gray-300 mt-2 leading-relaxed">{CHAIN.oneline}</p>
      </div>

      <div className="flex flex-wrap gap-2 text-[11px]">
        <button onClick={() => setFilter(null)}
          className={`px-2 py-1 rounded border ${filter == null ? "border-gray-300 text-gray-100" : "border-gray-700 text-gray-400"}`}>
          all {CHAIN.links.length}
        </button>
        {counts.map(([s, n]) => (
          <button key={s} onClick={() => setFilter(filter === s ? null : s)}
            className={`px-2 py-1 rounded border flex items-center gap-1.5 ${filter === s ? "bg-gray-800" : ""}`}
            style={{ borderColor: filter === s ? STATUS_COLOUR[s] : "#374151", color: STATUS_COLOUR[s] }}>
            <span className="inline-block w-2 h-2 rounded-full" style={{ background: STATUS_COLOUR[s] }} />
            {s} {n}
          </button>
        ))}
      </div>

      {CHAIN.sections.map((sec, si) => {
        const items = CHAIN.links.filter((l) => l.section === si && (filter == null || l.status === filter));
        if (!items.length) return null;
        return (
          <Panel key={sec.title} title={sec.title} subtitle={sec.subtitle} accent="#475569">
            <div className="space-y-2">
              {items.map((l) => {
                const active = sel === l.n;
                return (
                  <div key={l.n} ref={(el) => { refs.current[l.n] = el; }}
                    onClick={() => setSel(active ? null : l.n)}
                    className={`rounded border p-2 cursor-pointer transition ${active ? "bg-gray-800 border-gray-500" : "border-gray-800 hover:border-gray-600"}`}>
                    <div className="flex items-start gap-2">
                      <span className="font-mono text-[11px] text-gray-500 w-6 shrink-0">{l.n}.</span>
                      <div className="flex-1 min-w-0">
                        <div className="flex flex-wrap items-center gap-2">
                          <span className="text-sm text-gray-100">{l.title}</span>
                          <span className="text-[10px] px-1.5 py-0.5 rounded border font-mono uppercase tracking-wider"
                            style={{ color: STATUS_COLOUR[l.status], borderColor: STATUS_COLOUR[l.status] + "80" }}>{l.status}</span>
                        </div>
                        <p className="text-xs text-gray-400 mt-1">{l.desc}</p>
                        <div className="flex flex-wrap items-center gap-3 mt-1 text-[10px]">
                          <span className="text-gray-500 italic">{l.ref}</span>
                          {l.code && <span className="font-mono text-gray-600 truncate">{l.code}</span>}
                          {l.tab && (
                            <button onClick={(e) => { e.stopPropagation(); go(l.tab as Module); }}
                              className="ml-auto text-cyan-400 hover:text-cyan-300">open {TAB_NAME[l.tab as Module]} →</button>
                          )}
                        </div>
                      </div>
                    </div>
                  </div>
                );
              })}
            </div>
          </Panel>
        );
      })}

      <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
        <Panel title="What Enters from Outside" accent="#818cf8">
          <ul className="space-y-1.5 text-xs">
            {CHAIN.outside.map((o) => <li key={o.label}><span className="text-gray-200">{o.label}:</span> <span className="text-gray-400">{o.text}</span></li>)}
          </ul>
        </Panel>
        <Panel title="Open Links, Tensions and Queued Corrections" accent="#f87171">
          <ul className="space-y-1.5 text-xs">
            {CHAIN.open.map((o) => <li key={o.label}><span className="text-gray-200">{o.label}:</span> <span className="text-gray-400">{o.text}</span></li>)}
          </ul>
        </Panel>
      </div>
    </div>
  );
}
