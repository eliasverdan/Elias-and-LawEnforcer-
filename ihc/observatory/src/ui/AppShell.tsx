/**
 * Main observatory shell — navigation ribbon + split layout.
 * Left: unified 3D scene (morphs per module).
 * Right: module panels (equations, tables, sliders).
 */

import { useState } from "react";
import { PAPERS, doiUrl } from "../data/constants";
import { type Module, useStore } from "../store/useStore";
import { UnifiedScene } from "../visual/UnifiedScene";
import { RP4Module } from "./modules/RP4Module";
import { SelectionModule } from "./modules/SelectionModule";
import { WeylModule } from "./modules/WeylModule";
import { InflatonModule } from "./modules/InflatonModule";
import { DarkMatterModule } from "./modules/DarkMatterModule";
import { MatterModule } from "./modules/MatterModule";
import { VacuumModule } from "./modules/VacuumModule";
import { ChainModule } from "./modules/ChainModule";

interface NavItem {
  id: Module;
  label: string;
  shortLabel: string;
  paperRef: string;
  color: string;
}

const NAV: NavItem[] = [
  { id: "rp4",        label: "RP4 Geometry",         shortLabel: "RP4",   paperRef: "Paper 1; Paper 2 Lemma 1", color: "#6366f1" },
  { id: "selection",  label: "No-Boundary Selection", shortLabel: "Saddle",paperRef: "Paper 1 §6; Paper 2 Prop. 3", color: "#10b981" },
  { id: "weyl",       label: "Weyl Gauge Lab",        shortLabel: "Weyl",  paperRef: "Paper 2 Thm 1, Prop. 4", color: "#f59e0b" },
  { id: "inflaton",   label: "Inflaton & CMB",        shortLabel: "CMB",   paperRef: "Paper 3 v2, Props. 1–6", color: "#ec4899" },
  { id: "darkmatter", label: "Dark Matter",           shortLabel: "DM",    paperRef: "Paper 3 v2, Prop. 7", color: "#22d3ee" },
  { id: "matter",     label: "Matter & CP",           shortLabel: "CP",    paperRef: "Paper 4", color: "#a3e635" },
  { id: "vacuum",     label: "Vacuum & Data",         shortLabel: "Λ",     paperRef: "Paper 5", color: "#f97316" },
  { id: "chain",      label: "Derivation Chain",      shortLabel: "Chain", paperRef: "Papers 1–5", color: "#e2e8f0" },
];

function NavButton({ item, active }: { item: NavItem; active: boolean }) {
  const setActiveModule = useStore((s) => s.setActiveModule);
  return (
    <button
      onClick={() => setActiveModule(item.id)}
      className={`
        flex flex-col items-start px-4 py-3 border-b-2 transition-all text-left whitespace-nowrap
        ${active
          ? "border-current text-white bg-gray-900/60"
          : "border-transparent text-gray-500 hover:text-gray-300 hover:bg-gray-900/30"
        }
      `}
      style={active ? { borderBottomColor: item.color, color: item.color } : {}}
    >
      <span className="text-sm font-medium hidden lg:block">{item.label}</span>
      <span className="text-sm font-medium lg:hidden">{item.shortLabel}</span>
      <span className="text-[10px] opacity-60 hidden lg:block">{item.paperRef}</span>
    </button>
  );
}

const MODULES: Record<Module, React.ReactNode> = {
  rp4:        <RP4Module />,
  selection:  <SelectionModule />,
  weyl:       <WeylModule />,
  inflaton:   <InflatonModule />,
  darkmatter: <DarkMatterModule />,
  matter:     <MatterModule />,
  vacuum:     <VacuumModule />,
  chain:      <ChainModule />,
};

export function AppShell() {
  const activeModule = useStore((s) => s.activeModule);
  // Phones: the scene sits above the panels and can be collapsed to give the panels the whole screen
  const [sceneOpen, setSceneOpen] = useState(true);

  return (
    <div className="flex flex-col h-[100dvh] bg-obsidian text-gray-100 overflow-hidden">
      {/* Header */}
      <header className="flex items-center justify-between px-4 md:px-6 py-2 md:py-3 bg-gray-950 border-b border-gray-800 shrink-0">
        <div>
          <h1 className="text-base font-semibold tracking-wide">IHC Observatory</h1>
          <p className="hidden sm:block text-[11px] text-gray-500">
            Gauged Scale-Invariant Gravity on Elliptic de Sitter Space · Peacock &amp; Hall (2026)
          </p>
        </div>
        <div className="hidden md:flex items-center gap-3 text-[11px] text-gray-600">
          <span>RP4 = S4/Z₂</span>
          <span>·</span>
          <span>n_s = 0.9615</span>
          <span>·</span>
          <span>r = 4.3×10⁻³</span>
        </div>
      </header>

      {/* Navigation */}
      <nav className="flex border-b border-gray-800 bg-gray-950/80 backdrop-blur shrink-0 overflow-x-auto">
        {NAV.map((item) => (
          <NavButton key={item.id} item={item} active={activeModule === item.id} />
        ))}
      </nav>

      {/* Layout: phones — scene on top, panels below; md and up — scene left, panels right */}
      <main className="flex-1 flex flex-col md:flex-row overflow-hidden min-h-0">
        <div className={`relative flex shrink-0 w-full md:w-[44%] md:h-auto bg-slate-800 border-b md:border-b-0 md:border-r border-slate-600/60 transition-[height] duration-300 ${sceneOpen ? "h-[50vh]" : "h-0 md:h-auto"}`}>
          <UnifiedScene />
        </div>
        <button
          onClick={() => setSceneOpen((o) => !o)}
          className="md:hidden shrink-0 w-full py-1 text-[11px] text-gray-400 bg-gray-950 border-b border-gray-800"
        >
          {sceneOpen ? "▲ hide 3D scene" : "▼ show 3D scene"}
        </button>

        {/* Module panels — scrollable */}
        <div className="flex-1 overflow-y-auto overflow-x-hidden min-h-0">
          {MODULES[activeModule]}
        </div>
      </main>

      {/* Footer */}
      <footer className="hidden md:flex px-6 py-2 bg-gray-950 border-t border-gray-800 items-center justify-between text-[10px] text-gray-700 shrink-0">
        <span>Research prototype · Not a validated cosmological model</span>
        <span className="flex items-center gap-2">
          <span>Papers on Zenodo:</span>
          {PAPERS.map((p) => (
            <a key={p.n} href={doiUrl(p.doi)} target="_blank" rel="noreferrer" title={`Paper ${p.n}: ${p.short} (${p.version})`}
              className="text-gray-500 hover:text-gray-300 underline decoration-dotted">{p.n}</a>
          ))}
        </span>
      </footer>
    </div>
  );
}
