import { create } from "zustand";

export type Module = "rp4" | "selection" | "weyl" | "inflaton" | "darkmatter" | "matter" | "vacuum" | "chain";
export type PinView = "sum" | "s+" | "s-";

interface ObservatoryState {
  activeModule: Module;
  setActiveModule: (m: Module) => void;

  // Shared physics sliders (log10 values for range control)
  betaExp: number;   // log10(β),   default log10(4.6e8) → β ≈ 4.6e8 (Paper 3 v2)
  setBetaExp: (b: number) => void;
  etaExp: number;    // log10(η),   default -4  → η = 1e-4
  setEtaExp: (e: number) => void;
  qExp: number;      // log10(q),   default → q = 5.8e-7 (q/√η = 5.8e-5 at η = 1e-4)
  setQExp: (q: number) => void;
  phiOverM: number;  // canonical inflaton φ/M_P, default 0 (hilltop)
  setPhiOverM: (p: number) => void;

  // Reheating temperature for the relic abundance (Ω ∝ T_rh), log10 GeV
  tRhExp: number;
  setTRhExp: (t: number) => void;

  // Convenience derived values
  beta: number;
  eta: number;
  q: number;

  // RP4 scene toggles
  showAntipodal: boolean;
  toggleAntipodal: () => void;
  showSectors: boolean;
  toggleSectors: () => void;

  // Matter & CP (paper 4): light ν_R count ℓ, Pin⁺ counterterm class K, which structure the scene shows
  pinEll: number;
  setPinEll: (l: number) => void;
  pinK: number;
  setPinK: (k: number) => void;
  pinView: PinView;
  setPinView: (v: PinView) => void;

  // Vacuum & data (paper 5): delay row of the ρ_Λ prediction, observer epoch t_obs (Gyr), N* explorer
  vacDelay: number;
  setVacDelay: (i: number) => void;
  tObs: number;
  setTObs: (t: number) => void;
  nStar: number;
  setNStar: (n: number) => void;

  // Derivation chain: selected link number and status filter
  chainSel: number | null;
  setChainSel: (n: number | null) => void;
  chainFilter: string | null;
  setChainFilter: (f: string | null) => void;

  // Selected S4 point
  selectedPoint: [number, number, number, number, number] | null;
  setSelectedPoint: (p: [number, number, number, number, number] | null) => void;
}

export const useStore = create<ObservatoryState>((set) => ({
  activeModule: "rp4",
  setActiveModule: (m) => set({ activeModule: m }),

  betaExp: Math.log10(4.6e8),
  setBetaExp: (b) => set({ betaExp: b, beta: Math.pow(10, b) }),
  etaExp: -4,
  setEtaExp: (e) => set({ etaExp: e, eta: Math.pow(10, e) }),
  // q = 5.8×10⁻⁷ so that q/√η = 5.8×10⁻⁵ at η = 10⁻⁴ (conformal benchmark, Paper 3 v2 Prop. 7)
  qExp: Math.log10(5.8e-7),
  setQExp: (q) => set({ qExp: q, q: Math.pow(10, q) }),
  phiOverM: 0,
  setPhiOverM: (p) => set({ phiOverM: p }),

  tRhExp: Math.log10(1.44e8),
  setTRhExp: (t) => set({ tRhExp: t }),

  // Derived values initialised to match defaults above
  beta: 4.6e8,
  eta: 1e-4,
  q: 5.8e-7,

  showAntipodal: false,
  toggleAntipodal: () => set((s) => ({ showAntipodal: !s.showAntipodal })),
  showSectors: true,
  toggleSectors: () => set((s) => ({ showSectors: !s.showSectors })),

  pinEll: 0,
  setPinEll: (l) => set({ pinEll: l }),
  pinK: 0,
  setPinK: (k) => set({ pinK: k }),
  pinView: "sum",
  setPinView: (v) => set({ pinView: v }),

  vacDelay: 4,
  setVacDelay: (i) => set({ vacDelay: i }),
  tObs: 10,
  setTObs: (t) => set({ tObs: t }),
  nStar: 50.0,
  setNStar: (n) => set({ nStar: n }),

  chainSel: null,
  setChainSel: (n) => set({ chainSel: n }),
  chainFilter: null,
  setChainFilter: (f) => set({ chainFilter: f }),

  selectedPoint: null,
  setSelectedPoint: (p) => set({ selectedPoint: p }),
}));
