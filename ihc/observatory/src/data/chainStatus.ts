/** Colours for the derivation-chain statuses (shared by the chain panel and its scene). */
export const STATUS_COLOUR: Record<string, string> = {
  Derived: "#fbbf24",
  Adopted: "#818cf8",
  Assumed: "#94a3b8",
  "Measured input": "#34d399",
  Open: "#f87171",
  Tested: "#22d3ee",
};
export const STATUS_ORDER = ["Derived", "Adopted", "Assumed", "Measured input", "Open", "Tested"];
