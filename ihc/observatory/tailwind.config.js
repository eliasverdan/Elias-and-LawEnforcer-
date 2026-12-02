/** @type {import('tailwindcss').Config} */
export default {
  content: [
    "./index.html",
    "./src/**/*.{js,ts,jsx,tsx}",
  ],
  theme: {
    extend: {
      colors: {
        obsidian: "#0a0a0f",
        "deep-space": "#0d1117",
        panel: "#111827",
        border: "#1f2937",
        accent: "#6366f1",
        "accent-dim": "#4338ca",
        muted: "#6b7280",
        highlight: "#f59e0b",
        twisted: "#ec4899",
        untwisted: "#22d3ee",
        prediction: "#10b981",
        tension: "#f87171",
      },
      fontFamily: {
        mono: ["'JetBrains Mono'", "Consolas", "monospace"],
      },
    },
  },
  plugins: [],
}
