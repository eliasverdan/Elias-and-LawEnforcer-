import { defineConfig } from "vite";
import react from "@vitejs/plugin-react";

// For GitHub Pages the base path will be the repo sub-path; override with VITE_BASE_PATH env.
// When running locally no base is needed.
const base = process.env.VITE_BASE_PATH ?? "/";

export default defineConfig({
  plugins: [react()],
  base,
  build: {
    outDir: "dist",
    sourcemap: false,
  },
});
