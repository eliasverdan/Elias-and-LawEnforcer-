import { type ReactNode } from "react";

interface PanelProps {
  title?: string;
  subtitle?: string;
  children: ReactNode;
  className?: string;
  accent?: string;
}

export function Panel({ title, subtitle, children, className = "", accent = "#6366f1" }: PanelProps) {
  return (
    <div
      className={`rounded-lg border border-gray-800 bg-gray-900/80 backdrop-blur ${className}`}
      style={{ borderTopColor: accent, borderTopWidth: 2 }}
    >
      {(title || subtitle) && (
        <div className="px-4 py-3 border-b border-gray-800">
          {title && <h3 className="text-sm font-semibold text-gray-100 tracking-wide">{title}</h3>}
          {subtitle && <p className="text-xs text-gray-500 mt-0.5">{subtitle}</p>}
        </div>
      )}
      <div className="p-4">{children}</div>
    </div>
  );
}

interface BadgeProps {
  label: string;
  variant?: "claim" | "measured" | "derived" | "tension" | "consistent";
}

export function Badge({ label, variant = "claim" }: BadgeProps) {
  const colors: Record<string, string> = {
    claim:      "bg-indigo-900/60 text-indigo-300 border-indigo-700",
    measured:   "bg-emerald-900/60 text-emerald-300 border-emerald-700",
    derived:    "bg-amber-900/60 text-amber-300 border-amber-700",
    tension:    "bg-red-900/60 text-red-300 border-red-700",
    consistent: "bg-teal-900/60 text-teal-300 border-teal-700",
  };
  return (
    <span className={`text-[10px] px-2 py-0.5 rounded border font-mono uppercase tracking-wider ${colors[variant]}`}>
      {label}
    </span>
  );
}
