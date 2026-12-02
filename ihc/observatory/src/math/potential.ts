/**
 * Inflaton potential and slow-roll observables (Paper 3, Props. 1, 4, 5).
 *
 *   U(φ) = U₀ (1 − 6η sinh²(φ/√6))²,   U₀ = M⁴/(16β),   M = M_P = 1
 *
 * φ is the canonical field, φ = √6 arsinh(Φ/√6). Shape:
 *   • φ = 0: hilltop (U = U₀). The twisted field starts here (Prop. 3).
 *   • 0 < φ < φ_v: the plateau. For φ ≫ √6 it is Starobinsky in the distance from the vacuum,
 *     U ≃ U₀(1 − e^{−√(2/3)(φ_v − φ)})²  (Prop. 5, α = 1).
 *   • φ = φ_v = √6 arsinh(1/√(6η)): the vacuum, U = 0 exactly (Prop. 4).
 * U is even in φ; the twisted field rolls either way off the top.
 *
 * Slow roll: ε = ½(U′/U)², η_sr = U″/U, n_s = 1 − 6ε + 2η_sr, r = 16ε.
 * Verified against Paper 3 v2: at η = 10⁻⁴, N* = 50.0 this gives n_s = 0.9616, r = 4.2×10⁻³
 * (exact Mukhanov–Sasaki: 0.9615, 4.25×10⁻³); at N* = 51.2, 0.9625 and 4.0×10⁻³ (exact 0.9624, 4.1×10⁻³).
 */

import { BETA, ETA_FIDUCIAL } from "../data/constants";

const SQ6 = Math.sqrt(6);

export function u0(beta = BETA): number {
  return 1 / (16 * beta);
}

/** Vacuum position φ_v = √6 arsinh(1/√(6η)) */
export function phiVacuum(eta = ETA_FIDUCIAL): number {
  return SQ6 * Math.asinh(1 / Math.sqrt(6 * eta));
}

/** Non-canonical Φ/M from canonical φ/M: Φ = √6 sinh(φ/√6) */
export function PhiFromphi(phi: number): number {
  return SQ6 * Math.sinh(phi / SQ6);
}

/** K(Φ) = 6M²/(6M² + Φ²)  (Paper 3, Prop. 1) */
export function kineticK(PhiOverM: number): number {
  return 6 / (6 + PhiOverM * PhiOverM);
}

export function potential(phi: number, eta = ETA_FIDUCIAL, beta = BETA): number {
  const inner = 6 * eta * Math.sinh(phi / SQ6) ** 2;
  return u0(beta) * (1 - inner) ** 2;
}

export function potentialPrime(phi: number, eta = ETA_FIDUCIAL, beta = BETA): number {
  const s = Math.sinh(phi / SQ6), c = Math.cosh(phi / SQ6);
  return u0(beta) * 2 * (1 - 6 * eta * s * s) * (-12 * eta * s * c / SQ6);
}

export function potentialDoublePrime(phi: number, eta = ETA_FIDUCIAL, beta = BETA): number {
  const s = Math.sinh(phi / SQ6), c = Math.cosh(phi / SQ6);
  const inner = 1 - 6 * eta * s * s;
  const dInner = -12 * eta * s * c / SQ6;
  const d2Inner = -2 * eta * (c * c + s * s);
  return u0(beta) * 2 * (dInner * dInner + inner * d2Inner);
}

export function epsilon(phi: number, eta = ETA_FIDUCIAL): number {
  const U = potential(phi, eta, 1);
  if (Math.abs(U) < 1e-300) return Infinity;
  return 0.5 * (potentialPrime(phi, eta, 1) / U) ** 2;
}

export function etaSR(phi: number, eta = ETA_FIDUCIAL): number {
  const U = potential(phi, eta, 1);
  if (Math.abs(U) < 1e-300) return Infinity;
  return potentialDoublePrime(phi, eta, 1) / U;
}

/**
 * Slow-roll observables N e-folds before the end of inflation (ε = 1).
 * Integrates dN = (U/|U′|) dφ back from φ_end toward the hilltop.
 */
export function slowRollAtN(Nstar: number, eta = ETA_FIDUCIAL) {
  const phiV = phiVacuum(eta);
  // φ_end: first φ (moving outward from the top) where ε reaches 1
  let lo = 1e-3, hi = phiV - 1e-9;
  for (let i = 0; i < 200; i++) {
    const mid = 0.5 * (lo + hi);
    if (epsilon(mid, eta) >= 1) hi = mid; else lo = mid;
  }
  const phiEnd = 0.5 * (lo + hi);

  let phi = phiEnd, N = 0;
  const dphi = 1e-3;
  while (N < Nstar && phi > dphi) {
    const mid = phi - 0.5 * dphi;
    N += Math.abs(potential(mid, eta, 1) / potentialPrime(mid, eta, 1)) * dphi;
    phi -= dphi;
  }
  const eps = epsilon(phi, eta);
  const ns = 1 - 6 * eps + 2 * etaSR(phi, eta);
  return { phiStar: phi, phiEnd, phiV, ns, r: 16 * eps, reached: N >= Nstar };
}

/** Curve for plotting, U normalised to U₀ */
export function potentialCurve(phiMin: number, phiMax: number, nPoints: number, eta = ETA_FIDUCIAL) {
  const pts: Array<{ phi: number; Unorm: number }> = [];
  for (let i = 0; i < nPoints; i++) {
    const phi = phiMin + (i / (nPoints - 1)) * (phiMax - phiMin);
    pts.push({ phi, Unorm: potential(phi, eta, 1) / u0(1) });
  }
  return pts;
}

/** Paper 3, Table 1 — exact Mukhanov–Sasaki at k* = 0.05 Mpc⁻¹ */
export const CMB_TABLE = [
  { eta: 1e-4, Nstar: 50, ns: 0.9615, r: 4.25e-3, alpha_s: -7.5e-4 },
  { eta: 1e-4, Nstar: 55, ns: 0.9649, r: 3.55e-3, alpha_s: -6.2e-4 },
  { eta: 1e-4, Nstar: 60, ns: 0.9677, r: 3.01e-3, alpha_s: -5.2e-4 },
  { eta: 1e-3, Nstar: 50, ns: 0.9609, r: 4.19e-3, alpha_s: null },
  { eta: 1e-3, Nstar: 55, ns: 0.9643, r: 3.49e-3, alpha_s: null },
  { eta: 1e-3, Nstar: 60, ns: 0.9671, r: 2.94e-3, alpha_s: null },
  { eta: 3e-3, Nstar: 50, ns: 0.9566, r: 3.73e-3, alpha_s: null },
  { eta: 3e-3, Nstar: 55, ns: 0.9596, r: 3.03e-3, alpha_s: null },
  { eta: 3e-3, Nstar: 60, ns: 0.9620, r: 2.50e-3, alpha_s: null },
] as const;
