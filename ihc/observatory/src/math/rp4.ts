/**
 * RP4 / S4 mathematical kernel.
 *
 * S4 = { x ∈ ℝ⁵ : ‖x‖ = R }
 * RP4 = S4 / {x ~ −x}  (antipodal identification)
 *
 * The antipodal map Â: x ↦ −x generates the Z₂ action.
 * A field is untwisted (H₊) if Â·ψ = +ψ, twisted (H₋) if Â·ψ = −ψ.
 */

export type Vec5 = [number, number, number, number, number];

/** S4 radius R (in natural units where M_Pl = 1 during inflation) */
export const DEFAULT_RADIUS = 1;

/** Normalise a 5-vector onto S4 of radius R */
export function normaliseS4(v: Vec5, R = DEFAULT_RADIUS): Vec5 {
  const norm = Math.sqrt(v.reduce((s, x) => s + x * x, 0));
  if (norm === 0) return [R, 0, 0, 0, 0];
  const scale = R / norm;
  return v.map((x) => x * scale) as Vec5;
}

/** Antipodal map: x ↦ −x */
export function antipodal(v: Vec5): Vec5 {
  return v.map((x) => -x) as Vec5;
}

/** Canonical representative in RP4: pick the point with positive first non-zero coordinate */
export function canonicalRP4(v: Vec5): Vec5 {
  for (const x of v) {
    if (x > 1e-12) return v;
    if (x < -1e-12) return antipodal(v);
  }
  return v;
}

/** Check whether two S4 points are antipodally equivalent */
export function areAntipodal(a: Vec5, b: Vec5, tol = 1e-10): boolean {
  return a.every((ai, i) => Math.abs(ai + b[i]) < tol);
}

/** S4 norm */
export function normS4(v: Vec5): number {
  return Math.sqrt(v.reduce((s, x) => s + x * x, 0));
}

// ─── Sector classification ────────────────────────────────────────────────────

/**
 * Parity of a spherical harmonic Y_{l₁ l₂ l₃ l₄} on S4 under the antipodal map:
 * Â · Y_L = (−1)^(l₁ + l₂ + l₃ + l₄) · Y_L
 *
 * Even total angular momentum → untwisted (H₊).
 * Odd total angular momentum → twisted (H₋).
 */
export type Sector = "untwisted" | "twisted";

export function harmonicSector(totalL: number): Sector {
  return totalL % 2 === 0 ? "untwisted" : "twisted";
}

// ─── Volume ratio ─────────────────────────────────────────────────────────────

/**
 * Vol(RP4) / Vol(S4) = 1/2
 * This halving of the integration domain gives I[RP4] = I[S4] / 2.
 */
export const VOLUME_RATIO_RP4_TO_S4 = 0.5;

// ─── Stereographic projection S4 → ℝ⁴ (for 3D visualisation) ────────────────

/**
 * Project a point on S4 stereographically from the south pole (0,0,0,0,−R)
 * onto the equatorial hyperplane x₅ = 0, then drop to 3D by taking (y₁, y₂, y₃).
 */
export function stereoS4to3D(v: Vec5, R = DEFAULT_RADIUS): [number, number, number] {
  const [x1, x2, x3, _x4, x5] = v; void _x4;
  const denom = R - x5;
  if (Math.abs(denom) < 1e-12) return [0, 0, 0];
  const scale = (2 * R) / denom;
  return [x1 * scale, x2 * scale, x3 * scale];
}

// ─── Sector field value (pedagogical) ────────────────────────────────────────

/**
 * For visualisation: a twisted scalar field Φ on S4 that vanishes on the equator x₅ = 0.
 * In the lowest twisted harmonic this goes as Φ ∝ x₅ / R (odd in x₅).
 * Value in [−1, 1].
 */
export function twistedScalarField(v: Vec5, R = DEFAULT_RADIUS): number {
  return v[4] / R;
}

/**
 * An untwisted scalar (constant on S4 at lowest harmonic, or x₁²+x₂²+x₃²+x₄² for l=2).
 * Returns a positive-definite value in [0, 1].
 */
export function untwistedScalarField(v: Vec5, R = DEFAULT_RADIUS): number {
  const [x1, x2, x3, x4] = v;
  return (x1 ** 2 + x2 ** 2 + x3 ** 2 + x4 ** 2) / R ** 2;
}

// ─── Sample points on S4 ─────────────────────────────────────────────────────

/** Uniform-ish sample on S4 using Gaussian normalisation */
export function sampleS4(n: number, R = DEFAULT_RADIUS, seed = 42): Vec5[] {
  const points: Vec5[] = [];
  // Simple deterministic pseudo-random (LCG)
  let rng = seed;
  const rand = () => {
    rng = (rng * 1664525 + 1013904223) & 0xffffffff;
    return (rng >>> 0) / 0x100000000;
  };
  const randn = () => {
    const u = rand(), v2 = rand();
    return Math.sqrt(-2 * Math.log(u + 1e-12)) * Math.cos(2 * Math.PI * v2);
  };

  for (let i = 0; i < n; i++) {
    const raw: Vec5 = [randn(), randn(), randn(), randn(), randn()];
    points.push(normaliseS4(raw, R));
  }
  return points;
}
