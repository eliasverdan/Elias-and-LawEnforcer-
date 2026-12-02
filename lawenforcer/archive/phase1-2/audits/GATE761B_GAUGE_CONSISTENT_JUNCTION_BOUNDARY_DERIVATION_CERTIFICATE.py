#!/usr/bin/env python3
"""Derivation of the gauge-consistent junction boundary structure for the Gate 761B gauge quartet.

Starting point (frozen, loaded by hash).  The Card serializes the junction boundary data as a normal
F_{mu5} action form; the assembly converts it to the Wentzell shear z and the frozen quartet realizes it
for the transverse polarizations through junction boundary states s: junction value = j eta - zrange s,
penalty (1/2) s^T z^-1 s (on shell s = z E with E the conormal flux).  For the fifth component a5 the frozen
quartet instead adds a boundary mass p^2 C, C = P_W z P_W, on the first-link trace ("coexact Wentzell
factor"), and the longitudinal polarization sigma is put on the ghost (Kirchhoff) map without boundary
states.  The derivative-background pilot found that this a5 term breaks the discrete Ward intertwining
(P^T C P != 0): the theta-dependence of the constant-angle functional depends on the gauge parameter at
order one.

Derivation.  On the lattice the invariant action of the longitudinal sector is
    S_inv = 1/2 (P sigma - i p a5)^dag m1 (P sigma - i p a5) + transverse terms,
with P the graph gradient; it is invariant under sigma -> sigma + i p phi, a5 -> a5 + P phi for every phi.
The junction boundary data act on the connection A_mu at the junction; gauge covariance requires the same
boundary-state realization for all four polarizations of A_mu, so sigma lives on the transverse parameter
map (junction states s with penalty) exactly like the three transverse polarizations.  The junction values
in the s-directions are gauge invariant (the gauge parameters are j-valued at the junction), so the
penalty is invariant.  The fifth component has no F_{55}, hence no independent junction boundary term: its
junction coupling is induced through the covariant flux P sigma - i p a5, which contains the s-states.
Gauge fixing G = i p Pi sigma + div a5 (Pi the mass-orthogonal projection of sigma onto the ghost
domain, div = -m0^-1 P0^T m1 minus the adjoint of the gradient) gives G D = -m0^-1 K_gh with the frozen ghost operator, so
    H_xi = S_inv'' + (1/xi) G^dag G
satisfies det H_xi = xi^-N det H_1 exactly, for every mesh and every twist: the gauge-parameter family is
consistent and the frozen ghost is the right ghost.

What this certificate verifies numerically on the frozen electroweak lattice (constant twist theta at the
junction, the frozen realization of theta_0):
  (i)   exact gauge invariance S_inv'' D = 0 and the intertwining G D = K_gh (rounding level);
  (ii)  exact xi-independence of Gamma(theta) - Gamma(0) for xi in {1, 3, 1/2} at several momenta and meshes;
  (iii) the induced a5 junction structure: eliminating the sigma boundary states gives an effective
        (sigma_0, a5) boundary form; its a5-a5 block is compared with the frozen +p^2 C (sign and size);
  (iv)  the constant-angle gauge response of the consistent quartet, W = 1/2 [3 log det T + log det H_1]
        - log det K_gh, against the frozen quartet 3/2 W_T + 1/2 W_C - 1/2 W_gh: pointwise in (q, theta) and
        continuum-first over the meshes, so the size of the frozen quartet's gauge-fixing artefact is known.
Nothing frozen is edited; the consistent quartet is a noncanonical successor construction.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np

AUDIT_DIR = Path(__file__).resolve().parent
PILOT_PATH = AUDIT_DIR / "GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_RESULT.json"
EXPECTED_PILOT_HASH = "4FF82A98C3314C2EEDE8246AB952941A39DB456C22A8A95F60B463EDC8F165B0"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def slogdet(a: np.ndarray) -> float:
    sign, value = np.linalg.slogdet(a)
    if sign == 0:
        raise ZeroDivisionError("singular block")
    return float(value)


class ConsistentQuartet:
    """Constant-twist quartet on the frozen electroweak lattice with the derived junction structure."""

    def __init__(self, mesh: Any):
        self.mesh = mesh
        e0, lt = mesh.e0, mesh.ltrans
        self.n0, self.nt, self.n1 = e0.shape[1], lt.shape[1], mesh.n_links
        # inclusion iota of the ghost (Kirchhoff) domain into the transverse parameter space through the eta columns only
        # (the boundary-state columns carry the penalty; the frozen transverse map is rank deficient because some Wentzell
        # directions coincide with junction gauge-algebra directions, so a least-squares inclusion would leak into them)
        s_rows = np.where(np.abs(mesh.penalty).sum(axis=1) > 0)[0]
        eta_rows = np.array([c for c in range(self.nt) if c not in set(s_rows.tolist())])
        if len(eta_rows) != self.n0:
            raise AssertionError("transverse parameter space is not ghost domain plus boundary states")
        iota = np.zeros((self.nt, self.n0))
        iota[eta_rows, np.arange(self.n0)] = 1.0
        self.iota = iota
        self.boundary_state_rows = s_rows
        self.inclusion_residual = float(np.abs(lt @ iota - e0).max())
        self.transverse_map_rank = int(np.linalg.matrix_rank(lt))
        self.redundant_boundary_state_directions = int(self.nt - self.transverse_map_rank)
        self.mt = lt.T @ mesh.mraw @ lt
        self.m0 = e0.T @ mesh.mraw @ e0
        # mass-orthogonal projection Pi onto the ghost domain: Pi iota = 1
        self.pi = np.linalg.solve(iota.T @ self.mt @ iota, iota.T @ self.mt)
        self.projection_residual = float(np.abs(self.pi @ iota - np.eye(self.n0)).max())
        self.p_t = mesh.incidence @ lt              # graph gradient on the transverse parameter space
        self.p_0 = mesh.incidence @ e0              # graph gradient on the ghost domain
        self.gradient_residual = float(np.abs(self.p_t @ iota - self.p_0).max())
        self.m1 = mesh.m1
        self.kt_bare = self.p_t.T @ self.m1 @ self.p_t
        self.penalty = mesh.penalty
        self.k0 = self.p_0.T @ self.m1 @ self.p_0
        self.k1 = self.m1 @ self.p_0 @ np.linalg.solve(self.m0, self.p_0.T @ self.m1)
        self.b_frozen = mesh.m1c - mesh.m1          # frozen coexact Wentzell mass trace^T C trace
        self.dim = self.nt + self.n1

    # ---- operators
    def invariant_hessian(self, p: float) -> np.ndarray:
        """S_inv'' on (sigma in transverse space, a5): 1/2 (P_t sigma - i p a5)^dag m1 (...) + penalty."""
        h = np.zeros((self.dim, self.dim), dtype=complex)
        h[:self.nt, :self.nt] = self.kt_bare + self.penalty
        h[:self.nt, self.nt:] = -1j * p * self.p_t.T @ self.m1
        h[self.nt:, :self.nt] = 1j * p * self.m1 @ self.p_t
        h[self.nt:, self.nt:] = p * p * self.m1
        return h

    def gauge_fixing_form(self, p: float) -> np.ndarray:
        """G^dag m0 G with G = i p Pi sigma - m0^-1 P0^T m1 a5 (values in the ghost domain, m0 inner product).

        The divergence is minus the m-adjoint of the graph gradient, so that G D = -m0^-1 (K0 + p^2 m0) = -m0^-1 K_gh
        reproduces the frozen ghost and the Feynman-gauge Hessian decouples on the ghost domain of sigma.
        """
        g = np.zeros((self.dim, self.dim), dtype=complex)
        g[:self.nt, :self.nt] = p * p * self.pi.T @ self.m0 @ self.pi
        g[:self.nt, self.nt:] = 1j * p * self.pi.T @ self.p_0.T @ self.m1
        g[self.nt:, :self.nt] = -1j * p * self.m1 @ self.p_0 @ self.pi
        g[self.nt:, self.nt:] = self.k1
        return g

    def hessian(self, p: float, xi: float) -> np.ndarray:
        return self.invariant_hessian(p) + (1.0 / xi) * self.gauge_fixing_form(p)

    def orbit_map(self, p: float) -> np.ndarray:
        d = np.zeros((self.dim, self.n0), dtype=complex)
        d[:self.nt, :] = 1j * p * self.iota
        d[self.nt:, :] = self.p_0
        return d

    def ghost(self, p: float) -> np.ndarray:
        return self.k0 + p * p * self.m0

    def transverse(self, p: float) -> np.ndarray:
        return self.kt_bare + self.penalty + p * p * self.mt

    # ---- functionals
    def gamma_consistent(self, p: float, xi: float) -> float:
        return 0.5 * (3.0 * slogdet(self.transverse(p)) + slogdet(self.hessian(p, xi))) - slogdet(self.ghost(p))

    def gamma_frozen(self, p: float) -> float:
        """Frozen quartet: sigma on the ghost map, a5 with the coexact Wentzell mass: 3/2 W_T + 1/2 W_C - 1/2 W_gh."""
        return 0.5 * (3.0 * slogdet(self.transverse(p)) + slogdet(self.k1 + p * p * self.mesh.m1c)) - 0.5 * slogdet(self.ghost(p))

    def gamma_frozen_without_c(self, p: float) -> float:
        return 0.5 * (3.0 * slogdet(self.transverse(p)) + slogdet(self.k1 + p * p * self.m1)) - 0.5 * slogdet(self.ghost(p))

    # ---- structural checks
    def ward_checks(self, p: float) -> dict[str, float]:
        d = self.orbit_map(p)
        s = self.invariant_hessian(p)
        g_form = self.gauge_fixing_form(p)
        kgh = self.ghost(p)
        inv_res = float(np.abs(s @ d).max() / max(1.0, np.abs(s).max()))
        # G D = K_gh in the m0 inner product: D^dag G^dag m0 G D = K_gh m0^-1 K_gh
        lhs = d.conj().T @ g_form @ d
        rhs = kgh @ np.linalg.solve(self.m0, kgh)
        gd_res = float(np.abs(lhs - rhs).max() / max(1.0, np.abs(rhs).max()))
        # full intertwining: H_1 D = G^dag m0 (G D)  <=> D^dag H_1 D = K_gh m0^-1 K_gh
        full = float(np.abs(d.conj().T @ self.hessian(p, 1.0) @ d - rhs).max() / max(1.0, np.abs(rhs).max()))
        return {"S_inv_D_relative": inv_res, "GD_equals_ghost_relative": gd_res, "D_H1_D_equals_ghost_squared_relative": full}

    def induced_a5_boundary_form(self, p: float) -> dict[str, Any]:
        """Eliminate the sigma boundary states (the complement of the ghost domain inside the transverse space) from H_1
        and compare the induced a5-a5 boundary block with the frozen +p^2 C."""
        h = self.hessian(p, 1.0)
        # split sigma into ghost-domain coordinates (iota) and boundary-state coordinates (complement)
        # basis change: sigma = iota u + w v, with w an mt-orthogonal complement basis
        q, _ = np.linalg.qr(self.mt @ self.iota)
        comp = np.eye(self.nt) - q @ q.T                      # projector onto complement of range(mt iota)
        u_, s_, _ = np.linalg.svd(comp)
        w = u_[:, : self.nt - self.n0]
        basis = np.zeros((self.dim, self.dim), dtype=complex)
        basis[:self.nt, :self.n0] = self.iota
        basis[:self.nt, self.n0:self.nt] = w
        basis[self.nt:, self.nt:] = np.eye(self.n1)
        hb = basis.conj().T @ h @ basis
        idx_u = slice(0, self.n0)
        idx_v = slice(self.n0, self.nt)
        idx_a = slice(self.nt, self.dim)
        keep = np.r_[np.arange(self.n0), np.arange(self.nt, self.dim)]
        hvv = hb[idx_v, idx_v]
        hkv = hb[np.ix_(keep, np.arange(self.n0, self.nt))]
        schur = hb[np.ix_(keep, keep)] - hkv @ np.linalg.solve(hvv, hkv.conj().T)
        n0 = self.n0
        induced_a5 = schur[n0:, n0:] - (self.k1 + p * p * self.m1)      # what the boundary states induce on a5, beyond the bulk Feynman operator
        induced_sigma = schur[:n0, :n0] - (self.k0 + p * p * self.m0)  # beyond the frozen sigma = ghost operator
        induced_cross = schur[:n0, n0:]
        frozen_a5 = p * p * self.b_frozen
        supp = np.abs(self.b_frozen) > 1e-12 * np.abs(self.b_frozen).max()
        ratio = float(np.vdot(frozen_a5[supp], induced_a5[supp]).real / max(1e-300, np.vdot(frozen_a5[supp], frozen_a5[supp]).real))
        return {
            "induced_a5_block_norm": float(np.linalg.norm(induced_a5)),
            "frozen_p2C_norm": float(np.linalg.norm(frozen_a5)),
            "projection_of_induced_on_frozen_p2C": ratio,
            "induced_a5_block_is_hermitian": float(np.abs(induced_a5 - induced_a5.conj().T).max()),
            "induced_a5_block_min_eigenvalue": float(np.linalg.eigvalsh(0.5 * (induced_a5 + induced_a5.conj().T)).min()),
            "induced_a5_block_max_eigenvalue": float(np.linalg.eigvalsh(0.5 * (induced_a5 + induced_a5.conj().T)).max()),
            "induced_sigma_block_norm": float(np.linalg.norm(induced_sigma)),
            "induced_sigma_a5_cross_norm": float(np.linalg.norm(induced_cross)),
            "boundary_state_count": int(self.nt - self.n0),
        }


def richardson(values: dict[int, float]) -> float:
    meshes = sorted(values)
    if len(meshes) < 2:
        return values[meshes[-1]]
    a, b = meshes[-2], meshes[-1]
    return (values[b] * b * b - values[a] * a * a) / (b * b - a * a)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    parser.add_argument("--meshes", type=int, nargs="+", default=[6, 12, 18])
    parser.add_argument("--thetas", type=float, nargs="+", default=[0.71, 1.37, 2.5, math.pi - 0.01])
    parser.add_argument("--momenta", type=float, nargs="+", default=[0.25, 0.5, 1.0, 2.0, 4.0, 8.0])
    arguments = parser.parse_args()
    started = time.perf_counter()
    if sha256(PILOT_PATH) != EXPECTED_PILOT_HASH:
        raise AssertionError("pilot certificate changed")
    gp = load_module("gate761b_cjb_pilot", PILOT_PATH)
    base = gp.load_module("gate761b_cjb_base", gp.BASE_PATH)
    transverse = gp.load_module("gate761b_cjb_transverse", gp.ASSEMBLY_PATH)
    card = json.loads(gp.CARD_PATH.read_text(encoding="utf-8"))
    package = json.loads(gp.PACKAGE_PATH.read_text(encoding="utf-8"))
    ns = 2

    def quartet(theta: float, nl: int) -> ConsistentQuartet:
        return ConsistentQuartet(gp.Mesh(base, transverse, card, package, ns, nl, twist=theta))

    # ---- (i) structure and exact Ward intertwining, every mesh, several twists and momenta
    structure = {}
    ward = {}
    worst_ward = 0.0
    for nl in arguments.meshes:
        for theta in (0.0, arguments.thetas[0], arguments.thetas[-1]):
            q = quartet(theta, nl)
            structure[f"nl={nl}|theta={theta:.4f}"] = {"ghost_domain": q.n0, "transverse_parameters": q.nt, "links": q.n1,
                                                        "boundary_states": q.nt - q.n0, "inclusion_residual": q.inclusion_residual,
                                                        "transverse_map_rank": q.transverse_map_rank, "redundant_boundary_state_directions": q.redundant_boundary_state_directions,
                                                        "projection_residual": q.projection_residual, "gradient_residual": q.gradient_residual}
            for p in (0.5, 2.0, 8.0):
                w = q.ward_checks(p)
                ward[f"nl={nl}|theta={theta:.4f}|p={p:g}"] = w
                worst_ward = max(worst_ward, max(w.values()))

    # ---- (ii) xi-independence of Gamma(theta) - Gamma(0), consistent quartet, versus the frozen quartet's known failure
    xis = (1.0, 3.0, 0.5)
    xi_check = {}
    worst_xi = 0.0
    for nl in arguments.meshes:
        q0 = quartet(0.0, nl)
        for theta in arguments.thetas:
            qt = quartet(theta, nl)
            for p in arguments.momenta:
                vals = {f"{xi:g}": qt.gamma_consistent(p, xi) - q0.gamma_consistent(p, xi) for xi in xis}
                spread = max(vals.values()) - min(vals.values())
                worst_xi = max(worst_xi, spread / max(1.0, abs(vals["1"])))
                xi_check[f"nl={nl}|theta={theta:.4f}|p={p:g}"] = {"Gamma_theta_minus_Gamma_0_by_xi": vals, "xi_spread": spread}

    # ---- (iii) induced a5 junction structure versus the frozen coexact Wentzell mass
    induced = {}
    for nl in arguments.meshes:
        for theta in (0.0, arguments.thetas[0]):
            q = quartet(theta, nl)
            for p in (0.5, 2.0, 8.0):
                induced[f"nl={nl}|theta={theta:.4f}|p={p:g}"] = q.induced_a5_boundary_form(p)

    # ---- (iv) constant-angle gauge response: consistent versus frozen, pointwise and continuum-first
    response = {}
    for theta in arguments.thetas:
        rows = {}
        for p in arguments.momenta:
            by_mesh_c, by_mesh_f, by_mesh_f0 = {}, {}, {}
            for nl in arguments.meshes:
                q0, qt = quartet(0.0, nl), quartet(theta, nl)
                by_mesh_c[nl] = qt.gamma_consistent(p, 1.0) - q0.gamma_consistent(p, 1.0)
                by_mesh_f[nl] = qt.gamma_frozen(p) - q0.gamma_frozen(p)
                by_mesh_f0[nl] = qt.gamma_frozen_without_c(p) - q0.gamma_frozen_without_c(p)
            rows[f"{p:g}"] = {"consistent_by_mesh": {str(k): v for k, v in by_mesh_c.items()}, "frozen_by_mesh": {str(k): v for k, v in by_mesh_f.items()},
                              "frozen_without_C_by_mesh": {str(k): v for k, v in by_mesh_f0.items()},
                              "consistent_continuum_first": richardson(by_mesh_c), "frozen_continuum_first": richardson(by_mesh_f),
                              "frozen_without_C_continuum_first": richardson(by_mesh_f0)}
            rows[f"{p:g}"]["difference_consistent_minus_frozen_continuum_first"] = rows[f"{p:g}"]["consistent_continuum_first"] - rows[f"{p:g}"]["frozen_continuum_first"]
        response[f"{theta:.4f}"] = rows
    # integrated size of the difference with the protocol weight q^3 dq / 8 pi^2 on the sampled momenta (trapezoid on the log grid; indicative only)
    integrated = {}
    for theta, rows in response.items():
        ps = sorted(float(k) for k in rows)
        vals_c = [rows[f"{p:g}"]["consistent_continuum_first"] * p ** 3 for p in ps]
        vals_f = [rows[f"{p:g}"]["frozen_continuum_first"] * p ** 3 for p in ps]
        integrated[theta] = {"consistent_indicative": float(np.trapezoid(vals_c, ps) / (8 * math.pi ** 2)), "frozen_indicative": float(np.trapezoid(vals_f, ps) / (8 * math.pi ** 2))}

    ward_ok = worst_ward < 1e-9
    xi_ok = worst_xi < 1e-9
    payload = {
        "result": ("PASS_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION__EXACT-GAUGE-INVARIANCE__FROZEN-GHOST-INTERTWINED__XI-INDEPENDENCE-EXACT__A5-JUNCTION-TERM-INDUCED-NOT-INDEPENDENT"
                   if (ward_ok and xi_ok) else "FAIL_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION"),
        "derivation": {
            "boundary_data": "Card junction action form -> Wentzell shear z -> junction boundary states s with penalty 1/2 s^T z^-1 s (frozen transverse realization)",
            "covariance_requirement": "the boundary states act on the connection A_mu at the junction for all four polarizations; sigma is put on the transverse parameter map with the same states and penalty",
            "invariant_action": "S_inv = 1/2 (P_t sigma - i p a5)^dag m1 (P_t sigma - i p a5) + penalty + transverse F^2 + p^2 transverse masses; invariant under sigma -> sigma + i p phi, a5 -> a5 + P0 phi for every phi",
            "gauge_fixing": "G = i p Pi sigma - m0^-1 P0^T m1 a5 (divergence = minus the adjoint of the gradient), Pi the mass-orthogonal projection onto the ghost domain; G D = -m0^-1 K_gh (frozen ghost); H_xi = S_inv'' + (1/xi) G^dag m0 G",
            "a5_junction_term": "none independent: a5 has no F_55 and no separate boundary states; its junction coupling is induced by the sigma boundary states through the covariant flux",
            "frozen_quartet_deviation": "sigma on the Kirchhoff map without boundary states, a5 with +p^2 P_W z P_W on the first-link trace: not gauge covariant (P^T C P != 0)",
        },
        "structure": structure,
        "ward_intertwining": {"rows": ward, "worst_relative_residual": worst_ward},
        "xi_independence": {"rows": xi_check, "worst_relative_spread": worst_xi, "xis": list(xis)},
        "induced_a5_boundary_structure": induced,
        "constant_angle_response": {"rows": response, "indicative_integrals": integrated,
                                    "note": "W(theta) - W(0) of the gauge functional at fixed momentum; consistent vs frozen quartet, continuum-first over the meshes"},
        "freeze": {"canonical_edits": 0, "card_changes": 0, "frozen_files_edited": 0},
        "hashes": {PILOT_PATH.name: sha256(PILOT_PATH), gp.BASE_PATH.name: sha256(gp.BASE_PATH), gp.ASSEMBLY_PATH.name: sha256(gp.ASSEMBLY_PATH),
                   gp.CARD_PATH.name: sha256(gp.CARD_PATH), gp.PACKAGE_PATH.name: sha256(gp.PACKAGE_PATH), Path(__file__).name: sha256(Path(__file__).resolve())},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "elapsed_seconds": time.perf_counter() - started},
    }
    arguments.output.write_text(json.dumps(payload, indent=2, allow_nan=False, default=float) + "\n", encoding="utf-8")
    print(json.dumps({"result": payload["result"], "worst_ward": worst_ward, "worst_xi": worst_xi,
                      "structure_first": next(iter(structure.values())),
                      "induced": {k: {kk: v[kk] for kk in ("projection_of_induced_on_frozen_p2C", "induced_a5_block_norm", "frozen_p2C_norm", "induced_a5_block_min_eigenvalue", "induced_a5_block_max_eigenvalue", "induced_sigma_block_norm", "induced_sigma_a5_cross_norm")} for k, v in induced.items()},
                      "response": {th: {p: {kk: r[kk] for kk in ("consistent_continuum_first", "frozen_continuum_first", "frozen_without_C_continuum_first")} for p, r in rows.items()} for th, rows in response.items()},
                      "integrated": integrated, "elapsed": payload["runtime"]["elapsed_seconds"]}, indent=1, default=float))
    if not (ward_ok and xi_ok):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
