# Topology and mechanisms beyond the metric bundle (25 September 2026)

An exploratory review at the author's request. It revisits the topological mechanisms of the monolith in the light
of the spectral-route walls, and surveys related mechanisms from outside the pure metric bundle. Nothing here is
pre-registered.

**Read first:** `TOPOLOGY_AND_BEYOND.md` §0 (the bottom line in four items), then §3 and §4.

## Contents
- `TOPOLOGY_AND_BEYOND.md`: the review.
  - §1: what the monolith's topology was and how each piece ended.
  - §2: the lock theorem on flat-connection backgrounds (class-weighted lock).
  - §3: projection by holonomies and orbifolds, with a no-go for the charge bit.
  - §4: whether the Hosotani energy can select the needed holonomy (no, on S¹, S³/T* or L(3,1), in either statistics
    orientation).
  - §5: fifth-dimension walls (the two-region test rotated).
  - §6: the map of mechanisms beyond the bundle.
  - §7: what to do next.
- `working/`: scripts, run logs and the three agent reports. Scripts run with the Codex 3.12 runtime, using
  `spectral_route_2026-09/scripts/_deps` if present, or with any Python that has numpy.

| script | what it computes | log |
|---|---|---|
| `topo_projection_scan.py` | constant modes of every vacuum field under PS holonomies of order ≤ 12 and orbifold parity pairs | `topo_projection_scan_run1_output.txt`, `topo_projection_scan.json` |
| `topo_hosotani_z3.py` | one-loop S¹ energy, W_B versus trivial, and the full B−L line | `topo_hosotani_z3_run1_output.txt` |
| `topo_tstar_orientation.py` | Z3 sectors on S³/T* and L(3,1) with the monolith's exact Casimirs, in both orientations (reproduces script 232's 527/536) | `topo_tstar_orientation_run1_output.txt` |
| `topo_domain_wall_toy.py` | rank one versus spread for a wall-localised Majorana coupling on a 5D kink | `topo_domain_wall_toy_run1_output.txt` |
| `topo_domain_slab_toy.py` | the same for a slab condensate with a PS-invariant Γ-odd outside mass, index 1 and index 0 | `topo_domain_slab_toy_run1_output.txt`, `…_resolution_check.txt` |
| `topo_ncg_orbifold_lift.py` | orbifold parities implemented canonically in the spectral triple (U = uJuJ⁻¹): which Higgs and Majorana components survive | `topo_ncg_orbifold_lift_run1_output.txt` |

The agent reports are read-only and line-referenced. Their [inferred] items are unverified unless the review says it
re-checked them.
- `working/agent_A1_monolith_topology_inventory.txt`: the monolith's 16 topological mechanisms, the untested ideas,
  every ν_R/B−L passage, and 11 tensions the manuscript does not flag.
- `working/agent_A2_topology_verdict_trail.txt`: the final status of each mechanism through canon, gates, audits and
  the 14 Sep reports, and exactly which backgrounds test B covered.
- `working/agent_A3_literature_map.txt`: a verified literature map of topological and related mechanisms against the
  walls W1–W5.
