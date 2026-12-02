#!/usr/bin/env python3
"""Lepton boundary sign convention v2 (chirality-signed kinetic boundary terms).

Rule.  Every kinetic-type boundary term of a Weyl source, the bulk-induced
junction response and the Wentzell coefficient alike, carries the chirality
sign of the source in the frame in which the source is written.  The frozen
v1 engines realize this only for left-handed sources.  The two engines use
different frames, so the rule has two realizations that describe the same
boundary conditions:

* charged L/R frame (parent engine, matching matrix): the Wentzell coefficient
  of every right-handed source slot enters with -1.  Implemented here as a
  configuration transform ``wentzell_signed(configuration)`` that negates
  ``Z_short_PsiR``, ``Z_long_Lm_1_2``, ``Z_junction_long_ell``,
  ``Z_junction_high_e`` and the ``N_hR`` block of ``Z_neutral6``.  The bulk
  responses of right-handed slots are already negative in this frame.

* neutral all-left Nambu frame (interval core, native 24 by 24 block): after
  conjugation every field is left-handed, so every response must be positive
  and every Wentzell coefficient keeps its positive Card value.  Implemented
  by the right-handed Darboux pair of the domain map (its eq. 8b) taking the
  sign ``y_b = +epsilon_b psi_L`` instead of ``-epsilon_b psi_L``:
  ``right_polarization`` becomes ``[[0, I], [+eps I, 0]]`` and the long-edge
  junction/far polarizations flip the ``y`` rows of the right-handed slots
  (``d`` at the junction, ``s`` at the far end).  Installed on a loaded core
  module by ``install_neutral(core)``; removed by ``uninstall_neutral(core)``.

Both realizations impose the same far relation ``L_s = -q Z R_s`` and the same
junction relations up to the frame-dependent sign of the Yukawa bridge, which
is Hermitian in the charged frame and antisymmetric in the all-left Nambu
frame.  The frozen v1 files are not modified; downstream certificates load
them by hash and install this convention explicitly.
"""

from __future__ import annotations

import copy
from typing import Any

import numpy as np

RIGHT_HANDED_WENTZELL_KEYS = ("Z_short_PsiR", "Z_long_Lm_1_2", "Z_junction_long_ell", "Z_junction_high_e")
NEUTRAL6_RIGHT_HANDED_SIGNATURE = np.diag([-1.0, -1.0, -1.0, 1.0, 1.0, 1.0])   # N_hR (right-handed at J) then N_lL (left-handed)


def wentzell_signed(configuration: dict[str, Any]) -> dict[str, Any]:
    """Charged L/R frame realization: chirality sign on right-handed Wentzell coefficients."""

    signed = copy.deepcopy(configuration)
    for key in RIGHT_HANDED_WENTZELL_KEYS:
        signed[key] = -np.asarray(configuration[key])
    sigma = NEUTRAL6_RIGHT_HANDED_SIGNATURE
    signed["Z_neutral6"] = sigma @ np.asarray(configuration["Z_neutral6"]) @ sigma
    return signed


def make_right_polarization_v2(core: Any):
    def right_polarization_v2(epsilon: int):
        eye = np.eye(3, dtype=complex)
        zero = np.zeros_like(eye)
        return core.point(np.block([[zero, eye], [epsilon * eye, zero]]))

    return right_polarization_v2


def make_long_polarizations_v2(core: Any):
    def long_polarizations_v2(t0: float, t1: float):
        theta = core.interval_argument(t0, t1)
        cosine = core.real_interval_ball(core.iv.cos(theta / 2))
        sine = core.real_interval_ball(core.iv.sin(theta / 2))
        eye = core.identity(3)
        c_eye = core.scalar_multiply(cosine, eye)
        s_eye = core.scalar_multiply(sine, eye)
        u_kron = core.block([[c_eye, s_eye], [core.negate(s_eye), c_eye]])
        wilson = core.block_diagonal(u_kron, u_kron)
        e = np.eye(3, dtype=complex)
        z = np.zeros_like(e)
        # x_J = (R_d, L_s), y_J = (-L_d, -R_s): the d slot is right-handed at J, y = +eps_J L_d = -L_d
        p_junction = core.point(np.block([[z, z, e, z], [z, e, z, z], [-e, z, z, z], [z, z, z, -e]]))
        # x_F = (L_d, R_s), y_F = (R_d, +L_s): the s slot is right-handed at F, y = +eps_F L_s = +L_s
        p_far_bare = core.point(np.block([[e, z, z, z], [z, z, z, e], [z, z, e, z], [z, e, z, z]]))
        return p_junction, core.matmul(p_far_bare, wilson)

    return long_polarizations_v2


def install_neutral(core: Any) -> dict[str, Any]:
    """Install the all-left frame realization on a loaded interval-core module; returns the originals."""

    originals = {"right_polarization": core.right_polarization, "long_polarizations_ball": core.long_polarizations_ball}
    core.right_polarization = make_right_polarization_v2(core)
    core.long_polarizations_ball = make_long_polarizations_v2(core)
    return originals


def uninstall_neutral(core: Any, originals: dict[str, Any]) -> None:
    core.right_polarization = originals["right_polarization"]
    core.long_polarizations_ball = originals["long_polarizations_ball"]


CONVENTION_ID = "gate761b-lepton-boundary-sign-convention-v2-chirality-signed-kinetic-terms"
