"""Referee check 7 (no engine): is the stored Cm diagonal, so that Cm @ u and Cm^T @ u agree (MD-C3's tied-vector
check uses the former, md_space the latter)? Also Pm^2 = 1 and [Pm, Cm] = 0 on the stored maps.
EXPECTED (written before the run): Cm = diag(+-1) to ~1e-12; Pm^2 = 1 and [Pm, Cm] = 0 to ~1e-10.
Usage: py -3.11 ref_md_cm.py   Output: ref_md_cm_output.txt (stdout).
"""
import pathlib
import sys

sys.dont_write_bytecode = True
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
z = np.load(HERE.parents[2] / 'theta_bar_scoping_2026-11-11' / 'working' / 's1_Pm_Cm.npz')
Pm, Cm = z['Pm'], z['Cm']
off = Cm - np.diag(np.diag(Cm))
print(f'max |Cm off-diagonal| {np.abs(off).max():.2e}; diagonal values {sorted(set(np.round(np.diag(Cm), 10).tolist()))}')
print(f'|Pm^2 - 1| {np.abs(Pm @ Pm - np.eye(len(Pm))).max():.2e}; |[Pm, Cm]| {np.abs(Pm @ Cm - Cm @ Pm).max():.2e}')
