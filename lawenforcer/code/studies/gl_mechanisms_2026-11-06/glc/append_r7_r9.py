"""Appends R7 (direction checks, lambda_1 variants) and R9 (overall) below the marker of working/GLC_PROTOCOL.txt,
from c1_direction_output.json and c2_out/D_c_l05.json, D_c_l2.json. Run once, after both are complete."""
import json, collections, pathlib
import glc_common as G

H = G.assert_frozen()
d = json.load(open(G.HERE / 'c1_direction_output.json'))
ch = d['checks']
cnt = collections.Counter(tuple(c['case']) for c in ch)
nwin = sum(1 for c in ch if c['why'] == 'window grid point'); ncen = len(ch) - nwin
smin = min(c['sph'] for c in ch); vmin = min(c['minV'] for c in ch); vmax = max(c['minV'] for c in ch)
v05 = json.load(open(G.HERE / 'c2_out' / 'D_c_l05.json')); v2 = json.load(open(G.HERE / 'c2_out' / 'D_c_l2.json'))
M0 = v05['R0']['MWR']
txt = f"""R7 (C1 direction checks, and the C2 matched-start variants; NUMERICAL; glc/c1_direction_run1_output.txt,
   c1_direction_output.json, c2_higher_D_c_l05/l2_run1_output.txt).
   - W1's flat-first multistart at mu* (lambda_N = 1e4): {len(ch)} checks ({nwin} at the grid points inside the M1 windows of
     the R5 cases, {ncen} at the grid point nearest each other case's window centre). D5 (rank-one Delta_R, Delta_L = Phi
     = 0, stabiliser 12) is the minimiser at {len(ch) - d['nfail']} of {len(ch)}; failures {d['nfail']}. Minimum of V_4 on the
     sphere between {vmin:+.1e} and {vmax:+.1e} (zero up to rounding, as at mu*); smallest spherical-Hessian eigenvalue
     {smin:+.4f}. With R4: D5 flat first, B > 0 and no tachyon hold at the limit throughout the windows.
   - Matched-start variants at the (0.5681, D) window centre, first order (one evaluation of the source; compare the
     first-order value 1.0500 and the converged 1.0195 at lambda_1 = 1):
       lambda_1 = 0.5 (t_1 = ln Lambda_b - 1.161; singlet lambda_N(t_1) = {v05['lambdaN_at_t1']:.3f}): M_abc/M_0 =
         {v05['Rabc']['MWR'] / M0:.4f}, u_3 = {v05['Rabc3']['u3']:.4f}, u_d = {v05['d']['u_d']:.4f}, F = {v05['F']:.4f};
       lambda_1 = 2 (t_1 = ln Lambda_b - 0.290; singlet lambda_N(t_1) = {v2['lambdaN_at_t1']:.3f}): M_abc/M_0 =
         {v2['Rabc']['MWR'] / M0:.4f}, u_3 = {v2['Rabc3']['u3']:.4f}, u_d = {v2['d']['u_d']:.4f}, F = {v2['F']:.4f}
         (interpolation check {max(v2['interp_check']):.2f}: the source is steepest there).
     Reading: the three-loop estimate grows from 0.018 to 0.087 as the matched start moves from lambda_N = 0.5 to 2,
     as R5's series predicts; with the perturbative region started at lambda_N = 2 the total reaches the 1.25 threshold.
R9 (overall, frozen rule s.5; ARGUED for the reading).
   - C1 ASYMPTOTE and C2 CONTROLLED: "lambda_N REMOVED as a limit".
   - The count of declared inputs does not fall: removing lambda_N trades a number for the premise of a strongly
     coupled boundary sector at Lambda_b (not named); Lambda_b, B1, B2, B3 stay declared (R5 clause 1). The computation is
     generic to left-right-symmetric Pati-Salam with this content (W1 R11): R5 clause 2 fails.
   - Qualifications, each pre-registered: BR-UNCONTROLLED (R5) means Lambda_b here is the one-loop-extrapolated pole of
     the perturbative trajectory; its relation to a compositeness scale is uncertain by at least 0.34 e-fold (a factor
     1.4), so Lambda_b/M_WR = 157-199 is not a statement about a compositeness scale. C2 passes by 0.058 in ln F and
     becomes SHIFTED with W1's wider scale range (R6) or at the threshold with a matched start at lambda_N = 2 (R7).
     C3 is CONSISTENT only through the extended convention: the self-consistent Lambda_b^sc = 7.1-8.6e15 GeV lies
     5.7-7.2 % below W1's windows, where M_WR = m_R(own) = 0.958-0.961 m_R (R8).
"""
p = G.HERE.parent / 'working' / 'GLC_PROTOCOL.txt'
assert b'R7 (C1 direction checks' not in p.read_bytes(), 'already appended'
with open(p, 'ab') as fh:                      # binary append: the frozen prefix is untouched byte for byte
    fh.write(txt.encode('utf-8'))
assert G.protocol_hash() == H, 'frozen prefix changed'
print(txt)
