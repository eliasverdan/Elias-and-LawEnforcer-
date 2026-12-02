"""ref_thermal_bound.py -- referee check 4: (a) the zero-start thermal part at the 12 best rows, central configuration,
with the referee's own Boltzmann solution (source on), against GL-NT's central thermal value Nc_th; (b) the referee's
H3 engine against GL-NT at every row of two fits (all producers and z_p, staged and unstaged producers, every
production regime option), BR_req vs BR_req."""
import sys
import json
import math
import time
sys.dont_write_bytecode = True
import ref_lib as L          # noqa: E402
import ref_h3 as H           # noqa: E402

np = L.np
from scipy.integrate import solve_ivp   # noqa: E402
from scipy.special import kv, kve       # noqa: E402

lines = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    lines.append(s)


def zero_start_kappa(Ki, z0, ze, P0list):
    """Own zero-initial-abundance stage: dN/dz = -D (N - N_eq), N(z0) = 0; dk_a/dz = D (N - N_eq) - P0_a W k_a."""
    P0list = np.asarray(P0list, float)

    def neq(z):
        return 0.5 * z * z * kv(2, z)

    def rhs(z, y):
        Dz = Ki * z * kve(1, z) / kve(2, z)
        Wz = 0.25 * Ki * z ** 3 * kv(1, z)
        dl = y[0] - neq(z)
        out = np.empty_like(y)
        out[0] = -Dz * dl
        out[1:] = Dz * dl - P0list * Wz * y[1:]
        return out

    y0 = np.zeros(1 + len(P0list))
    sol = solve_ivp(rhs, (z0, ze), y0, method='LSODA', rtol=1e-10, atol=1e-20)
    assert sol.success, sol.message
    return sol.y[1:, -1]


say('ref_thermal_bound.py', time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
res = json.loads((L.HERE / 'ref_h3_results_all.json').read_text(encoding='utf-8'))
for r in res:
    j = r['job']
    d = json.loads((L.GLNT / 'h3_out' / ('h3_job_%02d_run1.json' % j)).read_text(encoding='utf-8'))
    c = d['candidates'][r['cand']]
    row = min([x for x in c['h3']['rows'] if x['admitted']], key=lambda x: x['BR_adm'])
    R = H.prep(c['k0'], r['k'])
    M, K, h = R['M'], R['K'], R['h']
    T = row['T_RH']
    eps = R['eps_by'][R['mds'][1]]
    staged = [i for i in (2, 1, 0) if M[i] / T <= L.ZMAX]
    A = np.zeros((3, 3), complex)
    for i in staged:
        reg = L.regime_of(M[i])
        A = L.decohere(A, reg)
        Ka = K[i]
        Ki = float(Ka.sum())
        z0 = max(1e-4, M[i] / T)
        ze = L.z_end(Ki, M[i])
        om = L.omega(z0, ze)
        e = eps[i]
        if reg == 'U':
            k1 = zero_start_kappa(Ki, z0, ze, [1.0])[0]
            l = h[:, i] / np.linalg.norm(h[:, i])
            P = np.outer(l, l.conj())
            X = math.exp(-0.5 * Ki * om) * P + (np.eye(3) - P)
            A = X @ A @ X + e.sum() * k1 * P
        elif reg == '2F':
            Kt, Kp = float(Ka[2]), float(Ka[0] + Ka[1])
            kt, kp = zero_start_kappa(Ki, z0, ze, [Kt / Ki, Kp / Ki])
            A[2, 2] = A[2, 2] * math.exp(-Kt * om) + e[2] * kt
            t = h[0:2, i] / np.linalg.norm(h[0:2, i])
            Pt = np.outer(t, t.conj())
            X = math.exp(-0.5 * Kp * om) * Pt + (np.eye(2) - Pt)
            A[0:2, 0:2] = X @ A[0:2, 0:2] @ X + (e[0] + e[1]) * kp * Pt
        else:
            k3 = zero_start_kappa(Ki, z0, ze, Ka / Ki)
            dg = np.real(np.diag(A)) * np.exp(-Ka * om) + e * k3
            A = np.diag(dg).astype(complex)
    Nc = float(np.real(np.trace(A)))
    say('job %02d k %.4f %-4s: T_RH %.4e staged %s ; central thermal N mine %.6e GL-NT %.6e (rel %.1e) ; R_c(0) mine '
        '%.3e ; GL-NT R_lo(0) %.3e R_hi(0) %.3e' % (j, r['k'], r['ang'], T, staged, Nc, row['Nc_th'],
                                                   (Nc / row['Nc_th'] - 1) if row['Nc_th'] else float('nan'),
                                                   L.CONV * Nc / L.ETA_OBS, row['at0']['R_lo'], row['at0']['R_hi']))

# (b) every row of two fits
for j, ci in ((7, 4), (2, 8)):
    d = json.loads((L.GLNT / 'h3_out' / ('h3_job_%02d_run1.json' % j)).read_text(encoding='utf-8'))
    c = d['candidates'][ci]
    k = d['frame']['k']
    R = H.prep(c['k0'], k)
    worst = 0.0
    nrow = 0
    for row in c['h3']['rows']:
        mine = H.h3_row(R, row['p'], row['T_RH'], row['m_phi'])
        g = row['BR_req']
        g = float(g) if not isinstance(g, str) else math.inf
        # compare R_lo at BR = 1 (non-thermal part, DL2 included) where the non-thermal part dominates
        r1g = row['at1']['R_lo']
        r1m = L.R_THR / mine['BR_req'] if math.isfinite(mine['BR_req']) and mine['BR_req'] > 0 else -math.inf
        r0 = row['at0']['R_lo']
        nrow += 1
        if abs(r1g) > 1e3 * abs(r0) and r1g > 0:
            worst = max(worst, abs((r1m + r0) / r1g - 1))
        say('   job %02d cand %d p %d z_p %-7.4g T_RH %.3e r_opts %-12s: R_lo(1) GL-NT %.6e mine(+R_lo(0)) %.6e ; BR_req '
            'GL-NT %.4e mine %.4e ; adm GL-NT %s' % (j, ci, row['p'], row['z_p'], row['T_RH'], ','.join(row['r_opts']),
                                                     r1g, r1m + r0, g, mine['BR_req'], row['admitted']))
    say('job %02d cand %d: %d rows; worst relative deviation of R_lo(1) where the non-thermal part dominates: %.2e'
        % (j, ci, nrow, worst))
(L.HERE / 'ref_thermal_bound_output.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8')
