# Referee Q, item 1: take the agent's best points (read as DATA from its json files), evaluate them in MY code (checks
# the quoted chi^2 independently of its engine), then try to go lower by polishing and basin hopping in my chart.
# usage: py -3.11 rq_seed.py CASE SCALE PATH_TO_BEST_JSON NHOP SEED
import sys, json
import numpy as np
from rq_core import *

case, scale, path, nhop, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed)
T = tgt(scale)
d = json.load(open(path))
x = np.array(d['x'], float)
if case == 'd':
    A = V2(*(1e-5 * np.sinh(x[0:4]))); B = V2(*(1e-5 * np.sinh(x[4:8])))
    r = np.exp(x[8]); rho = 1e-4 * np.sinh(x[9]); eu = np.exp(1j * x[10])
else:
    A = V2(np.exp(x[0] + 1j * x[4]), np.exp(x[1]), np.exp(x[2]), np.exp(x[3]))
    B = V2(*np.exp(x[5:9] + 1j * x[9:13])); r = np.exp(x[13]); rho = np.exp(x[14] + 1j * x[15]); eu = 1.0
# the form, written out from REPORT_Q4 section 1 (case d: the phase sits on B in M_u only; rho real)
Mu = A + eu * B; Md = r * (A + rho * B); Me = r * (A - 3 * rho * B)
c0 = np.sum(res13(obs13(Mu, Md, Me), T) ** 2)
print(f'{case} {scale}: agent quotes {d.get("chi2")}; the same point in my code: chi2 = {c0:.6f}')


def vec(M):
    return np.array([M[1, 1], M[0, 1], M[0, 0], M[0, 2]])


w = eu / rho; ad = (3 + w) / (4 * r); ae = (1 - w) / (4 * r); xi = ae / ad
xv, yv = vec(Md), vec(Me)
if case == 'd':
    SG = np.sign(np.real(np.concatenate([xv, yv])))
    x0 = np.concatenate([np.log(np.abs(xv)), np.log(np.abs(yv)), [np.log(abs(ad)), np.log(abs(xi)), np.angle(xi)]])

    def mats(x):
        X = V2(*(SG[0:4] * np.exp(x[0:4]))); Y = V2(*(SG[4:8] * np.exp(x[4:8])))
        return np.exp(x[8]) * (X + np.exp(x[9] + 1j * x[10]) * Y), X, Y
else:
    x0 = np.concatenate([np.log(np.abs(xv)), np.angle(xv), np.log(np.abs(yv)), np.angle(yv),
                         [np.log(abs(ad)), np.log(abs(xi)), np.angle(xi)]])

    def mats(x):
        X = V2(*np.exp(x[0:4] + 1j * x[4:8])); Y = V2(*np.exp(x[8:12] + 1j * x[12:16]))
        return np.exp(x[16]) * (X + np.exp(x[17] + 1j * x[18]) * Y), X, Y


def fun(x):
    r_ = res13(obs13(*mats(x)), T)
    return r_ if len(x) <= 13 else np.concatenate([r_, np.zeros(len(x) - 13)])


print(f'  in my chart: chi2 = {np.sum(fun(x0)**2):.6f}')
p = polish(fun, x0)
print(f'  polished: {p[0]:.6f}', flush=True)
best = p
for sc in (0.05, 0.3, 1.0):
    h = hop(fun, best[1], rng, n=nhop, scale=sc, verbose=True)
    h = polish(fun, h[1])
    print(f'  after {nhop} hops at scale {sc}: {h[0]:.6f}', flush=True)
    if h[0] < best[0]:
        best = h
o = obs13(*mats(best[1])); rr = res13(o, T)
print(f'BEST seeded {case} {scale}: chi2 = {best[0]:.6f}')
for k in range(13):
    print(f'  {N13[k]:6s} ratio {abs(o[k])/T[k]:.4f} pull {rr[k]:+.2f}')
x = best[1]; Jm = np.array([(fun(x + h_) - fun(x - h_)) / 2e-6 for h_ in 1e-6 * np.eye(len(x))]).T
print('  Jacobian singular values:', np.array2string(np.linalg.svd(Jm, compute_uv=False), precision=3))
