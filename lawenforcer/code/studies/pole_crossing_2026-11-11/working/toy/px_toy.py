# Toy estimate [E], exploratory, NOT the W1 engine and NOT a registered test.
# Question: if every scalar quartic vanishes at k_tr (flat potential at the Planck scale),
# where does the O(N)-singlet quartic reach its one-loop pole on the way down, and where
# does the D5 direction go flat after re-emerging on the positive side?
# Singlet channel only; gauge sources only; D5 excess source added linearly.
import math

PI = math.pi
MBAR = 2.435e18
MPL = 1.2209e19
M_R = 4.5e13           # one-step scale used for the gauge couplings
A2_MR, A4_MR = 43.2, 38.5   # alpha^-1 at M_R from SM one-loop running (g_L = g_R)

# irreps: (complex dim, C2 SU4, C2 SU2L, C2 SU2R, T4 per SU4 irrep * mult, etc.) entered by hand
C4 = {'10': 4.5, '15': 4.0, '1': 0.0}
T4 = {'10': 3.0, '15': 4.0, '1': 0.0}
D4 = {'10': 10, '15': 15, '1': 1}
C2 = {1: 0.0, 2: 0.75, 3: 2.0}
T2 = {1: 0.0, 2: 0.5, 3: 2.0}

def content(with_sigma):
    f = [('10', 1, 3), ('10', 3, 1), ('1', 2, 2)]
    if with_sigma:
        f.append(('15', 2, 2))
    return f

def group_data(fields):
    N = 0
    I = {'4': 0.0, 'L': 0.0, 'R': 0.0}
    sC2 = {'4': 0.0, 'L': 0.0, 'R': 0.0}   # sum d C^2
    sC = {'4': 0.0, 'L': 0.0, 'R': 0.0}    # sum d C
    cross = {'4L': 0.0, '4R': 0.0, 'LR': 0.0}
    bcoef = {'4': -44.0 / 3, 'L': -22.0 / 3, 'R': -22.0 / 3}
    # three families of (4,2,1)+(4bar,1,2)
    bcoef['4'] += (2.0 / 3) * 3 * (2 * 0.5 + 2 * 0.5)
    bcoef['L'] += (2.0 / 3) * 3 * (4 * 0.5)
    bcoef['R'] += (2.0 / 3) * 3 * (4 * 0.5)
    for (r4, dl, dr) in fields:
        dc = D4[r4] * dl * dr
        d = 2 * dc
        N += d
        c = {'4': C4[r4], 'L': C2[dl], 'R': C2[dr]}
        idx = {'4': T4[r4] * dl * dr, 'L': T2[dl] * D4[r4] * dr, 'R': T2[dr] * D4[r4] * dl}
        for k in '4LR':
            I[k] += 2 * idx[k]
            sC2[k] += d * c[k] ** 2
            sC[k] += d * c[k]
            bcoef[k] += idx[k] / 3.0
        cross['4L'] += d * c['4'] * c['L']
        cross['4R'] += d * c['4'] * c['R']
        cross['LR'] += d * c['L'] * c['R']
    return N, I, sC2, sC, cross, bcoef

def run(with_sigma, ktr, label):
    fields = content(with_sigma)
    N, I, sC2, sC, cross, bc = group_data(fields)
    CG = {'4': 4.0, 'L': 2.0, 'R': 2.0}
    dimG = {'4': 15, 'L': 3, 'R': 3}
    b = (N + 8) / (8 * PI ** 2)

    def g2(mu):
        L = math.log(mu / M_R)
        a4 = A4_MR - bc['4'] / (2 * PI) * L
        a2 = A2_MR - bc['R'] / (2 * PI) * L
        return 4 * PI / a4, 4 * PI / a2

    def avg_trMV4(g4sq, g2sq):
        gs = {'4': g4sq, 'L': g2sq, 'R': g2sq}
        tot = 0.0
        for k in '4LR':
            tot += gs[k] ** 2 * (dimG[k] * I[k] ** 2 + 2 * (sC2[k] - 0.25 * CG[k] * sC[k]))
        tot += 2 * 2 * cross['4L'] * gs['4'] * gs['L']
        tot += 2 * 2 * cross['4R'] * gs['4'] * gs['R']
        tot += 2 * 2 * cross['LR'] * gs['L'] * gs['R']
        return tot / (N * (N + 2))

    def d5_trMV4(g4sq, g2sq):
        return (6 * g2sq ** 2 + 15 * g4sq ** 2 + 12 * g4sq * g2sq) / 4.0

    def coeffs(t):
        mu = ktr * math.exp(t)
        g4sq, g2sq = g2(mu)
        av = avg_trMV4(g4sq, g2sq)
        s = 3 * av / (8 * PI ** 2)
        d = -(3 / (4 * PI ** 2)) * (g4sq * sC['4'] / N + g2sq * (sC['L'] + sC['R']) / N)
        ds = 3 * (d5_trMV4(g4sq, g2sq) - av) / (32 * PI ** 2)
        return s, d, ds

    # Riccati linearisation: lam = -y'/(b y);  y'' = d y' - b s y.  Integrate downward in t.
    h = -1e-4
    t, y, yp, c = 0.0, 1.0, 0.0, 0.0
    t_pole = None
    out = None
    while t > -40:
        def f(t_, y_, yp_):
            s, d, ds = coeffs(t_)
            return yp_, d * yp_ - b * s * y_, ds
        k1 = f(t, y, yp)
        k2 = f(t + h / 2, y + h / 2 * k1[0], yp + h / 2 * k1[1])
        k3 = f(t + h / 2, y + h / 2 * k2[0], yp + h / 2 * k2[1])
        k4 = f(t + h, y + h * k3[0], yp + h * k3[1])
        y_new = y + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        yp_new = yp + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        c_new = c + h / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        if t_pole is None and y_new * y <= 0:
            t_pole = t + h * y / (y - y_new)
        t, y, yp, c = t + h, y_new, yp_new, c_new
        if t_pole is not None:
            lam = -yp / (b * y)
            if lam > 0 and lam / 4 + c <= 0:
                out = (t, lam, c)
                break
    g4p, g2p = g2(ktr)
    print(f"--- {label}: N = {N}, b_4 = {bc['4']:.3f}, b_R = {bc['R']:.3f}, start {ktr:.3e} GeV")
    print(f"    g4^2, g2^2 at start: {g4p:.3f}, {g2p:.3f};  <Tr M_V^4> there = {avg_trMV4(g4p, g2p):.4f}")
    if t_pole is None:
        print("    no pole reached")
        return
    Lb = ktr * math.exp(t_pole)
    print(f"    pole after {-t_pole:.2f} e-folds: Lambda_b = {Lb:.3e} GeV")
    if out is None:
        print("    D5 direction does not go flat below the pole in range")
        return
    tw, lam, c = out
    Mw = ktr * math.exp(tw)
    print(f"    D5 flat after a further {t_pole - tw:.2f} e-folds (Lambda_b/M = {Lb / Mw:.1f}), lambda_N there = {lam:.3f}")
    print(f"    scale of the flat direction: {Mw:.3e} GeV;  ln(start/scale) = {-tw:.2f};  ratio to 4.5e13: {Mw / 4.5e13:.2f}")

    # control: exact-B1 start at the pole (the record's strong-limit reading): c = 0 at the pole
    t2, y2, yp2, c2 = t_pole - 1e-6, 1e-12, 1.0, 0.0   # y -> 0 with slope, lam = +inf just below
    # choose sign so that lam = -y'/(b y) > 0 just below the pole when stepping downward
    y2, yp2 = -1e-9, 1.0
    res = None
    while t2 > -40:
        def f2(t_, y_, yp_):
            s, d, ds = coeffs(t_)
            return yp_, d * yp_ - b * s * y_, ds
        k1 = f2(t2, y2, yp2)
        k2 = f2(t2 + h / 2, y2 + h / 2 * k1[0], yp2 + h / 2 * k1[1])
        k3 = f2(t2 + h / 2, y2 + h / 2 * k2[0], yp2 + h / 2 * k2[1])
        k4 = f2(t2 + h, y2 + h * k3[0], yp2 + h * k3[1])
        y2 += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        yp2 += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        c2 += h / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        t2 += h
        lam2 = -yp2 / (b * y2)
        if lam2 > 0 and lam2 / 4 + c2 <= 0:
            res = t2
            break
    if res is not None:
        print(f"    control (exact shape-blind start at the pole): Lambda_b/M = {math.exp(t_pole - res):.1f}"
              f"   [record: 27-29 with Sigma, 163-201 without]")

for ws, lab in ((True, 'decuplets + bidoublet + Sigma'), (False, 'decuplets + bidoublet')):
    for ktr, kl in ((MBAR, 'reduced Planck mass'), (MPL, 'Planck mass')):
        run(ws, ktr, lab + ', start at the ' + kl)
