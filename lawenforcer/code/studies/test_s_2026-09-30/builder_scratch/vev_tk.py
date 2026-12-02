_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts"))
import tss_common as T
import mpmath as mp
mp.mp.dps = 40
coefs = T.tower_coefs()
dT = T.su4_character_dT(); tab = T.content_table(dT['adj'], dT['fund'])
base = {}
for key in (('s', 0), ('s', 1), ('s', 2), ('co', 0), ('co', 1), ('co', 2)):
    co, nu0, c0 = coefs[key]
    base[key] = T.zeta_closed(co, nu0, c0)
tk0, _, _ = T.t_k_from(base, tab, -11.5)
print('x = 0: t_K = %s' % mp.nstr(tk0, 12))
# shift the TWISTED vector towers (scalar spectrum, V weight) and twisted co-exact towers by delta = 3 x (units 1/R^2);
# X towers and untwisted towers unshifted (gluons, B-L boson: no vev mass; B-L boson carries no charge)
for x in (0.05, 0.1, 0.2, 0.4, 0.6, 1.0):
    d = 3 * x
    z = dict(base)
    zsV = {}
    for c in (1, 2):
        co, nu0, c0 = coefs[('s', c)]
        zsV[c] = T.zeta_closed(co, nu0, c0 - d)
        co2, nu02, c02 = coefs[('co', c)]
        z[('co', c)] = T.zeta_closed(co2, nu02, c02 - d)
    # t_k_from uses the same scalar zeta for V and X; do V separately
    tot = mp.mpf(0)
    wV, dV = tab['V']; wA, dA = tab['A']; wX, dX = tab['X']
    for c in range(3):
        zV = base[('s', c)][1] if c == 0 else zsV[c][1]
        tot += mp.mpf(wV) * dV[c] / 6 * zV + mp.mpf(wA) * dA[c] / 6 * z[('co', c)][1] + mp.mpf(wX) * dX[c] / 6 * base[('s', c)][1]
    ln = tot / (2 * -11.5)
    tk = mp.e ** ln / mp.sqrt(3)
    print('x = M_V^2/gap^2 = %.2f: t_K = %s  (ratio %s, sigma factor %s) ; zeta(0) of shifted twisted towers %s'
          % (x, mp.nstr(tk, 10), mp.nstr(tk / tk0, 8), mp.nstr((tk0 / tk) ** 2, 8), mp.nstr(zsV[1][0], 6)))
