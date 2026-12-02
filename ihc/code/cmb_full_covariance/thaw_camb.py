"""
Thawing quintessence for paper 5: a physically realisable dark energy that cannot cross w = -1.

Any minimally coupled canonical scalar field has w >= -1. A thawing field is frozen by Hubble friction at early
times (w = -1) and starts to roll once dark energy matters. For any potential flat enough to give accelerated
expansion, the slow-roll thawing solution of Scherrer & Sen (Phys. Rev. D 77, 083515, 2008) is

    w(a) = -1 + (1 + w0) [F(Omega_phi(a)) / F(Omega_phi0)]^2,
    F(x) = 1/sqrt(x) - (1/x - 1) artanh(sqrt(x)),
    Omega_phi(a) = [1 + (1/Omega_phi0 - 1) a^-3]^-1,

with one parameter, w0 = w(a = 1) >= -1 (w0 = -1 is LCDM). It holds to a few per cent for 1 + w0 <~ 0.3 and is
the standard one-parameter thawing model (also Chiba 2009; Dutta & Scherrer 2008 add a potential-curvature
parameter, which moves w(a) little at the redshifts probed).

Implementation: Cobaya's CAMB wrapper, with the sampled 'w' read as w0; after Cobaya has set the CAMB parameters,
the PPF dark-energy module is given the tabulated w(a) above. Omega_phi0 = 1 - Omega_m (flat) is taken from the
same CAMB parameters, so it is consistent at every step. Use with extra_args dark_energy_model = 'ppf' and
wa fixed at 0 (wa is not used).
"""
import numpy as np
from cobaya.theories.camb import CAMB


def F(x):
    x = np.asarray(x, float)
    s = np.sqrt(x)
    out = np.empty_like(x)
    small = s < 1e-2
    # series near x = 0: F = (2/3) s + (2/15) s^3 + (2/35) s^5 + ... (avoids the cancellation)
    ss = s[small]
    out[small] = 2*ss/3 + 2*ss**3/15 + 2*ss**5/35
    sl = s[~small]
    out[~small] = 1/sl - (1/sl**2 - 1)*np.arctanh(sl)
    return out


def w_thaw(a, w0, om_phi0):
    a = np.asarray(a, float)
    om = 1/(1 + (1/om_phi0 - 1)*a**-3)
    return -1 + (1 + w0)*(F(om)/F(np.array([om_phi0]))[0])**2


A_TABLE = np.logspace(-6, 0, 400)


class CAMBThaw(CAMB):
    """CAMB with the Scherrer-Sen thawing w(a); the sampled parameter 'w' is w0.

    The table must be in place before CAMB solves H0 from theta, and its shape depends on Omega_phi0, which
    depends on H0. So: set the parameters once with w = -1 (gives H0), build the table from that Omega_m, set them
    again with the table (CAMB re-solves H0), and repeat until Omega_m stops moving (two or three passes)."""

    def set(self, params_values_dict, state):
        p = dict(params_values_dict)
        w0 = float(p.pop('w', -1.0))
        p.pop('wa', None)
        pars = super().set(p, state)                       # w = -1: Cobaya's own set-up (base params, errors)
        if pars is False or pars is None or w0 <= -1 + 1e-9:
            return pars
        args = {self.translate_param(k): v for k, v in p.items()}
        args.update(self._reduced_extra_args)
        om_prev = None
        try:
            for _ in range(6):
                h2 = (pars.H0/100.)**2
                om_m = (pars.ombh2 + pars.omch2 + pars.omnuh2)/h2
                if om_prev is not None and abs(om_m - om_prev) < 1e-6:
                    break
                om_prev = om_m
                wtab = w_thaw(A_TABLE, w0, 1 - om_m - pars.omk)
                # works with CAMB 1.5 and 2.x: put the table on a copy of the base parameters, then let set_params
                # re-solve H0 from theta (args carry no w or wa, so the table is not reset)
                cp = self._base_params.copy()
                cp.DarkEnergy.set_w_a_table(A_TABLE, wtab)
                pars = self.camb.set_params(cp, **args)
        except (self.camb.baseconfig.CAMBParamRangeError, self.camb.baseconfig.CAMBError) as e:
            self.log.debug("thawing set-up failed: %s", e)
            return False
        return pars
