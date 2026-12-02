"""
Likelihood pieces for the full-covariance CMB test of the Weyl-gauged twisted inflaton (paper 3).
- ACTDR6CMBonly: ACT DR6 foreground-marginalised TT/TE/EE bandpowers (Louis et al. 2025),
  real data from the candl_data repository (135 bandpowers, full covariance, windows l = 2..8501).
  Calibration as in the official ACT-lite likelihood: TT/A^2, TE/(A^2 P), EE/(A^2 P^2).
- DESIDR2BAO: DESI DR2 BAO (all tracers, Gaussian, full covariance), from CobayaSampler/bao_data.
- Model curve for eta -> 0 (Starobinsky alpha = 1), calibrated on the exact Mukhanov-Sasaki
  table (weyl_spectra.log, O4): n_s = 1 - 2/(N+1.95), r = 12/(N+3.15)^2, alpha_s = -2/(N+1.95)^2.
"""
import os, numpy as np
from cobaya.likelihood import Likelihood

SP = os.environ.get('IHC_DATA_DIR', '.')   # folder containing packages/, candl_data/, DR6-ACT-lite/
ACTDIR = next((d for d in (SP + '/candl_data/candl_data/ACT_DR6_CMB_only_v0',          # README layout
                            SP + '/ext/candl_data/candl_data/ACT_DR6_CMB_only_v0')       # older layout
               if os.path.isdir(d)), SP + '/candl_data/candl_data/ACT_DR6_CMB_only_v0')
DESIDIR = SP + '/packages/data/bao_data/desi_bao_dr2'

def ns_of(N):   return 1 - 2/(N + 1.95)
def r_of(N):    return 12/(N + 3.15)**2
def nrun_of(N): return -2/(N + 1.95)**2


class ACTDR6CMBonly(Likelihood):
    lmax_theory = 8501
    params = {'A_act': {'prior': {'dist': 'norm', 'loc': 1.0, 'scale': 0.003}, 'ref': 1.0, 'proposal': 0.003},
              'P_act': {'prior': {'min': 0.9, 'max': 1.1}, 'ref': 1.0, 'proposal': 0.01}}
    def initialize(self):
        self.data = np.loadtxt(ACTDIR + '/ACT_DR6_CMB_only_bdp.txt')
        cov = np.loadtxt(ACTDIR + '/ACT_DR6_CMB_only_cov.txt')
        self.icov = np.linalg.inv(cov)
        self.W = {}
        for s in ['TT', 'TE', 'EE']:
            w = np.loadtxt(f'{ACTDIR}/windows/{s}_lxl_window_functions.txt')
            self.ell = w[:, 0].astype(int); self.W[s] = w[:, 1:].T     # (45, nl)
        self.lmax_theory = int(self.ell.max())
    def get_requirements(self):
        return {'Cl': {k: self.lmax_theory for k in ['tt', 'te', 'ee']}}
    def logp(self, **pv):
        cl = self.provider.get_Cl(ell_factor=True, units='muK2')
        A, P = pv['A_act'], pv['P_act']
        th = np.concatenate([self.W['TT'] @ cl['tt'][self.ell] / A**2,
                             self.W['TE'] @ cl['te'][self.ell] / (A**2*P),
                             self.W['EE'] @ cl['ee'][self.ell] / (A**2*P**2)])
        d = self.data - th
        return -0.5*d @ self.icov @ d


class DESIDR2BAO(Likelihood):
    def initialize(self):
        m = np.loadtxt(DESIDIR + '/desi_gaussian_bao_ALL_GCcomb_mean.txt', dtype=str)
        self.z = m[:, 0].astype(float); self.val = m[:, 1].astype(float); self.kind = m[:, 2]
        self.icov = np.linalg.inv(np.loadtxt(DESIDIR + '/desi_gaussian_bao_ALL_GCcomb_cov.txt'))
        self.zs = np.unique(self.z)
    def get_requirements(self):
        return {'angular_diameter_distance': {'z': self.zs}, 'Hubble': {'z': self.zs}, 'rdrag': None}
    def logp(self, **pv):
        rd = self.provider.get_param('rdrag')
        DA = self.provider.get_angular_diameter_distance(self.z)
        H = self.provider.get_Hubble(self.z, units='km/s/Mpc')
        DM = DA*(1 + self.z); DH = 299792.458/H
        DV = (self.z*DM**2*DH)**(1/3)
        th = np.where(self.kind == 'DM_over_rs', DM, np.where(self.kind == 'DH_over_rs', DH, DV))/rd
        d = self.val - th
        return -0.5*d @ self.icov @ d
