"""Test BS, content BS2: the fit, by bs_fit.main with the BS2 model (bs2_model) in place of bs_model, in this process
and in the worker processes (the swap is done at import of this module, which the workers re-import as __mp_main__).
Usage: py -3.11 -B bs2_fit.py -> m_x2/gls_fit_sigma.npz + meta"""
import sys, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bs2_model as b2
import bs_model as bm
bm.build = b2.build; bm.BASIS_X = b2.BASIS_X; bm.MX = b2.MX; bm.NAMES = b2.NAMES
import bs_fit

if __name__ == '__main__':
    bs_fit.main()
