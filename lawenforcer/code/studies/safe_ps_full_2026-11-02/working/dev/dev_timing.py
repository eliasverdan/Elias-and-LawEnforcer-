import time, numpy as np
import spsf_groups as G, spsf_engine as E, spsf_rge as R
import spsf_run as RUN
t = time.time()
c = G.Content('all', {}, custom=({k: 2 for k in G.TYPE_ORDER}, [G.make_multiplet(m) for m in ('DR', 'DL', 'Phi', 'Sr', 'Sc')], 'all'))
fin, dims, gaps = G.clebsch(c, 4, ('4', 2, 2), ('4b', 1, 1)); print('clebsch big', round(time.time() - t, 2), dims, flush=True)
t = time.time()
c2 = RUN.make(('B0', (('V6', 2),))); S = G.structures(c2); X = E.Explicit(c2); print('V6x2 structures + explicit', round(time.time() - t, 1), len(S), X.nF, X.nS, flush=True)
rng = np.random.default_rng(0); F = RUN.rand_F(S, X.Ncop, rng); Y = X.assemble(S, F)
t = time.time(); B = E.beta_Y(Y, {'4': .3, 'L': .2, 'R': .5}, X.gauge); print('beta_Y V6x2', round(time.time() - t, 1), flush=True)
t = time.time(); P, _ = X.lemma_pieces(Y, {'4': .3, 'L': .2, 'R': .5}); print('lemma_pieces V6x2', round(time.time() - t, 1), flush=True)
t = time.time(); fr = R.FamilyRGE(c2, S); print('FamilyRGE V6x2', round(time.time() - t, 1), 'chains', len(fr.chains), flush=True)
