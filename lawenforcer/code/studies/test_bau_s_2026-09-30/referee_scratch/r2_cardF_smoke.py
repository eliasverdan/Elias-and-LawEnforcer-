"""Referee r2 scratch: smoke test of card F's code path on a SYNTHETIC card (VLbase Haar(5), D = (2e-3, 1, 60) GeV,
as bau_sign_run.card_kw_synth), at the recorded chart coordinates of the run-1 and E1 strict passes.  No T0 point:
the Dirac block and V_L are synthetic, so every P_F number here belongs to a synthetic texture and is not printed."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, json, time, pathlib
SCRIPTS = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(0, str(SCRIPTS))
import bau_sign_common as S
B = S.B
np = B.np
t0 = time.time()
kw = dict(VLbase=B.haar_unitary(np.random.default_rng(5)), D=np.array([2e-3, 1.0, 60.0]))
F, repro = S.card_F(kw)
for k, v in F.items():
    nrec = sum(1 for r in v['rows'] if r.get('pf'))
    print('%-24s rows %2d (vt > 0: %2d) reconstructed %2d ; verdict labels present %s'
          % (k, v['n_strict'], v['n_vt_pos'], nrec, sorted(v['verdicts'].keys())))
txt = json.dumps(B._jsonable(dict(card_F=F, card_F_repro=repro)))
print('JSON serialisable: %d bytes ; repro is a float: %s ; elapsed %.0f s' % (len(txt), isinstance(repro, float),
                                                                             time.time() - t0))
