"""Dev unit test (not a DIP run): the glue of dip_structure.main() -- startup with RESULTS redirected to this folder's
fake_results_structure/, a fake passing dip_controls.json (run 9), the log, the labels summary and both JSON files.
Heavy N_f = 3 pieces are stubbed (s1_i, s1i_controls, s3a, run_s5, run_s6) and S1 runs on N_f = 1 only; S3(d) uses a
NON-frozen seed.  A second test checks that a failed control makes startup abort.  Everything is removed at the end."""
import sys, pathlib, json, shutil
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'scripts'))
import dip_structure as S  # noqa: E402
import dip_common as C  # noqa: E402

FAKE = HERE / 'fake_results_structure'
if FAKE.exists():
    shutil.rmtree(FAKE)
FAKE.mkdir()
shutil.copyfile(C.RESULTS / 'jl_fits.json', FAKE / 'jl_fits.json')     # read by S4 (read-only copy for the test)
C.RESULTS = FAKE
C.SCRATCH = FAKE / 'dip_scratch'
C.SEED_S3D = 424242
ctrl = dict(run=9, all_pass=True, controls={k: {'pass': True} for k in C.CONTROL_NAMES})
(FAKE / 'dip_controls.json').write_text(json.dumps(ctrl), encoding='utf-8')
(FAKE / 'dip_controls_run9.json').write_text(json.dumps(ctrl), encoding='utf-8')
S.NFS = (1,)


def fake_s1i(bs, gs):
    rec = {k: dict(UF_residual=1e-14, decided=True, PQ_record='PQ-OPEN', PQ_residual_max=0.8, PQ_residual_min=0.7)
           for k in ('P', 'noP')}
    return rec, None


S.s1_i = fake_s1i
S.s1i_controls = lambda rng, gs, g3: dict(all_passed=True)
S.s3a = lambda gs: dict(label='HOLDS (stub)')
S.run_s5 = lambda ctx: dict(label='SR-PS-GENERIC (stub)')
S.run_s6 = lambda ctx: dict(label='RECORDED (stub)')
orig_out, orig_err = sys.stdout, sys.stderr
sys.argv = ['dip_structure.py', '--run', '9']
S.main()
sys.stdout, sys.stderr = orig_out, orig_err
rec = json.loads((FAKE / 'dip_structure_run9.json').read_text(encoding='utf-8'))
print('files:', sorted(p.name for p in FAKE.iterdir()))
print('labels:', json.dumps(rec['labels'], indent=0))
print('same JSON content in both files:', (FAKE / 'dip_structure.json').read_text(encoding='utf-8') ==
      (FAKE / 'dip_structure_run9.json').read_text(encoding='utf-8'))
log = (FAKE / 'dip_structure_run9_output.txt').read_text(encoding='utf-8')
print('log lines:', len(log.splitlines()), '; seeds printed:', [ln.strip() for ln in log.splitlines() if 'seed:' in ln])
# failed control -> abort before any check
ctrl['controls']['K4']['pass'] = False
ctrl['all_pass'] = False
(FAKE / 'dip_controls.json').write_text(json.dumps(ctrl), encoding='utf-8')
(FAKE / 'dip_controls_run9.json').write_text(json.dumps(ctrl), encoding='utf-8')
(FAKE / 'dip_structure_run9_output.txt').unlink()
sys.argv = ['dip_structure.py', '--run', '9']
try:
    S.main()
    print('ERROR: no abort')
except SystemExit as e:
    sys.stdout, sys.stderr = orig_out, orig_err
    print('failed control K4 -> dip_structure aborts with code', e.code)
print('abort log tail:', (FAKE / 'dip_structure_run9_output.txt').read_text(encoding='utf-8').strip().splitlines()[-1])
shutil.rmtree(FAKE)
print('done')
