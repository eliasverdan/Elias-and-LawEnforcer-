# pre-freeze mock run of the summary script on stored-boundary files (NOT A RESULT): the dry chain record of control
# C6 as S2_c1_it0 and as S2_c1_it1, Check PP's stored S3 row as S3_c1_it0/it1, control C1's margin as M_c1_it1, the
# six-start dry ORDER file as O_c1_it1_part0of1. Everything is written to gljn3/mock/ only.
import importlib, json, shutil, pathlib, gljn3_common, gljn3_summary
importlib.reload(gljn3_common); importlib.reload(gljn3_summary)
C3 = gljn3_common
mock = C3.HERE / 'mock'
mock.mkdir(exist_ok=True)
for it in (0, 1):
    shutil.copy(C3.OUT / 'dry_S2_c1_it0_run1.json', mock / ('S2_c1_it%d.json' % it))
    shutil.copy(C3.PPOUT / 'S3_K1_completed_run1.json', mock / ('S3_c1_it%d.json' % it))
shutil.copy(C3.OUT / 'dry_O_c1_it0_part0of1_run1.json', mock / 'O_c1_it1_part0of1_run1.json')
m = C3.load(C3.OUT / 'C1_run1.json')['margin']
(mock / 'M_c1_it1.json').write_text(json.dumps(m), encoding='utf-8', newline='\n')
for nm in ('C1', 'C2C4', 'C3', 'C5', 'C6'):
    shutil.copy(C3.OUT / ('%s_run1.json' % nm), mock / ('%s_run1.json' % nm))
gljn3_summary.OUT = mock
gljn3_summary.LINES.clear()
n = 1
while (mock / ('summary_run%d.json' % n)).exists():
    n += 1
gljn3_summary.main(n)
gljn3_summary.OUT = C3.OUT
