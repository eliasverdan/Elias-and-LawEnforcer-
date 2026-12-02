# Pre-freeze MOCK run of the summary script (NOT a result): the controls' dry outputs on the not-blind b84 member
# with A's direction, copied into gljn4/mock/ under the names the summary reads, so that its tables and its rule are
# exercised before the freeze. The mock RULE file is control C3's UNTIED rule output. Output: mock/summary_run0.*
import importlib, shutil, re
import gljn4_common, gljn4_summary
importlib.reload(gljn4_common); importlib.reload(gljn4_summary)
C4 = gljn4_common; SM = gljn4_summary
mock = C4.HERE / 'mock'; mock.mkdir(exist_ok=True)
src = C4.OUT


def last(pat, folder=src):
    fs = sorted(folder.glob(pat), key=lambda f: int(re.search(r'_run(\d+)\.json$', f.name).group(1)))
    return fs[-1]


def cp(a, b):
    if not (mock / b).exists():
        shutil.copyfile(a, mock / b)


s2 = last('dry_S2_c1_A_run*.json')
cp(s2, 'S2_c1_it0.json'); cp(s2, 'S2_c1_it1.json')
cp(C4.J3OUT / 'S3_c1_it1.json', 'S3_c1_it0.json'); cp(C4.J3OUT / 'S3_c1_it1.json', 'S3_c1_it1.json')
cp(last('dry_F_c1_it0_run*.json'), 'F_c1_it1.json')
cp(last('dry_CMP_c1_it0_run*.json'), 'CMP_c1_it1.json')
cp(last('dry_O_c1_it0_part0of1_run*.json'), 'O_c1_it1_part0of1_run1.json')
cp(last('dry_OTHER_A_run*.json'), 'OTHER_c1_it0.json')
for nm in ('C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8'):
    cp(last('%s_run*.json' % nm), '%s_run1.json' % nm)
c3 = C4.load(last('C3_run*.json')); c1 = C4.load(last('C1_run*.json'))
if not (mock / 'RULE_tied.json').exists():
    C4.dump(mock / 'RULE_tied.json', dict(c3['rule_untied'], MOCK='the UNTIED rule of control C3; not a result'))
if not (mock / 'M_c1_it1.json').exists():
    C4.dump(mock / 'M_c1_it1.json', dict(c1['margin'], MOCK='the margin of control C1 (stored boundary)'))
SM.OUT = mock
SM.LINES.clear()
n = 0
while (mock / ('summary_run%d.json' % n)).exists():
    n += 1
SM.main(n)
