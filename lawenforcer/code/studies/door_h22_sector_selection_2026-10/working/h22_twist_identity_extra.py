"""h22_twist_identity_extra.py -- recorded contrast cases added AFTER h22_twist_identity.py run 1 (14 Oct 2026).

KILL_TESTS.txt T1 fixed the contrast as the full linear menu (gauge, (10,1,3), (10bar,3,1), (6,1,1), (1,2,2),
(15,2,2)). Run 1 found B-I-I strictly separable there only with field-dependent coefficients, not with one
coefficient per spin. These extra cases (no kill attached; added after seeing that output) show which fields
decide it:
  E1  minimal linear arena: gauge + (10,1,3) + (10bar,3,1) + (6,1,1)
  E2  E1 + (1,2,2)
  E3  E1 + (15,2,2)
  E4  the cone content with a bulk (10,1,3) added (an elementary triplet beside the cone carrier)
each with per-field and per-spin (V/S) coefficients, maximiser and minimiser.
Output: h22_twist_identity_extra_output.txt beside this file.
"""
import os
import sys
import io

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import h22_twist_identity as T        # noqa: E402  (imports numpy/scipy from SR/scripts/_deps)

OUT = io.StringIO()


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')


G = {k: v for k, v in T.LINEAR_MENU.items() if k.startswith('gauge')}
E1 = dict(G, **{'Delta_R (10,1,3)': ('10', '1', '3'), 'Delta_L (10b,3,1)': ('10b', '3', '1'),
                'S6 (6,1,1)': ('6', '1', '1')})
E2 = dict(E1, **{'Phi (1,2,2)': ('1', '2', '2')})
E3 = dict(E1, **{'Sigma (15,2,2)': ('15', '2', '2')})
E4 = dict(T.CONE, **{'Delta_R (10,1,3)': ('10', '1', '3')})

say('h22_twist_identity_extra.py (recorded contrast cases, added after run 1 of h22_twist_identity.py)')
for label, content in [('E1 minimal linear arena', E1), ('E2 E1 + (1,2,2)', E2), ('E3 E1 + (15,2,2)', E3),
                       ('E4 cone + bulk (10,1,3)', E4)]:
    types = {k: ('V' if k.startswith('gauge') else 'S') for k in content}
    out = []
    for sense in ('max', 'min'):
        sep_f, x, st = T.lp_separable(content, sense=sense)
        sep_t, tn, xt = T.lp_separable_types(content, types, sense=sense)
        out.append('%s: per-field %s, per-spin %s' % (sense, 'YES' if sep_f else 'no', 'YES' if sep_t else 'no'))
    say('  %-26s %s' % (label, ' ; '.join(out)))
    # the per-spin twist vectors, to show where B-I-I sits
    tab = T.twist_table(content)
    keys = list(content.keys())
    tv = {s: (sum(tab[s][i] for i, k in enumerate(keys) if types[k] == 'V'),
              sum(tab[s][i] for i, k in enumerate(keys) if types[k] == 'S')) for s in T.SECTORS}
    say('      (t_V, t_S): ' + ' '.join('%s%s' % (T.name(s), tv[s]) for s in T.SECTORS))

with open(os.path.join(HERE, 'h22_twist_identity_extra_output.txt'), 'w', newline='\n', encoding='utf-8') as fh:
    fh.write(OUT.getvalue())
