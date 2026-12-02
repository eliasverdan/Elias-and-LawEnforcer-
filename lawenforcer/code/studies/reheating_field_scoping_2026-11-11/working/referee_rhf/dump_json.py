# Referee RHF: print the structure and the small entries of the stored GL-JN records (read-only).
import sys, json, os
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, '..', '..', '..', 'gl_joint_nt_2026-11-10', 'gljn', 'out'))


def show(o, pre='', depth=0, maxd=6):
    if isinstance(o, dict):
        for k, v in o.items():
            if isinstance(v, (dict, list)) and depth < maxd:
                if isinstance(v, list) and (len(v) == 0 or not isinstance(v[0], (dict, list))):
                    s = repr(v)
                    print(pre + str(k) + ' = ' + (s if len(s) < 400 else s[:400] + ' ...[%d]' % len(v)))
                else:
                    print(pre + str(k) + ':  (%s, len %d)' % (type(v).__name__, len(v)))
                    show(v, pre + '   ', depth + 1, maxd)
            else:
                s = repr(v)
                print(pre + str(k) + ' = ' + (s if len(s) < 400 else s[:400] + ' ...'))
    elif isinstance(o, list):
        for i, v in enumerate(o[:6]):
            if isinstance(v, (dict, list)):
                print(pre + '[%d]:' % i)
                show(v, pre + '   ', depth + 1, maxd)
            else:
                print(pre + '[%d] = %r' % (i, v))
        if len(o) > 6:
            print(pre + '... (%d items)' % len(o))


for n in sys.argv[1:]:
    print('#' * 30, n)
    with open(os.path.join(OUT, n)) as f:
        show(json.load(f))
