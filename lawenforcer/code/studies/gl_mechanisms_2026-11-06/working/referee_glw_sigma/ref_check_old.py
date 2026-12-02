"""Referee: check that every OLD string quoted in referee_glw_sigma.txt occurs in its target file (whitespace normalised;
for the protocol, only below the marker)."""
import re, sys, pathlib
sys.stdout.reconfigure(encoding='utf-8')
G = pathlib.Path(__file__).resolve().parents[2]
rep = ' '.join((G / 'glw' / 'GLW_REPORT.txt').read_text(encoding='utf-8').split())
pro_all = (G / 'glw' / 'GLW_PROTOCOL.txt').read_text(encoding='utf-8')
mk = '----- marker: everything above this line is frozen -----'
pro = ' '.join(pro_all[pro_all.index(mk) + len(mk):].split())
txt = (G / 'working' / 'referee_glw_sigma.txt').read_text(encoding='utf-8')
olds = re.findall(r'OLD: "(.*?)"\s*(?:NEW|$)', txt, flags=re.S)
for o in olds:
    s = ' '.join(o.split())
    where = ('report' if s in rep else '') + (' protocol(below marker)' if s in pro else '')
    print(('OK  ' if where else 'MISSING ') + f'[{where.strip()}] ' + s[:110])
print(len(olds), 'OLD strings checked')
