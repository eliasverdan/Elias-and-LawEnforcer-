from pathlib import Path
r=Path('..')
s=(r/'RESULTS_2026-09-21_ps_portal_vacuum_running.md').read_text(encoding='utf-8-sig')
s=s.split('## Completed results, proof and verdict\n\n',1)[1].split('\nF1 final proof review',1)[0].rstrip()+'\n'
assert s.startswith('# Stable portal vacuum') and '## Delivery verification' not in s
(r/'PS_PORTAL_RESULTS_2026-09-21.md').write_text(s,encoding='utf-8')
print('Restored summary from clean UTF-8 source already preserved in the results note.')
