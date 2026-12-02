"""Artifact audit only; no new physical calculation or changed frozen criteria."""
from pathlib import Path
import json,hashlib
root=Path('..');out=root/'results'; marker='(Results follow below; nothing above this line was edited after the run.)'
spec=[('vacuum_general_seed',20,'run2'),('vacuum_twist_and_alternatives',19,'run2'),('vacuum_full_grading_twist',8,'run1'),('vacuum_twist_closure',7,'run1')]
manifest={'date':'2026-09-21','scripts':{},'total_named_exact_checks':0}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for name,count,run in spec:
 data=json.loads((out/(name+'.json')).read_text(encoding='utf-8'))
 checks=data['checks'];assert len(checks)==count and all(v is True for v in checks.values())
 log=out/(name+'_'+run+'_output.txt');txt=log.read_text(encoding='utf-8')
 assert f'ALL {count} EXACT CHECKS PASS' in txt and 'Traceback' not in txt
 source=root/'scripts'/(name+'.py')
 manifest['scripts'][name]={'checks':count,'source_sha256':sha(source),'log':log.name,'log_sha256':sha(log),'json_sha256':sha(out/(name+'.json'))}
 manifest['total_named_exact_checks']+=count
 print(name,'PASS',count,flush=True)
assert manifest['total_named_exact_checks']==54
protocol=root/'RESULTS_2026-09-21_vacuum_priorities.md';text=protocol.read_text(encoding='utf-8')
positions=[];start=0
while True:
 i=text.find(marker,start)
 if i<0:break
 positions.append(i+len(marker));start=i+len(marker)
assert len(positions)==3
manifest['frozen_prefix_sha256_normalized_utf8']=[hashlib.sha256(text[:p].encode('utf-8')).hexdigest() for p in positions]
report=root/'VACUUM_PRIORITIES_2026-09-21.md';report_text=report.read_text(encoding='utf-8')
assert '**54 named exact checks**' in report_text
assert '2301.08346' in report_text and '2103.15643' in report_text
manifest['report_sha256']=sha(report)
manifest['scope']='No physical vacuum established; general-seed high-scale obstruction, bounded-twist tests, conditional alternatives and explicit remaining open cases.'
(out/'vacuum_priorities_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
print('TOTAL_NAMED_CHECKS',manifest['total_named_exact_checks'],flush=True)
print('FROZEN_PREFIX_HASHES',manifest['frozen_prefix_sha256_normalized_utf8'],flush=True)
print('REPORT_SHA256',manifest['report_sha256'],flush=True)
print('ARTIFACT_AUDIT_PASS',flush=True)
