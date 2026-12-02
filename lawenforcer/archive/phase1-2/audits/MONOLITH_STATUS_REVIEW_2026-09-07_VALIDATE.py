"""Verify manuscript synchronization without rerunning historical science suites."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,re,subprocess,sys

ROOT=Path(__file__).resolve().parent.parent
AUD=ROOT/'audits'
DEST=AUD/'MONOLITH_STATUS_REVIEW_2026-09-07_VALIDATION.json'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    build=json.loads((ROOT/'paper/MONOLITH_BUILD_2026-09-07.json').read_text())
    assert sha(ROOT/build['working_source'])==build['source_sha256']
    assert sha(ROOT/build['working_pdf'])==build['pdf_sha256']
    assert sha(ROOT/build['delivery_mirror'])==build['pdf_sha256']
    assert build['build_exit']==0
    assert not build['undefined_references_or_missing_glyphs']
    assert not build['outside_page_annotations']
    assert not build['old_labels_removed']
    before=json.loads((ROOT/'tmp/monolith_status_review_2026-09-07/before_hashes.json').read_text())
    historical={n:h for n,h in before.items() if n.startswith('audits/')}
    changed=[n for n,h in historical.items() if sha(ROOT/n)!=h]
    assert not changed,changed
    p=subprocess.run([sys.executable,str(ROOT/'scripts/tools/build_status.py'),'--check'],capture_output=True,text=True,encoding='utf-8')
    assert p.returncode==0,p.stdout+p.stderr
    live=['../record/README_working_repository.md','../record/STATUS_generated.md','canon/PROGRAMME_STATUS_2026-09-07.md',
          'canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md','canon/FOUNDATION_CONTRACT_v94.md',
          'canon/PREDICTIONS_LEDGER_v94.md','canon/LOGICAL_CHAIN_v94.md',
          'canon/CURRENT_STATE_LEDGER.md','scripts/tools/build_status.py',
          'paper/MONOLITH_BUILD_2026-09-07.json',build['working_source'],
          build['working_pdf'],build['delivery_mirror']]
    files=[ROOT/n for n in live]+[x for x in AUD.glob('MONOLITH*2026-09-07*') if x.is_file() and x!=DEST]
    # New report/status links are checked; archived links in historical ledgers
    # are not reinterpreted as current downloadable artifacts.
    review_md=[x for x in files if x.suffix=='.md' and (x.parent==AUD or x.name=='PROGRAMME_STATUS_2026-09-07.md')]
    checked=0;missing=[];control=[]
    for f in review_md:
        text=f.read_text(encoding='utf-8')
        control.extend(str(f) for c in text if ord(c)<32 and c not in '\r\n\t')
        for token in re.findall(r'\]\(([^)]+)\)',text):
            token=token.strip('<>').split('#')[0]
            if not token or token.startswith(('http:','https:','mailto:')):continue
            token=re.sub(r':\d+$','',token)
            if token.startswith('/D:/'):token=token[1:]
            target=f.parent/token
            checked+=1
            if not target.exists() and target.resolve()!=DEST.resolve():missing.append((str(f),token))
    assert not missing,missing
    assert not control,control
    source=(ROOT/build['working_source']).read_text(encoding='utf-8')
    assert r'\label{sec:construction-status}' in source
    assert r'\zeta_{G,\tau}' in source
    assert 'No QCD axion & none' not in source
    assert 'Physical content} & \\textbf{Status} & \\textbf{Params}' not in source
    assert '3\\times\\mathbf{16}' in source
    hashes={str(x.relative_to(ROOT)).replace('\\','/'):sha(x) for x in sorted(set(files))}
    result={'status':'PASS_MANUSCRIPT_SYNCHRONIZATION',
            'generated_at':datetime.now(timezone.utc).isoformat(),
            'scope':'Document/source/PDF synchronization and recorded review; not a universal scientific or physical-completion certificate.',
            'build':build,'status_generator_check':p.stdout.strip(),
            'verified_new_report_links':checked,'missing_links':missing,
            'prior_dated_audit_files_verified_unchanged':len(historical),
            'prior_dated_audit_files_changed':changed,'historical_hashes':historical,
            'hashes':hashes,'gate_frontier':761,'new_numbered_gate_opened':False,
            'frozen_deposit_updated':False,'complete_quantum_theory_established':False,
            'total_PQ_quality_established':False,'observed_coupled_vacuum_established':False}
    DEST.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps({k:result[k] for k in ['status','verified_new_report_links','prior_dated_audit_files_verified_unchanged','status_generator_check']},indent=2))

if __name__=='__main__':main()
