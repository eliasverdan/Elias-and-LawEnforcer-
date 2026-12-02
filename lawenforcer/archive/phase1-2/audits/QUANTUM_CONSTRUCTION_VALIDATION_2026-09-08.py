"""Validate the interacting-quantum pass and preserve all earlier records."""
from pathlib import Path
import argparse, datetime, hashlib, json, re
from pypdf import PdfReader
ROOT=Path(__file__).resolve().parents[1]
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--visual-reviewed',action='store_true')
    args=parser.parse_args()
    paper=ROOT/'paper'
    source=paper/'sm_from_lorentzian_metrics_standalone_clean.tex'
    pdf=source.with_suffix('.pdf'); mirror=ROOT/'output/pdf'/pdf.name
    reader=PdfReader(pdf); texts=[p.extract_text() or '' for p in reader.pages]
    start=next(i+1 for i,t in enumerate(texts) if 'An actual reference BV complex and physical covariance.' in t)
    end=next(i+1 for i,t in enumerate(texts) if i+1>=start and 'What can presently be compared with observation' in t)
    pages=sorted(set([1,2,3,4,start-1,end+1]+list(range(start,end+1))+list(range(len(texts)-3,len(texts)+1))))
    qa=ROOT/'tmp/quantum_construction_2026-09-08/qa';qa.mkdir(parents=True,exist_ok=True)
    (qa.parent/'pages.json').write_text(json.dumps({'pages':pages,'section_range':[start,end]},indent=2))
    oldbuildpath=paper/'MONOLITH_REQUIREMENTS_COMPLETION_BUILD_2026-09-08.json'
    oldbuild=json.loads(oldbuildpath.read_text())
    log=source.with_suffix('.log').read_text(encoding='utf-8',errors='replace')
    bad=[line for line in log.splitlines() if re.search(r'undefined references|Citation .* undefined|Reference .* undefined|Missing character:',line)]
    assert not bad,bad
    over=[line for line in log.splitlines() if 'Overfull' in line]
    widths=lambda rows:[re.search(r'\(([^)]*too wide)\)',line).group(1) for line in rows]
    assert widths(over)==widths(oldbuild['overfull_warnings'])
    priorpath=ROOT/'audits/REQUIREMENTS_COMPLETION_VALIDATION_2026-09-08.json'
    prior=json.loads(priorpath.read_text())
    historical={k:sha(ROOT/k)==v for k,v in prior['artifact_sha256'].items() if not k.startswith('canon/')}
    assert all(historical.values()),historical
    photon=json.loads((ROOT/'audits/PHOTON_MATCHING_VALIDATION_2026-09-08.json').read_text())
    photon_preserved={k:sha(ROOT/k)==v for k,v in photon['artifact_sha256'].items() if not k.startswith('canon/')}
    assert all(photon_preserved.values())
    older=json.loads((ROOT/'audits/PHYSICAL_QUANTUM_NEXT_VALIDATION_2026-09-08.json').read_text())
    older_preserved={k:sha(ROOT/k)==v for k,v in older['artifact_sha256'].items() if not k.startswith('canon/')}
    assert all(older_preserved.values())
    research=json.loads((ROOT/'audits/RESEARCH_VALIDATION_2026-09-08.json').read_text())
    original={k:sha(ROOT/k)==v for k,v in research['historical_record_sha256'].items()}
    assert all(original.values())
    fixed={
      'audits/GATE761A_SYNTHETIC_VALIDATION_CARD.json':'b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65',
      'audits/GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json':'453616da00700dc44b10be256d4a9e73b8cefb906dc27d699e65b9449b6c6a85',
      'benchmarks/classical_reference/radion_messenger.py':'98e6dadb9cdc7d47a7b347c2e8453cecc5c6838832e174c8cf4cb05127c7ec3a',
      'benchmarks/classical_reference/radion_messenger_input.json':'8a5a45ae3089a63f30f3ad46c3bd1e3d5dca00e3ede1f899662be4f075468fa8'}
    match=json.loads((ROOT/'benchmarks/classical_reference/matching_result_2026-09-08.json').read_text())
    fixed['benchmarks/classical_reference/radion_messenger_result.json']=match['input_sha256']['radion_messenger_result.json']
    frozen={k:sha(ROOT/k)==v for k,v in fixed.items()}
    assert all(frozen.values())
    outside=[]
    for n,page in enumerate(reader.pages,1):
        box=page.mediabox
        for ann in page.get('/Annots',[]):
            rect=ann.get_object().get('/Rect')
            if rect and (float(rect[0])<float(box.left)-2 or float(rect[1])<float(box.bottom)-2 or float(rect[2])>float(box.right)+2 or float(rect[3])>float(box.top)+2):
                outside.append(n)
    assert not outside,outside
    stems=['INTERACTING_REGULATOR_CONSTRUCTION','COUPLED_QUANTUM_VACUUM','COUPLED_SCALAR_CASIMIR','UV_CONTINUUM_CONSTRUCTION']
    reviewnames=[s+'_2026-09-08_REVIEW.md' for s in stems]
    assert all((ROOT/'audits'/n).exists() for n in reviewnames)
    resultnames=[stem+'_2026-09-08'+suffix+'.json'
                 for stem in stems for suffix in ['_RESULT','_REVIEW_RESULT']]
    evidence={}
    for name in resultnames:
        data=json.loads((ROOT/'audits'/name).read_text())
        checkkey=next(k for k in ['checks','exact_and_numeric_controls','controls'] if k in data)
        checks=data[checkkey]
        assert isinstance(checks,dict) and all(v is True for v in checks.values()),(name,checks)
        evidence[name]={'controls':len(checks),'sha256':sha(ROOT/'audits'/name)}
        for key in ['input_sha256','hashes']:
            for target,digest in data.get(key,{}).items():
                assert sha(ROOT/'audits'/target)==digest,(name,target)
    if args.visual_reviewed:
        assert all((qa/f'page-{n:03}.png').exists() for n in pages)
        assert mirror.exists() and sha(pdf)==sha(mirror)
    build={
      'generated_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
      'build_exit':0,'build_engine':'repository Tectonic --only-cached --keep-logs',
      'pages':len(texts),'section':'3.20','section_pages':[start,end],
      'source_sha256':sha(source),'pdf_sha256':sha(pdf),
      'working_source':source.relative_to(ROOT).as_posix(),
      'working_pdf':pdf.relative_to(ROOT).as_posix(),
      'delivery_mirror':mirror.relative_to(ROOT).as_posix(),
      'mirror_matches':mirror.exists() and sha(pdf)==sha(mirror),
      'undefined_references_or_missing_glyphs':bad,'outside_page_annotations':outside,
      'overfull_warnings':over,'overfull_widths_unchanged_from_prior':True,
      'prior_build_record':oldbuildpath.relative_to(ROOT).as_posix(),
      'prior_build_record_sha256':sha(oldbuildpath),
      'visual_review_passed':args.visual_reviewed,'rendered_pages':pages,
      'visual_review':'Root inspected every new section page, transitions, TOC and bibliography renders.' if args.visual_reviewed else 'PENDING',
      'rendered_qa_sha256':{p.relative_to(ROOT).as_posix():sha(p) for p in qa.glob('page-*.png')},
      'scope':'Stationary gauge BV homotopy and scalar counterterm; complete primitive EW selector tadpole; coupled real-Q/radion spatial stress; fixed-graph occupation continuum and common-Fock/core obstruction. No full interacting quantum or UV closure.',
      'frozen_deposit_updated':False}
    buildpath=paper/'MONOLITH_QUANTUM_CONSTRUCTION_BUILD_2026-09-08.json'
    buildpath.write_text(json.dumps(build,indent=2)+'\n')
    artifacts=[]
    for prefix in ['INTERACTING_REGULATOR_CONSTRUCTION','COUPLED_QUANTUM_VACUUM','COUPLED_SCALAR_CASIMIR','UV_CONTINUUM_CONSTRUCTION','QUANTUM_CONSTRUCTION']:
        artifacts.extend((ROOT/'audits').glob(prefix+'*2026-09-08*'))
    artifacts += [ROOT/'canon'/n for n in ['PROGRAMME_STATUS_2026-09-07.md','CONSTRUCTION_CORRECTIONS_2026-09-07.md','CLASSICAL_REFERENCE_MODEL_2026-09-08.md']]
    output=ROOT/'audits/QUANTUM_CONSTRUCTION_VALIDATION_2026-09-08.json'
    missing=[]
    for path in artifacts:
        if path.suffix!='.md':continue
        for target in re.findall(r'\]\(([^)]+)\)',path.read_text(encoding='utf-8')):
            target=target.strip('<>').split('#')[0]
            if not target or '://' in target or re.match(r'^[A-Z]:',target):continue
            resolved=(path.parent/target).resolve()
            if resolved!=output and not resolved.exists():missing.append([path.name,target])
    assert not missing,missing
    result={
      'status':'PASS_REVIEWED_AND_VISUALLY_VERIFIED' if args.visual_reviewed else 'PENDING_VISUAL_REVIEW',
      'generated_utc':build['generated_utc'],
      'frozen_preservation_checks':frozen,'prior_requirements_artifact_preservation_checks':historical,'prior_photon_artifact_preservation_checks':photon_preserved,
      'earlier_followup_preservation_checks':older_preserved,'historical_preservation_checks':original,
      'missing_local_links':missing,'independent_reviews':reviewnames,'finite_evidence':evidence,
      'new_numbered_gate':False,'release_published':False,
      'build_record':buildpath.relative_to(ROOT).as_posix(),
      'artifact_sha256':{p.relative_to(ROOT).as_posix():sha(p) for p in artifacts if p.is_file() and p!=output},
      'prior_validation_sha256':sha(priorpath)}
    output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':result['status'],'pages':len(texts),'section_pages':[start,end],'qa_pages':pages,'frozen_and_history_preserved':True},indent=2))
if __name__=='__main__':main()
