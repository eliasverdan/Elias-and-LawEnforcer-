"""Validate the reviewed photon successor and explicitly record visual inspection."""
from pathlib import Path
import argparse,datetime,hashlib,json,re
from pypdf import PdfReader
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--visual-reviewed',action='store_true')
    args=parser.parse_args()
    paper=ROOT/'paper';source=paper/'sm_from_lorentzian_metrics_standalone_clean.tex'
    pdf=source.with_suffix('.pdf');mirror=ROOT/'output/pdf'/pdf.name
    reader=PdfReader(pdf);texts=[p.extract_text() or '' for p in reader.pages]
    start=next(i+1 for i,t in enumerate(texts) if 'Actual charged spectra and a finite photon response.' in t.replace('ﬁ','fi'))
    end=next(i+1 for i,t in enumerate(texts) if i+1>=start and 'What can presently be compared with observation' in t)
    pages=sorted(set([1,2,3,4,start-1,end+1]+list(range(start,end+1))+list(range(len(texts)-3,len(texts)+1))))
    qa=ROOT/'tmp/photon_matching_2026-09-08/qa';qa.mkdir(parents=True,exist_ok=True)
    (qa.parent/'pages.json').write_text(json.dumps({'pages':pages,'section_range':[start,end]},indent=2))
    log=source.with_suffix('.log').read_text(encoding='utf-8',errors='replace')
    bad=[x for x in log.splitlines() if re.search(r'undefined references|Citation .* undefined|Reference .* undefined|Missing character:',x)]
    assert not bad,bad
    over=[x for x in log.splitlines() if 'Overfull' in x]
    oldpath=paper/'MONOLITH_PHYSICAL_QUANTUM_NEXT_BUILD_2026-09-08.json'
    old=json.loads(oldpath.read_text())
    widths=lambda rows:[re.search(r'\(([^)]*too wide)\)',x).group(1) for x in rows]
    assert widths(over)==widths(old['overfull_warnings'])
    fixed={
        'audits/GATE761A_SYNTHETIC_VALIDATION_CARD.json':'b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65',
        'audits/GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json':'453616da00700dc44b10be256d4a9e73b8cefb906dc27d699e65b9449b6c6a85',
        'benchmarks/classical_reference/radion_messenger.py':'98e6dadb9cdc7d47a7b347c2e8453cecc5c6838832e174c8cf4cb05127c7ec3a',
        'benchmarks/classical_reference/radion_messenger_input.json':'8a5a45ae3089a63f30f3ad46c3bd1e3d5dca00e3ede1f899662be4f075468fa8'}
    match=json.loads((ROOT/'benchmarks/classical_reference/matching_result_2026-09-08.json').read_text())
    fixed['benchmarks/classical_reference/radion_messenger_result.json']=match['input_sha256']['radion_messenger_result.json']
    frozen={k:sha(ROOT/k)==v for k,v in fixed.items()};assert all(frozen.values())
    prior=json.loads((ROOT/'audits/PHYSICAL_QUANTUM_NEXT_VALIDATION_2026-09-08.json').read_text())
    historic={k:sha(ROOT/k)==v for k,v in prior['artifact_sha256'].items() if not k.startswith('canon/')}
    assert all(historic.values()),historic
    oldresearch=json.loads((ROOT/'audits/RESEARCH_VALIDATION_2026-09-08.json').read_text())
    preserved={k:sha(ROOT/k)==v for k,v in oldresearch['historical_record_sha256'].items()}
    assert all(preserved.values())
    outside=[]
    for n,p in enumerate(reader.pages,1):
        b=p.mediabox
        for a in p.get('/Annots',[]):
            r=a.get_object().get('/Rect')
            if r and (float(r[0])<float(b.left)-2 or float(r[1])<float(b.bottom)-2 or float(r[2])>float(b.right)+2 or float(r[3])>float(b.top)+2):outside.append(n)
    assert not outside,outside
    reviewnames=[f'PHOTON_{name}_MATCHING_2026-09-08_REVIEW.md' for name in ['GAUGE','FERMION','VACUUM']]
    assert all((ROOT/'audits'/n).exists() for n in reviewnames)
    g=json.loads((ROOT/'audits/PHOTON_GAUGE_MATCHING_2026-09-08_RESULT.json').read_text())
    f=json.loads((ROOT/'audits/PHOTON_FERMION_MATCHING_2026-09-08_RESULT.json').read_text())
    v=json.loads((ROOT/'audits/PHOTON_VACUUM_MATCHING_2026-09-08_RESULT.json').read_text())
    assert all(g['checks'].values()) and all(f['checks'].values()) and all(v['exact_and_numeric_controls'].values())
    assembly=json.loads((ROOT/'audits/PHOTON_MATCHING_ASSEMBLY_2026-09-08.json').read_text())
    assert len(assembly['momentum_curve'])==4
    assert all(sha(ROOT/'audits'/n)==s for n,s in assembly['input_sha256'].items())
    if args.visual_reviewed:
        assert all((qa/f'page-{n:03}.png').exists() for n in pages)
        assert mirror.exists() and sha(pdf)==sha(mirror)
    build={'generated_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'build_exit':0,'build_engine':'repository Tectonic --only-cached --keep-logs',
        'pages':len(texts),'section':'3.18','section_pages':[start,end],
        'source_sha256':sha(source),'pdf_sha256':sha(pdf),
        'working_source':source.relative_to(ROOT).as_posix(),'working_pdf':pdf.relative_to(ROOT).as_posix(),
        'delivery_mirror':mirror.relative_to(ROOT).as_posix(),'mirror_matches':mirror.exists() and sha(pdf)==sha(mirror),
        'undefined_references_or_missing_glyphs':bad,'outside_page_annotations':outside,
        'overfull_warnings':over,'overfull_widths_unchanged_from_prior':True,
        'prior_build_record':oldpath.relative_to(ROOT).as_posix(),'prior_build_record_sha256':sha(oldpath),
        'visual_review_passed':args.visual_reviewed,'rendered_pages':pages,
        'visual_review':'Root inspected all new section pages and the TOC/transition/bibliography contact sheet.' if args.visual_reviewed else 'PENDING',
        'rendered_qa_sha256':{p.relative_to(ROOT).as_posix():sha(p) for p in qa.glob('page-*.png')},
        'scope':'Full-tower minimally charged one-loop subtracted photon response; v2 physical continuation verification; finite messenger graph-winding tadpole and torus pressure; absolute matching and full quantum vacuum remain open.',
        'frozen_deposit_updated':False}
    buildpath=paper/'MONOLITH_PHOTON_MATCHING_BUILD_2026-09-08.json'
    buildpath.write_text(json.dumps(build,indent=2)+'\n')
    artifacts=list((ROOT/'audits').glob('PHOTON*2026-09-08*'))
    artifacts+=[ROOT/'canon'/n for n in ['PROGRAMME_STATUS_2026-09-07.md','CONSTRUCTION_CORRECTIONS_2026-09-07.md','CLASSICAL_REFERENCE_MODEL_2026-09-08.md']]
    output=ROOT/'audits/PHOTON_MATCHING_VALIDATION_2026-09-08.json';missing=[]
    for p in artifacts:
        if p.suffix!='.md':continue
        for target in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8')):
            target=target.strip('<>').split('#')[0]
            if not target or '://' in target or re.match(r'^[A-Z]:',target):continue
            resolved=(p.parent/target).resolve()
            if resolved!=output and not resolved.exists():missing.append([p.name,target])
    assert not missing,missing
    validation={'status':'PASS_REVIEWED_AND_VISUALLY_VERIFIED' if args.visual_reviewed else 'PENDING_VISUAL_REVIEW',
        'generated_utc':build['generated_utc'],'frozen_preservation_checks':frozen,
        'prior_followup_artifact_preservation_checks':historic,'historical_preservation_checks':preserved,
        'missing_local_links':missing,'independent_reviews':reviewnames,
        'finite_evidence':{'gauge_author_controls':len(g['checks']),'gauge_independent_controls':26,'fermion_controls':len(f['checks']),'vacuum_controls':len(v['exact_and_numeric_controls'])},
        'new_numbered_gate':False,'release_published':False,'build_record':buildpath.relative_to(ROOT).as_posix(),
        'artifact_sha256':{p.relative_to(ROOT).as_posix():sha(p) for p in artifacts if p.is_file() and p!=output},
        'prior_followup_validation_sha256':sha(ROOT/'audits/PHYSICAL_QUANTUM_NEXT_VALIDATION_2026-09-08.json')}
    output.write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps({'status':validation['status'],'pages':len(texts),'range':[start,end],'qa_pages':pages,'frozen_and_history_preserved':True},indent=2))
if __name__=='__main__':main()
