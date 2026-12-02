"""Inspect the research successor and record explicit human visual acceptance.

Run after building the manuscript. --visual-reviewed records the caller's
completed image inspection; automatic text extraction is never its substitute.
"""
from pathlib import Path
import argparse
import datetime
import hashlib
import json
import re
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--visual-reviewed', action='store_true')
    args = p.parse_args()
    paper = ROOT/'paper'
    source = paper/'sm_from_lorentzian_metrics_standalone_clean.tex'
    pdf = source.with_suffix('.pdf')
    mirror = ROOT/'output/pdf'/pdf.name
    reader = PdfReader(pdf)
    texts = [page.extract_text() or '' for page in reader.pages]
    research = [i+1 for i,t in enumerate(texts) if
                ('Action ambiguity, inverse matching' in t or
                 'Exact-domain nonuniqueness.' in t or
                 'conditional inverse and two explicit degeneracies' in t or
                 'Continuation and exact gravitational tests.' in t or
                 'One actual quantum calculation and its limit.' in t)]
    start = [i+1 for i,t in enumerate(texts) if 'Exact-domain nonuniqueness.' in t][0]
    end = [i+1 for i,t in enumerate(texts) if i+1 >= start and
           'What can presently be compared with observation' in t][0]
    qa_pages = sorted(set([1,2,3,4,start-1,end+1]+list(range(start,end+1))+
                         [len(texts)-3,len(texts)-2,len(texts)-1,len(texts)]))
    log = source.with_suffix('.log').read_text(encoding='utf-8',errors='replace')
    bad = [line for line in log.splitlines() if re.search(
        r'undefined references|Citation .* undefined|Reference .* undefined|Missing character:',line)]
    overfull = [line for line in log.splitlines() if 'Overfull' in line]
    prior = json.loads((paper/'MONOLITH_CLOSURE_BUILD_2026-09-08.json').read_text())
    widths = lambda rows: [re.search(r'\(([^)]*too wide)\)',x).group(1)
                           for x in rows if re.search(r'\(([^)]*too wide)\)',x)]
    assert widths(overfull) == widths(prior['overfull_warnings']), (overfull,prior['overfull_warnings'])
    assert not bad, bad
    for name in ['RESEARCH_REVIEW_2026-09-08_ROOT_GLOBAL.md',
                 'RESEARCH_REVIEW_2026-09-08_SELECTION_MATCHING.md',
                 'RESEARCH_REVIEW_2026-09-08_GLOBAL_QUANTUM.md',
                 'RESEARCH_SELECTION_2026-09-08_INDEPENDENT_REVIEW.md']:
        assert (ROOT/'audits'/name).exists(), name
    fixed = {
        'audits/GATE761A_SYNTHETIC_VALIDATION_CARD.json':'b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65',
        'audits/GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json':'453616da00700dc44b10be256d4a9e73b8cefb906dc27d699e65b9449b6c6a85',
        'benchmarks/classical_reference/radion_messenger.py':'98e6dadb9cdc7d47a7b347c2e8453cecc5c6838832e174c8cf4cb05127c7ec3a',
        'benchmarks/classical_reference/radion_messenger_input.json':'8a5a45ae3089a63f30f3ad46c3bd1e3d5dca00e3ede1f899662be4f075468fa8',
    }
    match = json.loads((ROOT/'benchmarks/classical_reference/matching_result_2026-09-08.json').read_text())
    fixed['benchmarks/classical_reference/radion_messenger_result.json'] = match['input_sha256']['radion_messenger_result.json']
    frozen = {name:sha(ROOT/name)==expected for name,expected in fixed.items()}
    assert all(frozen.values()), frozen
    assert len(reader.pages)>=480
    annotations_outside=[]
    for n,page in enumerate(reader.pages,1):
        box = page.mediabox
        for ann in page.get('/Annots',[]):
            rect=ann.get_object().get('/Rect')
            if rect and (float(rect[0])<float(box.left)-2 or float(rect[1])<float(box.bottom)-2 or
                         float(rect[2])>float(box.right)+2 or float(rect[3])>float(box.top)+2):
                annotations_outside.append(n)
    assert not annotations_outside, annotations_outside
    qa=ROOT/'tmp/research_2026-09-08/qa'
    qa.mkdir(parents=True,exist_ok=True)
    (qa.parent/'pages.json').write_text(json.dumps({'pages':qa_pages,'research_range':[start,end]},indent=2))
    if args.visual_reviewed:
        assert all((qa/f'page-{n:03}.png').exists() for n in qa_pages)
        assert mirror.exists() and sha(pdf)==sha(mirror)
    build={
        'generated_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'build_exit':0,'build_engine':'repository Tectonic, --only-cached --keep-logs',
        'pages':len(texts),'research_section':'3.16','research_pages':[start,end],
        'source_sha256':sha(source),'pdf_sha256':sha(pdf),
        'working_source':source.relative_to(ROOT).as_posix(),
        'working_pdf':pdf.relative_to(ROOT).as_posix(),
        'delivery_mirror':mirror.relative_to(ROOT).as_posix(),
        'mirror_matches':mirror.exists() and sha(pdf)==sha(mirror),
        'undefined_references_or_missing_glyphs':bad,
        'outside_page_annotations':annotations_outside,
        'overfull_warnings':overfull,'overfull_widths_unchanged_from_closure':True,
        'visual_review_passed':args.visual_reviewed,'rendered_pages':qa_pages,
        'rendered_qa_sha256':{f.relative_to(ROOT).as_posix():sha(f) for f in qa.glob('page-*.png')},
        'prior_build_record':'paper/MONOLITH_CLOSURE_BUILD_2026-09-08.json',
        'prior_build_record_sha256':sha(paper/'MONOLITH_CLOSURE_BUILD_2026-09-08.json'),
        'scope':'Reviewed research continuation, no new gate: exact-row nonuniqueness; conditional synthetic full-tower inverse and degeneracies; strong all-grade continuation and exact gravitational tests; one mixed Gaussian loop and limited positive-bosonic microscopic obstruction. No observed vacuum, full EFT or UV completion.',
        'visual_review':'Root inspected every rendered research page individually and the table-of-contents/transition/bibliography contact sheet.' if args.visual_reviewed else 'PENDING',
        'frozen_deposit_updated':False,
    }
    (paper/'MONOLITH_RESEARCH_BUILD_2026-09-08.json').write_text(json.dumps(build,indent=2)+'\n')
    artifacts=list((ROOT/'audits').glob('RESEARCH*2026-09-08*'))
    artifacts += [ROOT/'benchmarks/classical_reference'/x for x in
                  ['matching_workbench.py','matching_registration_2026-09-08.json','matching_result_2026-09-08.json']]
    artifacts += [ROOT/'canon'/x for x in ['PROGRAMME_STATUS_2026-09-07.md',
                  'CONSTRUCTION_CORRECTIONS_2026-09-07.md','CLASSICAL_REFERENCE_MODEL_2026-09-08.md']]
    missing=[]
    for f in artifacts:
        if f.suffix != '.md':continue
        for target in re.findall(r'\]\(([^)]+)\)',f.read_text(encoding='utf-8')):
            target=target.strip('<>').split('#')[0]
            if not target or '://' in target or re.match(r'^[A-Z]:',target):continue
            resolved=(f.parent/target).resolve()
            if resolved.name=='RESEARCH_VALIDATION_2026-09-08.json':continue
            if not resolved.exists():missing.append([str(f.relative_to(ROOT)),target])
    assert not missing,missing
    validation={
        'status':'PASS_REVIEWED_AND_VISUALLY_VERIFIED' if args.visual_reviewed else 'PENDING_VISUAL_REVIEW',
        'generated_utc':build['generated_utc'],'frozen_preservation_checks':frozen,
        'missing_local_links':missing,
        'finite_evidence':{'matching_controls':11,'global_exact_identities':18,'global_negative_controls':3,
                          'quantum_exact_identities':3,'quantum_green_tower_comparisons':5},
        'reviews':{'selection':'accepted after complete matched-sector Fourier qualification',
                   'matching':'accepted in conditional synthetic scope',
                   'global':'accepted strong criterion and exact-family scopes',
                   'quantum':'accepted after positive-volume conformal tube and explicit measure/cutoff correction'},
        'new_numbered_gate':False,'release_published':False,
        'build_record':'paper/MONOLITH_RESEARCH_BUILD_2026-09-08.json',
        'artifact_sha256':{f.relative_to(ROOT).as_posix():sha(f) for f in artifacts
                           if f.is_file() and f.name != 'RESEARCH_VALIDATION_2026-09-08.json'},
        'historical_record_sha256':{x:sha(ROOT/x) for x in
            ['paper/MONOLITH_CLOSURE_BUILD_2026-09-08.json','audits/FOUNDATION_CLOSURE_2026-09-08_VALIDATION.json',
             'benchmarks/classical_reference/README.md','output/pdf/classical_reference_radion_benchmark.pdf']},
    }
    (ROOT/'audits/RESEARCH_VALIDATION_2026-09-08.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps({'status':validation['status'],'pages':len(texts),'research_range':[start,end],
                      'qa_pages':qa_pages,'prior_overfull_widths_retained':len(overfull),
                      'frozen_checks':frozen},indent=2))


if __name__=='__main__':main()
