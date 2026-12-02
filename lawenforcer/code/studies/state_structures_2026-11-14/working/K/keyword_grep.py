"""Agent K, part (D): which state-setting keywords occur in the record?

Scans (case-insensitive regex, line by line):
  PRIMARY   = spectral_route_2026-09/** (text files) + big_paper/big.tex,
              EXCLUDING spectral_route_2026-09/notes/state_structures_2026-11-14/ (this round's own folder, whose
              BRIEF.txt names most of the keywords and would make every one of them look present).
  SECONDARY = current papers and entry files outside spectral_route (for information only): restatement_paper,
              crux_paper, gauge_metric_paper, short_paper_2026-11, standalone_papers, context, START_HERE.md,
              STATUS.md, PAPERS.md, PAPER_PLAN.md.
Prose = .md .txt .tex .bib. Code and data (.py .json .csv .log, ~550 MB) are not scanned. Files under a "/lit/" folder or
named *_raw.txt are downloaded paper texts: their hits are counted apart ("lit-dump"), not as record prose.
Output: keyword_grep_output.txt beside this script.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os, re, sys, io, bisect

ROOT = str(_REPO)
SR = os.path.join(ROOT, "code")
EXCL = os.path.normpath(os.path.join(SR, "studies/state_structures_2026-11-14"))
PROSE = {".md", ".txt", ".tex", ".bib"}
CODE = set()  # code/data files (.py .json .csv .log, ~550 MB) are NOT scanned

SECONDARY_DIRS = ["archive/papers/restatement_paper", "archive/papers/crux_paper", "papers/S1_gauge_metric", "papers/SHORT_what_metrics_select",
                  "standalone_papers", "context"]
SECONDARY_FILES = ["archive/record/START_HERE.md", "archive/record/STATUS_generated.md", "archive/record/PAPERS.md", "archive/record/PAPER_PLAN.md"]

# (label, regex). Grouped as in the brief's families; extras added by Agent K.
KW = [
 # (b) quantum states and state selection
 ("KMS", r"\bKMS\b"),
 ("modular flow/theory/Hamiltonian", r"modular (flow|theory|hamiltonian|operator|automorphism|conjugation)"),
 ("Tomita / Takesaki", r"tomita|takesaki"),
 ("Hadamard (state/condition)", r"hadamard"),
 ("Bunch-Davies", r"bunch[-–— ]davies"),
 ("no-boundary", r"no[-–— ]boundary"),
 ("Hartle-Hawking", r"hartle[-–— ]hawking"),
 ("tunnelling wavefunction / Vilenkin", r"tunnel+ing (wave|weight|proposal|boundary)|vilenkin"),
 ("Kontsevich-Segal", r"kontsevich"),
 ("allowable (complex) metrics", r"allowable (complex )?metric"),
 ("complex metrics", r"complex(ified)? metric"),
 ("reflection positivity", r"reflection[-–— ]positiv"),
 ("Osterwalder-Schrader", r"osterwalder"),
 ("Lorentzian path integral", r"lorentzian path[-–— ]integral"),
 ("Picard-Lefschetz / thimbles", r"picard[-–— ]lefschetz|lefschetz thimble|thimble"),
 ("conformal-factor problem / GHP contour", r"conformal[-–— ]factor problem|conformal[-–— ]mode problem|gibbons[-–— ]hawking[-–— ]perry"),
 ("Wheeler-DeWitt", r"wheeler[-–— ]de ?witt|\bWdW\b"),
 ("minisuperspace", r"minisuperspace"),
 ("problem of time / Page-Wootters", r"problem of time|page[-–— ]wootters"),
 ("Unruh", r"\bunruh"),
 ("Sorkin-Johnston state", r"sorkin[-–— ]johnston"),
 ("microlocal / wavefront set", r"microlocal|wave ?front set"),
 ("positive frequency", r"positive[-–— ]frequency"),
 ("quasi-free state", r"quasi[-–— ]free"),
 ("GNS / Gelfand-Naimark", r"\bGNS\b|gelfand[-–— ]naimark"),
 ("von Neumann algebra / type III", r"von neumann algebra|type[-–— ]III factor|type III_1"),
 ("pure state (NCG/QM sense)", r"pure state"),
 ("spectral distance / Connes distance", r"spectral distance|connes('s)? distance"),
 # superselection, algebraic QFT
 ("superselection", r"superselect"),
 ("DHR / Doplicher-Haag-Roberts", r"\bDHR\b|doplicher"),
 ("Haag-Kastler / AQFT", r"haag[-–— ]kastler|algebraic quantum field|\bAQFT\b"),
 ("Elitzur", r"elitzur"),
 ("Frohlich-Morchio-Strocchi", r"morchio|fr[oö]hlich"),
 # (c) global and anomaly constraints
 ("anomaly matching", r"anomaly[-–— ]matching"),
 ("'t Hooft anomaly", r"'?t hooft anomal"),
 ("generalized symmetry", r"generali[sz]ed (global )?symmetr"),
 ("higher-form symmetry", r"higher[-–— ]form|one-form symmetr|1-form symmetr|2-form symmetr"),
 ("non-invertible symmetry", r"non-?invertible"),
 ("cobordism", r"cobordism|bordism"),
 ("theta vacua", r"theta[-–— ]vacu|θ[-–— ]vacu"),
 ("Dai-Freed", r"dai[-–— ]freed"),
 ("global / Witten SU(2) anomaly", r"witten anomaly|global anomal|su\(2\) anomal"),
 ("anomaly inflow / Callan-Harvey", r"anomaly inflow|callan[-–— ]harvey"),
 ("swampland", r"swampland"),
 ("weak gravity conjecture", r"weak[-–— ]gravity"),
 ("no global symmetries / completeness", r"no global symmetr|completeness hypothesis"),
 ("Vafa-Witten / persistent mass", r"vafa[-–— ]witten|persistent mass"),
 ("centre/center symmetry, Polyakov loop", r"cent(er|re) symmetr|polyakov loop"),
 # (d) stability and moduli
 ("Kempf-Ness", r"kempf"),
 ("GIT (geometric invariant theory; acronym checked case-sensitively apart)", r"geometric invariant theory|git quotient"),
 ("moment map", r"moment[-–— ]map"),
 ("K-stability", r"\bk-stab|k-polystab|k-semistab"),
 ("Bridgeland", r"bridgeland"),
 ("stability condition", r"stability condition"),
 ("polystable", r"polystab"),
 ("Hilbert-Mumford", r"hilbert[-–— ]mumford"),
 ("Kirwan", r"kirwan"),
 ("Hermitian-Yang-Mills / Donaldson-Uhlenbeck-Yau / Narasimhan-Seshadri", r"hermitian[-–— ]yang[-–— ]mills|uhlenbeck|narasimhan"),
 ("Kahler-Einstein / Calabi", r"k[aä]hler[-–— ]einstein|calabi[-–— ]yau|\bcalabi\b"),
 ("Morse theory/index", r"\bmorse\b"),
 ("Michel (isotropy)", r"michel"),
 ("coadjoint orbit", r"coadjoint"),
 ("Kostant (convexity)", r"kostant"),
 ("majorization", r"majori[sz]"),
 # (e) index theory
 ("APS / Atiyah-Patodi-Singer", r"\bAPS\b|atiyah[-–— ]patodi"),
 ("eta invariant", r"eta[-–— ]invariant|η[-–— ]invariant|eta and h invariant"),
 ("spectral flow", r"spectral flow"),
 ("Atiyah-Singer", r"atiyah[-–— ]singer"),
 ("index theorem", r"index theorem"),
 ("Lorentzian index (Bar-Strohmaier)", r"strohmaier|lorentzian index"),
 ("Jackiw-Rebbi / fractionalization", r"jackiw|fractionali[sz]ation|fractional fermion number"),
 # (a) geometry of the fibre and harmonic analysis
 ("Satake (compactification)", r"satake"),
 ("Furstenberg boundary", r"furstenberg"),
 ("boundary at infinity / ideal / Tits", r"boundary at infinity|ideal boundary|visual boundary|tits (boundary|building)"),
 ("Busemann", r"busemann"),
 ("horosphere / horocycle", r"horospher|horocycl"),
 ("Iwasawa", r"iwasawa"),
 ("spherical function / vector", r"spherical (function|vector)"),
 ("Harish-Chandra", r"harish"),
 ("Plancherel", r"plancherel"),
 ("Gelfand pair", r"gelfand pair|gel'fand pair"),
 ("principal / discrete series", r"principal series|discrete series|complementary series"),
 ("Clifford-Klein form", r"clifford[-–— ]klein"),
 ("conformal compactification", r"conformal(ly)? compactif"),
 ("projective structure", r"projective structure"),
 ("Cartan / parabolic geometry, tractor", r"parabolic geometr|cartan geometr|tractor"),
 ("twistor", r"twistor"),
 ("null infinity / BMS / asymptotic symmetry", r"null infinity|\bBMS\b|asymptotic symmetr"),
 ("celestial holography", r"celestial"),
 ("edge modes", r"edge mode"),
 ("totally geodesic / maximal flat", r"totally geodesic|maximal flat"),
 ("harmonic map", r"harmonic map"),
 ("Howe duality / theta correspondence / metaplectic", r"howe dual|theta correspondence|metaplectic|oscillator representation"),
 ("automorphic / Langlands / Hecke", r"automorphic|langlands|hecke"),
 ("arithmetic lattice / quotient", r"arithmetic (quotient|subgroup|lattice|group)"),
 # Krein, PT
 ("majorant", r"majorant"),
 ("Krein", r"krein"),
 ("PT-symmetric / pseudo-Hermitian", r"pt[-–— ]symmetr|pseudo[-–— ]hermit"),
 # (f) cosmology
 ("attractor", r"attractor"),
 ("alpha-attractor", r"alpha[-–— ]attractor|α[-–— ]attractor"),
 ("measure problem", r"measure problem"),
 ("eternal inflation", r"eternal inflation"),
 ("landscape", r"landscape"),
 ("anthropic", r"anthropic"),
 ("Boltzmann brain", r"boltzmann brain"),
 ("Coleman-De Luccia / Hawking-Moss", r"coleman[-–— ]de ?luccia|hawking[-–— ]moss"),
 ("stochastic inflation", r"stochastic inflation"),
 ("Kibble", r"kibble"),
 ("Weyl curvature hypothesis / past hypothesis", r"weyl curvature hypothesis|past hypothesis"),
 ("CPT-symmetric universe / Boyle-Turok", r"cpt[-–— ]symmetric universe|turok"),
 ("relaxion", r"relaxion"),
 ("cosmological natural selection", r"natural selection"),
 ("multiple-point principle", r"multiple[-–— ]point"),
 # (g) information theory
 ("holography", r"holograph"),
 ("code subspace", r"code subspace"),
 ("quantum error correction", r"error[-–— ]correct"),
 ("complexity (any)", r"complexity"),
 ("holographic/circuit/Krylov complexity", r"holographic complexity|circuit complexity|krylov"),
 ("quantum reference frame", r"quantum reference frame"),
 ("Born rule", r"born rule"),
 ("decoherence", r"decoheren"),
 ("einselection", r"einselect"),
 ("pointer states", r"pointer state"),
 ("quantum Darwinism", r"quantum darwinism"),
 ("entanglement entropy", r"entanglement entropy"),
 ("Ryu-Takayanagi / quantum extremal surface / islands", r"ryu[-–— ]takayanagi|quantum extremal|entanglement island"),
 ("relative entropy", r"relative entropy"),
 ("Fisher information / Bures / Fubini-Study", r"fisher (information|metric)|\bbures\b|fubini[-–— ]study"),
 ("Renyi / Tsallis", r"r[eé]nyi|tsallis"),
 ("maximum entropy / Jaynes", r"maximum[-–— ]entropy|maxent|jaynes"),
 ("Jacobson entanglement equilibrium", r"jacobson"),
 ("tensor network / MERA", r"tensor network|\bMERA\b"),
 ("typicality / ETH", r"typicality|eigenstate thermali"),
 ("Haar (measure/random)", r"\bhaar\b"),
 ("random matrix", r"random[-–— ]matrix"),
 ("Lindblad / open quantum system", r"lindblad|open quantum system"),
 ("measurement problem / Everett", r"measurement problem|everett|many[-–— ]worlds"),
 # QG approaches
 ("causal set", r"causal set"),
 ("spectral dimension", r"spectral dimension"),
 ("CDT / causal dynamical triangulation", r"\bCDT\b|causal dynamical"),
 ("loop quantum gravity / spin foam / GFT", r"loop quantum|spin ?foam|group field"),
 ("shape dynamics / Barbour", r"shape dynamics|barbour"),
 ("Horava", r"ho[rř]ava"),
 ("functional RG / Wetterich", r"functional rg|functional renormali[sz]ation|wetterich"),
 ("asymptotic safety", r"asymptotic(ally)? safe"),
 # vacuum alignment, condensates
 ("vacuum alignment / Dashen", r"vacuum alignment|dashen"),
 ("Peskin-Preskill", r"peskin"),
 ("most attractive channel", r"most attractive channel|most-attractive"),
 ("tumbling", r"tumbling"),
 ("Wilson line", r"wilson line"),
 ("Hosotani", r"hosotani"),
 ("self-adjoint extension / deficiency indices", r"self[-–— ]adjoint extension|deficiency ind"),
 ("Segre / secant variety", r"segre|secant variet"),
 ("LOCC / entanglement monotone", r"\bLOCC\b|entanglement monotone"),
 ("Bayesian", r"bayes"),
 ("Kolmogorov / description length", r"kolmogorov|description length"),
 ("crossed product / observer algebra / type II algebra", r"crossed[-–— ]product|observer algebra|type[-–— ]II(_1|_infinity)? algebra"),
 ("Liu-Marolf-Santos / LMS rule", r"marolf|\bLMS\b"),
 ("conformal rotation / covariant contour", r"conformal rotation|covariant contour"),
 ("Hertog / Lehners / Feldbrugge-Turok (Lorentzian QC)", r"hertog|lehners|feldbrugge"),
 ("KMS spelled out / Gibbs state / thermal state", r"kubo[-–— ]martin|gibbs state|thermal state"),
 ("selection rule (phrase)", r"selection rule"),
 ("complementarity / Fradkin-Shenker", r"fradkin|shenker|higgs[-–— ]confinement"),
 ("state principle / state rule (phrase)", r"state principle|state rule"),
 ("Perelomov", r"perelomov"),
 ("Hawking-Page / York / conformal boundary conditions", r"hawking[-–— ]page|york boundary|conformal boundary condition"),
 ("Euler characteristic", r"euler characteristic"),
 ("Ray-Singer / analytic torsion", r"ray[-–— ]singer|analytic torsion"),
 ("Pontryagin (class/number/space)", r"pontryagin"),
 ("bounded symmetric domain / Shilov / Bergman / Siegel", r"bounded symmetric domain|shilov|bergman|siegel (domain|upper)|hermitian symmetric"),
 ("Krein space / Pontryagin space / J-self-adjoint", r"krein space|pontryagin space|j-self-adjoint"),
 ("Cartan involution", r"cartan involution"),
 ("Kahler / symplectic / hyperkahler quotient", r"k[aä]hler quotient|symplectic quotient|hyperk[aä]hler quotient|symplectic reduction"),
 ("Duistermaat-Heckman / Atiyah-Bott / equivariant localisation", r"duistermaat|atiyah[-–— ]bott|equivariant locali"),
 ("Nash equilibrium / game theory", r"nash equilibri|game[-–— ]theor"),
 ("K-theory / Bott periodicity / Morita", r"k-theor|bott periodicity|morita"),
 ("Dixmier / Wodzicki", r"dixmier|wodzicki"),
 ("zeta-function regularisation", r"zeta[-–— ]function regulari"),
]

def iter_files(base, exclude=None):
    for dp, dn, fn in os.walk(base):
        ndp = os.path.normpath(dp)
        if exclude and (ndp == exclude or ndp.startswith(exclude + os.sep)):
            dn[:] = []
            continue
        for f in fn:
            ext = os.path.splitext(f)[1].lower()
            if ext in PROSE or ext in CODE:
                yield os.path.join(dp, f), ext

def load(path):
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            return fh.read().splitlines()
    except Exception:
        return []

NLPAT = re.compile(chr(10))

def main():
    # texts are lower-cased once per file, so the patterns are compiled lower-cased and without IGNORECASE (faster)
    pats = [(lab, re.compile(rx.lower())) for lab, rx in KW]
    prim_files = list(iter_files(SR, EXCL))
    prim_files.append((os.path.join(ROOT, "papers/BIG_complete_construction/big.tex"), ".tex"))
    sec_files = []
    for d in SECONDARY_DIRS:
        p = os.path.join(ROOT, d)
        if os.path.isdir(p):
            sec_files.extend(iter_files(p))
    for f in SECONDARY_FILES:
        p = os.path.join(ROOT, f)
        if os.path.isfile(p):
            sec_files.append((p, ".md"))
    res = {lab: {"prose": 0, "prose_files": set(), "code": 0, "first": [], "sec": 0} for lab, _ in KW}
    for path, ext in prim_files:
        if ext not in PROSE:
            continue
        try:
            text = open(path, "r", encoding="utf-8", errors="replace").read().lower()
        except Exception:
            continue
        rel = os.path.relpath(path, ROOT).replace("\\", "/")
        # downloaded literature texts (arXiv full-text dumps) are not record prose: count them apart as "lit"
        is_lit = ("/lit/" in rel) or rel.endswith("_raw.txt")
        nl = None
        for lab, pat in pats:
            m = pat.search(text)
            if not m:
                continue
            r = res[lab]
            if is_lit:
                r["code"] += len(pat.findall(text))   # "code" column now means: lines in literature dumps
                continue
            if nl is None:
                nl = [mm0.start() for mm0 in NLPAT.finditer(text)]
            r["prose_files"].add(rel)
            seen_lines = set()
            for k, mm in enumerate(pat.finditer(text)):
                if k > 2000:          # cap per file; counts are lower bounds for very frequent words
                    break
                ln = bisect.bisect_right(nl, mm.start()) + 1
                if ln in seen_lines:
                    continue
                seen_lines.add(ln)
                r["prose"] += 1
                if len(r["first"]) < 4:
                    r["first"].append(f"{rel}:{ln}")
    for path, ext in sec_files:
        if ext not in PROSE:
            continue
        try:
            text = open(path, "r", encoding="utf-8", errors="replace").read().lower()
        except Exception:
            continue
        for lab, pat in pats:
            n = len(pat.findall(text))
            if n:
                res[lab]["sec"] += n
    out = io.StringIO()
    out.write(f"files scanned: primary {len(prim_files)} (excluding {os.path.relpath(EXCL, ROOT)}), secondary {len(sec_files)}\n")
    out.write(f"keywords: {len(KW)}\n\n")
    out.write("ZERO in the primary record (record prose and literature dumps alike):\n")
    zero = [lab for lab, _ in KW if res[lab]["prose"] == 0 and res[lab]["code"] == 0]
    for lab in zero:
        out.write(f"  - {lab}   [secondary papers: {res[lab]['sec']} lines]\n")
    out.write(f"  ({len(zero)} of {len(KW)})\n\n")
    out.write("LITERATURE-DUMP ONLY (occurs only in downloaded paper texts, never in the record's own prose):\n")
    for lab, _ in KW:
        r = res[lab]
        if r["prose"] == 0 and r["code"] > 0:
            out.write(f"  - {lab}: {r['code']} lit-dump hits   [secondary: {r['sec']}]\n")
    out.write("\nRARE in prose (1-5 lines):\n")
    for lab, _ in KW:
        r = res[lab]
        if 1 <= r["prose"] <= 5:
            out.write(f"  - {lab}: {r['prose']} lines in {len(r['prose_files'])} files; {'; '.join(r['first'])}   [secondary: {r['sec']}]\n")
    out.write("\nFULL TABLE (record-prose lines / record-prose files / lit-dump hits / secondary-paper hits ; first record pointers):\n")
    for lab, _ in KW:
        r = res[lab]
        out.write(f"{lab:60s} {r['prose']:6d} {len(r['prose_files']):5d} {r['code']:6d} {r['sec']:6d} ; {'; '.join(r['first'][:3])}\n")
    txt = out.getvalue()
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "keyword_grep_output.txt"), "w", encoding="utf-8") as fh:
        fh.write(txt)
    sys.stdout.write(txt[:6000])

if __name__ == "__main__":
    main()
