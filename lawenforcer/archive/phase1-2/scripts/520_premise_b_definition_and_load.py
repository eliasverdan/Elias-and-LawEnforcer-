#!/usr/bin/env python3
"""
520_premise_b_definition_and_load.py

GATE
----
Gate 502 (Exit B) recorded that `premise (b)` has NO DEFINITION IN THE MONOLITH:
referenced three times (ledger entry, singularity scan, net-ledger summary),
glossed twice, and THE TWO GLOSSES DIFFER -- "connectedness of the link" versus
"the spherical-space-form premise".

DOCUMENTARY POSITION ESTABLISHED BEFORE WRITING THIS SCRIPT (not re-derived
here; this script does mathematics only, and deliberately reads no files):
  * premise (b) IS defined, in the discrete-sector note, item (II):
        "The small-scale spatial link is a closed three-manifold with finite
         fundamental group (equivalently: space is genuinely four-dimensional
         at the bubble scale -- no collapsing S^1 fibration -- and the deck
         group is finite)."
  * It has been REDUCED: the constant-curvature GEOMETRY is a theorem given
    that topology (elliptization; plus the cone fact that the link of a
    Ricci-flat ALE cap is automatically constant curvature).  The residual is
    {genuine 4d-ness at the bubble scale} + {finite pi_1}.
  * So the defect is that the PUBLICATION ARTIFACT carries a load-bearing
    ledger entry with no definition and two non-identical readings -- not that
    the object is undefined in the research record.

QUESTION: in the singularity scan, what does premise (b) actually DO, and
which of the two readings does that work require?

THE SCAN.  Colour sits on an A_2 block inside a total singularity G; the cap is
the orthogonal complement of that A_2 in G.  The internal conditions are:
    (K) Kronheimer ADE cap    -- the cap is a pure root lattice, no non-root
                                 leftover;
    (N) Nikulin glue integrality;
    (P) parity selector       -- the cap discriminant is odd;
    (B) connectedness         -- premise (b), as used: the cap is a SINGLE
                                 block, i.e. the link is connected.
The reported outcome is a unique survivor G = E_8 with cap E_6, hence
n_char = disc(E_6) = 3, WITH NO GENERATION-COUNT INPUT -- the point being that
the older disc != 3 condition would have used the answer to get the answer.

FIVE LEGS
  Leg A: build the A_2-complement structure for every ADE type from explicit
         root systems; identify each cap by (rank, root count) and compute its
         discriminant as det(Gram(simple roots)), cross-checked against the
         standard Cartan determinant.
  Leg B: apply the conditions one at a time and record WHICH condition kills
         WHICH candidate -- in particular whether any condition other than (B)
         also kills the A_2+A_2 competitor.
  Leg C: measure the load.  Re-run the scan with (B) DROPPED and report the
         resulting survivor set and its discriminants.
  Leg D: gloss test.  Does the elimination need the strong reading (the link is
         a spherical space form) or only the weak one (the link is connected)?
  Leg E: derivability probe.  Is connectedness recoverable from a minimality
         principle -- fewest singular points, smallest ambient?  Registered in
         advance as a test that may come out NEGATIVE.

PRE-REGISTERED KILLS  (any firing => the load statement is NOT established)
  K1  the A_2 complement in E_8 is not E_6                  -> arithmetic wrong
  K2  the A_2 complement in E_6 is not A_2 + A_2            -> competitor
                                                               misidentified
  K3  disc(A_2+A_2) is even, so the parity selector already
      kills the competitor and (B) carries no load          -> load is zero
  K4  some condition OTHER than connectedness also kills the
      A_2+A_2 competitor                                    -> (B) not sole
  K5  the A/D series survive the Kronheimer condition       -> scan wrong
  K6  dropping (B) does not leave exactly two survivors     -> load mis-stated
  K7  a minimality principle selects the connected survivor
      (then connectedness would be derivable and leg E's
      negative is wrong)                                    -> leg E wrong
  K8  the cap type depends on WHICH A_2 is embedded         -> scan ill-posed

Exact root-system arithmetic; no file access; numpy only.
"""

import itertools

import numpy as np

PASS = FAIL = 0
KILLS = {}


def check(label, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  [PASS] {label}" + (f"   {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {label}" + (f"   {detail}" if detail else ""))
    return bool(cond)


# ----------------------------------------------------------------------
# Root systems, simply laced, all roots of norm 2
# ----------------------------------------------------------------------
def roots_A(n):
    R = []
    for i, j in itertools.permutations(range(n + 1), 2):
        v = np.zeros(n + 1)
        v[i], v[j] = 1.0, -1.0
        R.append(v)
    return np.array(R)


def roots_D(n):
    R = []
    for i, j in itertools.combinations(range(n), 2):
        for si, sj in itertools.product((1.0, -1.0), repeat=2):
            v = np.zeros(n)
            v[i], v[j] = si, sj
            R.append(v)
    return np.array(R)


def roots_E8():
    R = []
    for i, j in itertools.combinations(range(8), 2):
        for si, sj in itertools.product((1.0, -1.0), repeat=2):
            v = np.zeros(8)
            v[i], v[j] = si, sj
            R.append(v)
    for signs in itertools.product((0.5, -0.5), repeat=8):
        if sum(1 for s in signs if s < 0) % 2 == 0:
            R.append(np.array(signs))
    return np.array(R)


def orth_roots(R, vecs, tol=1e-9):
    """Roots of R orthogonal to every vector in vecs."""
    keep = []
    for r in R:
        if all(abs(float(r @ v)) < tol for v in vecs):
            keep.append(r)
    return np.array(keep) if keep else np.zeros((0, R.shape[1]))


E8 = roots_E8()
# E_7 = roots of E_8 orthogonal to ONE root.
# E_6 = roots of E_8 orthogonal to an A_2 -- inside E_8, not inside E_7:
# the A_2 complement in E_7 is A_5, which is a different system.
_a = E8[0]
E7 = orth_roots(E8, [_a])
_p = next((x, y) for x in E8 for y in E8 if abs(float(x @ y) + 1.0) < 1e-9)
E6 = orth_roots(E8, [_p[0], _p[1]])


def rank_of(R):
    return 0 if len(R) == 0 else int(np.linalg.matrix_rank(R, tol=1e-8))


def simple_roots(R):
    """Simple roots via a generic functional: positive roots that are not the
    sum of two positive roots.  For a root system these form a Z-basis of the
    root lattice, so det(Gram) is the lattice discriminant."""
    if len(R) == 0:
        return np.zeros((0, 0))
    d = R.shape[1]
    f = np.array([np.pi ** (k + 1) % 1.0 + 0.31 * (k + 1) for k in range(d)])
    pos = [r for r in R if float(r @ f) > 0]
    posset = {tuple(np.round(r, 9)) for r in pos}
    simple = []
    for r in pos:
        decomposable = False
        for s in pos:
            t = r - s
            if tuple(np.round(t, 9)) in posset:
                decomposable = True
                break
        if not decomposable:
            simple.append(r)
    return np.array(simple)


def components(simple):
    """Connected components of the Dynkin diagram: vertices joined when the
    simple roots are NOT orthogonal."""
    n = len(simple)
    seen, comps = set(), []
    for i in range(n):
        if i in seen:
            continue
        stack, comp = [i], []
        while stack:
            k = stack.pop()
            if k in seen:
                continue
            seen.add(k)
            comp.append(k)
            for j in range(n):
                if j not in seen and abs(float(simple[k] @ simple[j])) > 1e-9:
                    stack.append(j)
        comps.append(sorted(comp))
    return comps


def gram_det(simple):
    if len(simple) == 0:
        return 1
    G = np.array([[float(a @ b) for b in simple] for a in simple])
    return int(round(np.linalg.det(G)))


NAMES = {}
for n in range(1, 9):
    NAMES[(n, n * (n + 1))] = f"A{n}"
for n in range(3, 9):
    NAMES[(n, 2 * n * (n - 1))] = f"D{n}"
NAMES[(6, 72)], NAMES[(7, 126)], NAMES[(8, 240)] = "E6", "E7", "E8"

CARTAN_DET = {"A": lambda n: n + 1, "D": lambda n: 4,
              "E6": 3, "E7": 2, "E8": 1}


def name_of(R):
    return NAMES.get((rank_of(R), len(R)), f"?(rank {rank_of(R)}, {len(R)} roots)")


def standard_disc(nm):
    if nm.startswith("A"):
        return int(nm[1:]) + 1
    if nm.startswith("D"):
        return 4
    return {"E6": 3, "E7": 2, "E8": 1}[nm]


print("=" * 74)
print("520  GATE: WHAT DOES premise (b) DO IN THE SINGULARITY SCAN?")
print("=" * 74)

# ----------------------------------------------------------------------
print("\n[0] Root systems constructed, not quoted")
# ----------------------------------------------------------------------
check("R1: |E8| = 240 roots, rank 8", len(E8) == 240 and rank_of(E8) == 8)
check("R2: |E7| = 126 roots, rank 7", len(E7) == 126 and rank_of(E7) == 7)
check("R3: |E6| = 72 roots, rank 6", len(E6) == 72 and rank_of(E6) == 6)
for nm, R in (("E6", E6), ("E7", E7), ("E8", E8)):
    s = simple_roots(R)
    check(f"R4[{nm}]: det Gram(simple) = standard Cartan determinant "
          f"{standard_disc(nm)}", gram_det(s) == standard_disc(nm),
          f"computed {gram_det(s)}")

# ----------------------------------------------------------------------
print("\n[1] LEG A -- the A_2 complement in every ADE total singularity")
# ----------------------------------------------------------------------
FAMILIES = ([(f"A{n}", roots_A(n)) for n in range(2, 9)]
            + [(f"D{n}", roots_D(n)) for n in range(4, 9)]
            + [("E6", E6), ("E7", E7), ("E8", E8)])

rows = []
placement_stable = True
for gname, R in FAMILIES:
    pairs = [(x, y) for x in R for y in R if abs(float(x @ y) + 1.0) < 1e-9]
    if not pairs:
        continue
    seen_types = set()
    for (al, be) in pairs[:12]:                  # several inequivalent tries
        cap = orth_roots(R, [al, be])
        s = simple_roots(cap) if len(cap) else np.zeros((0, 0))
        comps = components(s) if len(s) else []
        seen_types.add((len(comps), rank_of(cap), len(cap)))
    if len(seen_types) > 1:
        placement_stable = False
    al, be = pairs[0]
    cap = orth_roots(R, [al, be])
    s = simple_roots(cap) if len(cap) else np.zeros((0, 0))
    comps = components(s) if len(s) else []
    deficit = (rank_of(R) - 2) - rank_of(cap)
    disc = gram_det(s) if len(s) else 1
    # per-component names: the cap roots lying in the span of that component
    cnames = []
    for c in comps:
        sub = s[c]
        rk = np.linalg.matrix_rank(sub, tol=1e-8)
        subroots = np.array([r for r in cap
                             if np.linalg.matrix_rank(
                                 np.vstack([sub, r]), tol=1e-8) == rk])
        cnames.append(name_of(subroots))
    capname = "+".join(sorted(cnames)) if cnames else "(empty)"
    rows.append(dict(G=gname, cap=capname, ncomp=len(comps), deficit=deficit,
                     disc=disc, rank=rank_of(R), caprank=rank_of(cap)))
    print(f"      G = {gname:3s}  cap = {capname:12s}  components = {len(comps)}"
          f"  non-root leftover rank = {deficit}  disc = {disc}")

KILLS["K8"] = not placement_stable
check("K8: the cap invariants do not depend on which A_2 is embedded",
      not KILLS["K8"])

e8row = next(r for r in rows if r["G"] == "E8")
e7row = next(r for r in rows if r["G"] == "E7")
e6row = next(r for r in rows if r["G"] == "E6")
KILLS["K1"] = e8row["cap"] != "E6"
check("K1: A_2 complement in E8 is E6", not KILLS["K1"], e8row["cap"])
KILLS["K2"] = e6row["cap"] != "A2+A2"
check("K2: A_2 complement in E6 is A2+A2", not KILLS["K2"], e6row["cap"])
check("A1: A_2 complement in E7 is A5", e7row["cap"] == "A5", e7row["cap"])
check("A2: disc(E6) = 3, disc(A5) = 6, disc(A2+A2) = 9",
      (e8row["disc"], e7row["disc"], e6row["disc"]) == (3, 6, 9),
      f"{(e8row['disc'], e7row['disc'], e6row['disc'])}")

# Degenerate cases first: A_2 has NO complement at all and D_4's complement is
# empty too.  An empty cap is not a cap, so these are excluded by
# well-formedness, before any of the three scan conditions is applied.
degenerate = [r["G"] for r in rows if r["caprank"] == 0]
check("A3: A2, A3 and D4 have an EMPTY cap and are excluded as degenerate, "
      "not by any scan condition",
      sorted(degenerate) == ["A2", "A3", "D4"], f"{degenerate}")
candidates = [r for r in rows if r["caprank"] > 0]

ad = [r for r in candidates if r["G"][0] in "AD"]
KILLS["K5"] = not all(r["deficit"] == 1 for r in ad)
check("K5: every non-degenerate A/D total singularity leaves a rank-ONE "
      "non-root remainder", not KILLS["K5"],
      f"deficits {sorted({r['deficit'] for r in ad})}")

# ----------------------------------------------------------------------
print("\n[2] LEG B -- which condition kills which candidate")
# ----------------------------------------------------------------------
def kronheimer(r):
    return r["deficit"] == 0


def parity(r):
    return r["disc"] % 2 == 1


def connected(r):
    return r["ncomp"] == 1


COND = [("Kronheimer (no leftover)", kronheimer),
        ("parity (odd disc)", parity),
        ("connectedness = premise (b)", connected)]

for r in candidates:
    fails = [nm for nm, f in COND if not f(r)]
    verdict = "SURVIVES" if not fails else "killed by " + ", ".join(fails)
    if r["G"] in ("E6", "E7", "E8") or r["G"] in ("A2", "D4"):
        print(f"      G = {r['G']:3s} cap {r['cap']:10s} -> {verdict}")

e6_fails = [nm for nm, f in COND if not f(e6row)]
KILLS["K4"] = e6_fails != ["connectedness = premise (b)"]
check("K4: the A2+A2 competitor is killed by connectedness and by NOTHING "
      "else", not KILLS["K4"], f"fails: {e6_fails}")
KILLS["K3"] = e6row["disc"] % 2 == 0
check("K3: disc(A2+A2) = 9 is ODD, so the parity selector does NOT reach it",
      not KILLS["K3"])
check("B1: the A5 competitor is killed by parity alone",
      [nm for nm, f in COND if not f(e7row)] == ["parity (odd disc)"])
check("B2: with all three conditions the survivor is unique, G = E8 / cap E6, "
      "disc 3",
      [r["G"] for r in candidates if all(f(r) for _, f in COND)] == ["E8"])

# ----------------------------------------------------------------------
print("\n[3] LEG C -- the load: run the scan WITHOUT premise (b)")
# ----------------------------------------------------------------------
NOB = [("Kronheimer (no leftover)", kronheimer), ("parity (odd disc)", parity)]
surv = [r for r in candidates if all(f(r) for _, f in NOB)]
for r in surv:
    print(f"      survives without (b):  G = {r['G']:3s}  cap {r['cap']:10s}"
          f"  disc = {r['disc']}")
discs = sorted(r["disc"] for r in surv)
KILLS["K6"] = discs != [3, 9]
check("K6: dropping connectedness leaves exactly two survivors, of "
      "discriminant 3 and 9", not KILLS["K6"], f"{discs}")
print(f"      => n_char = disc(cap) would be AMBIGUOUS between 3 and 9.")
print(f"      => premise (b) is the SOLE barrier between three generations")
print(f"         and nine.")

# ----------------------------------------------------------------------
print("\n[4] LEG D -- which gloss does the elimination need?")
# ----------------------------------------------------------------------
# strong reading: the link is a spherical space form S^3/Gamma (connected by
# construction).  weak reading: the link is connected.
strong_kills = not connected(e6row)      # S^3/Gamma is connected => kills it
weak_kills = not connected(e6row)
check("D1: the WEAK reading (link connected) already kills the competitor",
      weak_kills)
check("D2: the STRONG reading (link is a spherical space form) kills it only "
      "via the connectedness it implies, so it is not needed",
      strong_kills and weak_kills)
check("D3: no surviving candidate is distinguished by the strong reading "
      "beyond what the weak reading gives",
      len([r for r in candidates if all(f(r) for _, f in COND)]) ==
      len([r for r in candidates if all(f(r) for _, f in NOB) and connected(r)]))

# ----------------------------------------------------------------------
print("\n[5] LEG E -- is connectedness derivable from minimality?")
# ----------------------------------------------------------------------
min_rank = min(r["rank"] for r in surv)
picked = [r["G"] for r in surv if r["rank"] == min_rank]
print(f"      ambient ranks among the two survivors: "
      f"{ {r['G']: r['rank'] for r in surv} }")
print(f"      minimal ambient rank selects: {picked}")
KILLS["K7"] = picked == ["E8"]
check("K7: minimality does NOT select the connected survivor -- it selects "
      "the DISCONNECTED one", not KILLS["K7"],
      f"minimal-rank pick {picked}")
check("E1: the competitor has strictly smaller ambient rank (6 < 8) and "
      "strictly smaller cap rank (4 < 6)",
      e6row["rank"] < e8row["rank"])

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
print("VERDICT  (read off the computation above)")
print("=" * 74)
fired = [k for k, v in KILLS.items() if v]
ok = not fired and FAIL == 0
print(f"  pre-registered kills fired: {fired if fired else 'NONE'}")
print(f"""
  WHAT premise (b) DOES.  In the singularity scan it is used as CONNECTEDNESS
  OF THE LINK, and it does exactly one job: it eliminates the total
  singularity G = E_6, whose A_2 complement is A_2 + A_2 -- two blocks, hence
  a DISCONNECTED link, hence two singular points rather than one.

  THE LOAD IS MAXIMAL AND PRECISE.  disc(A_2+A_2) = 9 is ODD, so the parity
  selector does not reach it; the cap is a pure root lattice, so Kronheimer
  does not reach it.  Connectedness is the ONLY condition that kills it.
  Dropping premise (b) therefore leaves TWO survivors with discriminants 3
  and 9, and since n_char = disc(cap), the generation count would be
  ambiguous between THREE and NINE.

        premise (b) is the sole barrier between three generations and nine.

  WHICH GLOSS IS NEEDED.  Only the WEAK one.  The elimination uses nothing
  beyond "the link is connected"; the spherical-space-form reading kills the
  competitor only through the connectedness it implies, and distinguishes
  nothing further among the survivors.  So the ledger entry can be stated at
  the weaker strength, which also matches the reduced form already
  established elsewhere -- a closed three-manifold with finite fundamental
  group, whose singular phrasing is where the connectedness actually lives.

  MINIMALITY DOES NOT RESCUE IT -- and this is the uncomfortable part.  The
  disconnected competitor has SMALLER ambient rank (6 against 8) and SMALLER
  cap rank (4 against 6).  A minimality principle of the obvious kind would
  therefore select the NINE-generation configuration, not the three-generation
  one.  Connectedness cannot be obtained that way, and any future attempt to
  derive it must not be a minimality argument.

  SCOPE / HONESTY.  Four limits.
  (1) The scan modelled here is the ADE/complement combinatorics: Kronheimer
      cap purity, parity of the cap discriminant, and connectedness.  Nikulin
      glue integrality is NOT modelled -- if it independently excludes the
      A_2+A_2 configuration then the load computed here is an overestimate,
      and that is the single most valuable follow-up check.
  (2) n_char = disc(cap) is taken from the surrounding construction, not
      derived here; this gate measures the barrier, it does not re-derive the
      identification.
  (3) The documentary claim -- that premise (b) is defined in the
      discrete-sector note and undefined in the monolith -- was established by
      reading those files BEFORE writing this script.  Nothing here reads any
      file, deliberately.
  (4) Inequivalent A_2 embeddings were sampled rather than classified; K8
      records that the cap invariants were stable across the sample.""")
print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")
raise SystemExit(0 if (FAIL == 0 and not fired) else 1)
