# c_search.py - Stage C combination search (Agent C, 14 Nov 2026).
# Reads ../S_TABLE.csv and c_model.py; enumerates pairs, triples and supply chains up to length 4; applies the
# compatibility filter; scores every compatible combination against the ledger baseline under L1-L4.
# Run: python c_search.py  (writes c_search_output.txt next to this file)
import csv, itertools, os, re, sys, collections

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import c_model as CM

TABLE = os.path.join(os.path.dirname(HERE), "S_TABLE.csv")
OUT = os.path.join(HERE, "c_search_output.txt")
lines = []
def P(*a):
    lines.append(" ".join(str(x) for x in a))

# ------------------------------------------------------------------ parsing
def parse_supply(s):
    out = []
    for t in [x.strip() for x in s.split(";") if x.strip()]:
        if ":" in t:
            key, rest = t.split(":", 1)
        else:
            key, rest = t, ""
        mq = re.match(r"([A-Za-z\-]+)(\((.*)\))?$", rest.strip())
        if mq:
            q, note = mq.group(1), (mq.group(3) or "")
        else:
            q, note = "UNPARSED", rest
        out.append((key.strip(), q.strip(), note))
    return out

class Row:
    def __init__(self, d):
        self.id = d["id"]; self.name = d["name"]; self.status = d["status"]
        mm = CM.M.get(self.id, {})
        self.m = mm
        self.grade = mm.get("grade", "ok")
        self.arena = set(mm.get("arena", {"any"}))
        for k in ("k2", "parity", "steps", "loop", "read", "higgs", "carrier", "sigma"):
            setattr(self, k, mm.get(k))
        self.need_band = mm.get("need_band"); self.give_band = mm.get("give_band")
        self.supplies = parse_supply(d["supply_tags"])
        costs = [x.strip() for x in d["cost_tags"].split(";") if x.strip()]
        costs = [c for c in costs if c not in mm.get("drop_cost", [])] + list(mm.get("add_cost", []))
        self.costs = costs
        self.down = mm.get("down", {})
        self.supply_cost = mm.get("supply_cost", {})
        self.conflicts = mm.get("conflicts", [])
        self.why = mm.get("why", "")

    def removing(self, key, q):
        """is this supply (key, quality) delivered, in the record's latest word?"""
        if key in self.down or (key + "|" + q) in self.down:
            return False
        if q == "MERGED" and key not in CM.LEDGER_KEYS and not key.startswith("(vi"):
            return True          # a premise-level merge (GL-07: three portals -> one premise) supplies the premise
        return q in CM.REMOVING

ROWS = {}
with open(TABLE, encoding="utf-8") as f:
    for d in csv.DictReader(f):
        ROWS[d["id"]] = Row(d)
assert len(ROWS) == 103, len(ROWS)
BASEMEMBERS = ["AR-01", "AR-02"]     # the premises strict K2 and exact parity: present in every BASE combination

# ------------------------------------------------------------------ compatibility
LOOPCONF = {frozenset(("GW", "cutoff")): "B3 (no mass terms) vs the cutoff reading: 'a tension, not a solution' "
                                          "[R: GLN l.155-161]",
            frozenset(("GW", "P1")): "B3 vs the P1 mass-term reading (GL-T replaces B3) [R: GLN l.614-627]",
            frozenset(("MI", "cutoff")): "the loop reading: mass-independent vs positive momentum cutoff; 'the sign "
                                         "is a choice of reading' [R: KL B14; BIG l.3806-3819]",
            frozenset(("notcutoff", "cutoff")): "VL-09 loses to the one-loop tilt in the cutoff reading [T]"}

def arena_ok(members):
    s = None
    for r in members:
        if "any" in r.arena:
            continue
        s = set(r.arena) if s is None else (s & r.arena)
    return (s is None) or bool(s), s

def pair_conflicts(a, b, regime):
    out = []
    if regime == "LOOSE":
        if {a.k2, b.k2} == {"strict", "breaks"}: out.append("strict K2: one member breaks it, the other needs it")
        if {a.parity, b.parity} == {"exact", "breaks"}: out.append("exact parity vs parity breaking")
        if {a.steps, b.steps} == {"one", "two"}: out.append("one step vs two steps")
    if a.loop and b.loop and a.loop != b.loop:
        c = LOOPCONF.get(frozenset((a.loop, b.loop)))
        if c: out.append(c)
    if a.read and b.read and {a.read, b.read} == {"N", "SO10"}:
        out.append("reading N (no SO(10)-type vectors) vs SO(10)-type completion [T: SC-06, SC-05]")
    if a.higgs and b.higgs and {a.higgs, b.higgs} == {"BD", "noBD"}:
        out.append("bidoublet light Higgs vs Higgs Parity's doublets (no bidoublet) [T: MP-04]")
    if a.carrier and b.carrier and a.carrier != b.carrier:
        out.append("carrier: elementary (10,1,3) vs %s (4bar,1,2) content" % ("confined" if "Xc" in (a.carrier, b.carrier) else "elementary"))
    if a.sigma is not None and b.sigma is not None and a.sigma != b.sigma:
        out.append("content with vs without the (15,2,2) (different Lambda_b windows) [R: GLN l.341-356]")
    if a.need_band and b.need_band:
        lo = max(a.need_band[0], b.need_band[0]); hi = min(a.need_band[1], b.need_band[1])
        if lo > hi * 1.0000001: out.append("disjoint Lambda_b windows")
    for x, y in ((a, b), (b, a)):
        for (tgt, why) in x.conflicts:
            if tgt == y.id: out.append(why)
            if tgt == "*carrierT" and y.carrier == "T": out.append(why)
            if tgt == "*GLwindow" and y.need_band and y.need_band[1] <= 2.6e15 and y.id.startswith("GL"): out.append(why)
    for (r1, tgt, why) in CM.EXTRA_CONFLICTS:
        for x, y in ((a, b), (b, a)):
            if x.id == r1:
                if tgt == "*B1" and "B1" in y.costs: out.append(why)
                if tgt == "*Z3" and "Z3-of-X" in y.costs: out.append(why)
                if tgt == y.id: out.append(why)
    if ("ghost" in a.costs) or ("ghost" in b.costs): out.append("ghost")
    return out

def base_conflicts(r):
    out = []
    if r.k2 == "breaks": out.append("breaks strict K2 (kept by the author 12 and 14 Nov) [R: KL B26; RC l.354-359]")
    if r.parity == "breaks": out.append("breaks exact parity (a declared premise) [R: BIG l.4658-4662]")
    if r.steps == "two": out.append("breaks one-step breaking (the m_R value rests on it) [R: BIG l.4659]")
    return out

def combo_conflicts(members, regime):
    out = []
    for a, b in itertools.combinations(members, 2):
        for c in pair_conflicts(a, b, regime):
            out.append((a.id, b.id, c))
    ok, s = arena_ok(members)
    if not ok:
        out.append(("arena", "", "no common arena (" + " vs ".join(sorted(set("/".join(sorted(r.arena)) for r in members
                                                                   if "any" not in r.arena))) + ")"))
    if regime == "BASE":
        for r in members:
            for c in base_conflicts(r):
                out.append((r.id, "baseline", c))
    return out

# ------------------------------------------------------------------ scoring
def item_name(c, rid):
    return c + "@" + rid if c in CM.GENERIC else c

def band_overlap(need, give):
    if need is None or give is None: return True
    return max(need[0], give[0]) <= min(need[1], give[1])

def score(members, regime):
    ids = [r.id for r in members]
    pool = list(members)
    if regime == "BASE":
        pool = pool + [ROWS[b] for b in BASEMEMBERS if b not in ids]
    # supplies available
    sup = collections.defaultdict(list)
    wrong = collections.defaultdict(list)
    for r in pool:
        for (k, q, note) in r.supplies:
            if q == "WRONG": wrong[k].append(r.id)
            if r.removing(k, q): sup[k].append((r.id, q, note))
    arena = arena_ok(members)[1]
    anti = []
    # the cutoff reading on the arena with the sextet sends eta to E [R: KL B14, B38]
    if any(r.loop == "cutoff" for r in members) and (arena is None or "F" in arena or "C2" in arena) and "N2" in sup:
        anti.append("N2 claimed while the cutoff reading sends eta to E on the linear field with the sextet (-0.95 b to "
                    "-10.6 b) and on C2 with the induced metric [R: KL B14, B38; BIG l.2429-2431]")
    # (i)
    removed = {}
    n1 = [s for s in sup.get("N1", [])]; n2 = [s for s in sup.get("N2", [])]
    if "N2" in wrong and any(w in ids for w in wrong["N2"]): n2 = []
    if anti: n2 = []
    complement = None
    if sup.get("(i)"):
        removed["(i)"] = [s[0] for s in sup["(i)"]]
    elif n1 and n2:
        removed["(i)"] = sorted(set([s[0] for s in n1] + [s[0] for s in n2]))
        if not (set(s[0] for s in n1) & set(s[0] for s in n2)):
            complement = "N1 from %s, N2 from %s" % ("/".join(sorted(set(s[0] for s in n1))),
                                                     "/".join(sorted(set(s[0] for s in n2))))
    elif sup.get("(i)-charge-half") and sup.get("(i)-colour-half"):
        removed["(i)"] = sorted(set(s[0] for s in sup["(i)-charge-half"] + sup["(i)-colour-half"]))
        complement = "charge half + colour half"
    for k in ["(ii)", "(iv)", "(v-a)", "(v-b)", "theta-bar", "(vi-N)", "(vii)"]:
        if sup.get(k):
            removed[k] = sorted(set(s[0] for s in sup[k]))
    # remove supplies by baseline members only (they are the ledger's own)
    for k in list(removed):
        if all(x in BASEMEMBERS for x in removed[k]): del removed[k]
    prem = {k: sorted(set(s[0] for s in sup[k])) for k in ("exact-parity", "one-step") if sup.get(k)
            and not all(s[0] in BASEMEMBERS for s in sup[k])}
    # costs
    items = collections.OrderedDict()
    def add_item(c, rid):
        if c in CM.BASELINE or c in CM.NONCOUNT or c in CM.CONFLICT_MARKERS: return
        if c == "internal-space":
            c = "internal-space:" + CM.SPACE.get(rid, rid)
        nm = item_name(c, rid)
        items.setdefault(nm, set()).add(rid)
    for r in members:
        for c in r.costs: add_item(c, r.id)
    if regime == "LOOSE":
        pass
    links = []; misses = []
    # internal supply, iterated so that per-supply costs are added (and can be supplied in turn)
    changed = True; guard = 0
    while changed and guard < 10:
        changed = False; guard += 1
        for nm in list(items):
            base = nm.split("@")[0]
            keys = list(CM.SATISFIES.get(base, []))
            if base == "reading-mass-independent" and any(r.loop == "GW" for r in members):
                links.append(("reading-mass-independent", "B3 (GW)", "the GW reading has no power divergences [I]"))
                del items[nm]; changed = True; continue
            for k in keys:
                cands = [s for s in sup.get(k, []) if s[0] not in items[nm]]
                good = []
                for (sid, q, note) in cands:
                    srow = ROWS[sid]
                    if base == "Lambda_b":
                        needs = [ROWS[o].need_band for o in items[nm] if ROWS[o].need_band]
                        if srow.give_band is None and sid not in CM.LAMBDA_TIES and sid not in ("GL-12",):
                            pass
                        if not all(band_overlap(nd, srow.give_band) for nd in needs):
                            misses.append((nm, sid, "scale miss: %s gives %s, needed %s" % (sid, srow.give_band, needs)))
                            continue
                    good.append(sid)
                if good:
                    sid = sorted(good)[0]
                    links.append((base, sid, "supplied"))
                    del items[nm]; changed = True
                    for c in ROWS[sid].supply_cost.get(k, []):
                        add_item(c, sid)
                    break
    # (v-a) traded for B3 where a member generates m_R from a boundary or by transmutation (c_model.VA_RELOC)
    if "B3" in items and "(v-a)" not in removed:
        rel = sorted(r.id for r in members if r.id in CM.VA_RELOC)
        if rel:
            removed["(v-a)"] = rel
            links.append(("(v-a)", "B3", "the m_R/Lambda tuning reappears in B3 (swap) [R: b3 S6]"))
    # items and weights
    newcount = sum(CM.WEIGHT.get(nm.split("@")[0], 1) for nm in items)
    delta = newcount - len(removed)
    sectors = sorted(set(("compact" if nm.startswith("internal-space") else CM.SECTOR.get(nm.split("@")[0], "other"))
                         for nm in items))
    sectors_noncontent = sorted(set(s for s in sectors if s != "content"))
    remover_ids = set(x for v in removed.values() for x in v)
    checkable = sorted(set(CM.CHECKABLE[nm] for nm in items if nm in CM.CHECKABLE and (items[nm] & remover_ids)))
    if "Lambda_b" in items and (items["Lambda_b"] & remover_ids) and any(i in CM.LAMBDA_TIES for i in ids):
        checkable.append("Lambda_b tied: " + "; ".join(CM.LAMBDA_TIES[i] for i in ids if i in CM.LAMBDA_TIES))
    # shared items: an item owned by >= 2 members that remove different ledger keys, or by one member removing >= 2
    shared = []
    owner_keys = collections.defaultdict(set)
    for k, rs in removed.items():
        for rid in rs: owner_keys[rid].add(k)
    for nm, owners in items.items():
        keys = set()
        for o in owners: keys |= owner_keys.get(o, set())
        if len(owners) >= 2 and len(keys) >= 2:
            shared.append((nm, sorted(owners), sorted(keys)))
    cross_corr = [s for s in shared]
    intra = [(rid, sorted(ks)) for rid, ks in owner_keys.items() if len(ks) >= 2]
    flags = []
    if removed and newcount == 0: flags.append("L1")
    if removed and delta < 0 and newcount > 0: flags.append("L2")
    if removed and delta == 0 and newcount > 0:
        why = []
        if checkable: why.append("a")
        if shared or intra: why.append("b")
        if why: flags.append("L3(" + ",".join(why) + ")")
        else: flags.append("L3-trade-only")
    if removed and delta == 1 and (checkable or shared): flags.append("near-L3(+1)")
    if cross_corr: flags.append("L4-cross")
    if intra: flags.append("L4-intra(record)")
    return dict(ids=ids, removed=removed, prem=prem, items=items, newcount=newcount, delta=delta, sectors=sectors,
                sectors_nc=sectors_noncontent, checkable=checkable, shared=shared, intra=intra, flags=flags,
                links=links, misses=misses, complement=complement, anti=anti)

def fmt(sc):
    rem = ", ".join("%s<-%s" % (k, "/".join(v)) for k, v in sc["removed"].items()) or "-"
    its = ", ".join(sorted(sc["items"])) or "-"
    s = "%-28s d=%+d removed[%s] new(%d)[%s] sectors=%s" % ("+".join(sc["ids"]), sc["delta"], rem, sc["newcount"], its,
                                                          "/".join(sc["sectors"]))
    if sc["links"]: s += " links=" + ";".join("%s<-%s" % (a, b) for a, b, c in sc["links"])
    if sc["complement"]: s += " complement=" + sc["complement"]
    if sc["flags"]: s += " FLAGS=" + ",".join(sc["flags"])
    if sc["anti"]: s += " ANTI=" + "|".join(sc["anti"])
    return s

# ------------------------------------------------------------------ stage S1: candidate members
P("STAGE C SEARCH OUTPUT (c_search.py, %d rows read)" % len(ROWS))
grades = collections.Counter(r.grade for r in ROWS.values())
P("grades:", dict(grades))
def has_usable(r):
    return any(q not in ("WRONG", "FAIL", "NONE") for (k, q, n) in r.supplies)
CAND = [r for r in ROWS.values() if r.grade in ("ok", "weak") and r.id not in BASEMEMBERS and has_usable(r)]
excluded = [r for r in ROWS.values() if r not in CAND]
P("S0 rows: 103; baseline members (premises, in every BASE combination): AR-01 (strict K2), AR-02 (exact parity)")
P("S1 candidate members (grade ok/weak, a usable supply): %d" % len(CAND))
P("   excluded: %d -> %s" % (len(excluded), ", ".join("%s(%s)" % (r.id, r.grade) for r in excluded)))
# what every single row removes on its own (BASE and LOOSE)
P("")
P("SINGLE ROWS (each scored alone; BASE adds AR-01 + AR-02):")
singles = {}
for r in CAND:
    for regime in ("BASE", "LOOSE"):
        cf = combo_conflicts([r], regime)
        sc = score([r], regime)
        singles[(r.id, regime)] = (cf, sc)
for r in CAND:
    cfB, scB = singles[(r.id, "BASE")]
    tag = "BASE-CONFLICT: " + "; ".join(c[2] for c in cfB) if cfB else "base-ok"
    P("  " + fmt(scB) + "  [" + tag + "]")

# ------------------------------------------------------------------ enumeration
def run(regime, sizes=(2, 3)):
    stats = collections.Counter(); confl = collections.Counter(); res = []
    for n in sizes:
        for combo in itertools.combinations(CAND, n):
            stats["n%d_all" % n] += 1
            cf = combo_conflicts(list(combo), regime)
            if cf:
                stats["n%d_conflict" % n] += 1
                for c in set(x[2].split(" [")[0] for x in cf): confl[c] += 1
                continue
            stats["n%d_compatible" % n] += 1
            sc = score(list(combo), regime)
            red = False
            for drop in combo:
                rest = [r for r in combo if r is not drop]
                sc2 = score(rest, regime)
                if sorted(sc2["removed"]) == sorted(sc["removed"]) and sorted(sc2["items"]) == sorted(sc["items"]):
                    red = True; break
            if red:
                stats["n%d_padded(a member changes nothing)" % n] += 1
                continue
            # interaction: does the combination do better than its members separately?
            sumdelta = sum(singles[(r.id, regime)][1]["delta"] for r in combo)
            sumrem = sum(len(singles[(r.id, regime)][1]["removed"]) for r in combo)
            sc["synergy"] = sumdelta - sc["delta"]
            interacting = bool(sc["links"] or sc["complement"] or sc["shared"] or sc["synergy"] > 0)
            if interacting:
                stats["n%d_interacting" % n] += 1
            if sc["removed"]:
                stats["n%d_removes" % n] += 1
            for fl in sc["flags"]:
                stats["n%d_%s" % (n, fl)] += 1
            if interacting or sc["removed"]:
                res.append(sc)
    return stats, confl, res

for regime in ("BASE", "LOOSE"):
    stats, confl, res = run(regime)
    P("")
    P("=" * 110)
    P("REGIME %s  (%s)" % (regime, "strict K2, exact parity and one step held, as the ledger has them" if regime == "BASE"
                            else "baseline premises may be relaxed; only member-member conflicts"))
    for k in sorted(stats): P("  %-28s %d" % (k, stats[k]))
    P("  conflict reasons (combinations hit):")
    for c, n in confl.most_common(25): P("    %6d  %s" % (n, c))
    best = sorted(res, key=lambda s: (s["delta"], -len(s["removed"]), len(s["sectors_nc"]), len(s["ids"])))
    P("  min delta over compatible combinations that remove a ledger item: %s" %
      (min([s["delta"] for s in res if s["removed"]]) if any(s["removed"] for s in res) else "none"))
    dist = collections.Counter(s["delta"] for s in res if s["removed"])
    P("  delta distribution (combinations removing >= 1 ledger item): %s" % dict(sorted(dist.items())))
    P("  -- best 40 by (delta, -removed, sectors, size):")
    for s in best[:40]: P("   " + fmt(s) + " synergy=%d" % s["synergy"])
    P("  -- combinations with synergy > 0 (do better than members separately), best 40:")
    syn = sorted([s for s in res if s["synergy"] > 0], key=lambda s: (s["delta"], -s["synergy"], len(s["ids"])))
    P("     count: %d" % len(syn))
    for s in syn[:40]: P("   " + fmt(s) + " synergy=%d" % s["synergy"])
    for crit in ("L1", "L2"):
        hits = [s for s in res if crit in s["flags"]]
        P("  -- %s hits: %d" % (crit, len(hits)))
        for s in hits[:20]: P("   " + fmt(s))
    l3 = [s for s in res if any(f.startswith("L3") for f in s["flags"])]
    P("  -- L3 (delta = 0 trades) hits: %d" % len(l3))
    for s in sorted(l3, key=lambda s: (len(s["sectors_nc"]), len(s["ids"])))[:30]: P("   " + fmt(s))
    nl3 = [s for s in res if "near-L3(+1)" in s["flags"]]
    P("  -- near-L3 (delta = +1 with a checkable or shared premise): %d" % len(nl3))
    for s in sorted(nl3, key=lambda s: (len(s["sectors_nc"]), len(s["ids"])))[:30]: P("   " + fmt(s))
    l4 = [s for s in res if "L4-cross" in s["flags"]]
    P("  -- L4-cross (a declared item shared by members that remove different ledger keys): %d" % len(l4))
    for s in sorted(l4, key=lambda s: (s["delta"], len(s["ids"])))[:30]:
        P("   " + fmt(s) + "  shared=" + "; ".join("%s by %s for %s" % (a, "/".join(b), "/".join(c)) for a, b, c in s["shared"]))
    one = [s for s in res if len(s["removed"]) >= 2 and len(s["sectors_nc"]) <= 1]
    P("  -- one sector or scale (remaining non-content items in <= 1 sector), removing >= 2 ledger keys: %d" % len(one))
    for s in sorted(one, key=lambda s: (s["delta"], -len(s["removed"]), len(s["ids"])))[:30]: P("   " + fmt(s))

# ------------------------------------------------------------------ chains (cost of one = supply of another)
P("")
P("=" * 110)
P("CHAINS: directed supply graph (edge X -> Y when a cost tag of X is a supply key of Y, any quality)")
allrows = [r for r in ROWS.values()]
edges = collections.defaultdict(set); edge_tags = {}
for x in allrows:
    for c in x.costs:
        for k in CM.SATISFIES.get(c, []):
            for y in allrows:
                if y.id == x.id: continue
                if any(kk == k for (kk, q, n) in y.supplies):
                    edges[x.id].add(y.id); edge_tags[(x.id, y.id)] = edge_tags.get((x.id, y.id), set()) | {c}
    for k, extra in x.supply_cost.items():
        for c in extra:
            for kk in CM.SATISFIES.get(c, [c]):
                for y in allrows:
                    if y.id != x.id and any(q[0] == kk for q in y.supplies):
                        edges[x.id].add(y.id); edge_tags[(x.id, y.id)] = edge_tags.get((x.id, y.id), set()) | {c}
ne = sum(len(v) for v in edges.values())
P("  edges: %d" % ne)
for x in sorted(edges):
    P("   %s -> %s" % (x, ", ".join("%s[%s]" % (y, "/".join(sorted(edge_tags[(x, y)]))) for y in sorted(edges[x]))))
paths = []
def dfs(path):
    if len(path) >= 2: paths.append(list(path))
    if len(path) == 4: return
    for y in sorted(edges.get(path[-1], [])):
        if y not in path: dfs(path + [y])
for x in sorted(edges): dfs([x])
P("  simple paths of 2-4 rows: %d" % len(paths))
# evaluate the path as a set (only the members that are candidates or baseline)
chain_res = []
for pth in paths:
    mem = [ROWS[i] for i in pth if i not in BASEMEMBERS]
    for regime in ("BASE", "LOOSE"):
        cf = combo_conflicts(mem, regime)
        sc = score(mem, regime)
        dead = [i for i in pth if ROWS[i].grade in ("dead",)]
        sc["path"] = pth; sc["regime"] = regime; sc["conf"] = cf; sc["deadmembers"] = dead
        chain_res.append(sc)
closed = [s for s in chain_res if not s["items"] and not s["conf"] and not s["deadmembers"]]
P("  paths compatible and alive (BASE): %d; (LOOSE): %d" % (
    len([s for s in chain_res if s["regime"] == "BASE" and not s["conf"] and not s["deadmembers"]]),
    len([s for s in chain_res if s["regime"] == "LOOSE" and not s["conf"] and not s["deadmembers"]])))
P("  CLOSED chains (every cost supplied inside or in the ledger), alive and compatible: %d" % len(closed))
for s in closed: P("   [%s] %s : %s" % (s["regime"], " -> ".join(s["path"]), fmt(s)))
P("  every path, BASE regime, with its verdict:")
for s in chain_res:
    if s["regime"] != "BASE": continue
    tag = ("CONFLICT: " + "; ".join("%s/%s: %s" % c for c in s["conf"])[:300]) if s["conf"] else "compatible"
    if s["deadmembers"]: tag += " | dead member(s): " + ",".join(s["deadmembers"])
    P("   %s : d=%+d removed=%s new=%s | %s" % (" -> ".join(s["path"]), s["delta"], sorted(s["removed"]),
                                               sorted(s["items"]), tag))

with open(OUT, "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
print("wrote", OUT, len(lines), "lines")

# ------------------------------------------------------------------ closure search (chains of any length, up to 7 rows)
P("")
P("=" * 110)
P("CLOSURE SEARCH: from each seed, add members that supply a remaining declared item, or remove a further ledger key")
P("while sharing an item already declared; keep the best delta (ties: fewer sectors, fewer members). Up to 7 rows.")
def closure(seed, regime, maxn=7):
    best = None
    frontier = [tuple(sorted(seed))]
    seen = set(frontier)
    while frontier:
        nxt = []
        for combo in frontier:
            mem = [ROWS[i] for i in combo]
            if combo_conflicts(mem, regime): continue
            sc = score(mem, regime)
            key = (sc["delta"], len(sc["sectors_nc"]), len(combo))
            if best is None or key < best[0]: best = (key, sc)
            if len(combo) >= maxn: continue
            for r in CAND:
                if r.id in combo: continue
                helps = False
                for nm in sc["items"]:
                    base = nm.split("@")[0]
                    for k in CM.SATISFIES.get(base, []):
                        if any(kk == k and r.removing(kk, q) for (kk, q, n) in r.supplies): helps = True
                if not helps:
                    # a further ledger key, with at least one shared declared item
                    rs = score([r], regime)
                    newkeys = set(rs["removed"]) - set(sc["removed"])
                    if newkeys and (set(rs["items"]) & set(sc["items"])): helps = True
                if not helps: continue
                c2 = tuple(sorted(combo + (r.id,)))
                if c2 in seen: continue
                seen.add(c2)
                if combo_conflicts([ROWS[i] for i in c2], regime): continue
                nxt.append(c2)
        frontier = nxt[:4000]
    return best

SEEDS = [["GL-01"], ["GL-02"], ["GL-02", "GL-06"], ["GL-02", "GL-08"], ["GL-02", "GL-04"], ["GL-13"], ["VL-03", "LP-02"],
         ["VL-02", "LP-02"], ["VL-08", "AR-04"], ["AR-04", "LP-02"], ["VL-09"], ["VL-09", "GL-03"], ["TP-01"],
         ["TP-01", "TP-02"], ["TP-03", "KK-01"], ["KK-01", "TP-02"], ["MP-04"], ["MP-04", "SC-02"], ["AR-05"], ["UV-09"],
         ["NU-01", "FL-01"], ["GL-12", "GL-01"], ["MP-02", "GL-02"], ["FL-03", "FL-06"], ["GL-09", "NU-01"],
         ["AR-06", "VL-04"], ["AR-06", "LP-07"], ["LP-03", "AR-06"], ["GL-05", "LP-03"]]
for regime in ("BASE", "LOOSE"):
    P("  regime %s:" % regime)
    for sd in SEEDS:
        mem = [ROWS[i] for i in sd]
        cf = combo_conflicts(mem, regime)
        if cf:
            P("   seed %-18s CONFLICT: %s" % ("+".join(sd), "; ".join("%s/%s: %s" % c for c in cf)[:260]))
            continue
        b = closure(sd, regime)
        sc0 = score(mem, regime)
        P("   seed %-18s d0=%+d -> best %s" % ("+".join(sd), sc0["delta"], fmt(b[1])))

with open(OUT, "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
print("wrote (with closures)", OUT, len(lines), "lines")
