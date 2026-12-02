"""Build verified \\bibitem lines for crux.tex from INSPIRE-HEP (or Crossref for works INSPIRE lacks).

Input: a tab-separated file, one reference per line:
    key <TAB> query <TAB> expected first-author surname <TAB> expected year
where query is one of
    arxiv:<id>            INSPIRE search by arXiv id
    doi:<doi>             INSPIRE search by DOI
    inspire:<query>       any INSPIRE search string (e.g. j Phys.Rev.D,46,3945)
    crossref:<doi>        Crossref record (books, mathematics papers not on INSPIRE)
Lines starting with # are skipped.

Output:
    <out>.tex  one \\bibitem per resolved reference, in the input order
    <out>.txt  the check log: the record found for each key, and MISMATCH or NOT FOUND flags

Raw API answers are cached in cache/<key>.json, so a rerun makes no network calls.
Usage: python inspire_bib.py refs.tsv out_basename
"""
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "cache")
FIELDS = ("titles,authors.full_name,collaborations,publication_info,dois,arxiv_eprints,document_type,"
          "imprints,isbns,control_number,preprint_date,earliest_date")
DASHED = ["Pati-Salam", "Fierz-Pauli", "Yang-Mills", "Kaluza-Klein", "Einstein-Hilbert", "Wheeler-DeWitt",
          "Coleman-Weinberg", "Gildener-Weinberg", "Peccei-Quinn", "Coleman-Mandula", "Liu-Marolf-Santos",
          "Gibbons-Hawking", "Chern-Simons", "Wess-Zumino", "Majorana-Weyl", "Higgs-Kibble", "Barrett-Glaser",
          "Einstein-Maxwell", "Weinberg-Witten", "Freund-Rubin", "Breitenlohner-Freedman", "Kempf-Ness",
          "Atiyah-Patodi-Singer", "Gell-Mann-Okubo", "Left-Right", "left-right"]


def fetch(url, cache_name):
    import hashlib
    os.makedirs(CACHE, exist_ok=True)
    cache_name = cache_name + "_" + hashlib.sha1(url.encode()).hexdigest()[:8]
    path = os.path.join(CACHE, cache_name + ".json")
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    req = urllib.request.Request(url, headers={"User-Agent": "crux-paper-bibcheck (mailto:none)",
                                               "Accept": "application/json"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=30) as r:
                data = json.load(r)
            break
        except Exception as e:  # rate limit or transient error
            if attempt == 3:
                raise
            time.sleep(3 * (attempt + 1))
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=1)
    time.sleep(0.4)
    return data


def fold(s):
    """Lower case without accents, for comparing names."""
    import unicodedata
    return "".join(c for c in unicodedata.normalize("NFKD", s) if not unicodedata.combining(c)).lower()


def initials(given):
    out = []
    for tok in given.replace(".", ". ").split():
        if not tok:
            continue
        parts = tok.split("-")
        out.append("-".join(p[0] + "." for p in parts if p))
    return "~".join(out)


def tex_escape(s):
    s = s.replace("&", r"\&").replace("%", r"\%")
    return s


def fix_title(t):
    t = re.sub(r"\s+", " ", t).strip()
    for d in DASHED:
        t = t.replace(d, d.replace("-", "--"))
    return tex_escape(t)


def journal_tex(j):
    j = j.strip()
    j = re.sub(r"\.(?=[A-Za-z])", r".\\ ", j)
    return j


def fmt_authors_inspire(md):
    names = [a["full_name"] for a in md.get("authors", [])]
    coll = [c["value"] for c in md.get("collaborations", [])]

    def one(n):
        if "," in n:
            sur, giv = [x.strip() for x in n.split(",", 1)]
            return (initials(giv) + "~" + sur) if giv else sur
        return n

    if coll:
        lead = (one(names[0]) + " et al.\\ ") if names else ""
        return lead + "(" + ", ".join(c + " Collaboration" for c in coll) + ")"
    if not names:
        return ""
    if len(names) > 5:
        return one(names[0]) + " et al."
    return ", ".join(one(n) for n in names)


def pick_pub(md):
    pubs = [p for p in md.get("publication_info", []) if p.get("journal_title")]
    main = [p for p in pubs if p.get("material") not in ("erratum", "addendum", "reprint", "translation")]
    errata = [p for p in pubs if p.get("material") == "erratum"]
    return (main[0] if main else (pubs[0] if pubs else None)), errata


def pub_tex(p):
    s = journal_tex(p["journal_title"])
    if p.get("journal_volume"):
        s += " " + p["journal_volume"]
    if p.get("year"):
        s += " (%s)" % p["year"]
    page = p.get("artid") or p.get("page_start")
    if page:
        s += " " + str(page)
    return s


def pick_doi(md, material=None):
    for d in md.get("dois", []):
        if material is None and d.get("material") in (None, "publication"):
            return d["value"]
        if material and d.get("material") == material:
            return d["value"]
    ds = md.get("dois", [])
    return ds[0]["value"] if (ds and material is None) else None


def bib_inspire(key, md):
    parts = [fmt_authors_inspire(md)]
    title = md["titles"][0]["title"] if md.get("titles") else ""
    parts.append(r"\emph{" + fix_title(title) + "}")
    doc = md.get("document_type", [])
    p, errata = pick_pub(md)
    year = None
    if p:
        parts.append(pub_tex(p))
        year = p.get("year")
    elif "book" in doc and md.get("imprints"):
        im = md["imprints"][0]
        bits = [im.get("publisher", ""), im.get("place", ""), str(im.get("date", ""))[:4]]
        parts.append(", ".join(b for b in bits if b))
        year = str(im.get("date", ""))[:4]
    ax = md.get("arxiv_eprints", [])
    if ax:
        parts.append(r"\arxiv{" + ax[0]["value"] + "}")
    doi = pick_doi(md)
    if doi:
        parts.append(r"\doi{" + doi + "}")
    s = ", ".join(x for x in parts if x)
    for e in errata:
        s += "; Erratum: " + pub_tex(e)
        edoi = pick_doi(md, "erratum")
        if edoi:
            s += r", \doi{" + edoi + "}"
    if not p and ax and "book" not in doc:
        y = (md.get("preprint_date") or md.get("earliest_date") or "")[:4]
        if y:
            s += " (%s)" % y
            year = y
    if year is None:
        year = (md.get("earliest_date") or "")[:4]
    return r"\bibitem{%s} %s." % (key, s), str(year)


def bib_crossref(key, m):
    names = []
    for a in m.get("author", []) or m.get("editor", []):
        giv = a.get("given", "")
        fam = a.get("family", a.get("name", ""))
        names.append((initials(giv) + "~" + fam) if giv else fam)
    auth = names[0] + " et al." if len(names) > 5 else ", ".join(names)
    title = (m.get("title") or [""])[0]
    sub = (m.get("subtitle") or [""])
    if sub and sub[0]:
        title += ": " + sub[0]
    year = None
    for k in ("published-print", "issued", "published-online"):
        if m.get(k, {}).get("date-parts"):
            year = str(m[k]["date-parts"][0][0])
            break
    typ = m.get("type", "")
    parts = [auth, r"\emph{" + fix_title(title) + "}"]
    publisher = m.get("publisher", "")
    if "Springer" in publisher:
        publisher = "Springer"
    place = (m.get("publisher-location", "") or "").split(",")[0].strip()
    if typ in ("journal-article", "proceedings-article"):
        cont = (m.get("short-container-title") or m.get("container-title") or [""])[0]
        s = cont
        if m.get("volume"):
            s += " " + m["volume"]
        s += " (%s)" % year
        if m.get("page"):
            s += " " + m["page"].split("-")[0]
        parts.append(s)
    elif typ == "book-chapter":
        cont = (m.get("container-title") or [""])
        s = "in \\emph{" + fix_title(cont[0]) + "}" if cont and cont[0] else ""
        if len(cont) > 1:
            s += ", " + cont[1]
        bits = [s, publisher, place, year]
        if m.get("page"):
            bits.append("pp.~" + m["page"].replace("-", "--"))
        parts.append(", ".join(b for b in bits if b))
    else:
        bits = [publisher, place, year]
        parts.append(", ".join(b for b in bits if b))
    parts.append(r"\doi{" + m["DOI"] + "}")
    return r"\bibitem{%s} %s." % (key, ", ".join(p for p in parts if p)), str(year), (m.get("author") or [{}])[0].get("family", "")


def main(tsv, out):
    lines = [l.rstrip("\n") for l in open(tsv, encoding="utf-8") if l.strip() and not l.startswith("#")]
    bibs, log = [], []
    for line in lines:
        cols = line.split("\t")
        key, query = cols[0].strip(), cols[1].strip()
        exp_au = cols[2].strip() if len(cols) > 2 else ""
        exp_yr = cols[3].strip() if len(cols) > 3 else ""
        try:
            if query.startswith("crossref:"):
                doi = query[len("crossref:"):]
                data = fetch("https://api.crossref.org/works/" + urllib.parse.quote(doi), key)
                bib, year, fam = bib_crossref(key, data["message"])
                first = fam
                found = "crossref " + doi
            else:
                if query.startswith("inspire:"):
                    q = query[len("inspire:"):]
                else:
                    q = query
                url = ("https://inspirehep.net/api/literature?size=3&fields=" + FIELDS + "&q="
                       + urllib.parse.quote(q))
                data = fetch(url, key)
                hits = data["hits"]["hits"]
                if not hits:
                    log.append("%-28s NOT FOUND  (%s)" % (key, query))
                    continue
                md = hits[0]["metadata"]
                bib, year = bib_inspire(key, md)
                first = md["authors"][0]["full_name"].split(",")[0] if md.get("authors") else \
                    (md.get("collaborations") or [{"value": ""}])[0]["value"]
                found = "inspire %s (%d hits)" % (md.get("control_number"), data["hits"]["total"])
            flags = []
            if exp_au and fold(exp_au) not in fold(first or "") and fold(exp_au) not in fold(bib):
                flags.append("MISMATCH author: expected %s, found %s" % (exp_au, first))
            if exp_yr and year and exp_yr != year:
                flags.append("MISMATCH year: expected %s, found %s" % (exp_yr, year))
            log.append("%-28s %s | %s %s" % (key, found, first, year) + ("  " + "; ".join(flags) if flags else ""))
            bibs.append(bib)
        except Exception as e:
            log.append("%-28s ERROR %s (%s)" % (key, e, query))
    with open(out + ".tex", "w", encoding="utf-8") as f:
        f.write("\n".join(bibs) + "\n")
    with open(out + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(log) + "\n")
    print("\n".join(log))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
