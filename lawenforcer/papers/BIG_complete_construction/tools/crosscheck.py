"""Cross-check a draft's \\bibitem lines against INSPIRE (or Crossref) and enrich them.

For each entry with an \\arxiv{} or \\doi{} identifier, the record is fetched (cached, as in inspire_bib.py) and
compared: year, volume, first page, DOI and arXiv id. Missing DOIs or arXiv ids are added. The entry's own wording
(authors, title) is kept. Entries without an identifier are listed for a manual check.

Usage: python crosscheck.py items.tex out.tex
Writes out.tex (enriched entries) and prints one line per entry: OK, ENRICHED, MISMATCH (with details) or MANUAL.
"""
import re
import sys
import urllib.parse

import inspire_bib as ib


def parse(line):
    d = {"key": re.match(r"\\bibitem\{([^}]*)\}", line).group(1)}
    m = re.search(r"\\arxiv\{([^}]*)\}", line)
    d["arxiv"] = m.group(1) if m else None
    m = re.search(r"\\doi\{([^}]*)\}", line)
    d["doi"] = m.group(1) if m else None
    years = re.findall(r"\((1[89]\d\d|20\d\d)\)", line)
    d["year"] = years[0] if years else None
    m = re.search(r"\s(\d+)(?:,\s*no\.~?\d+)?\s+\((?:1[89]\d\d|20\d\d)\)\s+([A-Za-z]?\d+)", line)
    d["vol"], d["page"] = (m.group(1), m.group(2)) if m else (None, None)
    return d


def inspire_record(key, q):
    url = ("https://inspirehep.net/api/literature?size=3&fields=" + ib.FIELDS + "&q=" + urllib.parse.quote(q))
    data = ib.fetch(url, key)
    hits = data["hits"]["hits"]
    return hits[0]["metadata"] if hits else None


def main(src, out):
    lines = [l.rstrip("\n") for l in open(src, encoding="utf-8") if l.startswith("\\bibitem{")]
    res = []
    for line in lines:
        d = parse(line)
        q = ("arxiv:" + d["arxiv"]) if d["arxiv"] else (("doi:" + d["doi"]) if d["doi"] else None)
        if not q:
            print("%-30s MANUAL (no identifier)" % d["key"])
            res.append(line)
            continue
        md = inspire_record(d["key"], q)
        if md is None:
            print("%-30s MANUAL (not on INSPIRE: %s)" % (d["key"], q))
            res.append(line)
            continue
        pub, _ = ib.pick_pub(md)
        flags, add = [], []
        if pub:
            if d["year"] and pub.get("year") and str(pub["year"]) != d["year"]:
                flags.append("year %s vs INSPIRE %s" % (d["year"], pub["year"]))
            if d["vol"] and pub.get("journal_volume") and pub["journal_volume"] != d["vol"]:
                flags.append("volume %s vs %s" % (d["vol"], pub["journal_volume"]))
            pg = str(pub.get("artid") or pub.get("page_start") or "")
            if d["page"] and pg and pg.lstrip("0") != d["page"].lstrip("0"):
                flags.append("page %s vs %s" % (d["page"], pg))
        idoi = ib.pick_doi(md)
        if idoi and d["doi"] and idoi.lower() != d["doi"].lower():
            flags.append("doi %s vs %s" % (d["doi"], idoi))
        ax = md.get("arxiv_eprints", [])
        iax = ax[0]["value"] if ax else None
        if iax and d["arxiv"] and iax != d["arxiv"]:
            flags.append("arxiv %s vs %s" % (d["arxiv"], iax))
        new = line
        if iax and not d["arxiv"]:
            add.append(r"\arxiv{%s}" % iax)
        if idoi and not d["doi"]:
            add.append(r"\doi{%s}" % idoi)
        if add:
            new = new.rstrip(".") + ", " + ", ".join(add) + "."
        status = "MISMATCH " + "; ".join(flags) if flags else ("ENRICHED" if add else "OK")
        first = md["authors"][0]["full_name"] if md.get("authors") else ""
        print("%-30s %s  [%s %s]" % (d["key"], status, first, pub.get("year") if pub else ""))
        res.append(new)
    with open(out, "w", encoding="utf-8") as f:
        f.write("\n".join(res) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
