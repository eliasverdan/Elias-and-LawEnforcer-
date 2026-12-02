# Referee 2, S7: labels / refs / cites / leftover symbols.
import re, sys
BS = chr(92)
t = open(sys.argv[1], encoding='utf8').read()
labs = set(re.findall(BS*2 + r'label\{([^}]+)\}', t))
refs = re.findall(BS*2 + r'ref\{([^}]+)\}', t)
print("refs without label:", set(refs) - labs)
print("labels never referenced:", sorted(labs - set(refs)))
cites = set(x.strip() for c in re.findall(BS*2 + r'cite(?:\[[^\]]*\])?\{([^}]+)\}', t) for x in c.split(','))
bib = set(re.findall(BS*2 + r'bibitem\{([^}]+)\}', t))
print("cited not in bib:", cites - bib, "; bib not cited:", bib - cites)
# typed references: does the word before \ref match the label prefix?
pref = {'thm': 'Theorem', 'lem': 'Lemma', 'prop': 'Proposition', 'rem': 'Remark', 'cor': 'Corollary', 'sec': 'Section',
        'tab': 'Table', 'eq': 'eq'}
for m in re.finditer(r'([A-Za-z]+)s?~' + BS*2 + r'ref\{([a-z]+):([^}]+)\}', t):
    word, p, name = m.groups()
    exp = pref.get(p)
    if exp and not word.startswith(exp[:5]) and not (word.startswith('Section') and p == 'sec'):
        line = t[:m.start()].count('\n') + 1
        print("  typed-ref mismatch at line", line, ":", m.group(0))
for i, l in enumerate(t.split('\n'), 1):
    if re.search(BS*2 + r'delta(?![_a-zA-Z])', l) or re.search(BS*2 + r'lambda(?![a-zA-Z])', l) or re.search(BS*2 + r'mu(?![a-zA-Z])', l):
        print(i, l[:160])
