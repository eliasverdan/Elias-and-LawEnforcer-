"""Referee helper (20 Nov 2026): what changed in S8_src.tex besides the five scripted replacements?
Rebuilds 'pre with the five blocks replaced by SUMMARY[...]' from restructure_2026-11-20.py (imported as text, not run)
and diffs it against the current tools/S8_src.tex. Every remaining hunk is a hand edit.
Run: py -3.11 r_handedits.py > r_handedits_out.txt   (from this folder)
"""
import ast
import difflib
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
S8T = HERE.parent.parent / 'S8_why_metrics' / 'tools'
pre = (S8T / 'S8_src_pre_restructure_2026-11-20.tex').read_text(encoding='utf-8')
post = (S8T / 'S8_src.tex').read_text(encoding='utf-8')
script = (S8T / 'restructure_2026-11-20.py').read_text(encoding='utf-8')

tree = ast.parse(script)
BLOCKS, SUMMARY = None, {}
for node in tree.body:
    if isinstance(node, ast.Assign):
        tgt = node.targets[0]
        if isinstance(tgt, ast.Name) and tgt.id == 'BLOCKS':
            BLOCKS = ast.literal_eval(node.value)
        if isinstance(tgt, ast.Subscript) and isinstance(tgt.value, ast.Name) and tgt.value.id == 'SUMMARY':
            key = ast.literal_eval(tgt.slice)
            SUMMARY[key] = ast.literal_eval(node.value)

s = pre
for name, a, b in BLOCKS:
    i = s.index(a)
    j = s.index(b, i)
    s = s[:i] + SUMMARY[name] + s[j:]

print('scripted result == current S8_src.tex:', s == post)
for line in difflib.unified_diff(s.splitlines(), post.splitlines(), 'scripted', 'current', n=0, lineterm=''):
    print(line)
