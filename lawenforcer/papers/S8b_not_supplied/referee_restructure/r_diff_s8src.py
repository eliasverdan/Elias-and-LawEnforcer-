"""Referee helper (20 Nov 2026): unified diff of S8_src before and after the restructure.
Run: py -3.11 r_diff_s8src.py  > r_diff_s8src_out.txt
"""
import difflib
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
S8T = HERE.parent.parent / 'S8_why_metrics' / 'tools'
pre = (S8T / 'S8_src_pre_restructure_2026-11-20.tex').read_text(encoding='utf-8').splitlines()
post = (S8T / 'S8_src.tex').read_text(encoding='utf-8').splitlines()
for line in difflib.unified_diff(pre, post, 'pre_restructure', 'S8_src', n=1, lineterm=''):
    print(line)
