"""Referee VC: parse the referee scripts (syntax only; nothing imported or run)."""
import ast
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
for f in sorted(HERE.glob('ref_*.py')):
    try:
        ast.parse(f.read_text(encoding='utf-8'))
        print(f'{f.name}: ok')
    except SyntaxError as e:
        print(f'{f.name}: SYNTAX ERROR {e}')
