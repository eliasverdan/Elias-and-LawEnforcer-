"""Referee NP2: tiny helper. Out(name) prints to stdout and keeps the text; save() writes <name>_run1_output.txt
(UTF-8, LF) beside the scripts in this folder only."""
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent


class Out:
    def __init__(self, name):
        self.name = name
        self.lines = []
        try:
            sys.stdout.reconfigure(encoding='utf-8')
        except Exception:
            pass

    def __call__(self, *a):
        s = ' '.join(str(x) for x in a)
        print(s, flush=True)
        self.lines.append(s)

    def save(self, suffix='run1_output'):
        p = HERE / f'{self.name}_{suffix}.txt'
        p.write_text('\n'.join(self.lines) + '\n', encoding='utf-8', newline='\n')
        return p
