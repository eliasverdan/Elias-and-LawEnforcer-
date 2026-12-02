"""Scoping FUB, case A: one Majorana case of fub_mp.py run on its own, to finish the grid's extreme case in time.
Same code (fub_mp.py's source is executed with the case list cut to one case and the fit list to F:0.7); the
pre-registration in fub_mp.py's header applies unchanged. Output to out/fub_mp_sub_N<N>.jsonl.
Usage: py -3.11 fub_mp_sub.py N H|S|D > out/fub_mp_sub_N<N>_<case>_run1_output.txt
"""
import sys, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
N_ARG = int(sys.argv[1]); CASE = sys.argv[2]
one = {'D': "(0.5681, 'D')", 'S': "(0.5681, 'S')", 'H': "(1e-5, 'H')"}[CASE]
src = (HERE / 'fub_mp.py').read_text(encoding='utf-8')
src = src.replace("CASES = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]", "CASES = [%s]" % one)
src = src.replace("FITS = ['F:0.7', \"F':0.5\"]", "FITS = ['F:0.7']")
src = src.replace("('fub_mp_N%d.jsonl' % N)", "('fub_mp_sub_N%d.jsonl' % N)")
assert ("CASES = [%s]" % one) in src and "FITS = ['F:0.7']" in src and 'fub_mp_sub_N%d' in src
sys.argv = [str(HERE / 'fub_mp.py'), str(N_ARG)]
exec(compile(src, str(HERE / 'fub_mp.py'), 'exec'), {'__name__': '__main__', '__file__': str(HERE / 'fub_mp.py')})
