"""Wait (idle) until <chainlog> has <n> lines, then run tl_chain.py <chainfile> in this process's place.
Usage: py -3.11 tl_after.py <chainlog> <n> <chainfile>"""
import sys, time, pathlib, subprocess
HERE = pathlib.Path(__file__).resolve().parent
log, n, chain = HERE / sys.argv[1], int(sys.argv[2]), sys.argv[3]
while not (log.exists() and len(log.read_text(encoding='utf-8').splitlines()) >= n):
    time.sleep(20)
subprocess.call([sys.executable, '-B', str(HERE / 'tl_chain.py'), chain], cwd=str(HERE))
