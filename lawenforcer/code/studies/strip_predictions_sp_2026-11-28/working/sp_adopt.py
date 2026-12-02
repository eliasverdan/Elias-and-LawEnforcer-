"""Test SP (DEVIATIONS_SP D1): adopt driver processes that kept running after their worker was stopped. Waits for each
PID to exit, then writes out/jobs/<id>.done with rc 0 if the driver's output file is complete (its log ends in 'done'),
else rc 1, and removes the lock. Usage: py -3.11 -B sp_adopt.py ID=PID [ID=PID ...]"""
import sys, time, json, ctypes, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sp_common as SC     # noqa: E402
k32 = ctypes.WinDLL('kernel32')


def alive(pid):
    h = k32.OpenProcess(0x1000, False, pid)   # PROCESS_QUERY_LIMITED_INFORMATION
    if not h:
        return False
    code = ctypes.c_ulong()
    k32.GetExitCodeProcess(h, ctypes.byref(code)); k32.CloseHandle(h)
    return code.value == 259                  # STILL_ACTIVE


todo = dict(a.split('=') for a in sys.argv[1:])
t0 = time.time()
while todo:
    for jid, pid in list(todo.items()):
        if not alive(int(pid)):
            lg = (SC.LOGS / f'{jid}.txt').read_text(encoding='utf-8', errors='replace').strip().splitlines()
            ok = bool(lg) and 'done' in lg[-1]
            if '.inf' in jid:                      # sp_inf ends with sp_thm's JSON: its output file decides
                P, tg = jid.rsplit('.inf', 1)
                ok = (SC.OUT / f'SP_{P}_thm_{tg}.json').exists()
            (SC.JOBS / f'{jid}.done').write_text(json.dumps(dict(rc=0 if ok else 1, sec=None, adopted=True,
                                                                 utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))),
                                                 encoding='utf-8')
            try:
                (SC.JOBS / f'{jid}.lock').unlink()
            except FileNotFoundError:
                pass
            print(jid, 'adopted rc', 0 if ok else 1, flush=True)
            del todo[jid]
    time.sleep(10)
