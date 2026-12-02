"""Test WR helper: opt the given worker processes (our own python3.11 workers) out of Windows' per-process power
throttling (EcoQoS), via SetProcessInformation(ProcessPowerThrottling) with ControlMask = EXECUTION_SPEED and
StateMask = 0. Changes nothing system-wide. Usage: py -3.11 no_throttle.py PID [PID ...]"""
import ctypes, sys
from ctypes import wintypes

class PPTS(ctypes.Structure):
    _fields_ = [('Version', wintypes.ULONG), ('ControlMask', wintypes.ULONG), ('StateMask', wintypes.ULONG)]

k32 = ctypes.WinDLL('kernel32', use_last_error=True)
k32.OpenProcess.restype = wintypes.HANDLE
PROCESS_SET_INFORMATION = 0x0200
ProcessPowerThrottling = 4
for pid in map(int, sys.argv[1:]):
    h = k32.OpenProcess(PROCESS_SET_INFORMATION, False, pid)
    if not h:
        print(pid, 'OpenProcess failed', ctypes.get_last_error()); continue
    st = PPTS(1, 1, 0)
    ok = k32.SetProcessInformation(h, ProcessPowerThrottling, ctypes.byref(st), ctypes.sizeof(st))
    print(pid, 'ok' if ok else 'failed %d' % ctypes.get_last_error())
    k32.CloseHandle(h)
