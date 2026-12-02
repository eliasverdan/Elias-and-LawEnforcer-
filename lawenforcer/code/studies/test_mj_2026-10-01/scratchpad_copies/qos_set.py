"""Per-process scheduling hint for the builder's own dry-run processes (no system setting is changed; nothing persists):
for each PID given, opt the process out of Windows' execution-speed power throttling (so that it may run on the idle
performance cores instead of only the four efficiency cores) and lower its priority class to BELOW_NORMAL (so that the
user's own work keeps precedence)."""
import ctypes
import ctypes.wintypes as wt
import sys

k32 = ctypes.WinDLL('kernel32', use_last_error=True)


class PPTS(ctypes.Structure):
    _fields_ = [('Version', wt.ULONG), ('ControlMask', wt.ULONG), ('StateMask', wt.ULONG)]


PROCESS_SET_INFORMATION = 0x0200
PROCESS_QUERY_LIMITED_INFORMATION = 0x1000
ProcessPowerThrottling = 4
PROCESS_POWER_THROTTLING_EXECUTION_SPEED = 0x1
BELOW_NORMAL_PRIORITY_CLASS = 0x4000
k32.OpenProcess.restype = wt.HANDLE
k32.SetProcessInformation.argtypes = [wt.HANDLE, ctypes.c_int, ctypes.c_void_p, wt.DWORD]
k32.SetProcessInformation.restype = wt.BOOL
k32.SetPriorityClass.argtypes = [wt.HANDLE, wt.DWORD]
k32.SetPriorityClass.restype = wt.BOOL
for a in sys.argv[1:]:
    pid = int(a)
    h = k32.OpenProcess(PROCESS_SET_INFORMATION | PROCESS_QUERY_LIMITED_INFORMATION, False, pid)
    if not h:
        print(pid, 'open failed', ctypes.get_last_error())
        continue
    st = PPTS(1, PROCESS_POWER_THROTTLING_EXECUTION_SPEED, 0)
    ok1 = k32.SetProcessInformation(h, ProcessPowerThrottling, ctypes.byref(st), ctypes.sizeof(st))
    ok2 = k32.SetPriorityClass(h, BELOW_NORMAL_PRIORITY_CLASS)
    print(pid, 'throttling off' if ok1 else 'throttling call failed %d' % ctypes.get_last_error(),
          '; below-normal priority' if ok2 else '; priority call failed %d' % ctypes.get_last_error())
    k32.CloseHandle(h)
