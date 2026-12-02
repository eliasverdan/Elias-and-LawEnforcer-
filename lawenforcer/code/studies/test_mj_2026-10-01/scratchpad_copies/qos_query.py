"""Read-only: query the power-throttling (EcoQoS) state of the running python.exe processes (no setting is changed)."""
import ctypes
import ctypes.wintypes as wt
import subprocess

k32 = ctypes.WinDLL('kernel32', use_last_error=True)


class PPTS(ctypes.Structure):
    _fields_ = [('Version', wt.ULONG), ('ControlMask', wt.ULONG), ('StateMask', wt.ULONG)]


PROCESS_QUERY_LIMITED_INFORMATION = 0x1000
ProcessPowerThrottling = 4
k32.OpenProcess.restype = wt.HANDLE
k32.GetProcessInformation.argtypes = [wt.HANDLE, ctypes.c_int, ctypes.c_void_p, wt.DWORD]
k32.GetProcessInformation.restype = wt.BOOL
k32.GetPriorityClass.argtypes = [wt.HANDLE]
out = subprocess.run(['tasklist', '/FI', 'IMAGENAME eq python.exe', '/FO', 'CSV', '/NH'], capture_output=True, text=True).stdout
pids = [int(l.split('","')[1]) for l in out.strip().splitlines() if l.startswith('"python.exe"')]
for pid in pids:
    h = k32.OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, False, pid)
    if not h:
        print(pid, 'open failed', ctypes.get_last_error())
        continue
    st = PPTS(1, 0, 0)
    ok = k32.GetProcessInformation(h, ProcessPowerThrottling, ctypes.byref(st), ctypes.sizeof(st))
    print(pid, 'ok' if ok else 'query failed %d' % ctypes.get_last_error(), 'ControlMask 0x%x StateMask 0x%x' % (st.ControlMask, st.StateMask),
          'priority class 0x%x' % k32.GetPriorityClass(h))
    k32.CloseHandle(h)
