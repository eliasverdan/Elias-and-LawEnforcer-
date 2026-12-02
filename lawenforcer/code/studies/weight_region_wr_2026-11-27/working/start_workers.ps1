# Test WR: start N detached chain workers (phase 1 -> 2 -> 3), one thread each. Usage: powershell -File start_workers.ps1 [N]
param([int]$N = 4)
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$env:OPENBLAS_NUM_THREADS = '1'; $env:OMP_NUM_THREADS = '1'; $env:MKL_NUM_THREADS = '1'
for ($k = 0; $k -lt $N; $k++) {
    $stamp = (Get-Date).ToUniversalTime().ToString('yyyyMMddTHHmmss')
    $p = Start-Process -FilePath 'py' -ArgumentList '-3.11', '-B', 'wr_run.py', 'chain' -WorkingDirectory $here `
        -RedirectStandardOutput (Join-Path $here "worker_${k}_${stamp}_log.txt") `
        -RedirectStandardError (Join-Path $here "worker_${k}_${stamp}_err.txt") -WindowStyle Hidden -PassThru
    "worker $k pid $($p.Id)"
    Start-Sleep -Seconds 20
}
# opt the workers (our own processes only) out of Windows' power throttling (DEVIATIONS_WR D2)
Start-Sleep -Seconds 5
$ids = Get-CimInstance Win32_Process -Filter "Name = 'python3.11.exe'" | Where-Object { $_.CommandLine -like '*wr_run.py*' } | ForEach-Object { $_.ProcessId }
if ($ids) { & py -3.11 (Join-Path $here 'no_throttle.py') @ids }
