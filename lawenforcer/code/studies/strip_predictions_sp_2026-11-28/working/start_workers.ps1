# Test SP: start N detached job workers (sp_sched.py worker k), one thread each. Usage: powershell -ExecutionPolicy Bypass -File start_workers.ps1 [N]
# Each worker opts itself and every child it starts out of Windows' power throttling (as Test WR's DEVIATIONS_WR D2).
param([int]$N = 4)
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$env:OPENBLAS_NUM_THREADS = '1'; $env:OMP_NUM_THREADS = '1'; $env:MKL_NUM_THREADS = '1'
for ($k = 0; $k -lt $N; $k++) {
    $stamp = (Get-Date).ToUniversalTime().ToString('yyyyMMddTHHmmss')
    $p = Start-Process -FilePath 'py' -ArgumentList '-3.11', '-B', 'sp_sched.py', 'worker', "$k" -WorkingDirectory $here `
        -RedirectStandardOutput (Join-Path $here "logs\worker_${k}_${stamp}_log.txt") `
        -RedirectStandardError (Join-Path $here "logs\worker_${k}_${stamp}_err.txt") -WindowStyle Hidden -PassThru
    "worker $k pid $($p.Id)"
    Start-Sleep -Seconds 3
}
