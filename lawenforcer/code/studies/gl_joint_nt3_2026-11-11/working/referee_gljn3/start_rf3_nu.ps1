# Referee of GL-JN3: start the neutrino-side driver detached (python 3.11 without SR/scripts/_deps).
# Usage: start_rf3_nu.ps1 <run number>. Refuses if two python processes of the referee are running or the last
# start was under 75 s ago.
param([int]$run)
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$mine = @(Get-CimInstance Win32_Process | Where-Object { $_.Name -like 'python*' -and $_.CommandLine -like '*rf3_*' })
if ($mine.Count -ge 2) { Write-Output "REFUSED: $($mine.Count) python processes of the referee are running"; exit 1 }
$now = [int][double]::Parse((Get-Date -UFormat %s))
$lastf = Join-Path $here 'last_start.txt'
if (Test-Path $lastf) {
  $last = [int](Get-Content $lastf -TotalCount 1)
  if ($now - $last -lt 75) { Write-Output "REFUSED: last start $($now - $last) s ago"; exit 1 }
}
$con = Join-Path $here "nu_run${run}_console.txt"
$err = Join-Path $here "nu_run${run}_stderr.txt"
if ((Test-Path $con) -or (Test-Path $err)) { Write-Output "REFUSED: $con exists"; exit 1 }
Remove-Item Env:PYTHONPATH -ErrorAction SilentlyContinue
$env:OMP_NUM_THREADS = '1'; $env:OPENBLAS_NUM_THREADS = '1'; $env:MKL_NUM_THREADS = '1'
Set-Content -Path $lastf -Value $now -Encoding ascii
$al = @('-3.11', '-B', 'rf3_nu.py', "$run")
$p = Start-Process -FilePath 'py' -ArgumentList $al -WorkingDirectory $here `
  -RedirectStandardOutput $con -RedirectStandardError $err -WindowStyle Hidden -PassThru
Write-Output "started nu run $run pid $($p.Id) at $((Get-Date).ToUniversalTime().ToString('yyyy-MM-ddTHH:mm:ssZ'))"
