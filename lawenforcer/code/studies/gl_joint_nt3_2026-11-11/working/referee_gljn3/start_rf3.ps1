# Referee of GL-JN3: start one engine worker detached. Usage: start_rf3.ps1 <r0|r1> <run number>
# Refuses if two python processes of the referee are running or the last start was under 75 s ago.
param([string]$w, [int]$run)
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$mine = @(Get-CimInstance Win32_Process | Where-Object { $_.Name -like 'python*' -and $_.CommandLine -like '*rf3_*' })
if ($mine.Count -ge 2) { Write-Output "REFUSED: $($mine.Count) python processes of the referee are running"; exit 1 }
$now = [int][double]::Parse((Get-Date -UFormat %s))
$lastf = Join-Path $here 'last_start.txt'
if (Test-Path $lastf) {
  $last = [int](Get-Content $lastf -TotalCount 1)
  if ($now - $last -lt 75) { Write-Output "REFUSED: last start $($now - $last) s ago"; exit 1 }
}
$con = Join-Path $here "server_${w}_run${run}_console.txt"
$err = Join-Path $here "server_${w}_run${run}_stderr.txt"
if ((Test-Path $con) -or (Test-Path $err)) { Write-Output "REFUSED: $con exists"; exit 1 }
$env:PYTHONPATH = '<repo>\spectral_route_2026-09\scripts\_deps'
$env:OMP_NUM_THREADS = '1'; $env:OPENBLAS_NUM_THREADS = '1'; $env:MKL_NUM_THREADS = '1'
$py = '<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe'
Set-Content -Path $lastf -Value $now -Encoding ascii
$p = Start-Process -FilePath $py -ArgumentList '-B', 'rf3_server.py', $w -WorkingDirectory $here `
  -RedirectStandardOutput $con -RedirectStandardError $err -WindowStyle Hidden -PassThru
Write-Output "started $w run $run pid $($p.Id) at $((Get-Date).ToUniversalTime().ToString('yyyy-MM-ddTHH:mm:ssZ'))"
