# Test GL-JN4: start one neutrino-side process detached (machinery only; python 3.11 without SR/scripts/_deps).
# Usage: start_nu.ps1 <console tag> <gljn4_nu.py arguments...>     e.g. start_nu.ps1 s3_c1_it0_run1 s3 1 it0 1
# Refuses if two python processes of this test are running, or the last start was less than 75 s ago.
param([string]$tag, [Parameter(ValueFromRemainingArguments = $true)][string[]]$rest)
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$mine = @(Get-CimInstance Win32_Process | Where-Object { $_.Name -like 'python*' -and $_.CommandLine -like '*gljn4_*' })
if ($mine.Count -ge 2) { Write-Output "REFUSED: $($mine.Count) python processes of this test are running"; exit 1 }
$now = [int][double]::Parse((Get-Date -UFormat %s))
$lastf = Join-Path $here 'last_start.txt'
if (Test-Path $lastf) {
  $last = [int](Get-Content $lastf -TotalCount 1)
  if ($now - $last -lt 75) { Write-Output "REFUSED: last start $($now - $last) s ago"; exit 1 }
}
$con = Join-Path $here "nu_${tag}_console.txt"
$err = Join-Path $here "nu_${tag}_stderr.txt"
if ((Test-Path $con) -or (Test-Path $err)) { Write-Output "REFUSED: $con exists"; exit 1 }
Remove-Item Env:PYTHONPATH -ErrorAction SilentlyContinue
$env:OMP_NUM_THREADS = '1'; $env:OPENBLAS_NUM_THREADS = '1'; $env:MKL_NUM_THREADS = '1'
Set-Content -Path $lastf -Value $now -Encoding ascii
$al = @('-3.11', '-B', 'gljn4_nu.py') + $rest
$p = Start-Process -FilePath 'py' -ArgumentList $al -WorkingDirectory $here `
  -RedirectStandardOutput $con -RedirectStandardError $err -WindowStyle Hidden -PassThru
Write-Output "started nu $tag ($rest) pid $($p.Id) at $((Get-Date).ToUniversalTime().ToString('yyyy-MM-ddTHH:mm:ssZ'))"
