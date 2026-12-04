# E3F N9/N12: stop e3f_driver3 once it has launched its N2 multi-starts, so that its Phase E (the full N2 flows of
# B(0) and T2(0)) never starts. The multi-start process itself is left running (it is a separate process).
# Usage: powershell -File e3f_stop_phaseE.ps1   (log: e3f_stop_phaseE_run1_output.txt)
$log = Join-Path $PSScriptRoot 'e3f_stop_phaseE_run1_output.txt'
function Say($s) { $line = "$s  [$(Get-Date -Format o)]"; Add-Content -Path $log -Value $line -Encoding utf8; $line }
Say 'waiting for e3f_driver3 to launch e3f_multistart.py on the N2 band files'
while ($true) {
    $ms = @(Get-CimInstance Win32_Process -Filter "Name='python.exe'" |
            Where-Object { $_.CommandLine -like '*e3f_multistart.py*e3f_bands_N2_R_run*' })
    if ($ms.Count -gt 0) { break }
    $d3 = @(Get-CimInstance Win32_Process -Filter "Name='python.exe'" | Where-Object { $_.CommandLine -like '*e3f_driver3.py*' })
    if ($d3.Count -eq 0) { Say 'e3f_driver3 is no longer running and never launched the N2 multi-starts; nothing stopped'; exit 1 }
    Start-Sleep -Seconds 5
}
Say "N2 multi-start running: pid $($ms[0].ProcessId): $($ms[0].CommandLine)"
$d3 = @(Get-CimInstance Win32_Process -Filter "Name='python.exe'" | Where-Object { $_.CommandLine -like '*e3f_driver3.py*' })
foreach ($p in $d3) {
    Stop-Process -Id $p.ProcessId -Force
    Say "stopped e3f_driver3 (pid $($p.ProcessId)); Phase E not run (N9)"
}
$eng = @(Get-CimInstance Win32_Process -Filter "Name='python.exe'" | Where-Object { $_.CommandLine -like '*e3f_engine.py n2*' })
Say "engine n2 processes still running after the stop: $($eng.Count)"
