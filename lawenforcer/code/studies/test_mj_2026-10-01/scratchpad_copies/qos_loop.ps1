# Applies qos_set.py (the builder's per-process scheduling hint) to every new msj_run.py / msj_controls.py process of the
# dry runs, once each, checking every 30 s.  No system setting is changed.
$py = '<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe'
$qs = '<home>/AppData/Local/Temp/claude/<project>/<session>/scratchpad/qos_set.py'
$done = @{}
while ($true) {
    $procs = Get-CimInstance Win32_Process -Filter "Name='python.exe'" | Where-Object { $_.CommandLine -match 'msj_(run|controls)\.py' }
    $new = @($procs | Where-Object { -not $done.ContainsKey([int]$_.ProcessId) } | ForEach-Object { [int]$_.ProcessId })
    if ($new.Count -gt 0) {
        $out = & $py $qs @new
        foreach ($i in $new) { $done[$i] = $true }
        Write-Output ("{0} {1}" -f (Get-Date -Format 'HH:mm:ss'), ($out -join ' | '))
    }
    Start-Sleep -Seconds 30
}
