# Runs the overnight tests (tests\night.py) every day at 23:30 as a scheduled task of this user, without a window and
# without administrator rights.
#
#   powershell -ExecutionPolicy Bypass -File tests\night_task.ps1 -Install   switch it on
#   powershell -ExecutionPolicy Bypass -File tests\night_task.ps1 -Remove    switch it off; a running night ends with it
#   powershell -ExecutionPolicy Bypass -File tests\night_task.ps1 -Status    is it on, when does it run, what came out
#   (-WhatIf after -Install or -Remove only says what would be done)
#
# It wakes nothing up: when the PC sleeps, is off or nobody is logged on at 23:30, that night has no tests. On battery
# it starts, but night.py starts no test until the PC is on mains power again.
[CmdletBinding(SupportsShouldProcess = $true, DefaultParameterSetName = 'Status')]
param(
    [Parameter(ParameterSetName = 'Install', Mandatory = $true)][switch]$Install,
    [Parameter(ParameterSetName = 'Remove', Mandatory = $true)][switch]$Remove,
    [Parameter(ParameterSetName = 'Status')][switch]$Status
)
$ErrorActionPreference = 'Stop'
$name = 'SolverStudio night tests'
$repo = Split-Path -Parent $PSScriptRoot
$task = Get-ScheduledTask -TaskName $name -TaskPath '\' -ErrorAction SilentlyContinue

if ($Install) {
    $python = Join-Path $repo '.venv\Scripts\pythonw.exe'                # (python.exe would open a console window)
    foreach ($f in $python, (Join-Path $repo 'tests\night.py')) {
        if (-not (Test-Path -LiteralPath $f)) { throw "not found: $f" }
    }
    $me = [System.Security.Principal.WindowsIdentity]::GetCurrent().Name
    $line = 'tests\night.py --until 07:00'
    $daily = New-ScheduledTaskTrigger -Daily -At '23:30'
    # local time: as the cmdlet makes it, the start is in UTC and moves to 00:30 when summer time begins
    $daily.StartBoundary = (Get-Date).Date.AddHours(23.5).ToString('yyyy-MM-ddTHH:mm:ss')
    $what = @{
        TaskName    = $name
        TaskPath    = '\'
        Description = "The long tests; report: tests\_out\NIGHT_REPORT.md; switch off: tests\night_task.ps1 -Remove"
        Action      = New-ScheduledTaskAction -Execute $python -Argument $line -WorkingDirectory $repo
        Trigger     = $daily
        # only while this user is logged on (the window tests need the desktop), with ordinary rights
        Principal   = New-ScheduledTaskPrincipal -UserId $me -LogonType Interactive -RunLevel Limited
        # WakeToRun and StartWhenAvailable stay off: a missed night is not made up for in the daytime. night.py ends
        # by 09:00 by itself; the limit of 10 hours only catches a night.py that hangs. Priority 5 is normal: tasks
        # start below normal (7) unless told otherwise, see PRIORITY in night.py
        Settings    = New-ScheduledTaskSettingsSet -AllowStartIfOnBatteries -DontStopIfGoingOnBatteries -Priority 5 `
                          -MultipleInstances IgnoreNew -ExecutionTimeLimit (New-TimeSpan -Hours 10)
    }
    if ($PSCmdlet.ShouldProcess($name, "run $python $line every day at 23:30")) {
        Register-ScheduledTask @what -Force | Out-Null
        $next = (Get-ScheduledTaskInfo -TaskName $name -TaskPath '\').NextRunTime
        "Switched on. Next night: $($next.ToString('yyyy-MM-dd HH:mm'))"
    }
}
elseif ($Remove) {
    if (-not $task) { 'It is not switched on; nothing to remove.' }
    elseif ($PSCmdlet.ShouldProcess($name, 'end a running night and remove the task')) {
        # (its test cases end with it; removed it is in any case, whatever the stop says)
        Stop-ScheduledTask -TaskName $name -TaskPath '\' -ErrorAction SilentlyContinue
        Unregister-ScheduledTask -TaskName $name -TaskPath '\' -Confirm:$false
        'Switched off.'
    }
}
else {
    if ($task) {
        $info = Get-ScheduledTaskInfo -TaskName $name -TaskPath '\'
        $codes = @{ 0 = 'no test failed'; 1 = 'a test failed'; 2 = 'could not work, see the report'
                    3 = 'another copy was running'; 0x41301 = 'running now'; 0x41303 = 'has not run yet'
                    0x41306 = 'was ended by hand' }
        $code = [int64]$info.LastTaskResult
        $text = 'error 0x{0:X}' -f $code
        if ($code -le [int]::MaxValue -and $codes.ContainsKey([int]$code)) { $text = $codes[[int]$code] }
        "Switched on ($($task.State))."
        if ($info.NextRunTime) { "Next night: $($info.NextRunTime.ToString('yyyy-MM-dd HH:mm'))" }
        if ($code -ne 0x41303) { "Last night: $($info.LastRunTime.ToString('yyyy-MM-dd HH:mm')), $text" }
    }
    else { 'Switched off (not installed).' }
    $report = Join-Path $repo 'tests\_out\NIGHT_REPORT.md'
    if (Test-Path -LiteralPath $report) {
        "Report: $report"
        Get-Content -LiteralPath $report -TotalCount 6 -Encoding UTF8 | Where-Object { $_ }
    }
    else { 'No night has run so far.' }
}
