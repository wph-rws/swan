<#
.SYNOPSIS
Sets up the scheduled task \SWAN\VTune, which runs VTune jobs with
administrator rights without asking each time.

.DESCRIPTION
Run once, with administrator rights; "vtune_profile.py --install" does that
and Windows asks for permission one time. The script copies vtune_job.ps1
from its own folder to C:\ProgramData\swan-vtune, where only administrators
can change it, and registers the task for the user who is logged on, with
the highest rights, started only on demand (schtasks /run).

What this opens up: any program of that user can now start the task, and the
task runs a swan.exe from C:\temp\swan-win with administrator rights. That
folder is writable by the user, so the task is a way around the question of
Windows for anything that can write there. vtune_job.ps1 limits the task to
VTune on swan.exe, but cannot check what that swan.exe does.

To remove the task, with administrator rights:
  Unregister-ScheduledTask -TaskPath '\SWAN\' -TaskName 'VTune' -Confirm:$false
  Remove-Item -Recurse C:\ProgramData\swan-vtune
#>
$ErrorActionPreference = 'Stop'
$source = Split-Path -Parent $MyInvocation.MyCommand.Path
$dest = 'C:\ProgramData\swan-vtune'

New-Item -ItemType Directory -Force -Path $dest | Out-Null
Copy-Item -Force (Join-Path $source 'vtune_job.ps1') $dest
# Administrators and SYSTEM may change the folder, users may only read it.
& icacls.exe $dest /inheritance:r /grant:r '*S-1-5-32-544:(OI)(CI)F' '*S-1-5-18:(OI)(CI)F' `
    '*S-1-5-32-545:(OI)(CI)RX' | Out-Null
if ($LASTEXITCODE -ne 0) { throw 'icacls failed' }

# The user who is logged on, also when this window runs elevated.
$user = (Get-CimInstance Win32_ComputerSystem).UserName
$action = New-ScheduledTaskAction -Execute 'powershell.exe' `
    -Argument "-NoProfile -ExecutionPolicy Bypass -WindowStyle Hidden -File `"$dest\vtune_job.ps1`""
$principal = New-ScheduledTaskPrincipal -UserId $user -LogonType Interactive -RunLevel Highest
$settings = New-ScheduledTaskSettingsSet -AllowStartIfOnBatteries -DontStopIfGoingOnBatteries `
    -ExecutionTimeLimit (New-TimeSpan -Hours 4) -MultipleInstances IgnoreNew
Register-ScheduledTask -TaskPath '\SWAN\' -TaskName 'VTune' -Action $action -Principal $principal `
    -Settings $settings -Force | Out-Null

Set-Content -LiteralPath (Join-Path $source 'installed.txt') -Value "$(Get-Date -Format o) $user"
