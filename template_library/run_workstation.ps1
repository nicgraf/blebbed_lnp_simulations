# Build the whole template library on one Windows workstation: several MATLAB workers run
# side by side, each takes every Workers-th particle, then one merge.
# (Windows version of run_workstation.sh; works in Windows PowerShell 5.1 and PowerShell 7.)
#
# From the repo folder, in PowerShell:
#   powershell -ExecutionPolicy Bypass -File template_library\run_workstation.ps1 -Workers 6 -Threads 4
#
# Parameters (defaults in brackets):
#   -Out         output folder                    [<repo>\lnp_meshes\templates]
#   -Workers     MATLAB processes at once         [4]
#   -Threads     threads per process              [4]   Workers x Threads <= physical cores
#   -Matlab      matlab.exe                       [on PATH, else newest C:\Program Files\MATLAB\*\bin\matlab.exe]
#   -NanobemDir  nanobem24_patched folder         [~\Documents\MATLAB\nanobem24_patched]
#
# Memory: a worker on the largest particles may need ~15-20 GB (estimate), so keep
# Workers x 20 GB below the machine's RAM.
# Resumable: run it again with the same -Out and finished particles are skipped
# (-Workers may change between runs). Don't run two copies on the same -Out at once.
# Signing out of Windows stops the workers; locking the screen or disconnecting Remote
# Desktop does not. Make sure the machine doesn't go to sleep.

param(
    [string]$Out = "",
    [int]$Workers = 4,
    [int]$Threads = 4,
    [string]$Matlab = "",
    [string]$NanobemDir = ""
)
$ErrorActionPreference = 'Stop'

$Repo = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
if (-not $Out) { $Out = Join-Path $Repo 'lnp_meshes\templates' }
$Logs = Join-Path $Out 'logs'
New-Item -ItemType Directory -Force -Path $Logs | Out-Null
$Out = (Resolve-Path $Out).Path
$Logs = Join-Path $Out 'logs'
if ($NanobemDir) { $env:NANOBEM_DIR = (Resolve-Path $NanobemDir).Path }   # read by setup_template_paths.m

# ---- find MATLAB ----
if (-not $Matlab) {
    $cmd = Get-Command matlab -ErrorAction SilentlyContinue
    if ($cmd) {
        $Matlab = $cmd.Source
    } else {
        $found = Get-ChildItem 'C:\Program Files\MATLAB\*\bin\matlab.exe' -ErrorAction SilentlyContinue |
                 Sort-Object FullName | Select-Object -Last 1
        if ($found) { $Matlab = $found.FullName }
    }
}
if (-not $Matlab -or -not (Test-Path $Matlab)) {
    throw "matlab.exe not found; pass -Matlab 'C:\Program Files\MATLAB\R20xxx\bin\matlab.exe'"
}

# MATLAB char literals: backslashes are literal, a single quote is doubled
function Q([string]$s) { "'" + $s.Replace("'", "''") + "'" }
$addp = "addpath(fullfile($(Q $Repo),'template_library'));"

Write-Host "repo   $Repo"
Write-Host "out    $Out"
Write-Host "matlab $Matlab"
Write-Host "$Workers workers x $Threads threads, logs in $Logs\worker_N.log"

# ---- start the workers ----
$procs = @()
for ($i = 1; $i -le $Workers; $i++) {
    $stmt = "$addp build_template_library($(Q $Repo), $(Q $Out), $i, $Workers, 'Threads', $Threads)"
    $procs += Start-Process -FilePath $Matlab -ArgumentList @('-batch', "`"$stmt`"") `
        -RedirectStandardOutput (Join-Path $Logs "worker_$i.log") `
        -RedirectStandardError  (Join-Path $Logs "worker_$i.err.log") `
        -NoNewWindow -PassThru
}
$procs | Wait-Process

# ---- check the workers ----
$failed = $false
for ($i = 1; $i -le $Workers; $i++) {
    $log = Join-Path $Logs "worker_$i.log"
    $ok = (Test-Path $log) -and (Select-String -Path $log -SimpleMatch "task $i done" -Quiet)
    if (-not $ok) {
        Write-Host "worker $i did not finish; see $log and worker_$i.err.log"
        $failed = $true
    }
}
$n = @(Get-ChildItem -Path $Out -Recurse -Filter '*_tmpl.mat').Count
Write-Host "workers done; built: $n particles (1498 when complete)"
if ($failed) { Write-Host "some workers failed; merging what exists" }
if (Test-Path (Join-Path $Out 'failed_task*.txt')) { Write-Host "particle failures: $Out\failed_task*.txt" }

# ---- merge ----
$ErrorActionPreference = 'Continue'   # PowerShell 5.1 would otherwise stop on MATLAB's stderr warnings
$stmt = "$addp merge_template_library($(Q $Repo), $(Q $Out), fullfile($(Q $Out),'template_library.mat'))"
& $Matlab -batch $stmt 2>&1 | Tee-Object -FilePath (Join-Path $Logs 'merge.log')
