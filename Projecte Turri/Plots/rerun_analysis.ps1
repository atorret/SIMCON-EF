<#
rerun_analysis.ps1 - redo the whole trajectory analysis (all DCD frames) with the
corrected scripts, keeping a backup of the previous results.

NOT run automatically. Start it yourself from PowerShell (Windows, not WSL):

    cd "C:\Users\Usuario\Documents\Arnau\Uni\4rt\SIMCOM\Github\Projecte Turri"
    .\Plots\rerun_analysis.ps1                    # all five systems, every frame
    .\Plots\rerun_analysis.ps1 -Only Step3        # just one (or several: Step3,Q2_N64)
    .\Plots\rerun_analysis.ps1 -Step 10 -Only Step3   # quick test, every 10th frame
    .\Plots\rerun_analysis.ps1 -BaseOnly              # only the first 1 ns, ignoring the
                                                      # parts added by extend_production.sh

By default the first production and every finished extension part are analysed together.

What it does
  1. Copies Plots\<Section>\ and Plots\_output\ to Plots\_backup_<timestamp>\
     (folders starting with "_" are ignored by make_plots.py, so the backup
     never shows up in the report).
  2. Runs  python Plots\run_analysis.py  -> NAMD log data, area per lipid,
     g(r), N(r) and H-bonds (VMD, all frames), then rebuilds the PDF report.
  3. Prints the log lines that matter (warnings / errors).

Takes a while: VMD reads every frame of every system (about 15 min per system
for g(r) + H-bonds is typical; the 192-lipid system is the slowest).
#>
param(
    [string[]]$Only,
    [int]$Step = 1,
    [switch]$SkipVmd,
    [switch]$BaseOnly,
    [switch]$NoBackup
)

$ErrorActionPreference = "Stop"
$plots = $PSScriptRoot
$sections = @("Step3", "Q1_T283K", "Q1_T323K", "Q2_N64", "Q2_N192")
if ($Only) { $sections = $Only }

if (-not $NoBackup) {
    $stamp  = Get-Date -Format "yyyyMMdd_HHmmss"
    $backup = Join-Path $plots "_backup_$stamp"
    New-Item -ItemType Directory -Path $backup | Out-Null
    foreach ($s in $sections + "_output") {
        $src = Join-Path $plots $s
        if (Test-Path $src) { Copy-Item $src -Destination $backup -Recurse }
    }
    Write-Host "Backup of the previous results: $backup"
}

$args_ = @((Join-Path $plots "run_analysis.py"), "--step", $Step)
if ($Only)    { $args_ += @("--only") + $Only }
if ($SkipVmd) { $args_ += "--skip-vmd" }
if ($BaseOnly) { $args_ += "--base-only" }

Write-Host "python $($args_ -join ' ')"
& python @args_ 2>&1 | Tee-Object -FilePath (Join-Path $plots "rerun_analysis.log")
exit $LASTEXITCODE
