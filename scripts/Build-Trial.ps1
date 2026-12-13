#Requires -Version 7.0
[CmdletBinding()]
param(
    [Parameter(Mandatory)][string]$Jobs,
    [Parameter(Mandatory)][string]$OutputDirectory,
    [string]$PythonPath,
    [string]$SolverPath,
    [switch]$ReuseJobs
)
$ErrorActionPreference = 'Stop'
$project = Split-Path -Parent $PSScriptRoot
if (-not $IsWindows) { throw 'The trial launcher requires Windows x64.' }
if (-not $PythonPath) { $PythonPath = Join-Path $project '.venv\Scripts\python.exe' }
if (-not $SolverPath) { $SolverPath = Join-Path $project 'target\release\soil-fem-3d.exe' }
$python = (Resolve-Path -LiteralPath $PythonPath).Path
$solver = (Resolve-Path -LiteralPath $SolverPath).Path
$output = [IO.Path]::GetFullPath($OutputDirectory, $PWD.Path)
$root = [IO.Path]::GetFullPath($Jobs, $PWD.Path)
if ([IO.Path]::GetExtension($output) -or (Test-Path -LiteralPath $output) -or (Test-Path -LiteralPath "$output.zip")) {
    throw 'Use a new output directory name without an extension and a free .zip path.'
}
if (-not $ReuseJobs) {
    if (Test-Path -LiteralPath $root) { throw 'Use a fresh jobs directory or -ReuseJobs.' }
    New-Item -ItemType Directory -Path $root | Out-Null
    foreach ($sample in 'Column','MccColumn','WetCycle','WetRefined','SeepageReset') {
        $options = @{ StageStress = $true }
        if ($sample -eq 'MccColumn') { $options = @{ StageMcc = $true } }
        $job = Join-Path $root $sample
        & "$PSScriptRoot\Invoke-Stages.ps1" -Example $sample -SolverPath $solver -PythonPath $python -OutputDirectory $job -StageReport @options
        if (-not (Test-Path -LiteralPath "$job\report.html")) { throw "No report for $sample" }
    }
}
& $python -X utf8 "$PSScriptRoot\trial_pack.py" $root $solver $output
if ($LASTEXITCODE -ne 0) { throw 'Could not verify and package the trial.' }
