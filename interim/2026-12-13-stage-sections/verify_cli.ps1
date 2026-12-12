param(
    [Parameter(Mandatory)][string]$OutputDirectory,
    [string]$PythonPath = '.venv\Scripts\python.exe',
    [string]$SolverPath = 'target\release\soil-fem-3d.exe'
)
$ErrorActionPreference = 'Stop'
$python = (Resolve-Path -LiteralPath $PythonPath).Path
$solver = (Resolve-Path -LiteralPath $SolverPath).Path
$out = [IO.Path]::GetFullPath($OutputDirectory)
if (Test-Path -LiteralPath $out) { throw "Output exists: $out" }

# Reuse the accepted initial column and its independent audit. This fixture
# also exercises the default and the diagnostics-only execution paths.
& "$PSScriptRoot\..\2026-12-12-stage-diagnostics\verify_cli.ps1" -OutputDirectory $out -PythonPath $python -SolverPath $solver
foreach ($mode in 'default','enabled','incomplete') {
    if (Test-Path -LiteralPath "$out\$mode\stage-section.html") {
        throw "Unexpected section in $mode"
    }
}
$options = @{
    GroundRun = "$out\initial"
    PythonPath = $python
    SolverPath = $solver
    StageSection = $true
}
foreach ($mode in 'section only','both') {
    $dir = Join-Path $out $mode
    & scripts\Invoke-Stages.ps1 @options -StageFile examples\stages-geostatic-column.json -OutputDirectory $dir -StageDiagnostics:($mode -eq 'both')
    if (-not (Test-Path -LiteralPath "$dir\accepted-stage-run.json")) { throw 'Missing accepted result' }
    if ((Test-Path -LiteralPath "$dir\stage-diagnostics.html") -ne ($mode -eq 'both')) { throw 'Wrong diagnostics switch' }
    $report = Get-Content -LiteralPath "$dir\stage-section.html" -Raw
    $digest = (Get-FileHash -LiteralPath "$dir\stage-results.json").Hash.ToLowerInvariant()
    if (-not $report.Contains('"schema":"soil-fem-stage-section/1"') -or -not $report.Contains($digest)) {
        throw 'Wrong section identity'
    }
}
$failed = Join-Path $out 'incomplete with section'
$stopped = $false
$PSNativeCommandUseErrorActionPreference = $false
try {
    & scripts\Invoke-Stages.ps1 @options -StageFile "$out\stop.json" -OutputDirectory $failed -StageDiagnostics
} catch {
    if ($_.Exception.Message -notlike 'Staged FEM incomplete*') { throw }
    $stopped = $true
}
if (-not $stopped -or (Test-Path -LiteralPath "$failed\stage-section.html") -or (Test-Path -LiteralPath "$failed\accepted-stage-run.json") -or -not (Test-Path -LiteralPath "$failed\stage-diagnostics.html")) {
    throw 'Incorrect incomplete run handling'
}
Write-Host 'Stage section CLI checks passed'
