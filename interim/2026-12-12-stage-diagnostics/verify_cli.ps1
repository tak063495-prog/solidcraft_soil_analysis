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
$init = Join-Path $out 'initial'
New-Item -ItemType Directory -Path $init | Out-Null
Copy-Item -LiteralPath examples\mc-column-mesh.json -Destination "$init\mesh.json"
Copy-Item -LiteralPath examples\ground-geostatic-mc-column.json -Destination "$init\ground.json"
$case = Get-Content -LiteralPath examples\stages-geostatic-column.json -Raw | ConvertFrom-Json
$case.stages = @()
$case | ConvertTo-Json -Depth 100 | Set-Content -LiteralPath "$init\stages.json" -Encoding utf8NoBOM
& $solver solve-stages "$init\mesh.json" "$init\ground.json" "$init\stages.json" "$init\initial-equilibrium.json"
if ($LASTEXITCODE) { throw 'Equilibration failed' }
& $python tools\export_stages.py "$init\mesh.json" "$init\initial-equilibrium.json" "$init\initial-results"
if ($LASTEXITCODE) { throw 'Initial export failed' }
& $python tools\verify_stage_package.py "$init\mesh.json" "$init\ground.json" "$init\initial-equilibrium.json" "$init\initial-results" --solver $solver
if ($LASTEXITCODE) { throw 'Independent verification failed' }
& $python tools\prepare_model_record.py $init --accepted
if ($LASTEXITCODE) { throw 'Verified inventory failed' }
$options = @{ GroundRun=$init; PythonPath=$python; SolverPath=$solver }
foreach ($mode in 'default','enabled') {
    $dir = Join-Path $out $mode
    & scripts\Invoke-Stages.ps1 @options -StageFile examples\stages-geostatic-column.json -OutputDirectory $dir -StageDiagnostics:($mode -eq 'enabled')
    if (-not (Test-Path -LiteralPath "$dir\accepted-stage-run.json")) { throw "Missing accepted result for $mode" }
    if ((Test-Path -LiteralPath "$dir\stage-diagnostics.html") -ne ($mode -eq 'enabled')) { throw 'Unexpected report presence' }
}

# This input deliberately rejects the first converged increment. With a
# minimum width of 1, the solver must stop without an accepted stage export.
$failed = Join-Path $out 'incomplete'
$case.settings.minimum_increment = 1.0
$case | ConvertTo-Json -Depth 100 | Set-Content -LiteralPath "$out\stop.json" -Encoding utf8NoBOM
$stopped = $false
$PSNativeCommandUseErrorActionPreference = $false
try {
    & scripts\Invoke-Stages.ps1 @options -StageFile "$out\stop.json" -OutputDirectory $failed -StageDiagnostics
} catch {
    if ($_.Exception.Message -notlike 'Staged FEM incomplete*') { throw }
    $stopped = $true
}
if (-not $stopped -or (Test-Path -LiteralPath "$failed\accepted-stage-run.json") -or (Test-Path -LiteralPath "$failed\results")) {
    throw 'Failure incorrectly promoted'
}
$report = Get-Content -LiteralPath "$failed\stage-diagnostics.html" -Raw
$digest = (Get-FileHash -LiteralPath "$failed\stage-results.json").Hash.ToLower()
if (-not $report.Contains('"status":"incomplete"') -or -not $report.Contains($digest)) { throw 'Missing failure diagnostics' }
Write-Host 'Stage diagnostics CLI checks passed'
