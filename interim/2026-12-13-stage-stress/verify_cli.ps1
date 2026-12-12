param(
    [Parameter(Mandatory)][string]$OutputDirectory,
    [string]$SolverPath = 'target\release\soil-fem-3d.exe'
)
$ErrorActionPreference = 'Stop'
$top = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputDirectory)
if (Test-Path -LiteralPath $top) { throw 'Specify a new output folder' }
$root = (Resolve-Path "$PSScriptRoot\..\..").Path
$solver = (Resolve-Path -LiteralPath $SolverPath).Path
$python = Join-Path $root '.venv\Scripts\python.exe'
function Test-StressExport {
    param([string]$Job)
    & $python "$root\scripts\stage_stress.py" $Job "$Job\stress" --check
    if ($LASTEXITCODE) { throw "Stress verification failed for $Job" }
    $summary = Get-Content -Raw -LiteralPath "$Job\stage-results.json" | ConvertFrom-Json -Depth 100
    $active = 0
    foreach ($frame in $summary.frames) {
        foreach ($p in $summary.integration_points) {
            if ($frame.state.active_elements[$p.element_index]) { $active++ }
        }
    }
    $csv = Import-Csv -LiteralPath "$Job\stress\stress.csv"
    if ($csv.Count -ne ($summary.frames.Count * $summary.integration_points.Count) -or
        ($csv | Where-Object active -eq '1').Count -ne $active) { throw 'Incomplete output' }
    Write-Output "Verified $($summary.schema) $active active rows"
}
foreach ($conflict in @(@{StageReview=$false},@{PrepareOnly=$true})) {
    try {
        & "$root\scripts\Invoke-Stages.ps1" -StageStress -Example Column -OutputDirectory $top @conflict
        throw 'Invalid flags were accepted'
    } catch {
        if ($_.Exception.Message -notlike '-StageStress requires*') { throw }
    }
    if (Test-Path -LiteralPath $top) { throw 'Conflict created an output folder' }
}
New-Item -ItemType Directory -Path $top | Out-Null
& "$root\scripts\Invoke-Stages.ps1" -Example SeepageReset -StageStress -SolverPath $solver -OutputDirectory "$top\浸透流"
Test-StressExport "$top\浸透流"
& "$root\scripts\Invoke-Joints.ps1" -Mcc -StageStress -JointReview -SolverPath $solver -OutputDirectory "$top\接触面"
Test-StressExport "$top\接触面\analysis"
if ((Get-FileHash "$top\接触面\analysis\joint-review.html").Hash -ne (Get-FileHash "$top\接触面\joint-review.html").Hash) { throw 'JOINT review mismatch' }
