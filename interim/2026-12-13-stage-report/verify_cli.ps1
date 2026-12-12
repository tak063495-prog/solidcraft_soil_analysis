param(
    [Parameter(Mandatory)][string]$OutputDirectory,
    [string]$SolverPath = 'target\release\soil-fem-3d.exe'
)
$ErrorActionPreference = 'Stop'
$top = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputDirectory)
if (Test-Path -LiteralPath $top) { throw 'Specify a new directory' }
$root = (Resolve-Path "$PSScriptRoot\..\..").Path
$solver = (Resolve-Path -LiteralPath $SolverPath).Path
$python = Join-Path $root '.venv\Scripts\python.exe'
foreach ($kind in 'Joints','Stages') {
    $flags = @(@{StageReview=$false})
    if ($kind -eq 'Stages') { $flags += @{PrepareOnly=$true} }
    foreach ($conflict in $flags) {
        try {
            & "$root\scripts\Invoke-$kind.ps1" -StageReport -OutputDirectory $top @conflict
            throw 'Invalid switches were accepted'
        } catch {
            if ($_.Exception.Message -notlike '-StageReport requires*') { throw }
        }
        if (Test-Path -LiteralPath $top) { throw 'Unexpected output directory' }
    }
}
New-Item -ItemType Directory -Path $top | Out-Null
& "$root\scripts\Invoke-Stages.ps1" -Example MccColumn -StageReport -StageStress -StageMcc -SolverPath $solver -OutputDirectory "$top\柱"
& $python "$root\scripts\stage_report.py" "$top\柱" "$top\柱\report.html" --check
if ($LASTEXITCODE) { throw 'MCC column report verification failed' }
& "$root\scripts\Invoke-Joints.ps1" -ElementOrder 1 -StageReport -StageStress -SolverPath $solver -OutputDirectory "$top\接触"
& $python "$root\scripts\stage_report.py" "$top\接触\analysis" "$top\接触\analysis\report.html" --check
if ($LASTEXITCODE) { throw 'CAD report verification failed' }
