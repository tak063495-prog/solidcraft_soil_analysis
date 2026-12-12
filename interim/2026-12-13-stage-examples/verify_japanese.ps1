param(
    [Parameter(Mandatory)][string]$OutputDirectory,
    [string]$PythonPath = '.venv\Scripts\python.exe',
    [string]$SolverPath = 'target\release\soil-fem-3d.exe'
)
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $false
$dir = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputDirectory)
if (Test-Path -LiteralPath $dir) { throw 'Use a fresh work directory.' }
New-Item -ItemType Directory -Path $dir | Out-Null
$options = @{
    PythonPath = (Resolve-Path -LiteralPath $PythonPath).Path
    SolverPath = (Resolve-Path -LiteralPath $SolverPath).Path
    MeshFile = 'examples\mc-column-mesh.json'
    GroundFile = 'examples\ground-geostatic-mc-column.json'
    StageReview = $true
}
$prior = $env:PYTHONUTF8
try {
    $env:PYTHONUTF8 = '0'
    $inputCase = Get-Content -Raw -LiteralPath 'examples\stages-geostatic-column.json' | ConvertFrom-Json
    $inputCase.stages[0].name = '再載荷 & 変位の確認'
    $inputCase.stages[1].name = '除荷'
    $caseFile = "$dir\施工 工程.json"
    $inputCase | ConvertTo-Json -Depth 100 | Set-Content -LiteralPath $caseFile -Encoding utf8NoBOM
    $job = "$dir\載荷 1"
    & scripts\Invoke-Stages.ps1 @options -StageFile $caseFile -OutputDirectory $job
    $page = Get-Content -Raw -LiteralPath "$job\index.html" -Encoding utf8
    if (-not $page.Contains('再載荷 &amp; 変位の確認') -or -not $page.Contains('除荷')) { throw 'Stage labels changed' }
    & $options.PythonPath scripts\stage_review.py $job --check
    if ($LASTEXITCODE) { throw 'Review mismatch' }

    # This input deliberately rejects the first converged initialization attempt.
    $inputCase.settings.minimum_increment = 1.0
    $stopFile = "$dir\中断.json"
    $inputCase | ConvertTo-Json -Depth 100 | Set-Content -LiteralPath $stopFile -Encoding utf8NoBOM
    $failed = "$dir\中断"
    $stopped = $false
    try {
        & scripts\Invoke-Stages.ps1 @options -StageFile $stopFile -OutputDirectory $failed
    } catch {
        if ($_.Exception.Message -notlike 'Staged FEM incomplete*') { throw }
        $stopped = $true
    }
    if (-not $stopped -or -not (Test-Path -LiteralPath "$failed\stage-diagnostics.html")) { throw 'Missing diagnostics' }
    foreach ($name in 'index.html','accepted-stage-run.json','stage-section.html','stage-review.json','stage-summary.csv','results') {
        if (Test-Path -LiteralPath "$failed\$name") { throw "Unexpected $name" }
    }
} finally { $env:PYTHONUTF8 = $prior }
Write-Host 'Japanese inputs, HTML labels and incomplete run checked.'
