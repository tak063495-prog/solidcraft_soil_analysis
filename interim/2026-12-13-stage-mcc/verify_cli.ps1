param(
    [Parameter(Mandatory)][string]$OutputDirectory,
    [string]$SolverPath = 'target\release\soil-fem-3d.exe'
)
$ErrorActionPreference = 'Stop'
$top = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputDirectory)
if (Test-Path -LiteralPath $top) { throw 'Specify a new output directory' }
$root = (Resolve-Path "$PSScriptRoot\..\..").Path
$solver = (Resolve-Path -LiteralPath $SolverPath).Path
$python = Join-Path $root '.venv\Scripts\python.exe'
foreach ($kind in 'Stages','Joints') {
    $scriptFile = Join-Path $root "scripts\Invoke-$kind.ps1"
    $cases = @(@{StageReview=$false},@{})
    if ($kind -eq 'Stages') {
        $cases = @(@{StageReview=$false},@{Example='WetCycle'},@{PrepareOnly=$true})
    }
    foreach ($options in $cases) {
        try {
            & $scriptFile -StageMcc -OutputDirectory $top @options
            throw 'Invalid flags were accepted'
        } catch {
            if ($_.Exception.Message -notlike '-StageMcc requires*') { throw }
        }
        if (Test-Path -LiteralPath $top) { throw 'Conflict created an output directory' }
    }
}
New-Item -ItemType Directory -Path $top | Out-Null
$column = Join-Path $top 'column'
& "$root\scripts\Invoke-Stages.ps1" -Example MccColumn -StageMcc -SolverPath $solver -OutputDirectory $column
& $python "$root\scripts\stage_stress.py" $column "$column\mcc" --mcc --check
if ($LASTEXITCODE -or (Test-Path "$column\stress")) { throw 'MCC column verification failed' }
if ((Import-Csv -LiteralPath "$column\mcc\stress.csv").Count -ne 36) { throw 'Incomplete MCC column' }
$contact = Join-Path $top 'joint'
& "$root\scripts\Invoke-Joints.ps1" -Mcc -StageMcc -StageStress -JointReview -SolverPath $solver -OutputDirectory $contact
$job = Join-Path $contact 'analysis'
& $python "$root\scripts\stage_stress.py" $job "$job\mcc" --mcc --check
if ($LASTEXITCODE) { throw 'MCC verification failed' }
& $python "$root\scripts\stage_stress.py" $job "$job\stress" --check
if ($LASTEXITCODE) { throw 'Stress verification failed' }
if ((Get-FileHash "$job\joint-review.html").Hash -ne (Get-FileHash "$contact\joint-review.html").Hash) { throw 'JOINT review mismatch' }
$summary = Get-Content -Raw -LiteralPath "$job\stage-results.json" | ConvertFrom-Json -Depth 100
$csv = Import-Csv -LiteralPath "$job\mcc\stress.csv"
if ($csv.Count -ne ($summary.frames.Count * $summary.integration_points.Count) -or
    ($csv | Where-Object active -eq '1').Count -ne $csv.Count) { throw 'Incomplete MCC history' }
Write-Output "Verified $($summary.schema) $($csv.Count) MCC samples"
