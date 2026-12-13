# Run from the checkout root in PowerShell 7. Every destination must be new.
param(
    [Parameter(Mandatory)][string]$Work,
    [string]$Solver = 'target/release/soil-fem-3d.exe',
    [string]$Python = '.venv/Scripts/python.exe'
)
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $false
$solverPath = (Resolve-Path -LiteralPath $Solver).Path
$pythonPath = (Resolve-Path -LiteralPath $Python).Path
if (Test-Path -LiteralPath $Work) { throw 'Choose a new work directory' }
New-Item -ItemType Directory -Path $Work | Out-Null
$workPath = (Resolve-Path -LiteralPath $Work).Path
$job = Join-Path $workPath 'source job'
$continued = Join-Path $workPath 'continued job'
$output = Join-Path $workPath 'verified report'
& $solverPath prepare-durable-stages-job examples/mc-column-mesh.json examples/ground-geostatic-mc-column.json examples/stages-geostatic-column.json 2 $job
if ($LASTEXITCODE) { throw 'prepare' }
& $solverPath stop-stages-job $job
if ($LASTEXITCODE) { throw 'pause request' }
& $solverPath run-stages-job $job
if ($LASTEXITCODE -ne 2) { throw 'expected a cooperative pause' }
& $solverPath prepare-stages-resume $job $continued
if ($LASTEXITCODE) { throw 'prepare continuation' }
& $solverPath run-stages-job $continued
if ($LASTEXITCODE) { throw 'run continuation' }
$before = (Get-FileHash -LiteralPath "$continued/result.json").Hash
& ./scripts/Invoke-Stages.ps1 -CompletedJob $continued -SolverPath $solverPath -PythonPath $pythonPath -OutputDirectory $output -StageReport -StageStress
if ($LASTEXITCODE) { throw 'import' }
& $pythonPath -X utf8 scripts/stage_review.py $output --check
if ($LASTEXITCODE) { throw 'review' }
$receipt = Get-Content -LiteralPath "$output/job-source.json" -Raw | ConvertFrom-Json
if ($receipt.inherited_attempts -lt 1 -or !$receipt.parent_job_id -or $receipt.result_sha256 -ne $before) { throw 'wrong provenance' }
foreach ($file in "$continued/result.json","$output/stage-results.json") {
    if ((Get-FileHash -LiteralPath $file).Hash -ne $before) { throw 'result changed' }
}
Write-Host "Checked $($receipt.progress_events) new events and $($receipt.inherited_attempts) inherited attempts."
