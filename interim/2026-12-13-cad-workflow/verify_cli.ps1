param(
    [Parameter(Mandatory)][string]$OutputDirectory,
    [string]$PythonPath = '.venv\Scripts\python.exe',
    [string]$SolverPath = 'target\release\soil-fem-3d.exe'
)
$ErrorActionPreference = 'Stop'
$dir = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputDirectory)
if (Test-Path -LiteralPath $dir) { throw 'Specify a fresh output directory' }
New-Item -ItemType Directory -Path $dir | Out-Null
$root = (Resolve-Path "$PSScriptRoot\..\..").Path
$python = (Resolve-Path -LiteralPath $PythonPath).Path
$settings = @{ PythonPath=$python; SolverPath=(Resolve-Path -LiteralPath $SolverPath).Path }
function Confirm-Review([string]$Job) {
    & $python -X utf8 "$root\scripts\stage_review.py" $Job --check
    if ($LASTEXITCODE) { throw "Review mismatch in $Job" }
}
Push-Location -LiteralPath "$root\examples"
try {
    & "$root\scripts\Invoke-Stages.ps1" @settings -Design layers.json -MeshSizeM 4 -PrepareOnly -OutputDirectory "$dir\準備"
    if (-not (Test-Path "$dir\準備\ground\prepared-model.json") -or
        -not (Test-Path "$dir\準備\prepared-stage-input.json") -or
        (Test-Path "$dir\準備\ground\initial-state.json") -or
        (Test-Path "$dir\準備\stage-results.json")) { throw 'Incorrect preparation mode' }

    & "$root\scripts\Invoke-Stages.ps1" @settings -PreparedModel "$dir\準備\ground" -GroundFile ground-staged-small.json -StageFile stages-small.json -StageReview -OutputDirectory "$dir\reuse"
    Confirm-Review "$dir\reuse"

    & "$root\scripts\Invoke-Joints.ps1" @settings -Design joint-column.json -SplitFile joint-column-split.json -GroundFile ground-joint-mc.json -StageFile stages-joint-column.json -StageReview -JointReview -OutputDirectory "$dir\dry"
    Confirm-Review "$dir\dry\analysis"
    if ((Get-FileHash "$dir\dry\joint-review.html").Hash -ne (Get-FileHash "$dir\dry\analysis\joint-review.html").Hash) { throw 'Inconsistent JOINT pages' }
} finally { Pop-Location }
Write-Host 'CAD preparation, K0 reuse and JOINT workflow passed'
