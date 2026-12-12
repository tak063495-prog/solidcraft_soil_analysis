param(
    [Parameter(Mandatory)][string]$OutputDirectory,
    [string]$PythonPath = '.venv\Scripts\python.exe',
    [string]$SolverPath = 'target\release\soil-fem-3d.exe',
    [string]$ExamplesDirectory
)
$ErrorActionPreference = 'Stop'
$projectRoot = (Resolve-Path "$PSScriptRoot\..\..").Path
$invoke = Join-Path $projectRoot 'scripts\Invoke-Stages.ps1'
$check = Join-Path $projectRoot 'scripts\stage_review.py'
$argsCommon = @{
    PythonPath = (Resolve-Path -LiteralPath $PythonPath).Path
    SolverPath = (Resolve-Path -LiteralPath $SolverPath).Path
}
$dir = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputDirectory)
if (Test-Path -LiteralPath $dir) { throw 'Use a fresh work directory.' }
if ($ExamplesDirectory) { $examples = (Resolve-Path -LiteralPath $ExamplesDirectory).Path }
else { $examples = Join-Path $dir 'demo examples' }
New-Item -ItemType Directory -Path $dir | Out-Null
function Confirm-StageRejection([hashtable]$Options,[string]$Message,[string]$Destination) {
    try {
        & $invoke @argsCommon @Options -OutputDirectory $Destination
    } catch {
        if ($_.Exception.Message -notlike "*$Message*") { throw }
        return
    }
    throw "Unexpected success for $Message"
}
function Confirm-StageReview([string]$Job) {
    & $argsCommon.PythonPath $check $Job --check
    if ($LASTEXITCODE) { throw "Review changed at $Job" }
}
$prepared = Join-Path $dir '入力 一式'
$unused = Join-Path $dir 'rejected'
Confirm-StageRejection @{Example='Column';Live=$true} 'supplies the mesh' $unused
Confirm-StageRejection @{Example='Column';StageFile='custom.json'} 'supplies the mesh' $unused
Confirm-StageRejection @{MeshFile='mesh.json'} 'requires explicit' $unused
Confirm-StageRejection @{Example='WetCycle';ElementOrder=2} 'CAD/meshing' $unused
Confirm-StageRejection @{Example='WetCycle';Connect='some-host'} 'CAD/meshing' $unused
if (Test-Path -LiteralPath $unused) { throw 'Invalid options created a job' }
& $invoke @argsCommon -Example Column -PrepareOnly -OutputDirectory $prepared
$record = Get-Content -Raw -LiteralPath "$prepared\prepared-stage-input.json" | ConvertFrom-Json -AsHashtable
if ($record.equilibrium_verified -ne $false -or $record.files_sha256.Count -ne 4) { throw 'PrepareOnly metadata' }
foreach ($file in $record.files_sha256.Keys) {
    if ((Get-FileHash -LiteralPath "$prepared\$file").Hash -ne $record.files_sha256[$file]) { throw "Snapshot mismatch $file" }
}
foreach ($file in 'stage-results.json','accepted-stage-run.json','index.html') {
    if (Test-Path -LiteralPath "$prepared\$file") { throw "$file in PrepareOnly" }
}
Confirm-StageRejection @{Example='Column'} 'Output exists' $prepared
$previous = $env:PYTHONOPTIMIZE
try {
    $env:PYTHONOPTIMIZE = '1'
    Confirm-StageRejection @{Example='Column'} 'assertions enabled' $unused
    if (Test-Path -LiteralPath "$unused\stage-results.json") { throw 'ran optimized' }
} finally { $env:PYTHONOPTIMIZE = $previous }
Push-Location -LiteralPath $dir
try {
    & $invoke @argsCommon -Example Column -StageReview:$false -OutputDirectory 'plain'
    if (-not (Test-Path 'plain\accepted-stage-run.json')) { throw 'Missing accepted run' }
    foreach ($name in 'stage-diagnostics.html','stage-section.html','index.html') {
        if (Test-Path "plain\$name") { throw "Unexpected $name" }
    }
    Push-Location -LiteralPath "$projectRoot\examples"
    try {
        & $invoke @argsCommon -MeshFile joint-column-mesh.json -GroundFile ground-joint-mc.json -StageFile stages-joint-column.json -StageReview -OutputDirectory "$dir\dry"
    } finally { Pop-Location }
    Confirm-StageReview "$dir\dry"
    if (-not (Test-Path "$dir\dry\joint-review.html")) { throw 'Missing dry JOINT review' }
    foreach ($id in 'Column','WetCycle','SeepageReset') {
        $job = Join-Path $examples $id
        if (-not $ExamplesDirectory) { & $invoke @argsCommon -Example $id -OutputDirectory $job }
        Confirm-StageReview $job
    }
    & $argsCommon.PythonPath "$PSScriptRoot\verify_examples.py" $examples "$dir\dry"
    if ($LASTEXITCODE) { throw 'Independent summary check failed' }
} finally { Pop-Location }
Write-Host 'CLI examples, direct mesh, independent summaries and rejected inputs checked.'
