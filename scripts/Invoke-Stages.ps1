param(
    [string]$GroundRun,
    [string]$PreparedModel,
    [string]$StageFile,
    [string]$Design,
    [string]$GroundFile,
    [switch]$Live,
    [string]$Connect = '127.0.0.1:7878',
    [double]$MeshSizeM = 2.0,
    [ValidateSet(1,2)][int]$ElementOrder = 1,
    [ValidateSet(3,4,5)][int]$QuadratureOrder = 3,
    [string]$SolverPath,
    [string]$OutputDirectory,
    [string]$PythonPath,
    [switch]$PrepareOnly,
    [switch]$StageDiagnostics,
    [switch]$StageSection,
    [string]$MeshFile,
    [ValidateSet('Column','MccColumn','WetCycle','WetRefined','SeepageReset')][string]$Example,
    [switch]$StageReview,
    [switch]$StageStress,
    [switch]$StageMcc,
    [switch]$StageReport,
    [string]$CompletedJob
)
$ErrorActionPreference = 'Stop'
if ($StageReport) {
    if ($PrepareOnly -or ($PSBoundParameters.ContainsKey('StageReview') -and -not $StageReview)) {
        throw '-StageReport requires a completed stage review. Remove -PrepareOnly and -StageReview:$false.'
    }
    $StageReview = $true
}
if ($StageMcc) {
    if ($PrepareOnly -or ($PSBoundParameters.ContainsKey('StageReview') -and -not $StageReview)) {
        throw '-StageMcc requires a completed stage review. Remove -PrepareOnly and -StageReview:$false.'
    }
    $StageReview = $true
}
if ($StageStress) {
    if ($PrepareOnly -or ($PSBoundParameters.ContainsKey('StageReview') -and -not $StageReview)) {
        throw '-StageStress requires a completed stage review. Remove -PrepareOnly and -StageReview:$false.'
    }
    $StageReview = $true
}

function Export-StageAttemptDiagnostics {
    param([string]$Interpreter, [string]$Directory)
    & $Interpreter -X utf8 tools\export_stage_diagnostics.py "$Directory\stage-results.json" "$Directory\stage-diagnostics.html"
    if ($LASTEXITCODE -ne 0) { throw 'Stage diagnostic export failed' }
    Write-Host "Stage diagnostics: $Directory\stage-diagnostics.html"
}
$projectRoot = Split-Path -Parent $PSScriptRoot
$env:PATH = "$env:USERPROFILE\.cargo\bin;$env:PATH"
$python = if($PythonPath){(Resolve-Path -LiteralPath $PythonPath).Path}else{Join-Path $projectRoot '.venv\Scripts\python.exe'}
if ($PSBoundParameters.ContainsKey('CompletedJob')) {
    if (-not $CompletedJob -or $PrepareOnly -or $Example -or $GroundRun -or $PreparedModel -or $Live -or $Design -or $MeshFile -or $GroundFile -or $StageFile) {
        throw '-CompletedJob requires a finished job directory and cannot be combined with new analysis inputs or -PrepareOnly.'
    }
    $CompletedJob = (Resolve-Path -LiteralPath $CompletedJob).Path
    $MeshFile = Join-Path $CompletedJob 'inputs/mesh.json'
    $GroundFile = Join-Path $CompletedJob 'inputs/ground.json'
    $StageFile = Join-Path $CompletedJob 'inputs/case.json'
    if (-not $SolverPath) { $SolverPath = Join-Path $projectRoot 'target/release/soil-fem-3d.exe' }
    if (-not $PSBoundParameters.ContainsKey('StageReview')) { $StageReview = $true }
}
if ($Example) {
    if ($MeshFile -or $GroundFile -or $StageFile -or $GroundRun -or $PreparedModel -or $Live -or $Design) {
        throw '-Example supplies the mesh, ground and stage files. Use -MeshFile, -GroundFile and -StageFile together for custom inputs.'
    }
    $examples = Join-Path $projectRoot 'examples'
    if ($Example -eq 'MccColumn') {
        # The initial pressure in this ground file needs the named top face set.
        $MeshFile = Join-Path $examples 'seepage-column-tet4-mesh.json'
        $GroundFile = Join-Path $examples 'ground-geostatic-mcc-column.json'
        $StageFile = Join-Path $examples 'stages-geostatic-mcc-refined.json'
    } elseif ($Example -eq 'Column') {
        $MeshFile = Join-Path $examples 'mc-column-mesh.json'
        $GroundFile = Join-Path $examples 'ground-geostatic-mc-column.json'
        $StageFile = Join-Path $examples 'stages-geostatic-column.json'
    } else {
        $MeshFile = Join-Path $examples 'joint-water-column-tet10-mesh.json'
        $GroundFile = Join-Path $examples 'ground-joint-water-mc.json'
        $caseName = switch ($Example) {
            'WetCycle'     { 'stages-joint-water-cycle.json' }
            'WetRefined'   { 'stages-joint-water-refined.json' }
            'SeepageReset' { 'stages-joint-water-reset.json' }
        }
        $StageFile = Join-Path $examples $caseName
    }
    if (-not $PSBoundParameters.ContainsKey('StageReview')) { $StageReview = $true }
}
if ($MeshFile) {
    if ($GroundRun -or $PreparedModel -or $Live -or $Design -or -not $GroundFile -or -not $StageFile) {
        throw '-MeshFile requires explicit GroundFile/StageFile and cannot be combined with GroundRun/PreparedModel/Design/Live'
    }
    foreach ($option in 'MeshSizeM','ElementOrder','QuadratureOrder','Connect') {
        if ($PSBoundParameters.ContainsKey($option)) { throw "-$option is a CAD/meshing option. The input mesh already defines its geometry and order." }
    }
    $MeshFile = (Resolve-Path -LiteralPath $MeshFile).Path
}
if ($StageReview) { $StageDiagnostics = $true; $StageSection = $true }
if ($PreparedModel -and ($GroundRun -or $Design -or $Live -or -not $GroundFile -or -not $StageFile)) { throw '-PreparedModel requires explicit GroundFile/StageFile and cannot be combined with GroundRun/Design/Live' }
if ($PreparedModel) { $PreparedModel=(Resolve-Path -LiteralPath $PreparedModel).Path }
if ($GroundRun -and -not $StageFile) { throw 'Specify -StageFile with -GroundRun: stage pressures are absolute and must match the initial load' }
if (-not $StageFile) { $StageFile = Join-Path $projectRoot 'examples\stages-small.json' }
if (-not $GroundRun -and -not $GroundFile) { $GroundFile = Join-Path $projectRoot 'examples\ground-staged-small.json' }
$StageFile = (Resolve-Path -LiteralPath $StageFile).Path
if ($SolverPath) { $SolverPath = (Resolve-Path -LiteralPath $SolverPath).Path }
if ($Design) { $Design = (Resolve-Path -LiteralPath $Design).Path }
if ($GroundFile) { $GroundFile = (Resolve-Path -LiteralPath $GroundFile).Path }
if ($GroundRun -and ($Design -or $GroundFile -or $Live)) { throw 'Use -GroundRun or CAD input options' }
if ($GroundRun) { $GroundRun = (Resolve-Path -LiteralPath $GroundRun).Path }
if ($StageMcc) {
    $materialFile = if ($GroundRun) { Join-Path $GroundRun 'ground.json' } else { $GroundFile }
    $soil = Get-Content -LiteralPath $materialFile -Raw -Encoding utf8 | ConvertFrom-Json -AsHashtable -Depth 100
    if (-not ($soil.materials | Where-Object { $null -ne $_['mcc'] })) { throw '-StageMcc requires a Modified Cam Clay material in the ground file.' }
}
if ($PrepareOnly -and $GroundRun) { throw '-PrepareOnly cannot be combined with an accepted GroundRun' }
if (-not ($PrepareOnly -and $MeshFile)) {
    # The independent verification scripts rely on Python assertions.
    & $python -X utf8 -c 'import sys; sys.exit(0 if __debug__ else 1)'
    if ($LASTEXITCODE -ne 0) { throw 'The staged audit requires Python with assertions enabled. Check PYTHONOPTIMIZE.' }
}
$tag = 'stages-' + (Get-Date -Format 'yyyyMMdd-HHmmss') + '-' + [guid]::NewGuid().ToString('N').Substring(0,8)
$runDir = if ($OutputDirectory) { $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputDirectory) } else { Join-Path $projectRoot "runs\$tag" }
if (Test-Path -LiteralPath $runDir) { throw "Output exists: $runDir" }
if ($CompletedJob) {
    & $python -X utf8 (Join-Path $PSScriptRoot 'import_stage_job.py') $CompletedJob $runDir --check $SolverPath
    if ($LASTEXITCODE -ne 0) { throw 'Completed job, inputs or solver could not be verified' }
}
New-Item -ItemType Directory -Path $runDir | Out-Null
Push-Location -LiteralPath $projectRoot
Start-Transcript -Path "$runDir\run.log" | Out-Null
try {
    if (-not $SolverPath) {
        cargo build --release --locked
        if ($LASTEXITCODE -ne 0) { throw 'Solver build failed' }
        $SolverPath = Join-Path $projectRoot 'target\release\soil-fem-3d.exe'
    }
    $sourceHash = (Get-FileHash -LiteralPath $SolverPath -Algorithm SHA256).Hash
    $binaryDirectory = Join-Path $runDir 'solver'
    New-Item -ItemType Directory -Path $binaryDirectory | Out-Null
    $jobSolver = Join-Path $binaryDirectory 'soil-fem-3d.exe'
    Copy-Item -LiteralPath $SolverPath -Destination $jobSolver
    if ((Get-FileHash -LiteralPath $jobSolver -Algorithm SHA256).Hash -ne $sourceHash -or (Get-FileHash -LiteralPath $SolverPath -Algorithm SHA256).Hash -ne $sourceHash) { throw 'Solver changed during job capture' }
    $SolverPath = $jobSolver
    if ($MeshFile) {
        $sourceFiles = [ordered]@{ 'ground/mesh.json'=$MeshFile; 'ground/ground.json'=$GroundFile; 'stages.json'=$StageFile }
        $hashes = @{}
        foreach ($name in $sourceFiles.Keys) {
            $hashes[$name] = (Get-FileHash -LiteralPath $sourceFiles[$name]).Hash
        }
        New-Item -ItemType Directory -Path "$runDir\ground" | Out-Null
        foreach ($name in $sourceFiles.Keys) {
            Copy-Item -LiteralPath $sourceFiles[$name] -Destination (Join-Path $runDir $name)
        }
        foreach ($name in $sourceFiles.Keys) {
            if ((Get-FileHash -LiteralPath $sourceFiles[$name]).Hash -ne $hashes[$name] -or
                (Get-FileHash -LiteralPath (Join-Path $runDir $name)).Hash -ne $hashes[$name]) {
                throw "Input changed during capture: $name"
            }
        }
        $meshPath = "$runDir\ground\mesh.json"; $groundPath = "$runDir\ground\ground.json"
    } else {
        Copy-Item -LiteralPath $StageFile -Destination "$runDir\stages.json"
    }
    if ($PreparedModel) {
        & $python -X utf8 tools\copy_prepared_model.py $PreparedModel $GroundFile "$runDir\ground"
        if ($LASTEXITCODE -ne 0) { throw 'Prepared geometry/input capture failed' }
        $meshPath = "$runDir\ground\mesh.json"; $groundPath = "$runDir\ground\ground.json"
    } elseif ($GroundRun) {
        $manifest = Get-Content -LiteralPath "$GroundRun\accepted-run.json" -Raw | ConvertFrom-Json
        Copy-Item -LiteralPath "$GroundRun\accepted-run.json" -Destination "$runDir\initial-input-package.json"
        foreach ($name in @('mesh.json','ground.json')) {
            $actual = (Get-FileHash -LiteralPath "$GroundRun\$name" -Algorithm SHA256).Hash.ToLower()
            if ($manifest.files_sha256.$name -ne $actual) { throw "Initial package hash mismatch: $name" }
            Copy-Item -LiteralPath "$GroundRun\$name" -Destination "$runDir\$name"
            if ((Get-FileHash -LiteralPath "$runDir\$name" -Algorithm SHA256).Hash.ToLower() -ne $actual) { throw "Initial file changed during capture: $name" }
        }
        $meshPath = "$runDir\mesh.json"; $groundPath = "$runDir\ground.json"
    } elseif (-not $MeshFile) {
        $arguments = @{ PythonPath=$python; OutputDirectory = "$runDir\ground"; MeshSizeM = $MeshSizeM; Connect = $Connect; ElementOrder=$ElementOrder; QuadratureOrder=$QuadratureOrder }
        if ($Design) { $arguments.Design = $Design }; if ($GroundFile) { $arguments.GroundFile = $GroundFile }; if ($Live) { $arguments.Live = $true }
        if ($SolverPath) { $arguments.SolverPath = $SolverPath }
        if ($PrepareOnly -or ($GroundFile -and (Get-Content -LiteralPath $GroundFile -Raw | ConvertFrom-Json).initialization.method -eq 'equilibrate')) {
            $arguments.PrepareOnly = $true
        }
        & "$PSScriptRoot\Invoke-Ground.ps1" @arguments
        $meshPath = "$runDir\ground\mesh.json"; $groundPath = "$runDir\ground\ground.json"
    }
    if ($PrepareOnly) {
        $preparedRecord = @{
            schema='soil-fem-prepared-stage-input/1'
            equilibrium_verified=$false
            mesh='ground/mesh.json'
            ground='ground/ground.json'
            stages='stages.json'
            solver='solver/soil-fem-3d.exe'
            files_sha256=@{
                'ground/mesh.json'=(Get-FileHash -LiteralPath $meshPath -Algorithm SHA256).Hash.ToLower()
                'ground/ground.json'=(Get-FileHash -LiteralPath $groundPath -Algorithm SHA256).Hash.ToLower()
                'stages.json'=(Get-FileHash -LiteralPath "$runDir\stages.json" -Algorithm SHA256).Hash.ToLower()
                'solver/soil-fem-3d.exe'=(Get-FileHash -LiteralPath $SolverPath -Algorithm SHA256).Hash.ToLower()
            }
        }
        $preparedRecord | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath "$runDir\prepared-stage-input.json" -Encoding utf8NoBOM
        Write-Host "Staged soil FEM inputs prepared; equilibrium not evaluated: $runDir"
        return
    }
    if ($CompletedJob) {
        & $python -X utf8 scripts\import_stage_job.py $CompletedJob $runDir
        if ($LASTEXITCODE -ne 0) { throw 'Completed job import failed. No accepted export was created.' }
    } else {
        try {
            & $SolverPath solve-stages $meshPath $groundPath "$runDir\stages.json" "$runDir\stage-results.json"
            if ($LASTEXITCODE -ne 0) { throw 'Staged FEM incomplete: inspect failed result and last_committed; no accepted export was created' }
        } catch {
            # An unsuccessful solve can still contain a useful attempt history.
            # Preserve the original error even if its optional report fails too.
            if ($StageDiagnostics -and (Test-Path -LiteralPath "$runDir\stage-results.json" -PathType Leaf)) {
                try { Export-StageAttemptDiagnostics -Interpreter $python -Directory $runDir }
                catch { Write-Warning "No stage diagnostics available: $_" }
            }
            throw
        }
    }
    & $python -X utf8 tools\export_stages.py $meshPath "$runDir\stage-results.json" "$runDir\results"
    if ($LASTEXITCODE -ne 0) { throw 'Stage result export/verification failed' }
    $verifyArgs = @('tools\verify_stage_package.py',$meshPath,$groundPath,"$runDir\stage-results.json","$runDir\results")
    if ($SolverPath) { $verifyArgs += @('--solver',$SolverPath) }
    & $python -X utf8 @verifyArgs
    if ($LASTEXITCODE -ne 0) { throw 'Independent staged force/load verification failed' }
    if ($StageDiagnostics) { Export-StageAttemptDiagnostics -Interpreter $python -Directory $runDir }
    if ($StageSection) {
        & $python -X utf8 tools\export_stage_section.py $meshPath "$runDir\stage-results.json" "$runDir\stage-section.html" --solver $SolverPath
        if ($LASTEXITCODE -ne 0) { throw 'Stage section export failed' }
        Write-Host "Stage section: $runDir\stage-section.html"
    }
    if ($StageReview) {
        & $python -X utf8 scripts\stage_review.py $runDir --solver $SolverPath
        if ($LASTEXITCODE -ne 0) { throw 'Stage review assembly failed' }
        Write-Host "Open the offline review: $runDir\index.html"
    }
    if ($StageStress) {
        & $python -X utf8 scripts\stage_stress.py $runDir "$runDir\stress"
        if ($LASTEXITCODE -ne 0) { throw 'Stress history export failed after stage review' }
        Write-Host "Open the stress paths: $runDir\stress\index.html"
    }
    if ($StageMcc) {
        & $python -X utf8 scripts\stage_stress.py $runDir "$runDir\mcc" --mcc
        if ($LASTEXITCODE -ne 0) { throw 'MCC history export failed after stage review' }
        Write-Host "Open the MCC yield surfaces: $runDir\mcc\index.html"
    }
    if ($StageReport) {
        & $python -X utf8 scripts\stage_report.py $runDir "$runDir\report.html"
        if ($LASTEXITCODE -ne 0) { throw 'Single-file report failed after stage review' }
        Write-Host "Open the single-file report: $runDir\report.html"
    }
    Write-Host "Staged soil FEM completed: $runDir"
} finally { Stop-Transcript | Out-Null; Pop-Location }
