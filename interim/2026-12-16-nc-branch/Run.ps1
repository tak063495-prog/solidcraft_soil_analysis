# NC-01 diagnostic sample runner for Windows PowerShell 5.1 / PowerShell 7
[CmdletBinding()]
param(
    [Parameter(Mandatory=$true)]
    [ValidateSet('original','order4','order5','bottom','supported','supported4','supported5','coarse3','coarse4','coarse5')]
    [string] $CaseName,
    [switch] $PrepareOnly
)
$ErrorActionPreference = 'Stop'
$exe = Join-Path $PSScriptRoot 'soil-fem-3d.exe'
$source = Join-Path $PSScriptRoot "examples\$CaseName"
$target = Join-Path $PSScriptRoot ("jobs\{0}-{1}" -f $CaseName, [guid]::NewGuid().ToString("N").Substring(0,10))
New-Item -Path (Split-Path -Parent $target) -ItemType Directory -Force | Out-Null
Write-Output "Job folder = $target"
& $exe prepare-durable-stages-job "$source\mesh.json" "$source\ground.json" "$source\case.json" 10 $target
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
$rc = 0
if (-not $PrepareOnly) {
    & $exe run-stages-job $target
    $rc = $LASTEXITCODE
}
$json = & $exe diagnose-stages-job $target
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
[IO.File]::WriteAllLines("$target\diagnosis.json", [string[]]$json, [Text.UTF8Encoding]::new($false))
Write-Output "Diagnosis = $target\diagnosis.json"
exit $rc
