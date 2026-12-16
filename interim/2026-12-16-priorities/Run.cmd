@echo off
setlocal EnableExtensions DisableDelayedExpansion
pushd "%~dp0" || exit /b 1
echo SolidCraft  /  NC-01   Dry cell, 100 kPa   /   Verification only
echo    1    96 Tet10  - quick check
echo    2   768 Tet10  - finer
echo    3  2592 Tet10  - reference, slow, large result
echo    Q  Quit
choice /C 123Q /M "Select mesh"
set "n=%errorlevel%"
if %n% GEQ 4 goto quit
if %n% LEQ 0 goto quit
set "name=96"
if %n%==2 set "name=768"
if %n%==3 set "name=2592"
set "src=examples\%name%"
if not exist jobs mkdir jobs
set "out=jobs\%name%-%random%-%random%"
if exist "%out%" goto error
echo Job folder = %out%
".\soil-fem-3d.exe" prepare-durable-stages-job "%src%\mesh.json" "%src%\ground.json" "%src%\case.json" 12 "%out%"
if errorlevel 1 goto error
".\soil-fem-3d.exe" run-stages-job "%out%"
set "rc=%errorlevel%"
".\soil-fem-3d.exe" diagnose-stages-job "%out%" > "%out%\diagnosis.json"
if errorlevel 1 goto error
echo Open index.html and choose %out%\diagnosis.json
goto finish
:error
echo Job preparation or diagnosis failed.
set "rc=1"
:finish
echo Exit code = %rc%
pause
popd
exit /b %rc%
:quit
popd
exit /b 0
