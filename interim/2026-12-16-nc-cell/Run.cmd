@echo off
setlocal EnableExtensions DisableDelayedExpansion
pushd "%~dp0" || exit /b 1
echo SolidCraft NC-01   /   Dry pressure cell   /   Verification only
echo.
echo   1   Quick            12 Tet10
echo   2   Standard         96 Tet10
echo   3   Small steps      96 Tet10
echo   4   Fine            768 Tet10 (slow)
echo   5   Open cut         96 Tet10 (expected to stop before completion)
echo   6   Double steps     96 Tet10 (loading path)
echo   7   Graded           96 Tet10 (recommended)
echo   8   Graded fine     768 Tet10 (slow)
echo   Q   Quit
choice /C 12345678Q /M "Select case"
set "n=%errorlevel%"
if %n% GEQ 9 goto quit
if %n% LEQ 0 goto quit
set "name=fast12"
if %n%==2 set "name=dense8"
if %n%==3 set "name=t96"
if %n%==4 set "name=fine"
if %n%==5 set "name=air"
if %n%==6 set "name=path2"
if %n%==7 set "name=graded3"
if %n%==8 set "name=child3"
set "src=examples\%name%"
if not exist jobs mkdir jobs
set "out=jobs\%name%-%random%-%random%"
if exist "%out%" goto error
echo Job folder = %out%
".\soil-fem-3d.exe" prepare-durable-stages-job "%src%\mesh.json" "%src%\ground.json" "%src%\case.json" 10 "%out%"
if errorlevel 1 goto error
".\soil-fem-3d.exe" run-stages-job "%out%"
set "rc=%errorlevel%"
".\soil-fem-3d.exe" diagnose-stages-job "%out%" > "%out%\diagnosis.json"
if errorlevel 1 goto error
echo Open index.html and select %out%\diagnosis.json
goto finish
:error
echo Could not prepare or inspect the job.
set "rc=1"
:finish
echo Exit code = %rc%
pause
popd
exit /b %rc%
:quit
popd
exit /b 0
