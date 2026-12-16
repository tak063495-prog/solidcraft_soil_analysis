@echo off
setlocal EnableExtensions DisableDelayedExpansion
pushd "%~dp0" || exit /b 1
echo SolidCraft  /  NC-01   Dry cell, 100 kPa   /   Verification only
echo    1    192 Tet10  - quick check
echo    2   1536 Tet10  - edge
echo    3   1536 Tet10  - mild
echo    4   1536 Tet10  - original
echo    5   2592 Tet10
echo    6   6144 Tet10  - slow, large output
echo    7   1536 Tet10  - tight
echo    8   1536 Tet10  - finer base, width 187.5 mm
echo    9   1536 Tet10  - finer base, width 156.25 mm
echo    A   1536 Tet10  - finer base, width 125 mm
echo    B   2592 Tet10  - finer base and sides
echo    Q  Quit
choice /C 123456789ABQ /M "Select mesh"
set "n=%errorlevel%"
if %n% GEQ 12 goto quit
if %n% LEQ 0 goto quit
set "name=192"
if %n%==2 set "name=edge"
if %n%==3 set "name=mild"
if %n%==4 set "name=old"
if %n%==5 set "name=2592"
if %n%==6 set "name=reference"
if %n%==7 set "name=tight"
if %n%==8 set "name=base"
if %n%==9 set "name=corner"
if %n%==10 set "name=align"
if %n%==11 set "name=balanced"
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
if not "%rc%"=="0" goto finish
".\fingerprint.exe" "%out%\result.json" "%out%\diagnosis.json" > "%out%\comparison.json"
if errorlevel 1 goto error
echo Open index.html and choose %out%\comparison.json
goto finish
:error
echo Preparation, diagnosis or result comparison failed.
set "rc=1"
:finish
echo Exit code = %rc%
pause
popd
exit /b %rc%
:quit
popd
exit /b 0
