@echo off
setlocal EnableExtensions DisableDelayedExpansion
pushd "%~dp0" || exit /b 1
echo SolidCraft NC-01  ^|  Verification only. Do not use for design.
echo.
echo     Input                 Tet10    Gauss points
echo  1  supported-coarse        12          27
echo  2  supported-coarse        12          64
echo  3  supported-coarse        12         125
echo  4  supported               96          27
echo  5  supported               96          64
echo  6  supported               96         125
echo  7  original                96          27   incomplete
echo  8  original                96          64   incomplete
echo  9  original                96         125   incomplete
echo  B  full bottom             96          27   incomplete
echo  P  original - check input only
echo  R  replay the 64-point prediction experiment   incomplete
echo  Q  quit
echo.
choice /C 123456789BPRQ /M "Select case"
set "num=%errorlevel%"
if %num% GEQ 13 goto quit
if %num% LEQ 0 goto quit
if %num%==12 goto replay
set "name=original"
if %num%==1 set "name=coarse3"
if %num%==2 set "name=coarse4"
if %num%==3 set "name=coarse5"
if %num%==4 set "name=supported"
if %num%==5 set "name=supported4"
if %num%==6 set "name=supported5"
if %num%==8 set "name=order4"
if %num%==9 set "name=order5"
if %num%==10 set "name=bottom"
set "src=examples\%name%"
if not exist jobs mkdir jobs
set "out=jobs\%name%-%random%-%random%"
if exist "%out%" goto error
echo Job folder = %out%
".\soil-fem-3d.exe" prepare-durable-stages-job "%src%\mesh.json" "%src%\ground.json" "%src%\case.json" 10 "%out%"
if errorlevel 1 goto error
set "rc=0"
if %num%==11 goto inspect
".\soil-fem-3d.exe" run-stages-job "%out%"
set "rc=%errorlevel%"
:inspect
".\soil-fem-3d.exe" diagnose-stages-job "%out%" > "%out%\diagnosis.json"
if errorlevel 1 goto error
echo Open index.html and select %out%\diagnosis.json
goto finish
:replay
if not exist jobs mkdir jobs
set "out=jobs\retry-%random%-%random%.json"
if exist "%out%" goto error
echo Experimental replay only. Expected incomplete excavation.
".\retry\nc_predictor.exe" retry retry "%out%"
if errorlevel 1 goto error
echo Experiment saved in %out%. Check complete and last_committed in this file.
echo Exit code zero means the experiment finished. It does not indicate convergence.
set "rc=0"
goto finish
:error
echo Failed to prepare or inspect the job.
set "rc=1"
:finish
echo Exit code = %rc%
pause
popd
exit /b %rc%
:quit
popd
exit /b 0
