@echo off
setlocal EnableExtensions DisableDelayedExpansion
pushd "%~dp0" || exit /b 1
echo SolidCraft C-01 - 75 percent opening, contact convergence study
echo Verification only. Do not use for design.
echo 1  Coarse      N = 256
echo 2  Medium      N = 512
echo 3  Fine        N = 1024
echo Q  Exit
choice /C 123Q /M "Select level"
set "key=%errorlevel%"
if %key% GEQ 4 goto quit
if %key% LEQ 0 goto quit
set "n=256"
if %key%==2 set "n=512"
if %key%==3 set "n=1024"
if not exist jobs mkdir jobs
set "out=jobs\level-%n%-%random%-%random%.json"
if exist "%out%" goto fail
echo Solving N=%n%. This can take several minutes.
".\c01_methods.exe" mesh.json ground.json "n%n%.json" "%out%"
if errorlevel 1 goto fail
echo Result = %out%
fc /b "%out%" "reference\n%n%.json" >nul
if errorlevel 1 goto changed
echo PASS - all seven stages complete. Result summary matches reference.
set "rc=0"
goto finish
:changed
echo Summary differs. Check complete, stop, last_accepted and max_force.
set "rc=2"
goto finish
:fail
echo Calculation failed.
set "rc=1"
:finish
pause
popd
exit /b %rc%
:quit
popd
exit /b 0
