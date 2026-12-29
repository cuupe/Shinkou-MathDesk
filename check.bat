@echo off
setlocal
cd /d "%~dp0"
mathcli.exe --self-test
if errorlevel 1 goto fail
bench.exe
if errorlevel 1 goto fail
echo Completed. Graph rendering must be checked in Shinkou MathDesk.
pause
exit /b 0
:fail
echo Test failed. Please keep the output above.
pause
exit /b 1
