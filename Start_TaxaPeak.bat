@echo off
rem ==========================================================================
rem  TaxaPeak - start. Opens TaxaPeak in your web browser.
rem  Keep this window open while you work. Closing it stops TaxaPeak.
rem  (Run Setup_TaxaPeak.bat once before the first start.)
rem ==========================================================================
setlocal
title TaxaPeak
set "HERE=%~dp0"
set "RS="
if exist "%HERE%setup\r_path.txt" set /p RS=<"%HERE%setup\r_path.txt"
if not defined RS goto :nosetup
if not exist "%RS%" goto :nosetup
echo.
echo   TaxaPeak is starting. Your web browser opens in a moment.
echo   Keep this window open while you work. Close it to stop TaxaPeak.
echo.
"%RS%" "%HERE%setup\launch.R"
if errorlevel 1 goto :failed
goto :eof

:nosetup
echo.
echo   TaxaPeak is not set up on this computer yet (or R was moved).
echo   Double-click Setup_TaxaPeak.bat first. It needs the internet once.
echo.
pause
goto :eof

:failed
echo.
echo   TaxaPeak stopped with an error. The message is above.
echo   If packages are missing, run Setup_TaxaPeak.bat again.
echo.
pause
