@echo off
rem ==========================================================================
rem  TaxaPeak - one-time setup. Double-click this file. Needs the internet once.
rem
rem  What it does:
rem    1. finds R on this computer (installs R only if there is none)
rem    2. downloads the R packages that are missing into the TaxaPeak folder
rem       (TaxaPeak\library) - your R installation is not changed
rem    3. checks that everything works
rem    4. gets BLAST+ and NCBI's 16S database, so BLAST runs on this
rem       computer in seconds (optional - TaxaPeak also works without it)
rem    5. puts a TaxaPeak shortcut with the TaxaPeak logo on the Desktop
rem       and in the Start menu
rem  Everything it prints is also saved in setup\setup_log.txt.
rem ==========================================================================
setlocal
title TaxaPeak setup
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0setup\setup.ps1"
echo.
if errorlevel 1 (
  echo Setup did not finish. The reason is printed above and saved in setup\setup_log.txt.
) else (
  echo Setup finished. Start TaxaPeak with the shortcut on your Desktop,
  echo or double-click Start_TaxaPeak.bat in this folder.
)
echo.
pause
