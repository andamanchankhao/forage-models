@echo off
rem Plan v4: runs the whole pipeline with run_all.R (double-click, or run_all.bat --smoke).
rem Arguments pass through to run_all.R: --smoke, --workers N, --from STEP, --fresh,
rem --dry-run. Keep this window open and the computer awake until it ends.
cd /d "%~dp0"
set "RS="
where Rscript >nul 2>nul && set "RS=Rscript"
if not defined RS for /d %%D in ("%ProgramFiles%\R\R-*") do if exist "%%D\bin\Rscript.exe" set "RS=%%D\bin\Rscript.exe"
if not defined RS (
  echo Rscript not found. Install R from https://cran.r-project.org or add its bin folder to PATH.
  pause
  exit /b 1
)
echo Using %RS%
"%RS%" run_all.R %*
set "RC=%ERRORLEVEL%"
echo.
if "%RC%"=="0" (echo Finished. Logs are in logs\run_all\) else (echo Stopped with an error ^(code %RC%^). See the messages above and logs\run_all\)
pause
exit /b %RC%
