@echo off
setlocal
:next
if "%~1"=="" exit /b 2
if /I "%~x1"==".tex" goto compile
shift
goto next
:compile
if not exist "Rd.sty" if defined R_HOME copy /y "%R_HOME%\share\texmf\tex\latex\Rd.sty" "Rd.sty" > nul
if not defined SURVIC_REF_LAYOUT goto engine
pwsh -NoLogo -NoProfile -File "%SURVIC_REF_LAYOUT%\prepare-reference-layout.ps1" -Tex "%~f1" -Style "%SURVIC_REF_LAYOUT%\reference-style.tex"
if errorlevel 1 exit /b 1
:engine
set "CACHE_FLAG=-C"
if "%SURVIC_TEX_WARM%"=="1" set "CACHE_FLAG="
"%SURVIC_TECTONIC_EXE%" %CACHE_FLAG% --untrusted --keep-logs --keep-intermediates --outdir "%CD%" "%~1"
exit /b %errorlevel%