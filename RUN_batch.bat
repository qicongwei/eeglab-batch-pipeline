@echo off
setlocal
title Exp1215 EEG batch analysis

rem ============================================================
rem  Set these two lines before running.
rem    MATLAB_EXE   -> path to matlab.exe
rem    EXP1215_ROOT -> folder holding SUBJ / Result / Waste
rem  Both can also be set in the environment beforehand.
rem ============================================================
if not defined MATLAB_EXE set "MATLAB_EXE=C:\Program Files\MATLAB\R2025b\bin\matlab.exe"
if not defined EXP1215_ROOT set "EXP1215_ROOT=%~dp0data"

if not exist "%MATLAB_EXE%" (
    echo [ERROR] matlab.exe not found: %MATLAB_EXE%
    echo         Set MATLAB_EXE to your MATLAB install path.
    pause
    exit /b 1
)

echo ==================================================
echo   Exp1215  EEG batch analysis
echo --------------------------------------------------
echo   Root   : %EXP1215_ROOT%
echo   ICA    : remove 7 least-brain components
echo   Output : %EXP1215_ROOT%\Result
echo   Bad    : %EXP1215_ROOT%\Waste
echo ==================================================
echo.
echo [1/2] Preflight - list subjects only, no computation ...
echo.
"%MATLAB_EXE%" -batch "addpath('%~dp0matlab'); exp1215_eeg_batch('--list')"
echo.
echo Press any key to START the full run, or close to abort.
pause >nul
echo.
echo [2/2] Running full batch. Do NOT close this window.
echo       Progress also written to Result\_batch_log.txt
echo.
"%MATLAB_EXE%" -batch "addpath('%~dp0matlab'); exp1215_eeg_batch"
echo.
echo ==================================================
echo   DONE. Summary: %EXP1215_ROOT%\Result\_summary.csv
echo ==================================================
pause
