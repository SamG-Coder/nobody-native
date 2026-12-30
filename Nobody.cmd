@echo off
setlocal
pwsh.exe -NoLogo -NoProfile -File "%~dp0Nobody.ps1" %*
if errorlevel 1 (
    echo Could not start Nobody. See NATIVE.md for setup.
    pause
    exit /b 1
)
exit /b 0
