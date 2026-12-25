@echo off
chcp 65001 >nul
cd /d "%~dp0"
echo AstroTrack local simulation - choose trusted Wi-Fi or Ethernet IPv4.
ipconfig
set /p HOST=Enter local LAN IPv4 address: 
where py >nul 2>&1
if %ERRORLEVEL% EQU 0 (
 py -3 host.py --bind "%HOST%"
) else (
 python host.py --bind "%HOST%"
)
pause
