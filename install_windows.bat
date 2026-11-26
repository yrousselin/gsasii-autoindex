@echo off
REM Installs the auto-indexing plugin into GSAS-II (Windows)
set "DEST=%USERPROFILE%\.GSASII\exports"
if not exist "%DEST%" mkdir "%DEST%"
copy /Y "%~dp0G2export_AutoIndex.py" "%DEST%\" >nul
copy /Y "%~dp0g2_autoindex.py" "%DEST%\" >nul
echo.
echo Files copied to: %DEST%
echo Conograph: the plugin looks for "Conograph CUI.exe" in Program Files (otherwise give its path).
echo Restart GSAS-II:
echo   Export - Entire project as - (user) Auto-index (find unit cell)
echo.
pause
