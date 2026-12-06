@echo off
rem Build the frozen Windows app, its installer and the portable zip from a CLEAN virtual environment (a global
rem site-packages drags unrelated libraries into the bundle). From the repo root:
rem     packaging\build_win.bat
rem Output: dist\EDSPRESSO\ (EDSPRESSO.exe + edspresso-cli.exe + licences), dist\EDSPRESSO-<v>-windows-x64-setup.exe,
rem         dist\EDSPRESSO-<v>-windows-x64.zip
rem The build environment .venv-build is Python 3.12 (uv or the py launcher), with the pins of
rem packaging\constraints.txt; it is recreated when its Python, constraints.txt or pyproject.toml changed.
rem Never build while EDSPRESSO runs from dist\EDSPRESSO: PyInstaller replaces that folder.
setlocal
set "ROOT=%~dp0.."
pushd "%ROOT%"
set "ROOT=%CD%"
set "VENV=%ROOT%\.venv-build"
set "PYV=%VENV%\Scripts\python.exe"
set "STAMPFILE=%VENV%\edspresso-build-stamp.txt"

rem ---------------------------------------------------------------- build environment (recreated when stale)
set "HAVE="
set "NOW="
if exist "%STAMPFILE%" set /p HAVE=<"%STAMPFILE%"
if exist "%PYV%" for /f "delims=" %%s in ('""%PYV%" "%ROOT%\packaging\specutil.py" stamp" 2^>nul') do set "NOW=%%s"
if "%NOW%"=="" goto :newvenv
if not "%NOW%"=="%HAVE%" goto :newvenv
if not "%NOW:~0,7%"=="py3.12." goto :newvenv
goto :venvok

:newvenv
if exist "%VENV%" echo recreating the stale build environment %VENV%
if exist "%VENV%" rmdir /s /q "%VENV%"
where uv >nul 2>nul
if errorlevel 1 goto :pylauncher
uv venv --seed --python 3.12 "%VENV%" || goto :fail
goto :created
:pylauncher
py -3.12 -c "pass" >nul 2>nul
if errorlevel 1 (
    echo EDSPRESSO builds with Python 3.12: install it ^(winget install Python.Python.3.12^) or uv ^(winget install astral-sh.uv^), then run this script again.
    goto :fail
)
py -3.12 -m venv "%VENV%" || goto :fail
:created
"%PYV%" -c "import sys; sys.exit(sys.version_info[:2] != (3, 12))" || (echo the build environment is not Python 3.12 & goto :fail)
"%PYV%" -m pip install --quiet --upgrade pip || goto :fail
"%PYV%" -m pip install --quiet "%ROOT%[build]" -c "%ROOT%\packaging\constraints.txt" || goto :fail
"%PYV%" "%ROOT%\packaging\specutil.py" stamp > "%STAMPFILE%" || goto :fail
:venvok
rem EDSPRESSO itself, non-editable, every time (its metadata carries the version being built)
"%PYV%" -m pip install --quiet --no-deps --force-reinstall "%ROOT%" -c "%ROOT%\packaging\constraints.txt" || goto :fail
for /f "delims=" %%v in ('""%PYV%" "%ROOT%\packaging\specutil.py" version"') do set "VERSION=%%v"
if "%VERSION%"=="" (echo could not read the version from edspresso\__init__.py & goto :fail)
echo building EDSPRESSO %VERSION% with Python 3.12 from %VENV%

rem ---------------------------------------------------------------- freeze, self-tests (console twin, windowed native)
"%PYV%" -m PyInstaller --noconfirm --clean --log-level WARN "%ROOT%\packaging\edspresso.spec" --distpath "%ROOT%\dist" --workpath "%ROOT%\build" || goto :fail
"%ROOT%\dist\EDSPRESSO\edspresso-cli.exe" --version || goto :fail
"%ROOT%\dist\EDSPRESSO\edspresso-cli.exe" --selftest --out "%ROOT%\dist\selftest-windows.json" || (echo frozen self-test FAILED & goto :fail)
start "" /wait "%ROOT%\dist\EDSPRESSO\EDSPRESSO.exe" --selftest --platform native --out "%ROOT%\dist\selftest-windows-native.json"
if errorlevel 1 (echo frozen native self-test FAILED: see dist\selftest-windows-native.json & goto :fail)

rem ---------------------------------------------------------------- installer (Inno Setup 6), portable zip
set "ISCC=%LOCALAPPDATA%\Programs\Inno Setup 6\ISCC.exe"
if not exist "%ISCC%" set "ISCC=%ProgramFiles(x86)%\Inno Setup 6\ISCC.exe"
if not exist "%ISCC%" set "ISCC=%ProgramFiles%\Inno Setup 6\ISCC.exe"
if not exist "%ISCC%" goto :noiscc
"%ISCC%" /Q "/DMyAppVersion=%VERSION%" "%ROOT%\packaging\edspresso.iss" || goto :fail
goto :zip
:noiscc
echo Inno Setup 6 not found, so no installer was built. Install it with: winget install --id JRSoftware.InnoSetup -e
:zip
if exist "%ROOT%\dist\EDSPRESSO-%VERSION%-windows-x64.zip" del /q "%ROOT%\dist\EDSPRESSO-%VERSION%-windows-x64.zip"
powershell -NoProfile -Command "Compress-Archive -Force -Path '%ROOT%\dist\EDSPRESSO' -DestinationPath '%ROOT%\dist\EDSPRESSO-%VERSION%-windows-x64.zip'" || goto :fail
echo built %ROOT%\dist\EDSPRESSO, EDSPRESSO-%VERSION%-windows-x64-setup.exe and EDSPRESSO-%VERSION%-windows-x64.zip
popd
endlocal
exit /b 0
:fail
popd
endlocal
exit /b 1
