@echo off
setlocal
pushd "%~dp0"
if errorlevel 1 goto folder_error
set "RNA_ENV=%LOCALAPPDATA%\TUWienRNASeqExplorer\venv312"
if exist "%RNA_ENV%\Scripts\python.exe" goto install
where py >nul 2>&1
if errorlevel 1 goto try_python
py -3.12 --version >nul 2>&1
if errorlevel 1 goto try_python
py -3.12 -m venv "%RNA_ENV%"
if errorlevel 1 goto setup_error
goto install
:try_python
python -c "import sys; sys.exit(0 if sys.version_info[:2] == (3,12) else 1)" >nul 2>&1
if errorlevel 1 goto python_error
python -m venv "%RNA_ENV%"
if errorlevel 1 goto setup_error

:install
set "RNA_LOCK=%CD%\requirements-lock.txt"
"%RNA_ENV%\Scripts\python.exe" -c "import hashlib,sys; from pathlib import Path; lock=Path(sys.argv[1]); stamp=Path(sys.argv[2]); sys.exit(0 if stamp.exists() and stamp.read_text()==hashlib.sha256(lock.read_bytes()).hexdigest() else 1)" "%RNA_LOCK%" "%RNA_ENV%\rnaseq_requirements.sha256"
if not errorlevel 1 goto run_app
"%RNA_ENV%\Scripts\python.exe" -m pip install --disable-pip-version-check -r requirements-lock.txt
if errorlevel 1 goto setup_error
"%RNA_ENV%\Scripts\python.exe" -c "import hashlib,sys; from pathlib import Path; Path(sys.argv[2]).write_text(hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest())" "%RNA_LOCK%" "%RNA_ENV%\rnaseq_requirements.sha256"
if errorlevel 1 goto setup_error
:run_app
"%RNA_ENV%\Scripts\python.exe" -m streamlit run app.py --server.address 127.0.0.1 --server.port 8507 --server.headless false
if errorlevel 1 goto run_error
popd
endlocal
exit /b 0
:python_error
echo Python 3.12 is required for this pinned release. Install Python 3.12 and rerun this launcher.
goto finish_error
:folder_error
echo Could not open the app folder. Check that the network drive is connected.
pause
endlocal
exit /b 1
:setup_error
echo Setup failed. Check the error above, network access, and Python installation.
goto finish_error
:run_error
echo The app stopped with an error. Check the message above.
:finish_error
pause
popd
endlocal
exit /b 1
