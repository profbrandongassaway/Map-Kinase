@echo off
setlocal
cd /d "%~dp0.."
for %%P in (".venv312\Scripts\python.exe" ".venv\Scripts\python.exe" "validation_artifacts\test_dependencies\python\Scripts\python.exe") do (
    if exist "%%~P" (
        "%%~P" -B cst_diagram_editor\app.py %*
        goto finished
    )
)
python -B cst_diagram_editor\app.py %*
:finished
if errorlevel 1 pause
