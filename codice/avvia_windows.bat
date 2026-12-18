@echo off
setlocal
REM ============================================================
REM  Progetto n. 7 - Il problema di Robertson
REM  Installa le dipendenze (numpy, matplotlib) e avvia robertson.py
REM  Uso: doppio clic su questo file
REM ============================================================

cd /d "%~dp0"

REM --- 1. Cerco Python (prima il launcher "py", poi "python") ---
set "PY="
py -3 --version >nul 2>&1 && set "PY=py -3"
if not defined PY (
    python --version >nul 2>&1 && set "PY=python"
)

REM --- 2. Se manca, provo a installarlo con winget ---
if not defined PY (
    echo Python non trovato. Provo a installarlo con winget...
    winget install -e --id Python.Python.3.12 --accept-package-agreements --accept-source-agreements
    echo.
    echo Installazione terminata. CHIUDI questa finestra e fai di nuovo
    echo doppio clic su avvia_windows.bat.
    echo Se winget non funziona, scarica Python da https://www.python.org/downloads/
    echo e durante l'installazione spunta "Add python.exe to PATH".
    pause
    exit /b 1
)

echo Uso Python:
%PY% --version

REM --- 3. Creo un ambiente virtuale nella cartella .venv (solo la prima volta) ---
if not exist ".venv\Scripts\python.exe" (
    echo Creo l'ambiente virtuale .venv ...
    %PY% -m venv .venv
    if errorlevel 1 goto errore
)

REM --- 4. Installo numpy e matplotlib ---
echo Installo le dipendenze...
".venv\Scripts\python.exe" -m pip install --upgrade pip --quiet
".venv\Scripts\python.exe" -m pip install -r requirements.txt --quiet
if errorlevel 1 goto errore

REM --- 5. Avvio il programma ---
echo.
echo ============================================================
echo  Avvio robertson.py (circa 10-20 secondi)
echo ============================================================
".venv\Scripts\python.exe" robertson.py
if errorlevel 1 goto errore

REM --- 6. Apro la cartella con i grafici ---
start "" "%~dp0figure"
echo.
echo Fatto! I grafici sono nella cartella "figure".
pause
exit /b 0

:errore
echo.
echo Qualcosa e' andato storto: leggi il messaggio qui sopra.
pause
exit /b 1
