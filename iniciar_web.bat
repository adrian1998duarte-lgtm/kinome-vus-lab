@echo off
cd /d "C:\Users\Duart\OneDrive\Desktop\kinome_vus_lab"
echo Iniciando Kinome-VUS Web Platform en http://127.0.0.1:8780 ...
start "" "http://127.0.0.1:8780"
".\.venv\Scripts\python.exe" -m uvicorn app:app --host 127.0.0.1 --port 8780
pause
