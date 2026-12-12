"""Copy/sync the standalone dashboard into web/index.html for local browser viewing."""
from pathlib import Path
import shutil

SRC = Path(r"C:\Users\Duart\.gemini\antigravity\brain\551d33cc-2992-431c-9aaf-b331ab477300\explorador_kinome_vus.html")
DST = Path(__file__).resolve().parent / "web" / "index.html"
DST.parent.mkdir(parents=True, exist_ok=True)
if SRC.exists():
    shutil.copy2(SRC, DST)
    print(f"Synced local dashboard -> {DST}")
