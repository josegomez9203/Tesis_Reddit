"""Rutas centrales del proyecto Tesis_Reddit.

Importar desde cualquier script para no repetir rutas absolutas:
    from config import ROOT, DATA_DIR, RAW_DIR, PROCESSED_DIR, OUTPUTS_DIR
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
PROCESSED_DIR = DATA_DIR / "processed"
OUTPUTS_DIR = ROOT / "outputs"

for _d in (RAW_DIR, PROCESSED_DIR, OUTPUTS_DIR):
    _d.mkdir(parents=True, exist_ok=True)


def require_file(path, hint=""):
    """Lanza FileNotFoundError con un mensaje claro si falta un dato."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Falta {path}. {hint}")
    return path
