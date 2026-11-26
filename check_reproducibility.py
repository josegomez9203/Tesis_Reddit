"""Chequeo rapido de reproducibilidad (no corre el pipeline completo).

Verifica:
1. que todos los scripts Python compilan,
2. que data/Yahoo_GME.csv carga y cubre el periodo esperado,
3. que archivos de datos estan presentes y cuales faltan,
4. que Simulaciones_V2.R ya no usa rutas absolutas.

Uso: python check_reproducibility.py
Sale con codigo 0 si lo verificable pasa; los datos de Reddit faltantes
se reportan como EXPECTED-MISSING, no como fallo del codigo.
"""
import py_compile
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ok = True

print("== 1. Compilacion de scripts Python ==")
for f in sorted(ROOT.glob("*.py")):
    if f.name in ("check_reproducibility.py", "config.py", "fix_tesis.py"):
        continue
    try:
        py_compile.compile(str(f), doraise=True)
        print(f"  OK   {f.name}")
    except Exception as e:
        ok = False
        print(f"  FAIL {f.name}: {e}")

print("== 2. Datos de GME ==")
try:
    import pandas as pd
    df = pd.read_csv(ROOT / "data" / "Yahoo_GME.csv", parse_dates=["Date"])
    print(f"  OK   Yahoo_GME.csv: {len(df)} filas, {df['Date'].min().date()} a {df['Date'].max().date()}")
    print(f"       columnas: {list(df.columns)}")
except Exception as e:
    ok = False
    print(f"  FAIL Yahoo_GME.csv: {e}")

print("== 3. Datos esperados ==")
expected = {
    "data/Yahoo_GME.csv": True,
    "data/WallStreetbets.csv": False,
    "data/processed/data_procesada.csv": False,
    "data/processed/data_title.csv": False,
    "data/data_conjunta.csv": False,
    "data/data_conjunta_pura.csv": False,
    "data/df_fin.csv": False,
}
for rel, should_exist in expected.items():
    exists = (ROOT / rel).exists()
    status = "OK" if exists else ("EXPECTED-MISSING" if not should_exist else "MISSING")
    print(f"  {status:16} {rel}")

print("== 4. Rutas en Simulaciones_V2.R ==")
r = (ROOT / "Simulaciones_V2.R").read_text(encoding="utf-8")
# solo cuentan las lineas de codigo, no los comentarios del encabezado
code_lines = [ln for ln in r.splitlines() if not ln.strip().startswith("#")]
code = "\n".join(code_lines)
if 'read.csv("/data' in code:
    ok = False
    print("  FAIL quedan rutas absolutas /data_conjunta*.csv")
else:
    print("  OK   sin rutas absolutas; usa data/data_conjunta*.csv")

print("RESULTADO:", "OK (con datos de Reddit pendientes)" if ok else "FALLO")
sys.exit(0 if ok else 1)
