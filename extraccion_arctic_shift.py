"""Extraccion de r/wallstreetbets con Arctic Shift (reemplazo de Pushshift).

Pushshift (`api.pushshift.io`) dejo de estar disponible para uso publico
en 2023, asi que el script original ya no puede regenerar
`data/WallStreetbets.csv`. Arctic Shift
(https://github.com/ArthurHeitmann/arctic_shift) republica ese mismo
archivo historico y expone una API de busqueda gratuita, sin autenticacion:

    GET https://arctic-shift.photon-reddit.com/api/posts/search
        ?subreddit=wallstreetbets&after=YYYY-MM-DD&before=YYYY-MM-DD
        &sort=asc&limit=auto

Verificado el 2026-11-24 con un dia tranquilo (2020-01-02): la API
devuelve submissions con los mismos campos que usaba Pushshift
(`id`, `title`, `url`, `subreddit`, `selftext`, `author`, `score`,
`created_utc`, `num_comments`, `permalink`, `link_flair_text`).

Uso:
    python extraccion_arctic_shift.py                 # 2020-01-01 a 2022-01-01
    python extraccion_arctic_shift.py --start 2020-01-02 --end 2020-01-03
    python extraccion_arctic_shift.py --start 2021-01-27 --end 2021-01-28 --resume

Escribe las mismas columnas que el script original, en el mismo orden,
para que `analisis_de_informacion_reddit.py` lo lea sin cambios:
Post ID, Title, Url, Subreddit, Body, Author, Score, Publish Date,
Total No. of Comments, Permalink, Flair.

Advertencias reales, no teoricas:
- Se descarga dia por dia. El endpoint de agregados (`/search/aggregate`)
  dio timeout para wallstreetbets el 2026-11-24, asi que no se usa.
- Los dias del pico (enero 2021) tienen muchisimos posts; la API es
  comunitaria y sin SLA, puede ir lenta o dar timeout. El script guarda
  cada dia en `data/raw/parts_arctic/` y un checkpoint
  (`data/raw/arctic_shift_checkpoint.json`), asi que se puede reanudar
  con `--resume` sin repetir los dias ya descargados.
- Si un dia falla tras los reintentos, queda registrado en el checkpoint
  como `failed` y el script sigue con el siguiente; no se inventan datos.
- PullPush (search.pullpush.io) es la otra alternativa compatible con
  Pushshift, pero el 2026-11-24 respondia con un reto de Cloudflare a
  peticiones directas, asi que no se usa aqui.
- La extraccion completa es grande (cientos de miles de posts en
  2020-2022); los CSV por dia quedan en `data/raw/`, fuera del repo
  segun `.gitignore`. Solo `data/WallStreetbets.csv` es la salida final.
"""
import argparse
import csv
import datetime as dt
import json
import sys
import time
from pathlib import Path

import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import DATA_DIR, RAW_DIR  # noqa: E402

BASE_URL = "https://arctic-shift.photon-reddit.com/api/posts/search"
SUBREDDIT = "wallstreetbets"
HEADERS = [
    "Post ID", "Title", "Url", "Subreddit", "Body", "Author", "Score",
    "Publish Date", "Total No. of Comments", "Permalink", "Flair",
]
PARTS_DIR = RAW_DIR / "parts_arctic"
CHECKPOINT = RAW_DIR / "arctic_shift_checkpoint.json"
MAX_RETRIES = 4


def fetch_day(day: dt.date, session: requests.Session):
    """Devuelve todas las submissions de un dia, paginando por created_utc."""
    after = day.isoformat()
    before = (day + dt.timedelta(days=1)).isoformat()
    rows = []
    last_created = None
    while True:
        params = {
            "subreddit": SUBREDDIT,
            "after": after,
            "before": before,
            "sort": "asc",
            "limit": "auto",
        }
        # Paginacion dentro del dia: tras la primera pagina, pedir solo
        # posts posteriores al ultimo visto, con epoch en segundos
        # (la API acepta epoch, ISO con Z y fecha; el formato con
        # offset "+00:00" dio 400 el 2026-11-24, asi que no se usa).
        if last_created is not None:
            params["after"] = str(last_created + 1)
        for attempt in range(MAX_RETRIES):
            try:
                resp = session.get(BASE_URL, params=params, timeout=60)
                resp.raise_for_status()
                payload = resp.json()
                break
            except Exception as exc:  # noqa: BLE001 - reintento con espera
                if attempt == MAX_RETRIES - 1:
                    raise
                time.sleep(5 * (attempt + 1))
                print(f"  reintento {attempt + 1} dia {day}: {exc}")
        data = payload.get("data") or []
        if not data:
            break
        for subm in data:
            rows.append([
                subm.get("id"),
                subm.get("title"),
                subm.get("url"),
                subm.get("subreddit"),
                subm.get("selftext") or "",
                subm.get("author"),
                subm.get("score"),
                dt.datetime.fromtimestamp(
                    subm["created_utc"], tz=dt.timezone.utc
                ).strftime("%Y-%m-%d %H:%M:%S"),
                subm.get("num_comments"),
                subm.get("permalink"),
                subm.get("link_flair_text"),
            ])
        new_last = data[-1]["created_utc"]
        if last_created is not None and new_last <= last_created:
            break  # sin avance: no hay mas paginas
        last_created = new_last
        # Seguir hasta una pagina vacia: `limit=auto` devuelve entre
        # 100 y 1000 por pagina segun la carga del servidor, asi que
        # una pagina corta no significa que se acabo el dia.
        time.sleep(1)
    return rows


def load_checkpoint():
    if CHECKPOINT.exists():
        return json.loads(CHECKPOINT.read_text(encoding="utf-8"))
    return {"done": [], "failed": []}


def save_checkpoint(state):
    CHECKPOINT.parent.mkdir(parents=True, exist_ok=True)
    CHECKPOINT.write_text(json.dumps(state, indent=2), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", default="2020-01-01")
    parser.add_argument("--end", default="2022-01-01", help="excluido")
    parser.add_argument("--out", default=str(DATA_DIR / "WallStreetbets.csv"))
    parser.add_argument("--resume", action="store_true",
                        help="saltar los dias ya descargados segun el checkpoint")
    args = parser.parse_args()

    start = dt.date.fromisoformat(args.start)
    end = dt.date.fromisoformat(args.end)
    PARTS_DIR.mkdir(parents=True, exist_ok=True)
    state = load_checkpoint() if args.resume else {"done": [], "failed": []}
    done = set(state["done"])

    session = requests.Session()
    session.headers.update({"User-Agent": "Tesis_Reddit-ArcticShift/1.0"})
    day = start
    while day < end:
        if day.isoformat() in done:
            print(f"{day}: ya descargado, se salta")
            day += dt.timedelta(days=1)
            continue
        try:
            rows = fetch_day(day, session)
        except Exception as exc:  # noqa: BLE001 - queda como fallido, no se para todo
            print(f"{day}: FALLO ({exc})")
            state["failed"].append(day.isoformat())
            save_checkpoint(state)
            day += dt.timedelta(days=1)
            continue
        part = PARTS_DIR / f"{day.isoformat()}.csv"
        with part.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(HEADERS)
            writer.writerows(rows)
        print(f"{day}: {len(rows)} submissions -> {part.name}")
        state["done"].append(day.isoformat())
        save_checkpoint(state)
        day += dt.timedelta(days=1)
        time.sleep(1)

    # Unir las partes en el CSV final, en orden cronologico.
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    total = 0
    with out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(HEADERS)
        for part in sorted(PARTS_DIR.glob("*.csv")):
            with part.open(newline="", encoding="utf-8") as src:
                reader = csv.reader(src)
                next(reader, None)  # encabezado de la parte
                for row in reader:
                    writer.writerow(row)
                    total += 1
    print(f"Total: {total} submissions en {out}")
    print("Fallidos (reintentar con --resume):", state["failed"] or "ninguno")


if __name__ == "__main__":
    main()
