# Tesis_Reddit

Tesis sobre la actividad de r/wallstreetbets y el precio de GameStop (GME),
enero 2020 - enero 2022.

La hipotesis que se prueba con los datos es si la actividad de Reddit
(volumen de posts y vocabulario) se relaciona con el precio de GME.
Las tres series finales son **Precio, Volumen y Vocabulario**, analizadas
con coherencia de wavelet (`biwavelet`) y entropia de transferencia
(`RTransferEntropy`), despues de validar el metodo en 9 sistemas simulados.

## Estructura

```
Tesis_Reddit/
  README.md
  requirements.txt            # dependencias Python
  requirements-r.md           # dependencias R
  config.py                   # rutas centrales (ROOT / data / outputs)
  check_reproducibility.py    # chequeo rapido (ver abajo)
  extraccion_reddit.py
  extraccion_submissions_de_reddit_usando_pushshift.py   # extraccion + analisis (669 lineas)
  analisis_de_informacion_reddit.py
  bertopic_reddit.py
  Simulaciones_V2.R           # simulaciones + aplicacion a datos reales
  Simulaciones.R              # original, sin tocar (ver Limitaciones)
  Untitled1.ipynb             # plantilla original en ingles (ene-feb 2019)
  data/
    Yahoo_GME.csv             # unico CSV presente en el repo
    README.md                 # inventario de datos presentes / faltantes
    raw/                      # extracciones de Reddit (no versionado)
    processed/                # data_procesada.csv, data_title.csv (no versionado)
  outputs/                    # figuras generadas (no versionado)
```

## Instalacion

```sh
python -m pip install -r requirements.txt
# R: ver requirements-r.md
```

## Como correr (en orden)

1. **Extraccion de Reddit** — `extraccion_arctic_shift.py` (recomendado)
   Usa Arctic Shift, el sucesor gratuito de Pushshift, y genera
   `data/WallStreetbets.csv` (r/wallstreetbets, 1 ene 2020 - 1 ene 2022)
   con las mismas columnas que el script original. Descarga dia por dia
   y se puede reanudar con `--resume`. Verificado el 2026-11-24 con el
   2020-01-02: 312 submissions, de 00:02 a 23:57, sin duplicados.
   El script original (`extraccion_submissions_de_reddit_usando_pushshift.py`)
   queda como referencia historica: Pushshift (`api.pushshift.io`) es un
   endpoint legacy que Reddit restringio; hoy probablemente no responde.
   Ver Limitaciones.
2. **Precio GME** — el mismo script descarga GME con `yfinance` a
   `data/Yahoo_GME.csv` (ya incluido en el repo).
3. **Analisis** — `analisis_de_informacion_reddit.py`
   Limpia titulos, calcula volumen por dia y palabras unicas por dia,
   y genera `data/data_conjunta.csv` y `data/data_conjunta_pura.csv`.
4. **BERTopic** — `bertopic_reddit.py`
   Temas sobre los titulos limpios (`data/processed/data_title.csv`).
5. **Simulaciones y metodo** — desde la raiz del repo:
   ```sh
   Rscript Simulaciones_V2.R
   ```
   Valida wavelet + entropia de transferencia en 9 sistemas simulados y
   luego lo aplica a Precio / Volumen / Vocabulario (estandarizados,
   estacionarios segun Dickey-Fuller y Phillips-Perron, lag 5).

## Chequeo rapido

```sh
python check_reproducibility.py
```

Verifica que los scripts compilan, que `Yahoo_GME.csv` carga
(505 filas, 2020-01-02 a 2021-12-31) y lista que datos faltan.
No corre el pipeline completo.

## Que se cambio para hacerlo reproducible (2026-11-24)

- Rutas absolutas (`/home/josegomez/`, `/content/drive/...`, `/data_conjunta*.csv`)
  por rutas relativas a la raiz del repo (`config.py`, `pathlib`).
- `location` nunca estaba definido en los scripts de extraccion (solo
  comentado) y fallaba con `NameError`; ahora se define desde `ROOT / data`.
- `pylab` (solo existia con `%pylab` en Colab) por `plt` de matplotlib.
- Ruta de GME: el codigo buscaba `data/Finance/Yahoo_GME.csv`, pero el
  archivo esta en `data/Yahoo_GME.csv`.
- `data/df_fin.csv` se leia pero nunca se generaba: ahora las pruebas de
  Granger solo corren si el archivo existe, si no avisan y siguen.
- Se comento el ejemplo de `statsmodels` con datos macroeconomicos, que
  sobreescribia la variable `data` (los posts de Reddit) con datos de PIB.
- Se agregaron `README.md`, `requirements.txt`, `requirements-r.md`,
  `.gitignore`, `data/README.md`, `config.py` y `check_reproducibility.py`.
- No se borro ni se reescribio la logica de analisis; los cambios son de
  rutas, guardas y documentacion.

## Limitaciones conocidas

- **Faltan los datos de Reddit en el repo**: `WallStreetbets.csv`,
  `data_procesada.csv`, `data_title.csv`, `data_conjunta.csv`,
  `data_conjunta_pura.csv` y `df_fin.csv`. Sin el primero no se puede
  reproducir el analisis completo; solo la parte de precio y la
  compilacion / carga de datos.
- **Pushshift**: la extraccion original depende de `api.pushshift.io`, hoy
  discontinuado en la practica. Para regenerar los datos se agrego
  `extraccion_arctic_shift.py` (Arctic Shift, ver paso 1); para los dias
  del pico de enero de 2021 la API puede ir lenta y dar timeout, en cuyo
  caso la alternativa son los dumps mensuales de Arctic Shift.
- **`Simulaciones.R`**: no se pudo leer con la herramienta de GitHub
  (error de blob, probablemente enlace simbolico). Se dejo sin tocar;
  `Simulaciones_V2.R` es la version que contiene el metodo completo.
- **`Untitled1.ipynb`**: plantilla original en ingles, se deja como
  referencia historica.
