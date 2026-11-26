# Datos

## Presentes en el repo

| Archivo | Contenido |
|---|---|
| `data/Yahoo_GME.csv` | Precio de GME (Yahoo Finance), 505 filas, 2020-01-02 a 2021-12-31. Columnas: Date, Open, High, Low, Close, Adj Close, Volume. |
| `data/Descripcion.txt` | "Informacion extraida de Reddit, utilizada en el analisis." |

## Faltantes (referenciados por el codigo, no estan en el repo)

| Archivo esperado | Donde se genera / se pone |
|---|---|
| `data/WallStreetbets.csv` | Extraccion Pushshift, 1 ene 2020 - 1 ene 2022, r/wallstreetbets. Ver README principal: Pushshift es legacy. |
| `data/processed/data_procesada.csv` | Paso de analisis: titulos limpios agrupados por dia. |
| `data/processed/data_title.csv` | Titulos limpios, entrada de BERTopic. |
| `data/data_conjunta.csv` y `data/data_conjunta_pura.csv` | Union Precio / Volumen / Vocabulario, entrada de Simulaciones_V2.R. |
| `data/df_fin.csv` | Tabla final para las pruebas de Granger (nunca se generaba en el pipeline). |
| `data/serie_precio.csv`, `data/serie_volumen.csv`, `data/serie_unica.csv` | Series diarias derivadas. |

Sin `WallStreetbets.csv` no se puede reproducir el analisis completo de
Reddit; con `Yahoo_GME.csv` si se puede reproducir la parte de precio y
verificar que los scripts compilan y cargan datos.
