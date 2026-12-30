# Publicación `cruce_puentes_h1h2` v1.0.0

Nota de publicación del paquete H1+H2. Estado: **publicado el
2026-12-30** en el repositorio público de GitHub y como registro
independiente en Zenodo.

## Identificación

- Repositorio público:
  `https://github.com/alexisromtz-lab/cruce_puentes_h1h2`
  (rama `main`, tag `v1.0.0`, sin GitHub Release).
- Versión: `1.0.0` (fecha de corte: 2026-12-30).
- DOI de esta versión: `10.5281/zenodo.25800244`
  (`https://doi.org/10.5281/zenodo.25800244`).
- Registrar relación: este paquete es un registro independiente; no es
  una nueva versión del concepto `10.5281/zenodo.25540889`. Está
  relacionado con el release previo de la línea `cruce_puentes` v1.1.0,
  DOI `10.5281/zenodo.25721713`, del que proceden funciones exactas
  adaptadas y resultados de referencia.
- Autor: José Alexis Román Martínez, ORCID
  `0009-0001-9116-075X`.
- Licencias: código `GPL-3.0-or-later` (`LICENSE`); documentación y
  textos `CC-BY-4.0` (`LICENSE-CC-BY-4.0.txt`).
- Archivo determinista depositado en Zenodo:
  `cruce_puentes_h1h2-v1.0.0.tar.gz` (generado con `git archive` del
  commit de `v1.0.0` y `gzip -n -9`) y su comprobante
  `cruce_puentes_h1h2-v1.0.0.tar.gz.sha256`. El SHA-256 se publica junto
  al archivo en Zenodo.

## Contenido del paquete

- `PREREGISTRO_H1_H2.md`: reglas G1–G5 y Enmiendas 1–3 fijadas antes de
  medir.
- `certificado_exacto.py` y `exacto/`: registro exacto de los 29 casos
  con `int`, `fractions.Fraction` y `Z[φ]`; sin `float`, reloj ni red.
- `benchmark.py` y `metodo_worker.py`: arnés empírico aislado (capa
  medida, única que usa reloj, `float64` y memoria).
- `rango_exacto.py`: herramienta y CLI de certificación exacta de rango
  (método (c)).
- `verificar.py`: autoverificación determinista del paquete.
- `resultados/`: certificado exacto, ground truth y `benchmark.json`.
- `RESULTADO_H1_H2.md`, `README.md`, `NOTICE.md`: informe, presentación
  y procedencia.
- `H0_ESQUELETO.md` y `H0_REGISTRO.md`: protocolo y registro de la
  búsqueda de prior art H0 (escenario **B parcial en componentes**; sin
  precedente directo del pipeline completo en las fuentes consultadas
  hasta el 2026-12-30).
- `.zenodo.json` y `CITATION.cff`: metadatos de depósito y cita.
- `SHA256SUMS.txt`: manifiesto SHA-256 de todos los archivos del paquete.

## Verificación

```sh
# Registro exacto (dos corridas: RC 0, stderr vacío, salidas idénticas)
PYTHONDONTWRITEBYTECODE=1 python3 -B certificado_exacto.py

# Autoverificación completa (RC 0; termina con TODO OK: verificar.py)
PYTHONDONTWRITEBYTECODE=1 python3 -B verificar.py

# Integridad del paquete
shasum -a 256 -c SHA256SUMS.txt
```

El benchmark (`benchmark.py`) usa además `numpy` (entorno medido:
CPython 3.9.6, numpy 2.0.2, Darwin 25.5.0, arm64); sus cifras son
mediciones de ese entorno, no certificados. El registro exacto y la
autoverificación usan solo la biblioteca estándar de Python 3.9+.

## Verificado (se puede afirmar)

- Banco exacto de 29 casos (22 en L, `min(m,n) >= 12`); rangos y cadenas
  SNF certificados; `TODO OK: certificado_exacto.py`.
- Benchmark de 5 repeticiones aisladas por (caso, método), mediana:
  - (a) SVD `float64`: 5 errores de rango y 1 duda, todos en
    `z12_k4..z12_k12`; ningún factor uniforme de tolerancia recupera los
    29 casos.
  - (b) SNF exacta completa: 0 errores; suma de medianas en L
    `13.219104083 s`.
  - (c) pipeline modular `(11, 2, 3)`: 0 errores; 24 `CERT_MOD_P` y 5
    `FALLBACK_SNF` (`rig_16`, `rig_24`, `rig_600_base`, `rig_600_trunc`,
    `z12_half`); suma de medianas en L `6.38800921 s`.
- Regla preregistrada G1–G5: las cinco pasan; **veredicto Go para H2**
  solo para este banco, entorno y métodos.
- H0: escenario B parcial en componentes, negativos acotados a fuentes
  consultadas hasta el 2026-12-30.

## Límites (no se afirma)

- Los 5 casos con fallback son más lentos que (b) (speedups 0.25–0.78);
  la ventaja agregada proviene de los casos con certificado modular
  temprano.
- G4 no demuestra ahorro de memoria (16 de 22 ratios en L son 0 por
  resolución de `ru_maxrss`).
- En `Z[φ]` el prototipo siempre hace fallback (no implementa
  refinamiento `p`-ádico `k=2`).
- No se reclama novedad mundial, prioridad ni «algoritmo nuevo»; la
  presentación es síntesis de ingeniería verificable y evaluación
  reproducible.
- No se reclama reducción de latencia o energía fuera del banco medido.
- No se abren H3 (códigos topológicos), H4 ni H5, ni P3/P4/P7/P8.
- No se citan trabajos no leídos; los autores de contactos públicos
  verificados corresponden a líneas de investigación relacionadas, no a
  endosos.

## Acciones de publicación (2026-12-30)

1. Depósito Zenodo independiente creado con metadatos de `software`,
   licencia `gpl-3.0-or-later`, ORCID `0009-0001-9116-075X` y relación
   con el release previo `10.5281/zenodo.25721713`.
2. Archivo determinista `cruce_puentes_h1h2-v1.0.0.tar.gz` y su
   `.sha256` subidos y cotejados contra el depósito antes de publicar;
   publicación irreversible con DOI `10.5281/zenodo.25800244`.
3. Repositorio público
   `https://github.com/alexisromtz-lab/cruce_puentes_h1h2` con `main` y
   tag `v1.0.0` (sin crear GitHub Release, para no duplicar DOI).
4. Difusión puntual, uno a uno, mediante correo técnico corto a
   contactos verificados; borradores y registros de envío quedan fuera
   del repositorio y no contienen datos privados en él.
