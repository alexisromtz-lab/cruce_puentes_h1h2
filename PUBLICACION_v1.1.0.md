# Publicación `cruce_puentes_h1h2` v1.1.0

Nota de publicación de la versión `1.1.0` del paquete H1+H2. Estado:
**publicada el 2026-12-30** en el repositorio público de GitHub y como
versión nueva del mismo concepto en Zenodo.

## Identificación

- Repositorio público:
  `https://github.com/alexisromtz-lab/cruce_puentes_h1h2`
  (rama `main`, tags `v1.0.0` y `v1.1.0`, sin GitHub Release).
- Versión: `1.1.0` (fecha de corte: 2026-12-30).
- DOI de esta versión: `10.5281/zenodo.25803608`
  (`https://doi.org/10.5281/zenodo.25803608`).
- Concepto Zenodo: `10.5281/zenodo.25800243`. Esta versión es una
  versión nueva del concepto; el registro v1.0.0
  (`10.5281/zenodo.25800244`) no se muta. La v1.1.0 es nueva versión de
  `10.5281/zenodo.25800244` y está relacionada con el release previo de
  la línea `cruce_puentes` v1.1.0, DOI `10.5281/zenodo.25721713`.
- Autor: José Alexis Román Martínez, ORCID
  `0009-0001-9116-075X`.
- Licencias: código `GPL-3.0-or-later` (`LICENSE`); documentación y
  textos `CC-BY-4.0` (`LICENSE-CC-BY-4.0.txt`).
- Archivo determinista depositado en Zenodo:
  `cruce_puentes_h1h2-v1.1.0.tar.gz` (generado con `git archive` del
  commit de `v1.1.0` y `gzip -n -9`) y su comprobante
  `cruce_puentes_h1h2-v1.1.0.tar.gz.sha256`. El SHA-256 se publica junto
  al archivo en Zenodo.

## Qué cambia respecto a v1.0.0

La enmienda `PREREGISTRO_v1.1.0.md` se fijó antes de la medición oficial
de v1.1.0 y no reescribe el veredicto ni las cifras de v1.0.0. Sobre el
mismo banco de 29 casos (22 en L), los mismos métodos (a) y (b) y las
mismas reglas G1–G5, cambia solo el método (c) y la medición de memoria:

- **Fallback entero de (c):** `rango_bareiss` (Bareiss fracción-libre
  con pivoteo completo) sustituye a `snf_diag`.
- **Refinamiento `Z/p²`:** `rho_mod_p2` sustituye a
  `rho_mod_pk(..., p, 2)`.
- **Refinamiento `k=2` en `Z[φ]`:** para `p=11`, raíces levantadas
  `φ → 37` y `φ → 85` módulo `121`; para `p=2,3`, `rho_phi_p2_inert`
  sobre `O/(p²)`.
- **Fallback en `Z[φ]`:** `rango_phi_exacto` sustituye a
  `snf_global_auto`/`dense_snf`.
- **Certificados y estados:** `trivial`, `mod_p`, `padic_p2`,
  `mod_p_phi`, `padic_p2_phi`, `exacto`, `exacto_phi`; estados de (c)
  `CERT_MOD_P`, `CERT_PADIC`, `FALLBACK_EXACTO`.
- **Memoria (G4):** segunda llamada no cronometrada con `tracemalloc` en
  cada trabajador de (b) y (c); mediana de las 5 mediciones del pico
  incremental en bytes. `ru_maxrss` queda como diagnóstico. Esquema
  `resultados/benchmark.json`: `h1h2-benchmark-v2`.

## Contenido del paquete

- `PREREGISTRO_H1_H2.md` (con Enmiendas 1–3) y
  `PREREGISTRO_v1.1.0.md`: reglas G1–G5 y enmienda v1.1.0 fijadas antes
  de medir.
- `certificado_exacto.py` y `exacto/`: registro exacto de los 29 casos
  con `int`, `fractions.Fraction` y `Z[φ]`; sin `float`, reloj ni red.
  Incluye `exacto/fallback_exacto.py` (`rango_bareiss`,
  `rango_phi_exacto`).
- `benchmark.py` y `metodo_worker.py`: arnés empírico aislado (capa
  medida, única que usa reloj, `float64`, `tracemalloc` y memoria).
- `rango_exacto.py`: herramienta y CLI de certificación exacta de rango
  (método (c) v1.1.0).
- `validar_v11.py`: validaciones §5 de la enmienda (semilla fija, LCG
  sin `random`, fuera de la CLI y del certificado).
- `verificar.py`: autoverificación determinista del paquete (incluye las
  validaciones §5 y los casos sintéticos de todos los certificados).
- `resultados/`: certificado exacto, ground truth y `benchmark.json`
  con esquema v2.
- `RESULTADO_H1_H2.md`, `README.md`, `NOTICE.md`: informe, presentación
  y procedencia; la sección 7 de `RESULTADO_H1_H2.md` recoge v1.1.0 sin
  alterar las secciones 1–6 de v1.0.0.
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

# Validaciones §5 de v1.1.0 (RC 0; termina con TODO OK: validar_v11.py)
PYTHONDONTWRITEBYTECODE=1 python3 -B validar_v11.py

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
  SNF certificados sin cambios respecto a v1.0.0;
  `TODO OK: certificado_exacto.py`; doble corrida con `CMP=0`.
- Validaciones §5 en RC 0: `validar_v11: bareiss=197+27 rho_p2=432+81
  rho_phi_p2=90+2 phi_exacto=130+2 OK` (pares aleatorias + banco) y
  `TODO OK: validar_v11.py`.
- Benchmark de 5 repeticiones aisladas por (caso, método), mediana,
  esquema `h1h2-benchmark-v2`:
  - (a) SVD `float64`: 5 errores de rango y 1 duda, todos en
    `z12_k4..z12_k12`; ningún factor uniforme de tolerancia recupera los
    29 casos.
  - (b) SNF exacta completa: 0 errores; suma de medianas en L
    `10.622680001 s`.
  - (c) pipeline modular: 0 errores; 24 `CERT_MOD_P` y 5
    `FALLBACK_EXACTO` (`rig_16`, `rig_24`, `rig_600_base`, `rig_600_trunc`,
    `z12_half`); suma de medianas en L `3.091654496 s`; mediana de
    speedup b/c en L `6.6403`; mediana de ratio de traza c/b en L
    `159/230 = 0.691304347826087`; ratio heredado de `ru_maxrss` `0.0`
    como diagnóstico.
- Regla preregistrada G1–G5: las cinco pasan; **veredicto Go para H2**
  solo para este banco, entorno y métodos.
- `verificar.py` comprueba, con aritmética exacta (`Fraction`), el
  esquema v2, las validaciones §5, los diagnósticos por caso
  (`fallback_exacto_por_caso`, `rho2_phi_por_primo`), los certificados y
  estados nuevos con casos sintéticos, y el manifiesto `SHA256SUMS.txt`.
- H0: escenario B parcial en componentes, negativos acotados a fuentes
  consultadas hasta el 2026-12-30.

## Límites (no se afirma)

- **Fallbacks (límite 1 atacado parcialmente):** el fallback de v1.1.0
  es más rápido que el de v1.0.0, pero sigue siendo más lento que (b) en
  4 de 5 casos fallback: `rig_16` 0.4287, `rig_24` 0.8304, `z12_half`
  0.7578, `rig_600_base` 0.9989; solo `rig_600_trunc` supera 1 (1.1665).
  El rango de speedups de fallback pasa de 0.25–0.78 (v1.0.0) a
  0.43–1.17. La ventaja temporal agregada proviene de los casos que
  certifican temprano.
- **Memoria (G4):** G4 pasa con la medida por `tracemalloc`, pero no es
  ahorro uniforme: los 5 fallbacks tienen ratio de traza > 1 (1.3014,
  2.0624, 3.5789, 2.9171, 1.5736). La traza mide memoria Python
  incremental, no la RSS total del proceso. El ratio heredado de
  `ru_maxrss` sigue en 0.0 por resolución de MiB y no decide G4.
- **`Z[φ]` (límite 2):** el refinamiento `p`-ádico `k=2` está
  implementado y validado, pero los dos casos `Z[φ]` del banco son
  deficientes en rango (`470 < 480` y `508 < 524`), así que ningún filtro
  modular puede certificar rango pleno y siguen haciendo fallback exacto.
  `rho2_phi_por_primo`: `rig_600_base = {11: 470, 2: 466, 3: 470}`,
  `rig_600_trunc = {11: 508, 2: 501, 3: 508}`.
- **(c) en el banco:** no hay ningún `CERT_PADIC` en los 29 casos;
  `padic_p2` y `padic_p2_phi` se cubren con casos sintéticos en
  `verificar.py`.
- No se reclama novedad mundial, prioridad ni «algoritmo nuevo»; la
  presentación es síntesis de ingeniería verificable y evaluación
  reproducible.
- No se reclama reducción de latencia o energía fuera del banco medido.
- No se abren H3 (códigos topológicos), H4 ni H5, ni P3/P4/P7/P8.
- No se citan trabajos no leídos; los autores de contactos públicos
  verificados corresponden a líneas de investigación relacionadas, no a
  endosos.
- No se reenvían correos de difusión por v1.1.0 sin instrucción
  explícita; la difusión de v1.0.0 se documenta en `PUBLICACION_v1.0.0.md`.

## Acciones de publicación v1.1.0 (2026-12-30)

1. Cierre local: doble `verificar.py` en RC 0 con `stderr` vacío y
   `CMP=0`, manifiesto `SHA256SUMS.txt` verificado, commit y tag anotado
   `v1.1.0`.
2. Versión nueva del concepto Zenodo `10.5281/zenodo.25800243` creada a
   partir del registro `10.5281/zenodo.25800244` (sin mutar ese
   registro), con metadatos de `software`, licencia `gpl-3.0-or-later`,
   ORCID `0009-0001-9116-075X`, relación `isNewVersionOf` con
   `10.5281/zenodo.25800244` y `references` con `10.5281/zenodo.25721713`.
3. Archivo determinista `cruce_puentes_h1h2-v1.1.0.tar.gz` y su
   `.sha256` subidos y cotejados contra el depósito antes de publicar;
   publicación irreversible con DOI `10.5281/zenodo.25803608`.
4. Repositorio público con `main` y tag `v1.1.0` (sin crear GitHub
   Release, para no duplicar DOI).
