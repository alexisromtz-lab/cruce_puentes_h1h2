# Resultado del benchmark preregistrado H1+H2

Fecha de cierre: 2026-12-30. Este documento reporta el resultado del
preregistro `PREREGISTRO_H1_H2.md` (incluidas sus Enmiendas 1, 2 y 3)
aplicado en este repositorio aislado GPL-3.0-or-later. Los tres registros
se mantienen separados.

## 1. Registro exacto (certificado)

- Herramienta: `certificado_exacto.py`, con los módulos `exacto/*.py`.
- Aritmética: solo `int` y `fractions.Fraction` (y `Z[phi]` exacto); sin
  `float`, sin reloj, sin aleatoriedad, sin red y sin marcas temporales.
- Corrida doble con `PYTHONDONTWRITEBYTECODE=1 python3 -B
  certificado_exacto.py`: `RC 0` en ambas, `stderr` de 0 bytes, salidas
  idénticas (`CMP=0`) para `resultados/certificado_exacto.txt`,
  `resultados/ground_truth.json` y `stdout`.
- Banco exacto: 29 casos, 22 en el subconjunto L (`min(m,n) >= 12`).
  - 17 Laplacianos de Hodge: cadenas SNF de P6 verificadas para 5-, 16-,
    8-, 24-celda y 600-celda `L0_red` (119x119).
  - 4 rigideces enteras sin primitivar de P6: `rig_5` (10), `rig_16` (22),
    `rig_8` (32), `rig_24` (86); cadenas de regresión verificadas.
  - 2 rigideces en `Z[phi]`: `rig_600_base` rango 470, `v2=[285,181,4,0]`,
    `vpi=[469,1]`; `rig_600_trunc` rango 508, `v2=[308,193,5,2]`,
    `vpi=[506,2]`; rango mod 5 con `phi -> 3` = 469 y 506.
  - 6 casos `Z12`: `z12_half` rango 11 con núcleo `span(h)`; `z12_k4` ...
    `z12_k12` rango 12, `A_k h = 12 h`, `A_k v = 12 D_k v` en el
    complemento, `det(A_k) = 12^12 D_k^11`.
- Salidas del certificado: `resultados/certificado_exacto.txt` y
  `resultados/ground_truth.json`. El texto termina con
  `TODO OK: certificado_exacto.py`.

## 2. Registro empírico (medido)

- Arnés: `benchmark.py` y `metodo_worker.py`; cada (caso, método) en
  subproceso aislado con `PYTHONDONTWRITEBYTECODE=1 python3 -B`, matriz
  cargada desde caché temporal externa antes de cronometrar, 5
  repeticiones, mediana. El trabajador no recibe el ground truth.
- Entorno medido: CPython 3.9.6, numpy 2.0.2, Darwin 25.5.0, arm64.
- Artefacto: `resultados/benchmark.json` (sin rutas locales ni
  timestamps).
- Métodos: (a) SVD `float64` con `tol = max(m,n)*eps*s_max` y marca de
  duda; (b) SNF exacta completa (`snf_diag` o `snf_global_auto`); (c)
  filtro modular con primos `(11,2,3)`, refinamiento `Z/p^2` en enteros,
  `F_p[phi]/(phi^2-phi-1)` en `Z[phi]` y fallback a SNF exacta.

Tabla por caso (tiempos medianos en segundos; `err/duda` solo aplica a
(a); `b/c` es `t_b/t_c`; `mem` es delta de `ru_maxrss` en MiB):

| caso | tipo | L | gt | (a) rango | (a) err/duda | (b) rango | (c) rango | (c) estado | t_a (s) | t_b (s) | t_c (s) | b/c | mem_b (MiB) | mem_c (MiB) |
|---|---|:--:|--:|--:|---|---:|--:|---|---:|---:|---:|---:|---:|---:|
| `lap_5_L0_red` | int | no | 4 | 4 | no/no | 4 | 4 | CERT_MOD_P | 0.000108 | 0.000040 | 0.000020 | 1.98 | 0.0000 | 0.0000 |
| `lap_5_L1` | int | no | 10 | 10 | no/no | 10 | 10 | CERT_MOD_P | 0.000129 | 0.000062 | 0.000039 | 1.59 | 0.0000 | 0.0000 |
| `lap_5_L2` | int | no | 10 | 10 | no/no | 10 | 10 | CERT_MOD_P | 0.000113 | 0.000052 | 0.000037 | 1.40 | 0.0000 | 0.0000 |
| `lap_5_L3_red` | int | no | 4 | 4 | no/no | 4 | 4 | CERT_MOD_P | 0.000077 | 0.000037 | 0.000021 | 1.79 | 0.0000 | 0.0000 |
| `lap_16_L0_red` | int | no | 7 | 7 | no/no | 7 | 7 | CERT_MOD_P | 0.000093 | 0.000207 | 0.000039 | 5.27 | 0.0000 | 0.0000 |
| `lap_16_L1` | int | sí | 24 | 24 | no/no | 24 | 24 | CERT_MOD_P | 0.000204 | 0.001407 | 0.000159 | 8.83 | 0.0000 | 0.0000 |
| `lap_16_L2` | int | sí | 32 | 32 | no/no | 32 | 32 | CERT_MOD_P | 0.000111 | 0.004707 | 0.000320 | 14.71 | 0.0000 | 0.0000 |
| `lap_16_L3_red` | int | sí | 15 | 15 | no/no | 15 | 15 | CERT_MOD_P | 0.000097 | 0.000932 | 0.000117 | 8.00 | 0.0000 | 0.0000 |
| `lap_8_L0_red` | int | sí | 15 | 15 | no/no | 15 | 15 | CERT_MOD_P | 0.000103 | 0.001145 | 0.000125 | 9.13 | 0.0000 | 0.0000 |
| `lap_8_L1` | int | sí | 32 | 32 | no/no | 32 | 32 | CERT_MOD_P | 0.000155 | 0.005355 | 0.000319 | 16.80 | 0.0000 | 0.0000 |
| `lap_8_L2` | int | sí | 24 | 24 | no/no | 24 | 24 | CERT_MOD_P | 0.000104 | 0.001412 | 0.000147 | 9.63 | 0.0000 | 0.0000 |
| `lap_8_L3_red` | int | no | 7 | 7 | no/no | 7 | 7 | CERT_MOD_P | 0.000078 | 0.000240 | 0.000040 | 5.99 | 0.0000 | 0.0000 |
| `lap_24_L0_red` | int | sí | 23 | 23 | no/no | 23 | 23 | CERT_MOD_P | 0.000100 | 0.006352 | 0.000369 | 17.24 | 0.0000 | 0.0000 |
| `lap_24_L1` | int | sí | 96 | 96 | no/no | 96 | 96 | CERT_MOD_P | 0.000501 | 1.427726 | 0.018676 | 76.45 | 0.0625 | 0.0781 |
| `lap_24_L2` | int | sí | 96 | 96 | no/no | 96 | 96 | CERT_MOD_P | 0.000526 | 1.130733 | 0.012357 | 91.51 | 0.0625 | 0.0781 |
| `lap_24_L3_red` | int | sí | 23 | 23 | no/no | 23 | 23 | CERT_MOD_P | 0.000124 | 0.007303 | 0.000422 | 17.30 | 0.0000 | 0.0000 |
| `lap_600_L0_red` | int | sí | 119 | 119 | no/no | 119 | 119 | CERT_MOD_P | 0.000994 | 5.811633 | 0.034025 | 170.81 | 0.1094 | 0.1250 |
| `rig_5` | int | no | 10 | 10 | no/no | 10 | 10 | CERT_MOD_P | 0.000097 | 0.000134 | 0.000064 | 2.10 | 0.0000 | 0.0000 |
| `rig_16` | int | sí | 22 | 22 | no/no | 22 | 22 | FALLBACK_SNF | 0.000152 | 0.001632 | 0.006590 | 0.25 | 0.0000 | 0.0000 |
| `rig_8` | int | sí | 32 | 32 | no/no | 32 | 32 | CERT_MOD_P | 0.000143 | 0.001946 | 0.000313 | 6.21 | 0.0000 | 0.0000 |
| `rig_24` | int | sí | 86 | 86 | no/no | 86 | 86 | FALLBACK_SNF | 0.000574 | 0.085592 | 0.255858 | 0.33 | 0.0625 | 0.1250 |
| `rig_600_base` | phi | sí | 470 | 470 | no/no | 470 | 470 | FALLBACK_SNF | 0.044269 | 1.938051 | 2.480873 | 0.78 | 2.8906 | 2.9531 |
| `rig_600_trunc` | phi | sí | 508 | 508 | no/no | 508 | 508 | FALLBACK_SNF | 0.066185 | 2.788995 | 3.574928 | 0.78 | 3.4531 | 1.5312 |
| `z12_half` | int | sí | 11 | 11 | no/no | 11 | 11 | FALLBACK_SNF | 0.000115 | 0.000581 | 0.001763 | 0.33 | 0.0000 | 0.0000 |
| `z12_k4` | int | sí | 12 | 11 | sí/sí | 12 | 12 | CERT_MOD_P | 0.000101 | 0.000723 | 0.000127 | 5.69 | 0.0000 | 0.0000 |
| `z12_k6` | int | sí | 12 | 11 | sí/no | 12 | 12 | CERT_MOD_P | 0.000114 | 0.000847 | 0.000144 | 5.87 | 0.0000 | 0.0000 |
| `z12_k8` | int | sí | 12 | 11 | sí/no | 12 | 12 | CERT_MOD_P | 0.000112 | 0.000758 | 0.000146 | 5.19 | 0.0000 | 0.0000 |
| `z12_k10` | int | sí | 12 | 11 | sí/no | 12 | 12 | CERT_MOD_P | 0.000080 | 0.000628 | 0.000114 | 5.51 | 0.0000 | 0.0000 |
| `z12_k12` | int | sí | 12 | 11 | sí/no | 12 | 12 | CERT_MOD_P | 0.000080 | 0.000646 | 0.000118 | 5.48 | 0.0000 | 0.0000 |

Notas del registro empírico:

- (a) comete 5 errores de rango en C (`z12_k4` ... `z12_k12`, reporta 11
  en vez de 12) y 1 duda (`z12_k4`). En los demás 24 casos acierta sin
  duda.
- (c) comete 0 errores en C: 24 casos `CERT_MOD_P` y 5 `FALLBACK_SNF`
  (`rig_16`, `rig_24`, `rig_600_base`, `rig_600_trunc`, `z12_half`).
- Barrido uniforme de tolerancia (Enmienda 3): ningún `f` de
  `{10^-6, 10^-4, 10^-2, 1, 10^2, 10^4, 10^6}` es recuperador global.
  Con `f=10^-2` quedan 3 errores (`rig_16`, `rig_24`, `z12_half`) y 9
  dudas; con `f<=10^-4` fallan 5 casos por ruido numérico en matrices
  singulares; con `f>=1` fallan los 5 `Z12(k>=4)`. De forma descriptiva,
  cada `Z12` individual se acierta con `f<=10^-2`, pero esos mismos `f`
  rompen otros casos del banco. El colapso de `Z12` en `float64` es de
  representación (la matriz redondeada es esencialmente singular), no se
  arregla con una tolerancia uniforme.

## 3. Registro de hipótesis y veredicto Go/No-go

Regla preregistrada (sección 7 con Enmienda 3), con el subconjunto L de
22 casos:

| regla | condición | medido | pasa |
|---|---|---|---|
| G1 | 0 errores de (c) en C (29) | 0 errores; 24 CERT_MOD_P + 5 FALLBACK_SNF | sí |
| G2 | existe caso con (a) falla/duda y (c) ok, y ningún f uniforme recupera todo C | candidatos `z12_k4..z12_k12`; 0 f recuperadores globales | sí |
| G3 | mediana en L de `t_b/t_c >= 2.0` | 7.108 | sí |
| G4 | mediana en L de `mem_delta_c/max(mem_delta_b,1e-9) <= 1.25` | 0.000 (16 de 22 ratios son 0 por resolución de MiB) | sí |
| G5 | suma de medianas `t_c <= t_b` en L | 6.388 s <= 13.219 s | sí |

**Veredicto: Go para H2** según la regla binaria preregistrada.

Matices obligatorios del Go:

- La ventaja de (c) en tiempo viene de los 17 casos de L donde el filtro
  modular certifica rango pleno temprano; los 5 casos con fallback son
  más lentos que (b) (speedups 0.25 a 0.78).
- En los dos casos `Z[phi]` (deficientes) el prototipo (c) siempre hace
  fallback y no implementa refinamiento `p`-ádico `k=2`; la limitación
  estaba declarada en el preregistro.
- G4 no demuestra ahorro de memoria: 16 de 22 ratios en L son 0 porque
  el delta de `ru_maxrss` quedó por debajo de la resolución del proceso;
  los ratios positivos son 0.443, 1.022, 1.143, 1.25, 1.25 y 2.0.
- Este Go vale para este banco de 29 casos, este entorno y estos métodos.
  No afirma superioridad de SNF en general ni novedad mundial.
- La búsqueda de prior art (H0) se ejecutó el 2026-12-30 con los 8
  términos de la sección 8 del preregistro y fuentes adicionales; registro
  completo en `H0_REGISTRO.md`. Resultado: **precedentes parciales (B) en
  componentes** (SNF, SNF en `Z[φ]`, rango modular, certificación de
  rango, SNF de Laplacianos y rigidez 600-cell en `Z[φ]`), **ningún
  precedente directo (A)** del pipeline o benchmark completo en las
  fuentes consultadas hasta esa fecha, y cobertura incompleta declarada
  (Google Scholar, Semantic Scholar, DBLP, MathSciNet y parte de Crossref
  no respondieron; rastreo de citas solo parcial). Escenario aplicado:
  **B parcial**; el paquete se presenta como síntesis verificable y
  evaluación reproducible, sin reclamar novedad mundial ni «algoritmo
  nuevo».
- No se abren H3, H4 ni H5, ni P3/P4/P7/P8; no se reclama reducción de
  latencia/energía. El commit es local en este repositorio aislado y no
  se publica ni se hace push.

## 4. Licencia y reproducibilidad

- Código y textos de este repositorio aislado: GPL-3.0-or-later
  (`LICENSE`), con documentación CC-BY-4.0 (`LICENSE-CC-BY-4.0.txt`);
  procedencia en `NOTICE.md`. Nada de esto vive en el árbol MIT.
- Reproducción del registro exacto:
  `PYTHONDONTWRITEBYTECODE=1 python3 -B certificado_exacto.py` (dos
  veces; `RC 0`, `stderr` vacío, `cmp` de salidas = 0).
- Reproducción del registro empírico:
  `PYTHONDONTWRITEBYTECODE=1 python3 -B benchmark.py` (escribe
  `resultados/benchmark.json` con `TODO OK: benchmark.py` en stdout).

## 5. Empaquetado local de la herramienta (posterior a la medición)

Tras el veredicto Go, el paquete se preparó como herramienta autónoma
GPL-3.0-or-later sin alterar el preregistro ni los artefactos medidos:

- `rango_exacto.py`: CLI y biblioteca de certificación exacta de rango
  que implementa el pipeline (c) del benchmark (filtros modulares con
  fallback a SNF exacta; enteros y `Z[phi]`, con SNF euclídea densa para
  primos de torsión distintos de `2` y `pi`; sin `float`, reloj ni red).
- `verificar.py`: autoverificación determinista del paquete con
  aritmética exacta (`Fraction`): certificado, ground truth, reproducción
  de los 29 rangos y estados con el método (c), casos sintéticos, rechazo
  de entradas inválidas, recálculo exacto de G1–G5 y veredicto Go,
  ausencia de rutas locales/marcas temporales y verificación de
  `SHA256SUMS.txt`.
- `README.md`: presentación, uso de la CLI, formatos de entrada/salida,
  límites de honestidad y estado de publicación.
- `H0_ESQUELETO.md`: protocolo fijado para la búsqueda de prior art
  (preguntas, fuentes, consultas, criterios de precedente y novedad,
  reglas de decisión), conservado sin reescribir; lleva una nota de
  estado que remite a `H0_REGISTRO.md`.
- `H0_REGISTRO.md`: registro de ejecución de H0 (2026-12-30): consultas
  literales, fuentes, revisados, clasificación A/B/C/D, evidencia,
  negativos acotados, limitaciones de fuentes y decisión B parcial.
- `SHA256SUMS.txt`: hashes SHA-256 de todos los archivos del paquete.

## 6. Búsqueda de prior art (H0) y decisión de presentación

H0 se ejecutó el 2026-12-30 por autorización explícita del usuario. El
detalle íntegro está en `H0_REGISTRO.md`.

- **Sin precedente directo A** del pipeline completo (prefiltro modular
  `(11,2,3)` con salida temprana, fallback SNF en `Z` y `Z[φ]`,
  certificado determinista y benchmark preregistrado con regla G1–G5) en
  las fuentes efectivamente consultadas hasta el 2026-12-30.
- **Precedentes parciales B** en todos los componentes: release previo de
  la línea `10.5281/zenodo.25721713` (SNF en `Z[φ]` y valores 600/120),
  Fernández Paniagua 2026 `10.5281/zenodo.24841069` (rigidez exacta del
  600-cell en `Q(√5)`), Stanley 2016, Lorenzini 2008, Alfaro et al. 2026,
  Braun–Park 2026, Havas–Holt–Rees 1993, Saunders–Storjohann–Villard
  2004, Storjohann 2009, Dumas–Kaltofen 2014, FLINT y Sage.
- **Contexto C:** dataset de Laplacianos de Hodge del 600-cell
  `10.5281/zenodo.22020928`, geometría `H_4` (`arXiv:1912.06156`) y
  rank-revealers numéricos (`arXiv:2405.04330`).
- **Decisión:** escenario B parcial; sin discrepancia con el release
  previo (la parte 5-ádica certificada coincide); presentación como
  síntesis/evaluación verificable, no como novedad mundial. Los negativos
  se redactan como «no encontrado en las fuentes consultadas hasta el
  2026-12-30», nunca como inexistencia.

El veredicto Go y las cifras medidas en las secciones 1–4 no cambian.
H0 no abre H3, H4 ni H5, ni P3/P4/P7/P8, y en sí mismo no asigna DOI ni
publica. La publicación posterior del paquete H1+H2 (commit de cierre,
tag `v1.0.0`, depósito Zenodo y difusión) se documenta en
`PUBLICACION_v1.0.0.md` y no modifica el veredicto ni las cifras.

## 7. Versión v1.1.0 (2026-12-30)

La versión `1.1.0` aplica la enmienda `PREREGISTRO_v1.1.0.md`, fijada
antes de su medición oficial, sobre el mismo banco de 29 casos (22 en L),
los mismos métodos (a) y (b) y las mismas reglas G1–G5. No reescribe el
veredicto ni las cifras de v1.0.0 de las secciones 1–6; los añade como
versión nueva del mismo concepto Zenodo (`10.5281/zenodo.25800243`), con
DOI propio `10.5281/zenodo.25803608` y tag `v1.1.0`.

### 7.1 Cambios implementados

- **Fallback entero de (c):** `rango_bareiss`, rango exacto por
  eliminación fracción-libre de Bareiss con pivoteo completo, en lugar de
  `snf_diag`. El método (b) sigue siendo `snf_diag` sin cambios.
- **Refinamiento `Z/p²` entero:** `rho_mod_p2` (pivotes unidad, residual
  dividido por `p`, rango mod `p`) en lugar de `rho_mod_pk(..., p, 2)`.
- **Refinamiento `k=2` en `Z[φ]`:** para `p=11`, raíces levantadas
  `φ → 37` y `φ → 85` módulo `121`; para `p=2,3`, `rho_phi_p2_inert`
  sobre `O/(p²)` con residual divisible por `p` y rango sobre `F_{p²}`.
- **Fallback en `Z[φ]`:** `rango_phi_exacto` (pivotes unidad, promoción
  iterativa por `2` o `π = φ - 3`, realificación y Bareiss entero) en
  lugar de `snf_global_auto`/`dense_snf`. El método (b) sigue siendo
  `snf_global_auto` sin cambios.
- **Certificados y estados:** certificados `trivial`, `mod_p`,
  `padic_p2`, `mod_p_phi`, `padic_p2_phi`, `exacto`, `exacto_phi`;
  estados de (c) `CERT_MOD_P`, `CERT_PADIC`, `FALLBACK_EXACTO`.
  `intentos` cuenta cada filtro modular ejecutado (en `Z[φ]`, `p=11`
  cuenta cada raíz).
- **Medida de memoria:** segunda llamada no cronometrada con
  `tracemalloc` en cada trabajador de (b) y (c); se reporta la mediana
  de las 5 mediciones del pico incremental en bytes. Los campos de
  `ru_maxrss` se conservan como diagnóstico. Esquema
  `resultados/benchmark.json`: `h1h2-benchmark-v2`.

### 7.2 Registro exacto y validaciones

- `certificado_exacto.py` produce el mismo ground truth que v1.0.0
  (cifras y cadenas certificadas sin cambios). Doble corrida:
  `RC 0`, `stderr` de 0 bytes, salidas idénticas (`CMP=0`).
- `validar_v11.py` (semilla fija, LCG sin `random`, fuera de la CLI y
  del certificado) pasa en RC 0 y reporta
  `validar_v11: bareiss=197+27 rho_p2=432+81 rho_phi_p2=90+2 phi_exacto=130+2 OK`
  (pares `aleatorias+banco`), con `TODO OK: validar_v11.py`.
- `verificar.py` ejecuta esas validaciones, comprueba el esquema v2,
  recalcula G1–G5 con `Fraction` y verifica los diagnósticos.

### 7.3 Registro empírico v1.1.0

- Entorno medido: CPython 3.9.6, numpy 2.0.2, Darwin 25.5.0, arm64.
- 5 repeticiones aisladas por (caso, método), orden fijo `a, b, c`,
  mediana. Capa empírica (no certificado).

| caso | tipo | L | gt | (a) rango | (a) err/duda | (b) rango | (c) rango | (c) estado | intentos | t_a (s) | t_b (s) | t_c (s) | b/c | traza_b (B) | traza_c (B) |
|---|---|:--:|--:|--:|---|---:|--:|---|---:|---:|---:|---:|---:|---:|---:|
| `lap_5_L0_red` | int | no | 4 | 4 | no/no | 4 | 4 | CERT_MOD_P | 1 | 0.000069 | 0.000035 | 0.000018 | 1.89 | 344 | 656 |
| `lap_5_L1` | int | no | 10 | 10 | no/no | 10 | 10 | CERT_MOD_P | 1 | 0.000065 | 0.000044 | 0.000034 | 1.32 | 1200 | 1904 |
| `lap_5_L2` | int | no | 10 | 10 | no/no | 10 | 10 | CERT_MOD_P | 1 | 0.000065 | 0.000048 | 0.000034 | 1.43 | 1200 | 1904 |
| `lap_5_L3_red` | int | no | 4 | 4 | no/no | 4 | 4 | CERT_MOD_P | 1 | 0.000066 | 0.000033 | 0.000018 | 1.80 | 420 | 656 |
| `lap_16_L0_red` | int | no | 7 | 7 | no/no | 7 | 7 | CERT_MOD_P | 1 | 0.000072 | 0.000177 | 0.000036 | 4.89 | 1248 | 1008 |
| `lap_16_L1` | int | sí | 24 | 24 | no/no | 24 | 24 | CERT_MOD_P | 1 | 0.000095 | 0.001277 | 0.000134 | 9.53 | 5884 | 5544 |
| `lap_16_L2` | int | sí | 32 | 32 | no/no | 32 | 32 | CERT_MOD_P | 1 | 0.000110 | 0.003912 | 0.000268 | 14.58 | 11248 | 9320 |
| `lap_16_L3_red` | int | sí | 15 | 15 | no/no | 15 | 15 | CERT_MOD_P | 1 | 0.000088 | 0.000778 | 0.000107 | 7.25 | 3680 | 2544 |
| `lap_8_L0_red` | int | sí | 15 | 15 | no/no | 15 | 15 | CERT_MOD_P | 1 | 0.000104 | 0.000778 | 0.000115 | 6.77 | 3680 | 2544 |
| `lap_8_L1` | int | sí | 32 | 32 | no/no | 32 | 32 | CERT_MOD_P | 1 | 0.000100 | 0.003901 | 0.000293 | 13.30 | 11248 | 9320 |
| `lap_8_L2` | int | sí | 24 | 24 | no/no | 24 | 24 | CERT_MOD_P | 1 | 0.000095 | 0.001277 | 0.000136 | 9.39 | 5884 | 5544 |
| `lap_8_L3_red` | int | no | 7 | 7 | no/no | 7 | 7 | CERT_MOD_P | 1 | 0.000073 | 0.000186 | 0.000036 | 5.14 | 1248 | 1008 |
| `lap_24_L0_red` | int | sí | 23 | 23 | no/no | 23 | 23 | CERT_MOD_P | 1 | 0.000093 | 0.006021 | 0.000360 | 16.71 | 10912 | 5160 |
| `lap_24_L1` | int | sí | 96 | 96 | no/no | 96 | 96 | CERT_MOD_P | 1 | 0.000462 | 1.458543 | 0.016948 | 86.06 | 184348 | 86152 |
| `lap_24_L2` | int | sí | 96 | 96 | no/no | 96 | 96 | CERT_MOD_P | 1 | 0.000614 | 1.169806 | 0.011322 | 103.33 | 129192 | 86152 |
| `lap_24_L3_red` | int | sí | 23 | 23 | no/no | 23 | 23 | CERT_MOD_P | 1 | 0.000100 | 0.007624 | 0.000347 | 21.97 | 10128 | 5160 |
| `lap_600_L0_red` | int | sí | 119 | 119 | no/no | 119 | 119 | CERT_MOD_P | 1 | 0.000753 | 4.682192 | 0.023167 | 202.11 | 264148 | 126672 |
| `rig_5` | int | no | 10 | 10 | no/no | 10 | 10 | CERT_MOD_P | 1 | 0.000092 | 0.000117 | 0.000051 | 2.30 | 2000 | 2792 |
| `rig_16` | int | sí | 22 | 22 | no/no | 22 | 22 | FALLBACK_EXACTO | 6 | 0.000104 | 0.001086 | 0.002532 | 0.43 | 6728 | 8756 |
| `rig_8` | int | sí | 32 | 32 | no/no | 32 | 32 | CERT_MOD_P | 1 | 0.000102 | 0.001536 | 0.000236 | 6.51 | 17040 | 17512 |
| `rig_24` | int | sí | 86 | 86 | no/no | 86 | 86 | FALLBACK_EXACTO | 6 | 0.000410 | 0.058930 | 0.070969 | 0.83 | 91212 | 188120 |
| `rig_600_base` | phi | sí | 470 | 470 | no/no | 470 | 470 | FALLBACK_EXACTO | 8 | 0.031432 | 1.403968 | 1.405480 | 1.00 | 2027856 | 7257562 |
| `rig_600_trunc` | phi | sí | 508 | 508 | no/no | 508 | 508 | FALLBACK_EXACTO | 8 | 0.039963 | 1.817559 | 1.558080 | 1.17 | 2457788 | 7169722 |
| `z12_half` | int | sí | 11 | 11 | no/no | 11 | 11 | FALLBACK_EXACTO | 6 | 0.000094 | 0.000457 | 0.000603 | 0.76 | 3452 | 5432 |
| `z12_k4` | int | sí | 12 | 11 | sí/sí | 12 | 12 | CERT_MOD_P | 1 | 0.000085 | 0.000670 | 0.000126 | 5.33 | 6312 | 2228 |
| `z12_k6` | int | sí | 12 | 11 | sí/no | 12 | 12 | CERT_MOD_P | 1 | 0.000096 | 0.000621 | 0.000106 | 5.86 | 6896 | 2236 |
| `z12_k8` | int | sí | 12 | 11 | sí/no | 12 | 12 | CERT_MOD_P | 1 | 0.000081 | 0.000570 | 0.000105 | 5.42 | 7480 | 2244 |
| `z12_k10` | int | sí | 12 | 11 | sí/no | 12 | 12 | CERT_MOD_P | 1 | 0.000083 | 0.000577 | 0.000105 | 5.48 | 8064 | 2252 |
| `z12_k12` | int | sí | 12 | 11 | sí/no | 12 | 12 | CERT_MOD_P | 1 | 0.000081 | 0.000599 | 0.000115 | 5.23 | 8648 | 2260 |

### 7.4 Regla G1–G5 y veredicto v1.1.0

| regla | condición (mismos umbrales que v1.0.0) | medido v1.1.0 | pasa |
|---|---|---|---|
| G1 | 0 errores de (c) en los 29 casos | 0 errores; 24 `CERT_MOD_P` + 5 `FALLBACK_EXACTO` | sí |
| G2 | (a) falla o duda y (c) acierta; ningún `f` uniforme recupera todo | `z12_k4..z12_k12`; 0 `f` global | sí |
| G3 | mediana en L de `t_b/t_c >= 2.0` | 6.6403 | sí |
| G4 | mediana en L de `traza_c/max(traza_b,1) <= 1.25` | 0.6913 | sí |
| G5 | suma de medianas en L `t_c <= t_b` | 3.091654496 s <= 10.622680001 s | sí |

**Veredicto v1.1.0: Go para H2**, solo para este banco, este entorno y
estos métodos. El veredicto y las cifras de v1.0.0 se conservan sin
cambios.

### 7.5 Diagnósticos obligatorios y límites (v1.1.0)

- **(a)** sigue con 5 errores (`z12_k4..z12_k12`) y 1 duda (`z12_k4`);
  ningún `f` uniforme de la rejilla recupera los 29 casos.
- **(c)** no tiene errores; en el banco no hay ningún `CERT_PADIC` (los
  29 casos se certifican con `CERT_MOD_P` o caen a `FALLBACK_EXACTO`);
  `CERT_PADIC` y `padic_p2_phi` se cubren con casos sintéticos en
  `verificar.py`.
- **Fallbacks (límite 1 atacado parcialmente):** el fallback ahora es
  más rápido que en v1.0.0, pero sigue siendo más lento que (b) en 4 de
  los 5 casos fallback:

  | caso | estado | intentos | b/c | ratio traza c/b | rho_2 `Z[φ]` (11/2/3) |
  |---|---|---:|---:|---:|---|
  | `rig_16` | FALLBACK_EXACTO | 6 | 0.4287 | 1.3014 | — |
  | `rig_24` | FALLBACK_EXACTO | 6 | 0.8304 | 2.0624 | — |
  | `rig_600_base` | FALLBACK_EXACTO | 8 | 0.9989 | 3.5789 | 470 / 466 / 470 |
  | `rig_600_trunc` | FALLBACK_EXACTO | 8 | 1.1665 | 2.9171 | 508 / 501 / 508 |
  | `z12_half` | FALLBACK_EXACTO | 6 | 0.7578 | 1.5736 | — |

  El rango de speedups de fallback pasa de 0.25–0.78 (v1.0.0) a
  0.43–1.17 (solo `rig_600_trunc` es más rápido que (b)). La ventaja
  temporal agregada de (c) sigue viniendo de los casos que certifican
  temprano.
- **Memoria (G4):** con la medición por `tracemalloc`, la mediana en L
  del ratio es 0.6913 (<= 1.25) y G4 pasa; no es ahorro uniforme: los 5
  fallbacks tienen ratio de traza > 1 (1.30–3.58). El ratio heredado de
  `ru_maxrss` sigue en 0.0 como diagnóstico por resolución de MiB y no
  decide G4. La traza mide memoria Python incremental, no la RSS total
  del proceso.
- **`Z[φ]` (límite 2):** el refinamiento `k=2` ya está implementado y
  validado, pero los dos casos `Z[φ]` del banco son deficientes en rango
  (`470 < 480` y `508 < 524`), así que ningún filtro modular puede
  certificar rango pleno en ellos; siguen cayendo al fallback exacto.
  Los valores `rho_2` por primo se reportan como diagnóstico.
- **H0 y alcance:** sin cambios respecto a v1.0.0 (escenario B parcial
  en componentes; negativos acotados a fuentes consultadas hasta el
  2026-12-30). No se reclama novedad mundial, prioridad, «algoritmo
  nuevo» ni reducción de latencia o energía fuera del banco medido. No
  se abren H3, H4 ni H5, ni P3/P4/P7/P8. La publicación v1.1.0 se
  documenta en `PUBLICACION_v1.1.0.md`.

## 8. Versión v1.2.0 (2026-12-30)

La versión `1.2.0` aplica la enmienda `PREREGISTRO_v1.2.0.md`, fijada
en el commit `113c997` antes de implementar y de ejecutar la medición
oficial. No modifica las secciones 1–7 ni reescribe el veredicto o las
cifras de v1.0.0 ni de v1.1.0. v1.2.0 es terminal para el Límite 1
(D3): no habrá v1.3.0 por el mismo tema.

### 8.1 Cambios implementados (fijados antes de la medición oficial)

- **Poda/parada temprana de la etapa modular en (c):** se conservan los
  mismos primos `(11, 2, 3)` y el mismo refinamiento `k <= 2`. Si el
  rango modular de un primo no certifica rango pleno pero supera
  `min(m,n)//2`, se omite el refinamiento `k=2` y el resto de primos y
  (c) pasa directamente al fallback exacto. Se aplica en
  `metodo_worker.py` y `rango_exacto.py` (`ejecutar_c`,
  `rango_exacto_entero`, `_rango_exacto_phi_con_n`). La implicación
  exacta se conserva: un certificado modular solo se emite con
  `r == min(m,n)`, es decir, con un menor no nulo en el cociente, por lo
  que no puede haber falsos positivos. Consecuencia declarada: v1.2.0
  puede caer al exacto en matrices de rango pleno donde v1.1.0
  certificaría tras `k=2` o en un primo posterior; el rango exacto no
  cambia.
- **Costo del fallback exacto:** `rango_bareiss` elige el pivote de
  menor valor absoluto en la columna activa (con barrido de respaldo en
  la submatriz si no hay pivote en la columna), evita la división y la
  aserción cuando `prev == 1` y solo permuta las filas desde `r`.
  `rango_phi_exacto` indexa las columnas base y su reducción dispersa
  con un heap por fila, promueve inline por `2` o `pi = phi - 3` cuando
  todo el residual es divisible y realifica el residual a rango entero
  por `rango_bareiss`. Devuelve el mismo rango exacto que v1.1.0.
- **Arnés empírico:** `benchmark.py` emite el esquema
  `h1h2-benchmark-v3`, añade la regla G6 caso por caso sobre
  `F = {rig_16, rig_24, rig_600_base, rig_600_trunc, z12_half}`
  (`t_c <= t_b`, sin margen ni cláusula de escape, empate permitido) y
  amplía los diagnósticos obligatorios de F (`t_b_s`, `t_c_s`,
  `b_sobre_c`, `ratio_traza_c_sobre_b`). El banco, el ground truth,
  (a), (b) y G1–G5 no cambian.
- **Validaciones §5:** `validar_v12.py` (semilla fija, LCG sin
  `random`, fuera de la CLI y del certificado) contrasta el exacto
  optimizado y la poda modular contra oráculos v1.1.0 incrustados en
  matrices aleatorias y en el banco, comprueba la cobertura sintética
  de `padic_p2`/`padic_p2_phi` y la ausencia de `float`, reloj, red y
  aleatoriedad en los módulos exactos. `verificar.py` recalcula G1–G6
  con `Fraction` y verifica los diagnósticos nuevos.
