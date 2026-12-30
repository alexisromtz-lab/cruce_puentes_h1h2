# Publicación `cruce_puentes_h1h2` v1.2.0

Nota de publicación de la versión `1.2.0` del paquete H1+H2. Estado:
**publicada el 2026-12-30** en el repositorio público de GitHub y como
versión nueva del mismo concepto en Zenodo; sin difusión. v1.2.0 es
terminal para el Límite 1: pase Go o No-go, no habrá v1.3.0 por el mismo
tema.

## Identificación

- Repositorio público:
  `https://github.com/alexisromtz-lab/cruce_puentes_h1h2`
  (rama `main`; tags `v1.0.0`, `v1.1.0` y `v1.2.0`; sin GitHub Release).
- Versión: `1.2.0` (fecha de corte: 2026-12-30).
- DOI de esta versión: `10.5281/zenodo.25808315`
  (`https://doi.org/10.5281/zenodo.25808315`).
- Concepto Zenodo: `10.5281/zenodo.25800243`. Esta versión es una
  versión nueva del concepto sobre el registro v1.1.0
  (`10.5281/zenodo.25803608`) y el registro v1.0.0
  (`10.5281/zenodo.25800244`), sin mutar ninguno de los dos.
- Autor: José Alexis Román Martínez, ORCID
  `0009-0001-9116-075X`.
- Licencias: código `GPL-3.0-or-later` (`LICENSE`); documentación y
  textos `CC-BY-4.0` (`LICENSE-CC-BY-4.0.txt`).
- Archivo determinista depositado en Zenodo:
  `cruce_puentes_h1h2-v1.2.0.tar.gz` (generado con `git archive` del
  commit de `v1.2.0` y `gzip -n -9`, SHA-256
  `e238ee78a8140063f4219ce7e90c90632c69a4f1d4458fab9a6cadda56fe1157`)
  y su comprobante `cruce_puentes_h1h2-v1.2.0.tar.gz.sha256`, cotejados
  contra el depósito.

## Qué cambia respecto a v1.1.0

La enmienda `PREREGISTRO_v1.2.0.md` se fijó en el commit `113c997` antes
de implementar y de medir. No reescribe el veredicto ni las cifras de
v1.0.0 ni de v1.1.0. Sobre el mismo banco de 29 casos (22 en L), los
mismos métodos (a) y (b), el mismo ground truth y las mismas reglas
G1–G5, cambia solo el método (c) y se añade G6:

- **Poda/parada temprana modular en (c):** mismos primos `(11, 2, 3)` y
  refinamiento `k <= 2`. Si el rango modular no certifica rango pleno
  pero supera `min(m,n)//2`, se omiten `k=2` y los primos restantes y
  (c) pasa al fallback exacto. Todo certificado modular sigue exigiendo
  `r == min(m,n)` (menor no nulo en el cociente), sin falsos positivos.
- **Fallback exacto más barato:** `rango_bareiss` pivotea por menor valor
  absoluto en la columna activa (con barrido de respaldo), evita
  divisiones cuando `prev == 1` y permuta solo desde `r`; `rango_phi_exacto`
  indexa columnas base con un heap por fila, promueve inline por `2` o
  `pi = phi - 3` y realifica el residual a rango entero. El rango
  devuelto no cambia.
- **Diagnósticos y esquema:** `benchmark.py` emite `h1h2-benchmark-v3`,
  añade G6 (`t_c <= t_b` caso por caso en
  `F = {rig_16, rig_24, rig_600_base, rig_600_trunc, z12_half}`, sin
  margen ni escape, empate permitido) y amplía los diagnósticos de F.
- **Validaciones:** `validar_v12.py` con oráculos v1.1.0 incrustados y
  `verificar.py` con recálculo exacto de G1–G6.

## Contenido del paquete

- `PREREGISTRO_H1_H2.md` (con Enmiendas 1–3), `PREREGISTRO_v1.1.0.md` y
  `PREREGISTRO_v1.2.0.md`: reglas y enmiendas fijadas antes de medir.
- `certificado_exacto.py` y `exacto/`: registro exacto de los 29 casos
  con `int`, `fractions.Fraction` y `Z[φ]`; sin `float`, reloj ni red.
  Incluye `exacto/fallback_exacto.py` (`rango_bareiss`,
  `rango_phi_exacto`).
- `benchmark.py` y `metodo_worker.py`: arnés empírico aislado (capa
  medida, única que usa reloj, `float64`, `tracemalloc` y memoria).
- `rango_exacto.py`: herramienta y CLI de certificación exacta de rango
  (método (c) v1.2.0).
- `validar_v11.py` y `validar_v12.py`: validaciones §5 de v1.1.0 y de
  v1.2.0 (semilla fija, LCG sin `random`, fuera de la CLI y del
  certificado).
- `verificar.py`: autoverificación determinista del paquete (validaciones
  §5, casos sintéticos, esquema v3, recálculo exacto de G1–G6,
  diagnósticos y manifiesto).
- `resultados/`: certificado exacto, ground truth y `benchmark.json` con
  esquema v3.
- `RESULTADO_H1_H2.md`, `README.md`, `NOTICE.md`: informe, presentación
  y procedencia; la sección 8 de `RESULTADO_H1_H2.md` recoge v1.2.0 sin
  alterar las secciones 1–7.
- `H0_ESQUELETO.md` y `H0_REGISTRO.md`: protocolo y registro de la
  búsqueda de prior art H0 (escenario **B parcial en componentes**).
- `.zenodo.json` y `CITATION.cff`: metadatos preparados para v1.2.0.
- `SHA256SUMS.txt`: manifiesto SHA-256 de todos los archivos del paquete.

## Verificación

```sh
# Registro exacto (dos corridas: RC 0, stderr vacío, salidas idénticas)
PYTHONDONTWRITEBYTECODE=1 python3 -B certificado_exacto.py

# Validaciones §5 de v1.1.0 y v1.2.0 (RC 0; TODO OK)
PYTHONDONTWRITEBYTECODE=1 python3 -B validar_v11.py
PYTHONDONTWRITEBYTECODE=1 python3 -B validar_v12.py

# Autoverificación completa (dos corridas: RC 0, CMP=0, TODO OK)
PYTHONDONTWRITEBYTECODE=1 python3 -B verificar.py

# Integridad del paquete
shasum -a 256 -c SHA256SUMS.txt
```

El benchmark (`benchmark.py`) usa además `numpy` (entorno medido:
CPython 3.9.6, numpy 2.0.2, Darwin 25.5.0, arm64); sus cifras son
mediciones de ese entorno, no certificados. El registro exacto y la
autoverificación usan solo la biblioteca estándar de Python 3.9+.

## Verificado (se puede afirmar)

- Banco exacto de 29 casos (22 en L, `min(m,n) >= 12`); ground truth sin
  cambios respecto a v1.0.0 y v1.1.0; doble corrida de
  `certificado_exacto.py` con `RC 0`, `stderr` vacío y `CMP=0`.
- `validar_v11.py` y `validar_v12.py` en RC 0; `validar_v12` reporta
  `exacto_random=int:134+phi:76 poda_random=int:56+phi:31
  poda_disparada=int:3+phi:2 banco=29 fallbacks=5 staticos=26 OK`.
- Benchmark de 5 repeticiones aisladas por (caso, método), mediana,
  esquema `h1h2-benchmark-v3`:
  - (a) SVD `float64`: 5 errores de rango y 1 duda, todos en
    `z12_k4..z12_k12`; ningún factor uniforme de tolerancia recupera los
    29 casos.
  - (b) SNF exacta completa: 0 errores; suma de medianas en L
    `29.772553501 s`.
  - (c) pipeline modular: 0 errores; 24 `CERT_MOD_P` y 5
    `FALLBACK_EXACTO` (`rig_16`, `rig_24`, `rig_600_base`,
    `rig_600_trunc`, `z12_half`); suma de medianas en L `4.518632625 s`;
    mediana de speedup b/c en L `8.5283`; mediana de ratio de traza c/b
    en L `159/230 = 0.691304347826087`; ratio heredado de `ru_maxrss`
    `0.0` como diagnóstico.
- Regla preregistrada G1–G6: las seis pasan; **veredicto Go para H2**
  solo para este banco, entorno y métodos. En F, b/c caso por caso:
  `rig_16` 2.0392, `rig_24` 2.3691, `rig_600_base` 2.1920,
  `rig_600_trunc` 2.6344, `z12_half` 1.8899; `intentos` 1, 1, 2, 2, 1.
- `verificar.py` comprueba, con aritmética exacta (`Fraction`), el
  esquema v3, G1–G6, los diagnósticos de F, las validaciones §5 de
  v1.1.0 integradas, los certificados y estados con casos sintéticos, la
  presencia de `validar_v12.py` y `SHA256SUMS.txt`; `validar_v12.py` se
  ejecuta aparte en RC 0. Doble corrida de `verificar.py`: `RC 0`,
  `stderr` vacío, `CMP=0`.
- H0: escenario B parcial en componentes, negativos acotados a fuentes
  consultadas hasta el 2026-12-30.

## Límites (no se afirma)

- El veredicto v1.2.0 vale solo para este banco de 29 casos, este
  entorno y estos métodos; no afirma superioridad general de (c) sobre
  SNF ni novedad mundial, prioridad o «algoritmo nuevo».
- La comparación (b) SNF completa frente a (c) rango solo en fallback
  sigue siendo asimétrica; se conserva declarada como límite.
- La poda agresiva puede llevar al fallback exacto matrices de rango
  pleno que v1.1.0 certificaría tras `k=2` o en un primo posterior; el
  rango exacto es correcto y no hay falsos positivos. El banco no se
  ve afectado (24 plenos certifican en el primer primo; 5 deficientes
  caen a exacto).
- **Memoria (G4):** G4 pasa con `tracemalloc` (mediana en L 0.6913),
  pero en fallback el ratio de traza es diagnóstico y vale 1.2931,
  1.1422, 3.7113, 3.0089 y 0.8447; el pico incluye etapa modular y
  exacto. La traza mide memoria Python incremental, no la RSS total.
- **`Z[φ]` (Límite 2):** los dos casos `Z[φ]` del banco son deficientes
  en rango y siguen haciendo fallback exacto; el refinamiento `k=2`
  sigue implementado y validado, pero la parada temprana lo omite en
  esos casos (`rho_2_phi_por_primo = {}`). No se abre banco nuevo.
- **Fallbacks:** aun con b/c > 1 en los 5 casos (1.89–2.63) y con la
  etapa modular estéril reducida a 1–2 intentos, el fallback sigue
  devolviendo solo rango y midiendo en milisegundos para `rig_16` y
  `z12_half`, donde el margen es más estrecho; las cifras absolutas
  dependen de la carga de la máquina y solo valen para este entorno.
- No hay ningún `CERT_PADIC` en el banco; `padic_p2` y `padic_p2_phi`
  se cubren con casos sintéticos.
- No se abren H3, H4 ni H5, ni P3/P4/P7/P8. No se reenvían correos de
  difusión por v1.2.0; la publicación se realizó con instrucción
  explícita del usuario y sin difusión.

## Acciones de publicación v1.2.0 (2026-12-30)

1. Cierre local: doble `verificar.py` en RC 0 con `stderr` vacío y
   `CMP=0`, manifiesto `SHA256SUMS.txt` verificado, commit `86846d7` y
   tag anotado `v1.2.0`; push de `main` y del tag al repositorio público
   (sin GitHub Release).
2. Archivo determinista `cruce_puentes_h1h2-v1.2.0.tar.gz` y su
   `.sha256` generados con `git archive` del commit de `v1.2.0` y
   `gzip -n -9`; SHA-256 del tarball
   `e238ee78a8140063f4219ce7e90c90632c69a4f1d4458fab9a6cadda56fe1157`.
3. Versión nueva del concepto Zenodo `10.5281/zenodo.25800243` creada a
   partir del registro `10.5281/zenodo.25803608` (sin mutar ese registro
   ni el v1.0.0), con metadatos de `software`, licencia
   `gpl-3.0-or-later`, ORCID `0009-0001-9116-075X`, relación
   `isNewVersionOf` con `10.5281/zenodo.25803608` y `references` con
   `10.5281/zenodo.25721713`.
4. Archivos subidos y cotejados por tamaño y suma contra el borrador
   antes de publicar; publicación irreversible con DOI
   `10.5281/zenodo.25808315`.
5. Enmienda documental aditiva del DOI en `.zenodo.json`,
   `CITATION.cff`, `README.md`, `NOTICE.md`, `RESULTADO_H1_H2.md` y esta
   nota, sin reescribir cifras ni veredicto, y regeneración de
   `SHA256SUMS.txt`. Sin difusión.
