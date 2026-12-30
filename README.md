# cruce_puentes H1+H2 — rango exacto certificado y filtro modular

Repositorio autónomo GPL-3.0-or-later con el preregistro, el certificado
exacto, el benchmark y la herramienta de **certificación exacta de rango**
de la línea `cruce_puentes`:

- **H1 (certificación exacta como producto):** rango exacto verificable,
  sin `float`, con certificado reproducible.
- **H2 (descomposición/filtro por perfil de Smith como algoritmo):**
  pipeline grueso→fino que intenta certificar rango pleno con filtros
  modulares (`F_p`, `Z/p^2`, `F_p[φ]`) antes de pagar una SNF exacta
  completa.

El experimento preregistrado terminó con **veredicto Go para H2** en el
banco fijo de 29 casos. La versión actual es **v1.2.0** (enmienda
`PREREGISTRO_v1.2.0.md`, fijada en el commit `113c997` antes de
implementar y medir), que ataca el Límite 1 de v1.1.0 (poda modular en
rango deficiente y abaratamiento del fallback exacto) y añade la regla
G6, sin reescribir el veredicto ni las cifras de v1.0.0 ni de v1.1.0;
v1.2.0 es terminal para el Límite 1. v1.2.0 está publicada en el tag
`v1.2.0` y en Zenodo con DOI `10.5281/zenodo.25808315`
(`https://doi.org/10.5281/zenodo.25808315`), documentada en
`PUBLICACION_v1.2.0.md`. La versión v1.0.0 se conserva en el tag
`v1.0.0` y en el depósito Zenodo `10.5281/zenodo.25800244`
(`https://doi.org/10.5281/zenodo.25800244`), documentado en
`PUBLICACION_v1.0.0.md`; v1.1.0 se conserva en el tag `v1.1.0` y en el
DOI `10.5281/zenodo.25803608`, con nota en `PUBLICACION_v1.1.0.md`.
Ambas son versiones del mismo concepto Zenodo
`10.5281/zenodo.25800243`. La búsqueda de prior art (H0) se ejecutó el
2026-12-30 con alcance y limitaciones declarados en `H0_REGISTRO.md`. El
paquete está publicado en el repositorio público
`https://github.com/alexisromtz-lab/cruce_puentes_h1h2` (tags `v1.0.0`,
`v1.1.0` y `v1.2.0`).

## Los tres registros (separados)

1. **Registro exacto (certificado):** `certificado_exacto.py` calcula y
   verifica el ground truth de los 29 casos con `int` / `Fraction` y
   `Z[φ]` exacto. Salidas: `resultados/certificado_exacto.txt` (termina en
   `TODO OK: certificado_exacto.py`) y `resultados/ground_truth.json`.
2. **Registro empírico (medido):** `benchmark.py` + `metodo_worker.py`
   comparan (a) SVD `float64`, (b) SNF exacta completa y (c) pipeline
   modular con fallback, en subprocesos aislados, 5 repeticiones por
   (caso, método), mediana. Salida: `resultados/benchmark.json` (esquema
   `h1h2-benchmark-v3` en v1.2.0, con memoria por `tracemalloc` y G6;
   sin rutas locales ni marcas temporales).
3. **Registro de hipótesis (veredicto):** regla binaria G1–G5 fijada en
   `PREREGISTRO_H1_H2.md` (con Enmiendas 1–3) antes de medir, enmienda
   `PREREGISTRO_v1.1.0.md` (mismos umbrales; G4 con `tracemalloc` en
   bytes) y enmienda `PREREGISTRO_v1.2.0.md` (G1–G5 idénticas y G6 nueva
   caso por caso en los 5 deficientes). El veredicto y sus matices están
   en `RESULTADO_H1_H2.md`.

Resumen de la regla G1–G6 de v1.2.0 sobre el subconjunto L (22 casos con
`min(m,n) ≥ 12`):

| regla | condición preregistrada | medido v1.2.0 | pasa |
|---|---|---|---|
| G1 | 0 errores de (c) en los 29 casos | 0 errores | sí |
| G2 | (a) falla o duda y (c) acierta; ningún `f` uniforme recupera todo | `z12_k4..z12_k12`; 0 `f` global | sí |
| G3 | mediana en L de `t_b/t_c ≥ 2.0` | 8.528 | sí |
| G4 | mediana en L de `traza_c/max(traza_b,1) ≤ 1.25` | 0.691 | sí |
| G5 | suma de medianas `t_c ≤ t_b` en L | 4.519 s ≤ 29.773 s | sí |
| G6 | en F, `t_c ≤ t_b` caso por caso (5/5, sin margen) | b/c 1.89–2.63 en los 5 | sí |

**Veredicto: Go para H2** (solo para este banco, este entorno y estos
métodos; el veredicto y las cifras de v1.0.0 y v1.1.0 no se reescriben y
siguen en `RESULTADO_H1_H2.md`, `PUBLICACION_v1.0.0.md` y
`PUBLICACION_v1.1.0.md`).

Matices obligatorios del resultado v1.2.0:

- (a) `float64` comete 5 errores de rango y 1 duda, todos en `Z12`
  (`z12_k4..z12_k12`): la matriz redondeada es esencialmente singular por
  representación, no por tolerancia. Ningún factor uniforme de la rejilla
  `{10^-6,...,10^6}` recupera los 29 casos.
- (c) no comete errores: certifica rango pleno en 24 casos con
  `CERT_MOD_P` y hace fallback exacto en 5 (`rig_16`, `rig_24`,
  `rig_600_base`, `rig_600_trunc`, `z12_half`). En el banco no hay
  ningún `CERT_PADIC`; los certificados `padic_p2` y `padic_p2_phi` se
  cubren con casos sintéticos.
- La parada temprana poda la etapa modular estéril: los fallbacks pasan
  de 6 a 1 intento en enteros y de 8 a 2 en `Z[φ]` (dos raíces de
  `p=11`; `rho_2_phi_por_primo` queda `{}` porque se omite `k=2`). Todo
  certificado modular sigue siendo de rango pleno; la poda puede caer al
  exacto en matrices de rango pleno que v1.1.0 certificaría en un primo
  posterior, sin cambiar el rango exacto.
- Los 5 fallbacks cumplen G6: b/c 2.0392 (`rig_16`), 2.3691 (`rig_24`),
  2.1920 (`rig_600_base`), 2.6344 (`rig_600_trunc`) y 1.8899
  (`z12_half`). El fallback sigue devolviendo solo rango (asimetría
  declarada frente a la SNF completa de (b)).
- G4 pasa con `tracemalloc` (mediana en L 0.691 ≤ 1.25), pero no es
  ahorro uniforme: en fallback el ratio de traza es diagnóstico (1.2931,
  1.1422, 3.7113, 3.0089 y 0.8447) y el pico incluye etapa modular y
  exacto. El ratio heredado de `ru_maxrss` sigue en 0.0 como diagnóstico
  y no decide G4; la traza mide memoria Python incremental, no la RSS
  total.
- En `Z[φ]` el refinamiento `p`-ádico `k=2` sigue implementado y
  validado, pero los dos casos `Z[φ]` del banco son deficientes en rango
  (`470 < 480` y `508 < 524`), así que siguen haciendo fallback exacto;
  no se abre un banco nuevo.
- No se reclama novedad mundial, ni reducción de latencia o energía, ni
  superioridad general de SNF. H0 quedó ejecutado con el alcance y las
  limitaciones de `H0_REGISTRO.md` (B parcial en componentes); no se
  abren H3, H4 ni H5, ni P3/P4/P7/P8. v1.2.0 es terminal para el Límite
  1 (D3): no habrá v1.3.0 por el mismo tema.

## Antecedentes H0 y postura de presentación

La búsqueda H0 del 2026-12-30 (consultas, fuentes, resultados revisados y
limitaciones en `H0_REGISTRO.md`) encontró **precedentes parciales (B)**
para los componentes reconocidos —SNF en enteros y en `Z[φ]`, rango
modular y certificación de rango, SNF de Laplacianos y rigidez en
`Z[φ]`—, pero **ningún precedente directo (A)** del pipeline completo ni
del benchmark head-to-head con regla G1–G5 en las fuentes consultadas
hasta esa fecha. Escenario aplicado: **B parcial en componentes**.

Citas clave (evidencia concreta en `H0_REGISTRO.md`):

- `10.5281/zenodo.25721713` (release previo v1.1.0 de la línea): ya
  publica la SNF en `Z[φ]` de la rigidez 600/120 y la parte 5-ádica
  `1^469, pi` (base) y `1^506, pi, pi` (truncada). Es el origen de este
  repositorio y no se presenta como aportación nueva.
- `10.5281/zenodo.24841069` (Fernández Paniagua, 2026): rigidez finita y
  paridad armónica del 600-cell en `Q(√5)` exacto, con censo modular
  áureo; no contiene SNF, certificación de rango ni benchmark.
- SNF en general y en Laplacianos: Stanley 2016
  (`10.1016/j.jcta.2016.06.013`), Lorenzini 2008
  (`10.1016/j.jctb.2008.02.002`), Alfaro et al. 2026 (`arXiv:2607.23506`),
  Braun–Park 2026 (`10.13001/ela.2026.10075`), Havas–Holt–Rees 1993
  (`10.1016/0024-3795(93)90241-F`).
- Rango y certificación: Saunders–Storjohann–Villard 2004
  (`10.13001/1081-3810.1118`), Storjohann 2009
  (`10.1145/1576702.1576748`), Dumas–Kaltofen 2014 (`arXiv:1401.4567`),
  FLINT `fmpz_mat_rank`/`fmpz_mat_rank_certify_lu_mod_p` y Sage
  `rank(algorithm='modp')` (prefiltro modular con fallback; usa primo
  aleatorio, no `Z[φ]` ni el banco G1–G5).

Por ello el paquete se presenta como **síntesis de ingeniería verificable
y evaluación reproducible**, no como «algoritmo nuevo» ni «novedad
mundial». La ausencia de precedente A se acota a las fuentes consultadas
el 2026-12-30 (Google Scholar, Semantic Scholar, DBLP, MathSciNet y parte
de Crossref no respondieron; rastreo de citas solo parcial).

## Herramienta: `rango_exacto.py`

Certificador exacto de rango, solo biblioteca estándar, sin `float`,
reloj, red ni aleatoriedad. Implementa el método (c) del benchmark:

- **Matriz entera densa:** prueba `rank mod p` para `p ∈ (11, 2, 3)`; si
  no es pleno, prueba `rho_mod_p2` sobre `Z/p^2`; si tampoco, calcula el
  rango exacto por `rango_bareiss` (Bareiss fracción-libre con pivoteo
  por menor valor absoluto en la columna activa). En v1.2.0, si el rango
  modular de un primo no certifica rango pleno pero supera
  `min(m,n)//2`, se omiten el refinamiento y los primos restantes y se
  pasa al fallback exacto.
- **Matriz en `Z[φ]`** (`φ² = φ + 1`, filas dispersas): prueba `rank` en
  `F_11[φ]/(φ²-φ-1)` por ambas raíces (`φ→4`, `φ→8`, máximo), luego
  `F_2` y `F_3` sobre el cociente `F_{p²}`; si no certifica, prueba
  refinamiento `p`-ádico `k=2` (para `p=11`, raíces levantadas `φ→37` y
  `φ→85` módulo `121`; para `p=2,3`, `rho_phi_p2_inert` sobre `O/(p²)`);
  si tampoco, calcula el rango exacto en `Z[φ]` por `rango_phi_exacto`
  (pivotes unidad con columnas base indexadas por heap, promoción
  iterativa por `2` o `π = φ - 3`, realificación y `rango_bareiss`). La
  misma parada temprana v1.2.0 se aplica en `Z[φ]`.

Un certificado modular solo se emite cuando el rango modular alcanza
`min(m,n)`; eso garantiza un menor no nulo módulo `p` (o `p²`) y, por
tanto, rango pleno exacto. En cualquier otro caso se devuelve el rango
exacto del fallback. `certificado = "trivial"` corresponde a dimensión
mínima 0. `intentos` cuenta cada filtro modular ejecutado (en `Z[φ]`,
`p=11` cuenta cada raíz).

### Uso

```sh
# Matriz entera densa por stdin
printf '[[1,0,0],[0,2,0],[0,0,3]]' | \
  PYTHONDONTWRITEBYTECODE=1 python3 -B rango_exacto.py --entrada -

# Matriz con rango pleno que cae a Z/11^2
printf '[[66,0],[0,1]]' | \
  PYTHONDONTWRITEBYTECODE=1 python3 -B rango_exacto.py --entrada -

# Matriz singular: fallback exacto por Bareiss
printf '[[1,2],[2,4]]' | \
  PYTHONDONTWRITEBYTECODE=1 python3 -B rango_exacto.py --entrada -

# Matriz en Z[phi] (filas dispersas [col, a, b] = a + b*phi)
printf '{"tipo":"phi","n":2,"filas":[[[0,1,0]],[[1,1,0]]]}' | \
  PYTHONDONTWRITEBYTECODE=1 python3 -B rango_exacto.py --entrada -
```

Salidas (JSON determinista, una línea):

```json
{"certificado":"mod_p","id":null,"intentos":1,"m":3,"n":3,"primo":11,"raices":null,"rango":3,"rango_pleno":true,"tipo":"int"}
{"certificado":"padic_p2","id":null,"intentos":2,"m":2,"n":2,"primo":11,"raices":null,"rango":2,"rango_pleno":true,"tipo":"int"}
{"certificado":"exacto","id":null,"intentos":6,"m":2,"n":2,"primo":null,"raices":null,"rango":1,"rango_pleno":false,"tipo":"int"}
{"certificado":"mod_p_phi","id":null,"intentos":2,"m":2,"n":2,"primo":11,"raices":[4,8],"rango":2,"rango_pleno":true,"tipo":"phi"}
```

Formatos de entrada admitidos:

- Matriz entera densa: `[[a, b, ...], ...]` (lista de filas) o
  `{"id": "opcional", "tipo": "int", "M": [[...]]}`.
- Matriz en `Z[φ]`: `{"id": "opcional", "tipo": "phi", "n": N,
  "filas": [[[col, a, b], ...], ...]}` con `0 ≤ col < N`; cada entrada
  de fila es `a + b·φ`. No se admiten columnas duplicadas por fila.
- Se rechazan `float`, constantes no finitas, booleanos, filas no
  rectangulares y columnas fuera de rango. Código de salida `0` si
  certifica, `2` si la entrada es inválida (mensaje por `stderr`).

Campos de salida: `id`, `tipo`, `m`, `n`, `rango`, `rango_pleno`,
`certificado` (`trivial` | `mod_p` | `padic_p2` | `mod_p_phi` |
`padic_p2_phi` | `exacto` | `exacto_phi`), `primo`, `raices`,
`intentos`. Los estados de (c) en el benchmark son `CERT_MOD_P`,
`CERT_PADIC` y `FALLBACK_EXACTO`.

## Reproducción y autoverificación

Requiere Python 3.9+; el certificado, la herramienta y el verificador
usan solo la biblioteca estándar. El benchmark usa además `numpy`
(medido con CPython 3.9.6 y numpy 2.0.2 en Darwin 25.5.0 arm64).

```sh
# 1) Registro exacto (dos corridas deben ser identicas; RC 0, stderr vacio)
PYTHONDONTWRITEBYTECODE=1 python3 -B certificado_exacto.py

# 2) Registro empírico (re-mide 29 casos x 3 metodos x 5 repeticiones)
PYTHONDONTWRITEBYTECODE=1 python3 -B benchmark.py

# 3) Validaciones §5 de las enmiendas (RC 0; terminan con TODO OK)
PYTHONDONTWRITEBYTECODE=1 python3 -B validar_v11.py
PYTHONDONTWRITEBYTECODE=1 python3 -B validar_v12.py

# 4) Autoverificación completa del paquete (RC 0; termina con TODO OK)
PYTHONDONTWRITEBYTECODE=1 python3 -B verificar.py

# 5) Manifiesto de integridad
shasum -a 256 -c SHA256SUMS.txt
```

`verificar.py` comprueba con aritmética exacta (`Fraction`): el
certificado y el ground truth, que `rango_exacto.py` reproduce los 29
rangos y estados esperados, casos sintéticos de cada certificado
(incluido el fallback general en `Z[φ]`) y rechazo de entradas inválidas,
la consistencia de `benchmark.json` (esquema v3), el recálculo exacto de
G1–G6 y el veredicto, los diagnósticos de F, la presencia del registro H0
y de sus identificadores estables, la ausencia de rutas locales o marcas
temporales en artefactos y documentación, cero
`__pycache__`/`*.pyc`/`.DS_Store`, y todos los hashes de
`SHA256SUMS.txt`.

## Estructura del repositorio

```text
README.md                  este documento
NOTICE.md                  procedencia y licencias
LICENSE                    GPL-3.0-or-later
LICENSE-CC-BY-4.0.txt      licencia de documentación
PREREGISTRO_H1_H2.md       preregistro fijado antes de medir (Enmiendas 1-3)
PREREGISTRO_v1.1.0.md      enmienda v1.1.0 fijada antes de su medición oficial
PREREGISTRO_v1.2.0.md      enmienda v1.2.0 (Límite 1, G6 y cierre terminal)
RESULTADO_H1_H2.md         informe de resultado y matices del veredicto Go
H0_ESQUELETO.md            protocolo fijado de prior art
H0_REGISTRO.md             registro de ejecución H0, hallazgos y decisión
.zenodo.json               metadatos del depósito Zenodo
CITATION.cff               metadatos de cita (CFF 1.2.0)
PUBLICACION_v1.0.0.md      nota de publicación, alcance y verificación
PUBLICACION_v1.1.0.md      nota de publicación v1.1.0 (versión del concepto)
PUBLICACION_v1.2.0.md      nota de publicación v1.2.0 (versión del concepto)
rango_exacto.py            CLI/librería de rango exacto certificado (H1+H2)
certificado_exacto.py      certificado exacto del banco de 29 casos
benchmark.py               arnés empírico (capa medida, puede usar reloj/float64)
metodo_worker.py           trabajador aislado de (a)/(b)/(c)
validar_v11.py             validaciones §5 de v1.1.0 (semilla fija, sin random)
validar_v12.py             validaciones §5 de v1.2.0 (oráculos v1.1.0, poda)
verificar.py               autoverificación determinista del paquete
exacto/                    módulos exactos (int/Fraction/Z[φ], sin floats)
resultados/
  certificado_exacto.txt   salida del certificado exacto
  ground_truth.json        rangos exactos de los 29 casos
  benchmark.json           mediciones, barrido de tolerancia y G1-G6
SHA256SUMS.txt             hashes SHA-256 de todos los archivos del paquete
```

## Licencia y procedencia

- Código: **GPL-3.0-or-later** (`LICENSE`).
- Documentación y textos: **CC-BY-4.0** (`LICENSE-CC-BY-4.0.txt`).
- Procedencia: funciones exactas adaptadas de la línea `cruce_puentes`
  (commit `86352babfad49d0d5706c4e183f575fe621b567b`, P6) y del release
  v1.1.0 (`10.5281/zenodo.25721713`); autor de la línea: Alexis Roman
  (según `CITATION.cff` del release v1.1.0). Ver `NOTICE.md`.
- Este paquete vive aislado del árbol MIT padre y no escribe en los
  perímetros sellados.

## Estado de publicación

- H0 ejecutado el 2026-12-30; registro en `H0_REGISTRO.md`.
- Publicación v1.0.0 del 2026-12-30: repositorio público
  `https://github.com/alexisromtz-lab/cruce_puentes_h1h2` (rama `main`,
  tag `v1.0.0`, sin GitHub Release) y depósito Zenodo independiente con
  DOI `10.5281/zenodo.25800244` (`https://doi.org/10.5281/zenodo.25800244`),
  relacionado con el release previo de la línea `10.5281/zenodo.25721713`
  (no es nueva versión del concepto `25540889`). El archivo determinista
  `cruce_puentes_h1h2-v1.0.0.tar.gz` y su `.sha256` están en el depósito.
- Publicación v1.1.0 del 2026-12-30: versión nueva del mismo concepto
  Zenodo `10.5281/zenodo.25800243`, DOI de versión
  `10.5281/zenodo.25803608` (`https://doi.org/10.5281/zenodo.25803608`),
  tag `v1.1.0` en el mismo repositorio; el depósito v1.0.0 no se muta.
  Archivo determinista `cruce_puentes_h1h2-v1.1.0.tar.gz` y su `.sha256`.
  Detalle en `PUBLICACION_v1.1.0.md`.
- Publicación v1.2.0 del 2026-12-30: versión nueva del mismo concepto
  Zenodo `10.5281/zenodo.25800243`, DOI de versión
  `10.5281/zenodo.25808315` (`https://doi.org/10.5281/zenodo.25808315`),
  tag `v1.2.0` en el mismo repositorio; los depósitos v1.0.0 y v1.1.0 no
  se mutan. Archivo determinista `cruce_puentes_h1h2-v1.2.0.tar.gz` y su
  `.sha256`. Detalle en `PUBLICACION_v1.2.0.md`. Sin difusión.
- Difusión v1.0.0: correo técnico puntual, uno a uno, a contactos
  verificados; los borradores y registros de envío quedan fuera del
  repositorio. No se reenvían correos por v1.1.0 ni v1.2.0 sin
  instrucción explícita.
- No se publican rutas locales, ubicaciones de respaldo, credenciales ni
  cifras sin el certificado reproducible de este repositorio.
