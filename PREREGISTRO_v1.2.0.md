# PREREGISTRO v1.2.0 — Cierre del Límite 1 sobre el banco H1+H2

Fecha de fijación: 2026-12-30. Esta enmienda se fija **antes** de
implementar y ejecutar la medición oficial de `v1.2.0`. No modifica el
preregistro `PREREGISTRO_H1_H2.md` (incluidas sus Enmiendas 1–3), ni
`PREREGISTRO_v1.1.0.md`, ni el veredicto o las cifras publicadas de
v1.0.0 (`RESULTADO_H1_H2.md`, DOI `10.5281/zenodo.25800244`, tag
`v1.0.0`) ni de v1.1.0 (DOI `10.5281/zenodo.25803608`, tag `v1.1.0`).
v1.2.0 sería una versión nueva del mismo concepto de software
(`10.5281/zenodo.25800243`) con su propio registro. Esta redacción no
autoriza ejecutar la medición oficial ni publicar v1.2.0: ambas acciones
requieren instrucción explícita posterior del usuario.

## 1. Diagnóstico que motiva la enmienda: el Límite 1 no es «Bareiss lento»

En v1.1.0, el fallback exacto de (c) ocurre en exactamente 5 de los 29
casos. Esos 5 casos son exactamente los 5 casos de rango deficiente
(`rango_exacto < min(m,n)`):

| caso | m×n | rango exacto | min(m,n) | estado v1.1.0 |
|---|---:|---:|---:|---|
| `rig_16` | 24×32 | 22 | 24 | FALLBACK_EXACTO |
| `rig_24` | 96×96 | 86 | 96 | FALLBACK_EXACTO |
| `rig_600_base` | 720×480 | 470 | 480 | FALLBACK_EXACTO |
| `rig_600_trunc` | 750×524 | 508 | 524 | FALLBACK_EXACTO |
| `z12_half` | 12×12 | 11 | 12 | FALLBACK_EXACTO |

El filtro modular de (c) **solo certifica rango pleno** (`r == min(m,n)`):
un menor no nulo en el cociente correspondiente certifica rango pleno
sobre `Z` (o `Z[φ]`). En una matriz de rango deficiente ningún filtro
—ni `k=1`, ni `k=2`, ni más primos— puede cerrar nunca; los 6 intentos
en enteros (8 en `Z[φ]`) son **estructuralmente estériles**. Por tanto
el Límite 1 no es «Bareiss lento» sino:

1. una **etapa modular estéril** pagada de antemano en los deficientes, y
2. una **comparación asimétrica**: (b) devuelve la cadena SNF completa y
   (c) en fallback devuelve solo el rango; el listón está a favor de (b)
   y aun así `rig_600_base` mide `b/c = 0.9989` en v1.1.0.

El Límite 2 (`Z[φ]`) no es un frente aparte: los dos únicos casos `Z[φ]`
del banco (`rig_600_base`, `rig_600_trunc`) son deficientes y son 2 de
esos 5 fallbacks; es la instancia `Z[φ]` del mismo límite estructural.
No se abre como banco nuevo.

## 2. Exploración previa declarada (no oficial)

Antes de fijar esta enmienda se ejecutaron mediciones exploratorias
**fuera de los artefactos oficiales** para diagnosticar el reparto de
tiempo entre etapa modular y exacto en los 5 fallbacks. Esas corridas no
son el resultado oficial, no se reutilizan como cifras oficiales y se
repetirán completas tras fijar esta enmienda. Lo observado (indicativo)
fue:

| caso | % etapa modular (exploratorio, no oficial) | mejora necesaria sobre `t_c` v1.1.0 para `t_c <= t_b` |
|---|---:|---:|
| `rig_16` | 63 % | 2.33× |
| `rig_24` | 49 % | 1.20× |
| `rig_600_base` | 44 % | 1.001× |
| `rig_600_trunc` | 56 % | ya cumple (`b/c = 1.1665`) |
| `z12_half` | 77 % | 1.32× |

La fracción modular exploratoria va de 44 % a 77 %; la columna de mejora
necesaria se deriva de las medianas oficiales de v1.1.0 (`t_c/t_b`) y
solo indica cuánto tendría que bajar `t_c` para cumplir `t_c <= t_b`.
La conclusión fijada ex ante es que optimizar solo el exacto
(Bareiss/realificación) no alcanza para `rig_16` (2.33×): la
intervención debe poder podar/reordenar la etapa modular en deficientes
y/o abaratar el exacto, siempre dentro de (c). Esto se fija ahora, no se
descubre después de medir.

## 3. Alcance de la intervención v1.2.0 (D1)

Una sola extensión candidata: **reducir el costo total de (c) en
matrices de rango deficiente**, sin cambiar su certificación ni el
contrato de salida. Dos palancas, ambas dentro de (c):

1. **Poda/orden de la etapa modular en deficientes.** Reducir los
   intentos modulares estériles (criterio de parada temprana, orden de
   filtros, uso acotado de la información modular para abaratar el
   exacto) manteniendo la implicación exacta de todo certificado
   modular. Se conservan los mismos primos `(11, 2, 3)` y el mismo
   refinamiento `k <= 2`; solo se permite podar, reordenar o parar antes
   dentro de esa etapa.
2. **Costo del fallback exacto.** Optimizar `rango_bareiss` (por
   ejemplo, pivoteo por tamaño) y `rango_phi_exacto` (por ejemplo,
   realificación más barata en `Z[φ]`) sin cambiar la exactitud del
   rango devuelto.

**Congelado (no se toca en v1.2.0):**

- el banco de 29 casos (`exacto/bancos.py`) y el subconjunto L de 22
  (`min(m,n) >= 12`), con el mismo ground truth de
  `resultados/ground_truth.json` y `certificado_exacto.py`;
- los métodos (a) SVD `float64` y (b) SNF exacta completa
  (`ejecutar_a`, `ejecutar_b`, `snf_diag`, `snf_global_auto`),
  idénticos a v1.1.0;
- el contrato de (c): en fallback sigue devolviendo solo el rango
  exacto (no la cadena SNF); la asimetría frente a (b) se conserva
  declarada como límite y no se corrige en esta versión;
- las definiciones y umbrales de G1–G5, la nueva G6, el protocolo de 5
  repeticiones aisladas en orden fijo `a, b, c` con mediana, los límites
  de `time.perf_counter()` (excluyendo importación, carga y
  serialización), el barrido uniforme de tolerancia, el protocolo de
  memoria por `tracemalloc` en segunda llamada no cronometrada y el
  registro de entorno;
- no se abren H3, H4, H5 ni P3/P4/P7/P8; el Límite 2 no se abre como
  banco nuevo.

La implementación concreta de las dos palancas se documenta y fija en el
commit de implementación previo a la corrida oficial; el diseño
exploratorio previo ocurre fuera de artefactos oficiales y no se reporta
como resultado. Cualquier cambio posterior a la medición oficial se
documenta como enmienda, no se oculta.

## 4. Banco, métodos, protocolo y reglas G1–G6 (D2)

- **Banco:** exactamente los mismos 29 casos de `exacto/bancos.py` y el
  subconjunto L de 22 casos (`min(m,n) >= 12`), con el mismo ground truth
  de `resultados/ground_truth.json` (congelado; v1.2.0 no recalcula el
  ground truth con otro método).
- **Métodos:** (a) SVD `float64` y (b) SNF exacta completa idénticos a
  v1.1.0. (c) es el pipeline modular con los cambios de la sección 3.
- **Repeticiones y tiempos:** 5 repeticiones aisladas por (caso, método),
  orden fijo `a, b, c`, mediana; `time.perf_counter()` alrededor de la
  llamada, excluyendo importación, carga y serialización. Entorno medido
  y plataforma se registran como en v1.1.0. La memoria se mide con una
  segunda llamada no cronometrada con `tracemalloc`, como en v1.1.0.
- **Reglas (G1–G5 idénticas a v1.1.0; G6 nueva):**
  - **G1:** (c) tiene 0 errores en los 29 casos.
  - **G2:** existe un caso de C donde (a) falla o duda, (c) acierta, y
    ningún factor uniforme `f` de la rejilla
    `{10^-6, 10^-4, 10^-2, 1, 10^2, 10^4, 10^6}` recupera los 29 casos
    sin error ni duda (misma lectura uniforme de la Enmienda 3 v1.0.0).
  - **G3:** mediana en L de `speedup = t_b / t_c >= 2.0`.
  - **G4:** mediana en L de
    `memoria_traza_pico_c / max(memoria_traza_pico_b, 1) <= 1.25`,
    usando la mediana de las 5 mediciones de `tracemalloc` en bytes por
    caso y método. El ratio heredado de `ru_maxrss` se conserva como
    diagnóstico sin usarlo para el veredicto.
  - **G5:** suma de tiempos medianos de (c) sobre L `<=` suma de tiempos
    medianos de (b) sobre L.
  - **G6 (nueva, caso por caso en los 5 deficientes):** sea F el conjunto
    de casos con `rango_exacto < min(m,n)` según el ground truth
    congelado, fijado a priori como
    `F = {rig_16, rig_24, rig_600_base, rig_600_trunc, z12_half}`. Para
    cada `cid` en F debe cumplirse `t_c(cid) <= t_b(cid)`, donde `t_x` es
    la mediana de las 5 repeticiones aisladas del mismo arnés y orden
    fijo. Debe cumplirse en los 5 casos, uno por uno. Sin margen de
    tolerancia añadido, sin cláusula de escape («o documentar por qué») y
    sin redefinir la medida después de ver resultados. La comparación se
    recalcula en `verificar.py` con `Fraction` sobre los valores
    publicados (empate permitido).
- **Veredicto:** `Go` si y solo si G1–G6 pasan; si cualquiera falla,
  `No-go`, documentado y publicado sin ocultar. El No-go de G6 es un
  resultado, no una razón para reabrir el alcance; cierra el Límite 1
  igual que el Go (D3). El veredicto v1.2.0 no reescribe el veredicto ni
  las cifras de v1.1.0 ni de v1.0.0.
- **Diagnósticos obligatorios (no cambian el veredicto):** por caso de F,
  estado, `intentos`, `t_b`, `t_c`, `b/c`, ratio de traza
  `traza_c / max(traza_b, 1)` y, si se instrumenta, tiempo de etapa
  modular frente a exacto. **Memoria en fallback = diagnóstico, no
  veredicto:** `tracemalloc` mide el pico de toda la llamada (incluida
  la etapa modular); el ratio > 1 en fallback es estructural y exigir lo
  contrario empujaría a cambiar la medida, no el algoritmo. G4 sigue
  siendo la única regla de memoria y se evalúa sobre L con el mismo
  umbral 1.25.

## 5. Validación exacta obligatoria antes de medir

Además de los self-tests existentes, v1.2.0 debe verificar:

- las nuevas podas/órdenes modulares y el exacto optimizado contra los
  oráculos de v1.1.0 (`rango_mod_p`, `rho_mod_p2`, `rango_phi_modular`,
  `rango_phi_raiz`, `rho_phi_p2_inert`, `rho_phi_p2_raiz`, `rango_bareiss`,
  `rango_phi_exacto`, `snf_diag`, `snf_global_auto`) en matrices
  aleatorias de semilla fija y en el banco de 29 casos;
- que todo certificado modular (incluidos los emitidos tras poda u
  orden nuevo) sigue siendo una implicación exacta: un menor no nulo en
  el cociente certifica rango pleno en `Z` o `Z[φ]`; ninguna poda puede
  producir un falso positivo;
- que (c) reproduce los 29 rangos exactos, que los 5 casos de F caen a
  `FALLBACK_EXACTO`, que los casos de rango pleno se certifican por vía
  modular y que `CERT_PADIC`/`padic_p2_phi` se cubren con casos
  sintéticos como en v1.1.0;
- aritmética exacta (`int`, `Fraction`, `Z[φ]`) en los módulos exactos:
  cero `float`, cero reloj, cero red, cero aleatoriedad; los tests
  aleatorios usan semilla fija y LCG sin `random`, fuera de la CLI y del
  certificado, como en `validar_v11.py`.

## 6. Cierre y reproducibilidad

- Doble corrida de `PYTHONDONTWRITEBYTECODE=1 python3 -B
  certificado_exacto.py`: `RC 0`, `stderr` vacío, salidas idénticas
  (`CMP=0`); el ground truth no cambia.
- Validaciones §5 en RC 0 (script nuevo `validar_v12.py` o integradas en
  `verificar.py`, con semilla fija y salida determinista).
- Doble corrida de `PYTHONDONTWRITEBYTECODE=1 python3 -B verificar.py`:
  `RC 0`, `stderr` vacío, `CMP=0`; recalcula G1–G6 con `Fraction` y
  termina en `TODO OK: verificar.py`.
- `PYTHONDONTWRITEBYTECODE=1 python3 -B benchmark.py` escribe
  `resultados/benchmark.json` con esquema `h1h2-benchmark-v3` (o
  superior declarado), incluyendo G1–G6 y los diagnósticos de F, y
  termina en `TODO OK: benchmark.py`.
- `shasum -a 256 -c SHA256SUMS.txt` con `RC 0`; cero `__pycache__`,
  `*.pyc` y `.DS_Store`; árbol limpio y commit local.
- Artefactos y documentación sin rutas locales, esquemas `file:`
  locales, timestamps ISO con hora ni credenciales.
- Patrón de publicación aditivo: nueva sección 8 en
  `RESULTADO_H1_H2.md` sin alterar las secciones 1–7; nota
  `PUBLICACION_v1.2.0.md`; metadatos actualizados; nueva versión Zenodo
  del mismo concepto sin mutar los registros previos; ORCID
  `0009-0001-9116-075X`; solo con instrucción explícita del usuario.

## 7. Regla de parada (D3): v1.2.0 es terminal para el Límite 1

- v1.2.0 es la **última iteración** de esta línea dedicada al Límite 1:
  pase Go o No-go, el Límite 1 queda cerrado y no habrá v1.3.0 por el
  mismo tema (ni otra ronda de micro-optimización del fallback o de la
  etapa modular en este banco).
- Excepción única: un contraejemplo externo verificable o la aparición
  de casos `Z[φ]` de rango pleno que justifiquen una nota de banco. Esa
  nota no reabre la optimización del fallback ni crea un frente nuevo.
- El Límite 2 no se abre como banco nuevo (es la instancia `Z[φ]` del
  mismo límite); solo nota de banco si aparecen casos `Z[φ]` no
  deficientes.
- No se abren H3, H4, H5, ni P3/P4/P7/P8.
- Difusión bloqueada: no se envían correos ni se difunde v1.2.0 sin
  instrucción explícita del usuario; la publicación (tag, push, Zenodo)
  también requiere instrucción explícita.

## 8. Límites que se conservan

- No se reclama novedad mundial, prioridad ni «algoritmo nuevo»; H0 sigue
  como escenario **B parcial** en componentes, con negativos acotados a
  las fuentes consultadas hasta el 2026-12-30.
- No se reclama reducción de latencia o energía fuera del banco medido.
- El veredicto v1.2.0 valdrá solo para este banco de 29 casos, este
  entorno y estos métodos; no afirma superioridad general de (c) sobre
  SNF.
- La comparación (b) SNF completa frente a (c) rango solo en fallback
  sigue siendo asimétrica; se documenta como límite, no se corrige aquí.
- Si G6 falla, se publica el No-go; no se cambia la definición de tiempo
  ni se recorta el banco para evitarlo.
