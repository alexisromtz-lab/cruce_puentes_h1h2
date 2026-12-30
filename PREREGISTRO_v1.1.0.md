# PREREGISTRO v1.1.0 — Enmienda de alcance sobre el banco H1+H2

Fecha de fijación: 2026-12-30. Esta enmienda se fija **antes** de ejecutar
la medición oficial de `v1.1.0` (certificado exacto, benchmark empírico y
autoverificación). No modifica el preregistro `PREREGISTRO_H1_H2.md`
v1.0.0 (incluidas sus Enmiendas 1–3), ni el veredicto o las cifras
publicadas de v1.0.0 (`RESULTADO_H1_H2.md`, DOI
`10.5281/zenodo.25800244`, tag `v1.0.0`). v1.1.0 es una versión nueva
del mismo concepto de software (`10.5281/zenodo.25800243`) con su propio
registro.

## 1. Motivación: límites declarados de v1.0.0

El resultado v1.0.0 declaró tres límites de su prototipo (c):

1. los 5 casos con fallback eran más lentos que (b) (`speedups` 0.25–0.78);
2. en `Z[φ]` no se implementaba refinamiento `p`-ádico `k=2`;
3. G4 no demostraba ahorro de memoria porque 16 de 22 ratios en L eran 0
   por la resolución de `ru_maxrss` (delta del pico del proceso).

v1.1.0 ataca esos tres límites sin cambiar el banco de 29 casos, sin
cambiar los métodos (a) y (b) y sin reescribir v1.0.0. El veredicto v1.1.0
se evalúa con las mismas reglas G1–G5 y el mismo subconjunto L, con la
única precisión de medida indicada en la sección 4 para G4.

## 2. Exploración previa declarada

Antes de fijar esta enmienda se ejecutaron prototipos exploratorios
**fuera de los artefactos oficiales** para comprobar viabilidad. Esas
corridas no son el resultado oficial y se repetirán completas tras fijar
esta enmienda. La exploración estableció:

- Un fallback entero por rango exacto de Bareiss fracción-libre con
  pivoteo completo (fila y columna) coincide con el rango sobre
  `Fraction` en matrices aleatorias y es más rápido que `snf_diag` en los
  casos fallback del banco. El caso `f == 0` debe escalar siempre
  `A[i][j] * pivote // previo`; omitir ese escalado rompe la divisibilidad
  exacta y fue descartado.
- Un refinamiento modular `Z/p²` optimizado (pivotes unidad y rango mod
  `p` del residual dividido por `p`) coincide con `rho_mod_pk(M, p, 2)`
  en cientos de matrices aleatorias y en el banco, y es más rápido.
- En `Z[φ]`, un fallback exacto con extracción de pivotes unidad,
  promoción por `2` o por `π = φ - 3` cuando todo el residual es
  divisible, realificación del residual y rango entero de Bareiss
  coincide con `dense_snf` en matrices aleatorias y en el banco, y es más
  rápido que `snf_global_auto`/`dense_snf`.
- El refinamiento `p`-ádico `k=2` en `Z[φ]` puede definirse de forma
  exacta: para `p=11` (partido) mediante las dos raíces levantadas a
  módulo `121` (`φ -> 37` y `φ -> 85`) y el mismo algoritmo escalar
  `Z/p²`; para `p=2,3` (inertes) sobre `O/(p²)` con pivotes unidad,
  residual divisible por `p`, división por `p` y rango sobre
  `O/(p) = F_{p²}`. En el banco los dos casos `Z[φ]` son deficientes
  (rango exacto menor que `min(m,n)`), por lo que el refinamiento no los
  convierte en certificados modulares plenos; sigue haciendo falta el
  fallback exacto. El refinamiento se incluye igualmente para que el
  método (c) no tenga esa laguna en matrices `Z[φ]` de rango pleno.
- La memoria incremental de (b) y (c) se puede medir con `tracemalloc`
  en una segunda llamada no cronometrada, con resolución de bytes; esto
  evita que el delta de `ru_maxrss` quede en 0 por el pico previo de
  carga del proceso.

Ninguno de estos ensayos exploratorios fijó el resultado oficial. Los
números oficiales se obtendrán una sola vez con los comandos de la
sección 6.

## 3. Cambios exactos de la versión v1.1.0

1. **Fallback entero de (c).** Se sustituye `snf_diag` dentro del
   fallback de (c) por `rango_bareiss` (rango exacto fracción-libre con
   pivoteo completo). El método (b) del benchmark sigue siendo `snf_diag`
   sin cambios. El fallback devuelve el rango exacto, no la cadena SNF
   completa; su certificado/estado se renombra en consecuencia.
2. **Refinamiento `p`-ádico entero de (c).** El pipeline entero usa
   `rho_mod_p2` (pivotes unidad en `Z/p²`, residual dividido por `p` y
   rango mod `p`) en lugar de `rho_mod_pk(..., p, 2)`. La función
   `rho_mod_pk` se conserva para regresión y validación.
3. **Refinamiento `p`-ádico en `Z[φ]`.** El pipeline `Z[φ]` recorre los
   mismos primos `(11, 2, 3)` en orden fijo y, si el rango mod `p` no
   certifica rango pleno, intenta `k=2`:
   - `p=11`: raíces levantadas `φ -> 37` y `φ -> 85` módulo `121`,
     tomando el máximo `rho_2` de las dos evaluaciones;
   - `p=2,3`: `rho_2` sobre `O/(p²)` (pivotes unidad, residual divisible
     por `p`, división por `p`, rango sobre `F_{p²}`).
   Si el máximo alcanza `min(m,n)`, se emite certificado `padic_p2_phi`;
   si no, se continúa. La certificación modular sigue siendo una
   implicación exacta (un menor no nulo en el cociente correspondiente
   certifica un menor no nulo en `Z[φ]`).
4. **Fallback exacto en `Z[φ]`.** Se sustituye el fallback
   `snf_global_auto`/`dense_snf` de (c) por `rango_phi_exacto`: pivotes
   unidad con reducción dispersa, promoción iterativa por `2` o `π`
   cuando todo el residual es divisible, realificación del residual y
   rango entero de Bareiss. El método (b) del benchmark sigue siendo
   `snf_global_auto` sin cambios. El fallback devuelve el rango exacto,
   no la cadena SNF completa.
5. **Nombres de certificados y estados en v1.1.0.**
   - Certificados de `rango_exacto.py`: `trivial`, `mod_p`, `padic_p2`,
     `mod_p_phi`, `padic_p2_phi`, `exacto`, `exacto_phi`.
   - Estados de (c) en `metodo_worker.py`: `CERT_MOD_P`,
     `CERT_PADIC`, `FALLBACK_EXACTO`.
   - `intentos` cuenta cada filtro modular efectivamente ejecutado, igual
     que en v1.0.0 (en `p=11` sobre `Z[φ]` cuenta cada raíz).
6. **Medida de memoria.** En cada trabajador de (b) o (c), después de la
   llamada cronometrada se ejecuta una segunda llamada no cronometrada
   con `tracemalloc`, y se reporta el pico de memoria Python incremental
   en bytes (`memoria_traza_pico_bytes`) junto con los campos heredados
   de `ru_maxrss`. La llamada de memoria no afecta el tiempo medido.

## 4. Banco, métodos y reglas G1–G5

- **Banco:** exactamente los mismos 29 casos de `exacto/bancos.py` y el
  subconjunto L de 22 casos (`min(m,n) >= 12`), con el mismo ground truth
  de `resultados/ground_truth.json`.
- **Métodos:** (a) SVD `float64` y (b) SNF exacta completa se conservan
  idénticos a v1.0.0. (c) es el pipeline modular con los cambios de la
  sección 3.
- **Repeticiones y tiempos:** 5 repeticiones aisladas por (caso, método),
  orden fijo `a, b, c`, mediana; `time.perf_counter()` alrededor de la
  llamada, excluyendo importación, carga y serialización. Entorno medido
  y plataforma se registran como en v1.0.0.
- **Reglas (mismos umbrales, misma letra):**
  - **G1:** (c) tiene 0 errores en los 29 casos.
  - **G2:** existe un caso de C donde (a) falla o duda, (c) acierta, y
    ningún factor uniforme `f` de la rejilla
    `{10^-6, 10^-4, 10^-2, 1, 10^2, 10^4, 10^6}` recupera los 29 casos
    sin error ni duda (misma lectura uniforme de la Enmienda 3 v1.0.0).
  - **G3:** mediana en L de `speedup = t_b / t_c >= 2.0`.
  - **G4:** mediana en L de
    `memoria_traza_pico_c / max(memoria_traza_pico_b, 1) <= 1.25`,
    usando la mediana de las 5 mediciones de `tracemalloc` en bytes por
    caso y método. Se conserva el ratio heredado de `ru_maxrss` como
    diagnóstico sin usarlo para el veredicto. El umbral 1.25 y la
    dirección de la comparación no cambian; solo se mide con resolución
    de bytes una magnitud que en v1.0.0 quedaba en 0 por resolución.
  - **G5:** suma de tiempos medianos de (c) sobre L `<=` suma de tiempos
    medianos de (b) sobre L.
- **Veredicto:** `Go` si y solo si G1–G5 pasan; en cualquier otro caso
  `No-go`, documentado sin ocultar. El veredicto v1.1.0 no reescribe el
  veredicto v1.0.0.
- **Diagnósticos obligatorios (no cambian el veredicto):** speedup por
  caso fallback frente a (b), estados y `intentos` de (c), rango `rho_2`
  en `Z[φ]` por primo, y ambos ratios de memoria (traza y `ru_maxrss`).

## 5. Validación exacta obligatoria antes de medir

Además de los self-tests existentes, v1.1.0 debe verificar:

- `rango_bareiss` contra rango sobre `Fraction` en matrices aleatorias y
  contra `snf_diag` en el banco;
- `rho_mod_p2` contra `rho_mod_pk(..., p, 2)` en matrices aleatorias y
  en el banco;
- `rho_2` en `Z[φ]` contra oráculos exactos (`dense_snf` para primos
  inertes/partidos en matrices pequeñas, y el banco);
- `rango_phi_exacto` contra `dense_snf` en matrices aleatorias y contra
  los rangos certificados del banco;
- que (c) reproduce los 29 rangos exactos y que los estados esperados se
  actualizan a `CERT_MOD_P`/`FALLBACK_EXACTO` (con `CERT_PADIC` cubierto
  por casos sintéticos, ya que el banco no tiene ninguno certificado por
  `k=2`).

Todas las validaciones usan solo `int`, `Fraction` y aritmética exacta en
`Z[φ]`; los módulos exactos no usan `float`, reloj, red ni aleatoriedad.
Los tests aleatorios de validación usan semilla fija, no se ejecutan en
la CLI/certificado y no introducen `random` en los módulos exactos.

## 6. Cierre y reproducibilidad

- Doble corrida del certificado exacto con `PYTHONDONTWRITEBYTECODE=1
  python3 -B certificado_exacto.py`: `RC 0`, `stderr` vacío, salidas
  idénticas (`CMP=0`).
- `PYTHONDONTWRITEBYTECODE=1 python3 -B verificar.py` dos veces: `RC 0`,
  `stderr` vacío, `CMP=0`; termina en `TODO OK: verificar.py`.
- `PYTHONDONTWRITEBYTECODE=1 python3 -B benchmark.py` escribe
  `resultados/benchmark.json` con esquema `h1h2-benchmark-v2` y termina
  en `TODO OK: benchmark.py`.
- `shasum -a 256 -c SHA256SUMS.txt` con `RC 0`; cero `__pycache__`,
  `*.pyc` y `.DS_Store`; árbol limpio y commit local.
- Artefactos y documentación sin rutas locales, esquemas `file:` locales, timestamps ISO
  con hora ni credenciales.

## 7. Límites que se conservan

- No se abre H3, H4, H5 ni P3/P4/P7/P8.
- No se reclama novedad mundial, prioridad ni «algoritmo nuevo»; H0 sigue
  como escenario **B parcial** en componentes, con negativos acotados a
  las fuentes consultadas hasta el 2026-12-30.
- No se reclama reducción de latencia o energía fuera del banco medido.
- El veredicto v1.1.0 vale solo para este banco de 29 casos, este entorno
  y estos métodos; no afirma superioridad general de (c) sobre SNF.
- La publicación de v1.1.0, si se realiza, será una versión nueva del
  registro Zenodo (sin modificar el depósito v1.0.0 `25800244`) y un tag
  nuevo; no se reenvían correos sin instrucción explícita.
