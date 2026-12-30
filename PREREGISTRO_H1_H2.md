# PREREGISTRO H1+H2 — Benchmark de rango exacto, SVD `float64` y filtro modular

Fecha de fijación: 2026-12-30. Este documento se escribe **antes** de correr
el certificado exacto y el arnés empírico del repositorio aislado
`cruce_puentes_h1h2` (GPL-3.0-or-later). Cualquier cambio posterior se
documenta como enmienda, no se oculta.

## 0. Tres registros separados

1. **Registro exacto (certificado):** `certificado_exacto.py` y los módulos
   `exacto/*.py` usan solo `int`, `fractions.Fraction` y aritmética exacta en
   `Z[phi]`; cero `float`, cero red, cero reloj, cero aleatoriedad, cero
   marcas temporales. Produce el ground truth de rango/SNF y se ejecuta dos
   veces con `CMP=0`.
2. **Registro empírico (medido):** `benchmark.py`, `metodo_worker.py` y
   `resultados/benchmark.json` pueden usar reloj (`time.perf_counter`),
   `float64`/`numpy` y memoria (`resource.getrusage`), exclusivamente en esta
   capa y claramente etiquetados. Las cifras empíricas no son certificados.
3. **Registro de hipótesis:** H1 y H2 según el diagnóstico previo. El
   veredicto Go/No-go se aplica solo con las reglas de la sección 7.

## 1. Pregunta y alcance

- **H1:** la certificación exacta de rango/SNF tiene valor como producto de
  auditoría.
- **H2:** un pipeline de filtro modular (`rank mod p`, con refinamiento
  `p`-ádico `k <= 2`) puede dar un certificado de salida temprana antes de la
  SNF completa y batir a la SNF exacta en tiempo/memoria sin errores.

Se compara el mismo banco de matrices con tres métodos y el mismo reloj y
máquina:

- **(a) `float64` SVD:** `numpy.linalg.svd(A, compute_uv=False)` y
  `rank = #{s_i > tol}` con `tol = max(m,n) * eps * s_max`,
  `eps = numpy.finfo(float64).eps` (2.220446049250313e-16), `numpy 2.0.2`,
  Python 3.9.6. Se marca `duda=True` si algún valor singular cae en
  `[tol/10, 10*tol]`. Se registra también un barrido diagnóstico de factores
  de tolerancia `10^-6..10^6` para distinguir error de tolerancia de colapso
  de representación. Para matrices en `Z[phi]` el embedding `float64` es
  `a + b*phi -> float(a) + float(b)*((1+sqrt(5))/2)` (calculado con
  `math.sqrt`), sobre las mismas filas primitivas que usan (b) y (c). Para
  `Z12(t_k)` se convierten a `float64` las entradas racionales exactas de
  `Z12(t_k)` (sección 2.4), cada una con redondeo correcto `float(Fraction)`.
- **(b) SNF exacta completa:**
  - matrices enteras: `snf_diag` exacta sobre `Z` (eliminación entera
    canónica), que devuelve la diagonal de Smith completa y de ahí el rango;
  - matrices en `Z[phi]`: `snf_global_auto` exacta sobre `Z[phi]`
    (descomposición canónica por factores, sin redondeos), que devuelve la
    cadena completa y de ahí el rango.
- **(c) pipeline modular propuesto:**
  - **Matrices enteras:** se recorren en orden fijo los primos
    `PRIMOS = (11, 2, 3)`. Para cada primo `p`:
    1. `r1 = rank_{F_p}(M)`;
    2. si `r1 == min(m,n)`, **salida temprana certificada**:
       `rango_Q(M) = min(m,n)` (un menor no nulo mod `p` certifica
       rango pleno sobre `Q`);
    3. si no, se refina una vez: `r2 = rank_{Z/p^2}(M)` (rango sobre
       `Z/p^2`, `k <= 2`); si `r2 == min(m,n)`, salida temprana certificada;
    4. si ningún primo certifica, **fallback** a la SNF exacta completa de
       (b) y se devuelve su rango con estado `FALLBACK_SNF`.
  - **Matrices en `Z[phi]`:** filtro modular en el anillo cociente
    `F_p[phi]/(phi^2 - phi - 1)` para `p in (11, 2, 3)`. Para `p=11` el
    polinomio se parte (`phi -> 4` y `phi -> 8` en `F_11`): se prueba ambos
    homomorfismos y se toma el rango máximo. Para `p in {2,3}` el cociente es
    el cuerpo `F_{p^2}` y se elimina con pares exactos. Si el rango modular
    alcanza `min(m,n)`, se certifica rango pleno; si no, fallback a
    `snf_global_auto` de (b). En el anillo `Z[phi]` no se implementa
    refinamiento `p`-ádico `k=2` porque los dos casos del banco son
    deficientes; esto se declara como limitación de alcance del prototipo.
  - El orden `(11, 2, 3)` se fija a priori: `11` es el primer primo fuera
    del soporte de torsión ya conocido en P6 (`{2,3,5,7}` para los
    Laplacianos y `(2)`/`(pi)` para rigidez áurea), y `2,3` quedan como
    refinamiento de respaldo. No se elige primo después de ver resultados.

## 2. Banco fijo de matrices (29 casos)

Todos los casos se construyen con aritmética exacta en `bancos.py`. La
construcción de la matriz queda **fuera** del tiempo medido de cada método:
el trabajador recibe la matriz ya cargada y solo se cronometra el algoritmo.

### 2.1 Laplacianos de Hodge de 4-politopos (17 casos)

De P6 (`perfil_laplacianos_politopos.py`):

- 5-celda: `L0r`, `L1`, `L2`, `L3r` (dimensiones 4, 10, 10, 4);
- 16-celda: `L0r`, `L1`, `L2`, `L3r` (7, 24, 32, 15);
- 8-celda: `L0r`, `L1`, `L2`, `L3r` (15, 32, 24, 7);
- 24-celda: `L0r`, `L1`, `L2`, `L3r` (23, 96, 96, 23);
- 600-celda: solo `L0r` reducido de 600-celda (119x119), construido desde
  el esqueleto 1D (`d1` 120x720) y cofactor.

`L0r`/`L3r` son cofactores (fila/columna 0 eliminadas) y `L1`/`L2` son los
Laplacianos completos. Todos son enteros. Los duplicados simétricos (p. ej.
5-celda `L0r=L3r`) se conservan como casos etiquetados.

### 2.2 Rigidez de 5, 16, 8 y 24-celda (4 casos)

Matrices enteras de rigidez con filas primitivas de P6
(`perfil_rigidez_politopos.py`):

- 5-celda: `10 x 20`, rango exacto 10;
- 16-celda: `24 x 32`, rango exacto 22;
- 8-celda: `32 x 64`, rango exacto 32;
- 24-celda: `96 x 96`, rango exacto 86.

### 2.3 Rigidez de 600-celda en `Z[phi]` (2 casos)

Del par áureo de P6:

- base: `720` aristas `x` `480` columnas (`4*120`), filas primitivas
  `filas_rigidez_primitivas`, rango exacto 470; rango mod 5 con
  `phi -> 3` = 469.
- truncada: corte del vértice 0 en `t=1/2` con `d2_vf=(4,0)` vía
  `truncar_aureo`, `750 x 524` (`4*131`), filas primitivas, rango exacto
  508; rango mod 5 = 506.

### 2.4 Familia paramétrica casi singular `Z12(t)` (6 casos)

Construcción explícita (no existe en el corpus previo; se fija aquí):

1. Sea `chi` el símbolo de Legendre módulo 11 (`chi(0)=0`,
   `chi(a)=a^5 mod 11 in {+1,-1}` para `a != 0`).
2. Sea `Q` la matriz `11 x 11` con `Q[i][j] = chi(i-j)` (índices en
   `0..10`, diferencias módulo 11), y `B = Q - I_11`.
3. Se define la matriz de Hadamard `H` de orden 12:
   `H = [[1, 1...1], [1...1; B]]`. Se verifica exactamente
   `H H^T = 12 I_12`.
4. Sea `h` la última columna de `H` (`h in {+1,-1}^12`).
5. Para racional `t`, sea `s(t) = (2t - 1)^4` y
   `Z12(t) = 12 I_12 + (s(t) - 1) h h^T`.

Propiedades exactas usadas como ground truth:

- En `t = 1/2`: `s=0`, `Z12(1/2) = 12 I - h h^T`, entero, rango exacto 11
  (núcleo `span(h)`), determinante 0.
- En `t_k = 1/2 + 10^{-k}`, `k in {4,6,8,10,12}`:
  `2 t_k - 1 = 2 * 10^{-k}`, `s_k = 16 * 10^{-4k}`.
  Sea el entero `D_k = 10^{4k}/16 = 2^{4k-4} * 5^{4k}` (es entero para
  `k >= 1`, y `D_k s_k = 1`). La matriz exacta usada por (b) y (c) es el
  entero `A_k = D_k * Z12(t_k) = 12 * D_k * I_12 + (1 - D_k) h h^T`.
  Tiene rango exacto 12 y `det(A_k) = 12^12 * D_k^{11}` (autovalores
  `12` simple sobre `h` y `12 * D_k` con multiplicidad 11).
- El método (a) recibe `float64(Z12(t_k))` (la matriz racional sin escalar);
  el método (b)/(c) recibe `A_k`. El rango es invariante por el escalar
  positivo `D_k`; para `k >= 6`, `s_k = 16 * 10^{-4k} < 2^{-50}` y
  `float(1 - s_k) = 1.0`, por lo que la matriz `float64` de entrada colapsa
  numéricamente a la matriz singular `Z12(1/2)`. Este colapso es una
  propiedad de la representación `float64`, no de la tolerancia de SVD.

### 2.5 Resumen del banco

- 29 casos: 17 Laplacianos + 4 rigideces enteras + 2 rigideces `Z[phi]` + 6
  `Z12`.
- Subconjunto predefinido **L (grandes/no triviales)**:
  `min(m,n) >= 12`. Lo forman 11 Laplacianos: 16-celda `L1,L2,L3r`;
  8-celda `L0r,L1,L2`; 24-celda `L0r,L1,L2,L3r`; 600-celda `L0r`;
  5 rigideces: `rig_16, rig_8, rig_24, rig_600_base, rig_600_trunc`;
  y 6 casos `Z12` (total 22 casos).

## 3. Certificado exacto y ground truth

`certificado_exacto.py` (solo `int`/`Fraction`, sin `float`, `time`,
`random`, red ni rutas absolutas) deberá:

1. Construir los 29 casos exactos y verificar sus dimensiones y
   propiedades estructurales (`H H^T = 12I`, `d_{k-1}d_k=0`, cofactores de
   rango pleno, `Z[phi]` con `phi^2=phi+1`).
2. Calcular el rango exacto de cada caso por SNF (o SNF en `Z[phi]`) y
   verificar las cadenas/valores de regresión conocidos de P6 y de `Z12`.
3. Verificar que en 600-celda base/truncada los rangos mod 5 con `phi -> 3`
   son `469`/`506` (caída `470->469`, `508->506`).
4. Escribir `resultados/certificado_exacto.txt` de forma determinista y
   terminar con `TODO OK: certificado_exacto.py`.
5. Ejecutarse dos veces con `PYTHONDONTWRITEBYTECODE=1 python3 -B`, `RC 0`,
   `stderr` vacío y `cmp` de salidas `= 0`.

## 4. Medición empírica

- Cada (caso, método) se ejecuta en un subproceso aislado
  (`metodo_worker.py`) con `PYTHONDONTWRITEBYTECODE=1 python3 -B`, cargando
  la matriz desde una caché temporal externa antes de iniciar el cronómetro.
- **Repeticiones:** 5 por (caso, método), en el mismo día/máquina, con orden
  fijo reproducible. Se reporta la mediana de las 5.
- **Tiempo:** `time.perf_counter()` alrededor de la llamada al método
  (excluye importación, carga de matriz y serialización).
- **Memoria:** `resource.getrusage(RUSAGE_SELF).ru_maxrss` antes y después
  de la llamada (en macOS bytes; se convierte a MiB dividiendo por 1048576).
  Se reporta `memoria_pico_abs_MiB` y `memoria_delta_MiB =
  max(0, maxrss_despues - maxrss_antes)`. El delta puede ser 0 si el pico
  del proceso ya ocurrió al importar/cargar.
- **Bytes/operaciones (descriptivo):** `bytes_entrada_json` = longitud UTF-8
  de la serialización JSON canónica de la matriz exacta (matrices enteras:
  lista densa de filas; matrices `Z[phi]`: lista de filas dispersas
  `[[col, a, b], ...]` con las filas primitivas que reciben (b) y (c));
  `trabajo_cubico` = `m*n*min(m,n)` como cota descriptiva de trabajo denso.
  No se usan para el veredicto.
- **Salida de cada método:** rango entero; para (a) también `duda` y vector
  de valores singulares solo en diagnóstico; para (c) estado
  `CERT_MOD_P`, `CERT_PADIC` o `FALLBACK_SNF` y número de intentos. El
  trabajador no recibe el ground truth.
- Se registra el entorno (`Python`, `numpy`, `platform`) sin rutas locales ni
  timestamps en los artefactos.

## 5. Métricas principales

Por caso y método: rango reportado, error booleano contra ground truth,
tiempo mediano (s), memoria pico/delta (MiB), bytes de entrada, trabajo
cúbico, estado de certificado para (c).

Agregados: tasa de errores/ambigüedad de (a), comparación (c)/(b) por caso
(`speedup = t_b / t_c`), mediana de speedup en L, suma de tiempos medianos en
L, mediana de ratio de memoria `mem_c/mem_b` en L.

## 6. Diagnóstico de tolerancia de (a)

Para cada caso donde (a) falle o dude, se ejecuta un barrido de tolerancias
`tol * f` con `f in {10^-6, 10^-4, 10^-2, 1, 10^2, 10^4, 10^6}` y se
registra si existe algún `f` que acierte el rango exacto. Si el error
persiste en todo el barrido se clasifica como **irrecuperable por
tolerancia** (colapso de representación `float64`).

## 7. Regla binaria Go / No-go (fijada antes de medir)

Sea `C` el banco de 29 casos y `L` el subconjunto `min(m,n) >= 12` (22
casos). **Go** si y solo si se cumplen las cinco condiciones:

- **G1 (corrección de c):** (c) tiene 0 errores en `C` (siempre debe devolver
  el rango exacto, por certificado o por fallback).
- **G2 (valor donde (a) falla):** existe al menos un caso de `C` donde (a)
  falla o duda, (c) acierta, y el barrido de tolerancia de la sección 6 no
  recupera el rango exacto (error irrecuperable por tolerancia).
- **G3 (velocidad en L):** mediana sobre `L` de `speedup = t_b / t_c`
  (usando medianas de 5 repeticiones por caso) `>= 2.0`.
- **G4 (memoria sin regresión en L):** mediana sobre `L` de
  `mem_delta_c / max(mem_delta_b, 1e-9)` `<= 1.25` (se admite empate por
  resolución; no se exige mitad de memoria).
- **G5 (sin regresión temporal global en L):** suma de tiempos medianos de
  (c) sobre `L` `<=` suma de tiempos medianos de (b) sobre `L`.

En cualquier otro caso el resultado es **No-go** para H2. En particular es
No-go si (c) comete algún error, si (a) se arregla con un ajuste de
tolerancia, o si (c) no baja al menos 2x en la mediana de L o empeora el
total de L. Un resultado No-go cierra H2 y conserva el paquete de auditoría
exacta H1 sin afirmar superioridad de SNF en general. Un Go se reporta con
todos los matices, sin ocultar los casos donde (c) hace fallback y es más
lento que (b).

## 8. Límites de honestidad y términos H0 (no ejecutar ahora)

- No se afirma reducción de latencia/energía ni novedad mundial sin este
  benchmark y sin auditoría de prior art.
- No se abre H0 (búsqueda de prior art) en este turno; solo se dejan 6–8
  términos para un turno autorizado:
  1. `Smith normal form Laplacian 4-polytope`
  2. `critical group regular polytopes 120-cell 600-cell`
  3. `modular rank filter before Smith normal form`
  4. `p-adic rank certificate integer matrix early exit`
  5. `infinitesimal rigidity matrix Smith normal form golden ratio`
  6. `torsion 600-cell framework rigidity matrix`
  7. `certified rank exact arithmetic vs floating point SVD`
  8. `Smith normal form Laplacian 600-cell`
- No se persiguen H3, H5 ni P3/P4/P7/P8 desde este repositorio.
- No se publica ni pusha; commit local en este repo aislado.

## 9. Enmienda 1 (antes de ejecutar certificado o mediciones)

Correcciones aritméticas detectadas al implementar la definición de `Z12` y
al contar el banco, antes de correr `certificado_exacto.py` o el arnés:

1. **Escala entera de `Z12(t_k)`:** `s_k = 16 * 10^{-4k}` no es `625^{-k}`
   para `k > 1`. Se corrige el escalar a `D_k = 10^{4k}/16 =
   2^{4k-4} * 5^{4k}` (entero, `D_k s_k = 1`), con
   `A_k = 12 * D_k * I_12 + (1 - D_k) h h^T`, autovalores `12` (sobre `h`)
   y `12 * D_k` (mult. 11), `det(A_k) = 12^12 * D_k^{11}`. Las propiedades
   de rango y el colapso `float64` para `k >= 6` se conservan.
2. **Tamaño de `L`:** con `min(m,n) >= 12` hay 11 Laplacianos (no 9) y 22
   casos en `L` (no 20); se enumeran explícitamente en la sección 2.5.
3. **Representaciones de entrada:** se fija el embedding `float64` de
   `Z[phi]` y la conversión de `Z12(t_k)` a `float64` en la sección 1(a), y
   la forma canónica de `bytes_entrada_json` en la sección 4.

No se ha ejecutado aún el certificado exacto ni ninguna medición oficial
cuando se aplica esta enmienda.

## 10. Enmienda 2 (antes de cualquier medicion oficial)

Correccion de redaccion en la seccion 2.2: las matrices de rigidez
enteras del banco son exactamente las de `perfil_rigidez_politopos.py`
(`matriz_rigidez(V, E)` sin primitivar). La seccion 2.2 decia "filas
primitivas"; era un error. Las cadenas SNF de regresion de P6
(`1^10`; `1^18|2^3|4`; `2^32`; `1^23|2^51|4^10|8^2`) corresponden a esas
matrices sin primitivar, y son las que exige el punto 2 de la seccion 3.
En los casos `Z[phi]` (seccion 2.3) si se usan las filas primitivas
`filas_rigidez_primitivas`, como ya decia el preregistro.

Detectado al ejecutar por primera vez `certificado_exacto.py`: la primera
corrida aborto en `rig_8` (matriz primitivada daba `1^32` en vez de
`2^32`) sin escribir resultados ni lanzar mediciones. Tras la correccion
se reinicia la verificacion del certificado; no se ha ejecutado aun
ninguna medicion oficial.

## 11. Enmienda 3: lectura uniforme del barrido de tolerancia (antes de medir)

Antes de ejecutar ninguna medicion oficial se precisa la lectura de las
secciones 6 y 7 (G2). Un barrido por caso con la regla literal "existe
algun f en {10^-6,...,10^6} cuyo rango coincide con el exacto" es
trivialmente satisfecho por cualquier matriz singular: con f muy pequeno
el umbral `tol*f` cae por debajo del ruido de redondeo (~eps*s_max) de la
SVD y todo valor singular numerico no nulo cuenta, sobrestimando el rango.
Para medir lo que la seccion 6 declara querer distinguir (error de
tolerancia frente a colapso de representacion), el barrido se evalua de
forma **uniforme**:

- Para cada f de la rejilla se aplica el mismo factor a los 29 casos:
  `rank_f(caso) = #{sigma_i > tol_caso * f}` y `duda_f` con la banda
  `[tol*f/10, 10*tol*f]`.
- `f` se declara **recuperador** si con ese mismo `f` los 29 rangos
  coinciden con el ground truth exacto y no hay dudas.
- G2 exige un caso donde (a) falla o duda, (c) acierta, y **ningun** f de
  la rejilla es recuperador global. Se reporta ademas, de forma
  descriptiva, el barrido por caso (incluyendo si algun f aislado acierta
  ese caso), sin usarlo para G2.

Se conserva la rejilla `f in {10^-6, 10^-4, 10^-2, 1, 10^2, 10^4, 10^6}`.
No se ha ejecutado aun ninguna medicion oficial cuando se aplica esta
enmienda.
