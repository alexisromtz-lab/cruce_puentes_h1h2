# H0 — Esqueleto del protocolo de prior art (no ejecutado)

Versión fijada: 2026-12-30. Documento de trabajo bajo CC-BY-4.0
(`LICENSE-CC-BY-4.0.txt`).

**Estado:** esqueleto de protocolo. **H0 no se ha ejecutado:** no se ha
hecho ninguna consulta en red, no se ha descargado bibliografía y no hay
resultados H0. La ejecución requiere autorización explícita del usuario.
Este documento no altera `PREREGISTRO_H1_H2.md` ni los artefactos
medidos; solo prepara la auditoría previa a cualquier depósito o
publicación.

H0 audita el paquete H1+H2 de este repositorio (certificación exacta de
rango en `Z` y `Z[φ]`, filtro modular previo a la SNF con fallback,
benchmark preregistrado de 29 casos y regla binaria G1–G5). No abre H3,
H4 ni H5, ni otras pistas del corpus.

## 1. Preguntas que H0 debe responder

| id | pregunta | Qué se busca como precedente |
|---|---|---|
| Q1 | ¿Existe certificación exacta de rango publicada para matrices enteras y en `Z[φ]`, con certificado reproducible y sin `float`? | Algoritmos de rango exacto, SNF/HNF, certificados modulares, software exacto |
| Q2 | ¿Existe ya el filtro modular de rango (`mod p`, `Z/p²`, `F_p[φ]` por raíces) como prefiltro de bajo coste **antes** de una SNF exacta, con salida temprana? | Rank modular, prefiltros, preconditioners, `p`-adic lifting, certificados de rango |
| Q3 | ¿Se han publicado SNF, grupo crítico o torsión de rigidez para 4-politopos (600-celda, 120-celda) o para matrices de rigidez en `Z[φ]`? | Laplacianos de 4-politopos, critical groups, matrices de rigidez infinitesimal, torsión |
| Q4 | ¿Existe un benchmark head-to-head preregistrado de SVD `float64` vs SNF exacta vs prefiltro modular con regla binaria de decisión sobre un banco fijo? | Benchmarks de rango exacto vs flotante; estudios de error numérico en matrices casi singulares |
| Q5 | ¿Qué partes del paquete son técnica conocida y qué combinación o medición no se encuentra en las fuentes consultadas? | Delimitación honesta de contribución |

## 2. Qué cuenta como precedente

Se considera precedente cualquier fuente pública citable:

- Artículo, preprint, tesis, acta o capítulo con DOI, arXiv o URL estable.
- Documentación oficial o código fuente público de software de álgebra
  (por ejemplo SageMath, Magma, FLINT, NTL, SymPy, PARI/GP, GAP, OSCAR,
  Macaulay2, LinBox), con versión o commit.
- Normas o notas técnicas publicadas.

Criterios de inclusión:

- **A — precedente directo:** describe el mismo objeto y el mismo método
  o combinación (misma clase de matrices, mismo tipo de certificado y
  misma lógica de decisión).
- **B — precedente parcial:** cubre un componente reconocible (SNF en
  anillos euclídeos, rango modular, rango exacto certificado, grupo
  crítico de un politopo, torsión de rigidez, comparación exacto vs
  flotante), aunque no la combinación completa.
- **C — contexto:** datos, valores o aplicaciones relacionadas que no
  reclaman el método.
- **D — irrelevante.**

Un resultado negativo de búsqueda se registra como «no encontrado en las
fuentes X hasta la fecha Y»; nunca como prueba de inexistencia ni como
novedad mundial. La ausencia de una cita no es evidencia de novedad.

## 3. Qué cuenta como novedad (candidata, sin afirmar)

Solo se podría presentar como aportación propia, y únicamente si H0 no
encuentra un precedente A, la **combinación concreta**:

1. prefiltro modular exacto (primos `11, 2, 3`; raíces en `F_11[φ]`;
   `F_p[φ]` sobre `F_{p²}`) que **solo certifica rango pleno** cuando
   alcanza `min(m,n)`;
2. fallback a SNF exacta en `Z` y en `Z[φ]` (con SNF euclídea densa para
   primos de torsión arbitrarios);
3. certificado determinista y herramienta CLI reproducible sin `float`;
4. benchmark preregistrado con regla binaria G1–G5 y resultado negativo
   explícito de `float64` sobre la familia `Z12`.

No se reclama como novedad propia: la SNF, el rango modular, el cálculo
de grupos críticos, la certificación exacta en general, el uso de
`Z[φ]`, ni la idea abstracta de comparar métodos exactos con flotantes.
Si H0 encuentra precedentes B para todo lo anterior, la contribución se
presenta como **síntesis de ingeniería verificable y evaluación
reproducible**, no como algoritmo nuevo.

## 4. Dónde buscar

Orden previsto (todas las consultas se registrarán con fecha, consulta
literal y fuente):

1. **Bibliografía primaria:** arXiv (matemática combinatoria, álgebra,
   métodos numéricos y software), zbMATH Open, MathSciNet si hay acceso,
   Semantic Scholar, Google Scholar, DBLP, Crossref/OpenAlex.
2. **Software y documentación:** repositorios y manuales de SageMath,
   Magma, FLINT, NTL, SymPy, PARI/GP, GAP, OSCAR, Macaulay2 y LinBox;
   búsqueda de código pública con los términos de la sección 5.
3. **Repositorios de datos y preprints:** Zenodo (incluido el release
   previo de la línea, `10.5281/zenodo.25721713`, y su concepto
   `10.5281/zenodo.25540889`), HAL, OSF y repositorios institucionales.
4. **Rastreo de citas:** hacia atrás y hacia adelante desde los
   resultados A/B más cercanos (snowballing), y seguimiento de autores.

No se usarán fuentes no públicas ni se registrarán rutas locales.

## 5. Matriz de consultas

Los 8 términos fijados en la sección 8 del preregistro, mapeados a las
preguntas:

| # | término del preregistro | pregunta |
|---|---|---|
| T1 | `Smith normal form Laplacian 4-polytope` | Q3 |
| T2 | `critical group regular polytopes 120-cell 600-cell` | Q3 |
| T3 | `modular rank filter before Smith normal form` | Q2 |
| T4 | `p-adic rank certificate integer matrix early exit` | Q1, Q2 |
| T5 | `infinitesimal rigidity matrix Smith normal form golden ratio` | Q3 |
| T6 | `torsion 600-cell framework rigidity matrix` | Q3 |
| T7 | `certified rank exact arithmetic vs floating point SVD` | Q1, Q4 |
| T8 | `Smith normal form Laplacian 600-cell` | Q3 |

Variantes adicionales previstas (se anotarán como tales):

- `Smith normal form` + `quadratic integer ring` / `golden ratio` /
  `Z[phi]` (Q1, Q3).
- `exact rank` + `modular` + `certificate` / `rank certificate`
  (Q1, Q2).
- `rank` + `finite field` + `integer matrix` + `lifting` / `p-adic`
  (Q2).
- `rigidity matrix` + `torsion` + `4-polytope` / `600-cell` (Q3).
- `critical group` + `regular polytope` / `4-polytope` (Q3).
- `Smith normal form` + `benchmark` + `SVD` / `float64` (Q4).
- `rank` + `modular prefilter` / `early exit` + `Smith normal form`
  (Q2).

Cada término T1–T8 se buscará al menos en arXiv, zbMATH Open, Semantic
Scholar y Google Scholar; T3, T4, T5, T7 y T8 se buscarán además en
DBLP/Crossref y en documentación o código de software. Para cada consulta
se guardará: texto exacto, fuente, filtros, fecha, número de resultados
revisados y decisión A/B/C/D de los candidatos.

## 6. Registro y cribado

Formato previsto para cada hallazgo (sin rutas locales):

- identificador estable (DOI, arXiv, ISBN o URL pública);
- título, autores, año, venue;
- tipo (artículo, preprint, tesis, software/documentación);
- pregunta(s) Q1–Q5;
- clasificación A/B/C/D;
- evidencia concreta: sección, página o línea citada;
- relación con H1/H2 y efecto sobre la presentación.

El cribado será conservador: en empate entre A y B se clasifica A; en
empate entre B y C se clasifica B. Los candidatos D no se listan salvo
recuento.

## 7. Reglas de decisión (qué hacer según el resultado)

| escenario H0 | efecto sobre el paquete | qué se hace |
|---|---|---|
| **A directo**: paper o software ya tiene el pipeline completo, incluido `Z[φ]` y evaluación equivalente | H1/H2 deja de ser método candidato | Citarlo en primer lugar; reencuadrar como réplica, verificación independiente o extensión; no reclamar novedad; decidir con el usuario si el depósito sigue teniendo sentido como réplica |
| **B parcial en componentes** (caso esperable: SNF y rango modular conocidos) | Componentes no son nuevos; la combinación puede serlo | Sección de antecedentes con citas; presentar como síntesis/evaluación; no usar «nuevo algoritmo»; mantener el valor del certificado y del benchmark |
| **Solo C/D** en las fuentes consultadas | Sin precedente encontrado, no inexistencia probada | Redacción acotada: «no se encontró precedente en las fuentes consultadas hasta la fecha»; prohibido «primero» o «novedad mundial» sin nueva autorización |
| **SNF en `Z[φ]` ya publicado** | El algoritmo de SNF no es aportación propia | Citar el trabajo; aclarar que la aportación es el certificado de rango, el prefiltro modular y el banco reproducible; comparar alcance y coste, sin afirmar superioridad |
| **Valores de torsión/grupo crítico ya publicados para 600-celda** | Los valores no son nuevos | Tratarlos como comprobación independiente y regresión; si los valores difieren, auditar antes de cualquier afirmación |
| **Discrepancia con un precedente A/B** | Riesgo de error o de definición distinta | No depositar; documentar la diferencia, revisar definiciones y resolver con el usuario |

En todos los escenarios: H0 se registra antes de cualquier depósito;
nunca se cita un trabajo no leído; nunca se atribuye a un precedente una
afirmación que no hace.

## 8. Criterio de parada y entregables (cuando se autorice)

- Ejecutar la matriz de la sección 5 en las fuentes de la sección 4.
- Hacer al menos una ronda de rastreo de citas por cada resultado A/B.
- Parar cuando dos rondas consecutivas no añadan A/B nuevos para cada
  pregunta y se hayan cubierto los 8 términos.
- Entregables previstos, solo tras autorización:
  1. `H0_REGISTRO.md`: consultas, fechas, hallazgos, clasificación y
     citas con identificador estable.
  2. Nota de decisión: escenario de la sección 7 y cambios concretos de
     presentación en `README.md` y `RESULTADO_H1_H2.md`.
  3. Sello local actualizado (`SHA256SUMS.txt`) y `verificar.py` en
     RC 0.
- No se abre H3, H4 ni H5; no se publica ni se hace push sin nueva
  autorización; no se promete DOI.

## 9. Límites de este esqueleto

- No es una búsqueda ejecutada ni un resultado de prior art.
- La novedad del paquete H1+H2 es **desconocida** hasta ejecutar H0.
- Este documento no modifica el veredicto Go ni los artefactos medidos.
- La autorización pendiente es doble y separada: (i) ejecutar H0;
  (ii) después, decidir depósito o publicación.
