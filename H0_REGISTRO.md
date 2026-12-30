# H0 — Registro de búsqueda de prior art

Versión 1 fijada el 2026-12-30. Documento de trabajo bajo CC-BY-4.0
(`LICENSE-CC-BY-4.0.txt`).

**Estado:** H0 ejecutado el 2026-12-30 por autorización explícita del
usuario para buscar prior art. **No** autoriza ni realiza push, release,
depósito ni DOI nuevo. Este registro se limita a las fuentes efectivamente
consultadas; enumera las fuentes que no se pudieron consultar para que la
ausencia de resultados no se confunda con inexistencia.

**Preguntas y términos:** los de `H0_ESQUELETO.md` (Q1–Q5, T1–T8) y la
sección 8 de `PREREGISTRO_H1_H2.md`. Las consultas se hicieron el
2026-12-30; no se registran horas para no introducir marcas temporales
variables.

## 1. Resumen ejecutivo

- **No se encontró precedente directo A** del pipeline completo de H1+H2
  (prefiltro modular exacto en `Z` y `Z[φ]` que solo certifica rango pleno
  al alcanzar `min(m,n)`, fallback a SNF exacta, certificado determinista y
  benchmark preregistrado con regla binaria G1–G5) en las fuentes
  efectivamente consultadas hasta el 2026-12-30.
- **Sí se encontraron precedentes parciales B** para todos los componentes
  reconocidos: SNF en general y en `Z[φ]`, rango modular y certificación de
  rango, SNF de Laplacianos de complejos simpliciales, rigidez del
  600-cell en aritmética exacta áurea, y SNF de la rigidez de 4-politopos
  en la línea previa pública del propio proyecto.
- **Escenario de decisión (sección 7 de `H0_ESQUELETO.md`):** **B parcial
  en componentes**, junto con la regla **SNF en `Z[φ]` ya publicado**. El
  paquete se presenta como **síntesis de ingeniería verificable y
  evaluación reproducible**, no como algoritmo nuevo; se cita el release
  previo de la línea para la SNF en `Z[φ]` y los valores de 600/120.
- **Cobertura incompleta declarada:** Google Scholar (CAPTCHA/HTTP 429),
  Semantic Scholar (HTTP 429), DBLP (desafío anti-bot), MathSciNet (sin
  acceso) y parte de Crossref (HTTP 429) no respondieron. Por tanto la
  frase correcta es «no encontrado en las fuentes consultadas hasta el
  2026-12-30», nunca «inexistente» ni «novedad mundial».
- **Rastreo de citas:** parcial. Se revisaron las referencias públicas de
  los candidatos más cercanos y los metadatos Zenodo; no se pudo completar
  el rastreo hacia delante por los bloqueos anteriores. Esa limitación se
  registra antes de cualquier afirmación más fuerte.

## 2. Clasificación aplicada

- **A — precedente directo:** mismo objeto y mismo método o combinación
  (misma clase de matrices, mismo tipo de certificado y misma lógica de
  decisión).
- **B — precedente parcial:** cubre un componente reconocible (SNF en
  anillos euclídeos/PID, rango modular, rango exacto certificado, grupo
  crítico de un politopo, torsión de rigidez, comparación exacto vs
  flotante), aunque no la combinación completa.
- **C — contexto:** datos, valores o aplicaciones relacionadas que no
  reclaman el método.
- **D — irrelevante:** no se lista salvo en el recuento de consultas.

Empates: A/B → A; B/C → B. Los candidatos D no se desarrollan.

## 3. Consultas registradas

Todas las consultas de esta sección tienen fecha **2026-12-30**. El campo
«revisados» es el número de resultados cuya ficha o resumen se leyó
efectivamente (no el total devuelto).

### 3.1 Búsqueda web general (los 8 términos del preregistro)

Fuente: herramienta de búsqueda web general. No es Google Scholar (véase
la sección 3.8). Filtros: sin filtros adicionales; se revisaron los
primeros resultados de cada consulta (aprox. 6–10 por término).

| id | texto exacto de la consulta | fuente | revisados | resultado y decisión |
|---|---|---|---:|---|
| T1 | `Smith normal form Laplacian 4-polytope` | búsqueda web general | 8 | Stanley 2016 (B), Lorenzini 2008 (B), Alfaro et al. 2026 (B), Braun–Park 2026 (B); no apareció SNF de Laplaciano de un 4-politopo concreto. |
| T2 | `critical group regular polytopes 120-cell 600-cell` | búsqueda web general | 8 | Solo geometría/Coxeter de 600-cell y 120-cell; no apareció grupo crítico de esos politopos. Negativo en esta fuente. |
| T3 | `modular rank filter before Smith normal form` | búsqueda web general | 8 | Informe técnico TR0247 de Havas–Sterling (técnicas modulares y SNF, no verificado en metadatos completos; no se cita), FLINT y SageDocs (B), Stanley 2016 (B); no apareció el prefiltro concreto con fallback y banco G1–G5. |
| T4 | `p-adic rank certificate integer matrix early exit` | búsqueda web general | 8 | FLINT (`fmpz_mat`, multimodular, `rank_certify_lu_mod_p`) (B), Dumas–Kaltofen 2014 (B), Saunders–Storjohann–Villard 2004 (B), Sage `rank(algorithm='modp')` (B); no apareció el pipeline completo. |
| T5 | `infinitesimal rigidity matrix Smith normal form golden ratio` | búsqueda web general | 8 | Apareció el preprint Zenodo de Fernández Paniagua 2026 sobre rigidez exacta del 600-cell en `Q(√5)` (B); no apareció SNF de matriz de rigidez en `Z[φ]` fuera de la línea previa del proyecto. |
| T6 | `torsion 600-cell framework rigidity matrix` | búsqueda web general | 8 | Tesis y artículos generales de rigidez de politopos regulares y rigidez infinitesimal genérica (C); no apareció torsión de la matriz de rigidez del 600-cell. |
| T7 | `certified rank exact arithmetic vs floating point SVD` | búsqueda web general | 8 | arXiv:2405.04330 sobre rank-revealers numéricos (C), documentación de `numpy.linalg.matrix_rank` (C), certificación de rango (B); no apareció benchmark preregistrado head-to-head con regla G1–G5. |
| T8 | `Smith normal form Laplacian 600-cell` | búsqueda web general | 8 | Lorenzini 2008 (B), Stanley 2016 (B), geometría de `H_4` arXiv:1912.06156 (C); no apareció SNF del Laplaciano del 600-cell. |

Recuento de candidatos D revisados y descartados en esta tanda: 15
(principalmente geometría de politopos, códigos y contextos ajenos al
método).

### 3.2 arXiv API (export.arxiv.org)

Filtros: API Atom de arXiv, `start=0`, `max_results` 6–10; se revisaron
título, autores y resumen de todos los resultados devueltos en los
términos con coincidencias.

| consulta exacta (`search_query`) | total | revisados | decisión |
|---|---:|---:|---|
| `all:"Smith normal form" AND all:Laplacian` | 16 | 8 | Alfaro–Medrano–Serrano–Téllez–Villagrán 2026, arXiv:2607.23506 (B, Q3). Abiad–Alfaro–Heysse arXiv:1910.12502 (C). Grafos y matrices q-Varchenko; sin 4-politopo. |
| `all:"critical group" AND (all:polytope OR all:"600-cell" OR all:"120-cell")` | 0 | 0 | Negativo en arXiv. |
| `all:"Smith normal form" AND all:modular AND all:rank` | 1 | 1 | Gribanov–Zolotykh arXiv:2010.05768 (D, conteo de puntos reticulares). |
| `(all:"rank certificate" OR all:"rank certification") AND all:matrix` | 7 | 7 | Dumas–Kaltofen arXiv:1401.4567 (B, Q1). Resto: marcos, grafos, optimización, ranking (D). |
| `all:rigidity AND all:"Smith normal form"` | 2 | 2 | Kaygun arXiv:2608.14057 (perfiles de Smith locales de álgebras; D para Q3) y un trabajo de juegos en red (D). |
| `all:rigidity AND (all:"600-cell" OR all:"regular polytope")` | 2 | 2 | Chao arXiv:1303.1801 y Zhang–Qiu arXiv:2610.21024 (D/C; no torsión de 600-cell). |
| `all:rank AND all:"floating-point" AND all:"exact arithmetic"` | 2 | 2 | Zhang arXiv:2204.05398 (SVD incremental, C) y un trabajo de capacidad cuántica (D). Sin benchmark de rango exacto vs SVD con regla binaria. |
| `all:"Smith normal form" AND (all:"600-cell" OR all:"120-cell")` | 0 | 0 | Negativo en arXiv. |
| `all:"Smith normal form" AND all:benchmark` | 0 | 0 | Negativo en arXiv (Q4). |
| `all:rank AND all:modular AND all:"Smith normal form"` | 1 | 1 | Gribanov–Zolotykh arXiv:2010.05768 (D). |
| `all:"Smith normal form" AND (all:"golden ratio" OR all:"quadratic integer")` | 1 | 1 | arXiv:2611.34150 (curvas elípticas; D). |
| `all:"600-cell" AND (all:critical OR all:sandpile OR all:torsion)` | 4 | 4 | Cuatro trabajos de contextos cuánticos/Kochen–Specker (D). Sin grupo crítico ni torsión de rigidez. |

Consultas por identificador (`id_list`) para leer resúmenes y metadatos:
`2607.23506`, `1401.4567`, `1912.06156`, `2405.04330`, `math/9406205`,
`1602.00166`. Revisados 6/6.

### 3.3 zbMATH Open API

Filtros: API `api.zbmath.org/v1/document/_search`, `results_per_page`
2–6; se revisaron títulos, autores, año y reseña cuando estuvo
disponible.

| consulta exacta (`search_string`) | total | revisados | decisión |
|---|---:|---:|---|
| `Smith normal form Laplacian` | 54 | 5 | Merris 1992 (grafo; D/C), Lorenzini 2008 (B), Bapat–Lal–Pati 2006 (C), Grone–Merris–Watkins 1993 (C), Sin 2018 (grafo; D). Sin 4-politopo. |
| `critical group regular polytope` | 7 | 5 | McMullen–Schulte 2002 (C), Hristova–Maciazek–Tsanov 2015 (D), actas STOC (D), Breiding–Kohn–Sturmfels 2024 (D), Pellegrini 2021 (D). Sin grupo crítico de 4-politopo. |
| `modular rank Smith normal form` | 4 | 4 | Terskii arXiv:2611.29586 (formas normales `p`-ádicas certificadas; D/C para Q2), Gribanov–Zolotykh 2022 (D), Sims 1994 (D), un ítem con reseña no disponible (D). |
| `rank certificate integer matrix` | 6 | 5 | Dumas–Kaltofen 2014 (B), Elsheikh–Giesbrecht–Novocin–Saunders 2012 (SNF dispersa sobre anillos locales; C/D), Azimifard 2026 (D), Adegoke–Müller 2026 (D), Bonnet et al. 2023 (D). |
| `rigidity matrix Smith normal form` | 0 | 0 | Negativo en zbMATH (HTTP 404 sin resultados). |
| `rigidity 600-cell` | 3 | 3 | Itoh–Nara 2021 (plegado continuo del 24-cell; D), Nozaki 2008 (diseños esféricos `H_4`; D), McMullen 2020 (geometría de politopos; C). Sin torsión de rigidez. |
| `exact arithmetic floating point matrix rank` | 4 | 4 | Boyer–Kaltofen 2014 (C), Koev 2019 (C), un ítem sin reseña (D), Escobedo 2024 (D). Sin benchmark exacto-vs-SVD A. |
| `Smith normal form Laplacian 600-cell` | 0 | 0 | Negativo en zbMATH. |
| `Smith normal form golden ratio` | 0 | 0 | Negativo en zbMATH. |
| `Smith normal form quadratic integer ring` | 0 | 0 | Negativo en zbMATH. |
| `critical group 4-polytope` | 0 | 0 | Negativo en zbMATH. |
| `modular rank integer matrix p-adic` | 5 | 5 | Alekseyev–Khomovsky 2026, Wake–Wang-Erickson 2017, Wang 2014, Kume 1996, actas STACS 2026 (todos D). |
| `rank modular Smith normal form prefilter` | 0 | 0 | Negativo en zbMATH. |

Consultas de metadatos/reseñas en zbMATH (`search_string` exacto):
`Smith normal form in combinatorics Stanley`,
`Smith normal form and Laplacians Lorenzini`, `Matrix rank certification`,
`Integer matrix rank certification Storjohann`,
`Recognizing badly presented Z-modules`,
`Smith normal form Laplacian simplicial annuli`,
`Smith normal form graphical Hermite simplices`,
`Havas Sterling Smith normal form`,
`Elsheikh Giesbrecht Novocin Smith forms sparse matrices local rings`,
`Koev exact zero Jordan blocks totally nonnegative`,
`Braun Park graphical Hermite simplices`. Se revisaron los 1–2 primeros
resultados de cada una (14 fichas).

### 3.4 Crossref (consulta parcial)

Filtros: `api.crossref.org/works`, `query.bibliographic`, `rows=2–5`,
campos DOI/título/autor/año/venue; User-Agent identificado.

| consulta exacta | fuente | revisados | decisión |
|---|---|---:|---|
| `Smith normal form Laplacian polytope` | Crossref | 5 | Resultados genéricos de álgebra y matrices; sin 4-politopo ni A. |
| `Smith normal form and combinatorics Stanley` | Crossref | 2 | Stanley 2016, DOI 10.1016/j.jcta.2016.06.013 (título exacto «Smith normal form in combinatorics»); B. |
| `Smith normal form and Laplacians Lorenzini` | Crossref | 2 | Lorenzini 2008, DOI 10.1016/j.jctb.2008.02.002; B. |
| `Matrix rank certification Saunders Storjohann Villard` | Crossref | 2 | Saunders–Storjohann–Villard 2004, DOI 10.13001/1081-3810.1118; Storjohann 2009, DOI 10.1145/1576702.1576748; ambos B. |
| `Integer matrix rank certification` | Crossref | 2 | Storjohann 2009, DOI 10.1145/1576702.1576748; B. |
| `Certified singular value decomposition` | Crossref | 2 | Resultados de SVD aplicada y referencia de Springer (D); no se localizó el trabajo certificado citado en la búsqueda web. |
| `critical group regular polytopes 120-cell 600-cell` | Crossref | 0 | HTTP 429, cuerpo vacío; sin resultados. |
| `modular rank filter before Smith normal form` | Crossref | 0 | HTTP 429, cuerpo vacío; sin resultados. |
| `Smith normal forms graphical Hermite simplices Braun` | Crossref | 0 | HTTP 429 en el primer intento; metadatos de Braun–Park obtenidos por zbMATH. |

Tras las primeras consultas, Crossref devolvió HTTP 429 de forma
sostenida; no se insistió para no forzar el servicio.

### 3.5 OpenAlex (consulta parcial)

Filtros: `api.openalex.org/works?search=...&per-page=8` (o 5), primera
página, orden de mejor coincidencia. La API avisó de presupuesto diario
compartido sin clave; no se usó para evidencia detallada.

| consulta exacta | revisados | decisión |
|---|---:|---|
| `Smith normal form golden ratio` | 8 | Sin A; resultados de SNF/Smith y campos cuadráticos, sin pipeline H1+H2. |
| `modular rank Smith normal form` | 8 | Sin A; rango modular/SNF en trabajos generales. |
| `Smith normal form 600-cell` | 8 | Sin A; geometría y SNF de grafos/simpliciales. |
| `Smith normal form Laplacian 4-polytope` | 5 | Sin A; Laplacianos y SNF generales. |

### 3.6 Zenodo API

Filtros: `zenodo.org/api/records/<id>` y
`zenodo.org/api/records?q=...&size=10`; se revisaron metadatos,
descripción, README o texto cuando se indicó.

| consulta exacta | revisados | decisión |
|---|---:|---|
| registro `24639816` | 1 | Resuelve al registro de versión `24841069` (concepto `24639816`), Fernández Paniagua 2026, v2.0.0; B Q3. |
| registro `24841069` + archivos `README_ZENODO_19.md` y `rigidez_y_dicotomia_aurea.tex` | 2 | Se leyó README y se buscó en el `.tex` (63 070 caracteres): 0 apariciones de `Smith`, `SNF`, `benchmark`, `SVD`, `prefiltro`; 1 de `modular`, 1 de `inert`, 1 de `escind`. Clasificación B Q3. |
| registro `22020928` | 1 | Zunzunegui 2026, dataset de Laplacianos de Hodge del 600-cell; C Q3. |
| registro `25721713` | 1 | Roman 2026, release v1.1.0 de la línea `cruce_puentes`; B Q3 (misma línea, SNF en `Z[φ]` de rigidez 600/120 y parte 5-ádica publicadas). |
| `"cruce_puentes"` (`size=10`) | 1 | Solo el registro `25721713`; sin otro precedente. |
| `"certificación exacta" rango "Smith"` (`size=10`) | 10 | Resultados ajenos (suelos, entomología, legislación, etc.); todos D. |

### 3.7 Documentación y código de software

Filtros: páginas oficiales de documentación; versión visible en la
página; se leyó la sección citada.

| consulta / página | revisados | decisión |
|---|---:|---|
| FLINT 3.7.0-dev, índice `fmpz_mat` (`https://flintlib.org/doc/fmpz_mat.html`) | 1 | Índice de funciones; contiene `fmpz_mat_rank`, `fmpz_mat_rank_certify_lu_mod_p`, HNF/SNF. B. |
| FLINT 3.7.0-dev, `fmpz_mat_rank` (`https://flintlib.org/doc/fmpz_mat/fmpz_mat_rank.html`) | 1 | «Returns the rank of A over Q»; eliminación entera en palabras, `fmpz_mat_fflu` si `min(m,n) < 25`, y `fmpz_mat_rref` (multimodular `fmpz_mat_rref_mul`) para mayores; «The result is always exact». B Q1. |
| FLINT 3.7.0-dev, `fmpz_mat_rank_certify_lu_mod_p` (`https://flintlib.org/doc/fmpz_mat/fmpz_mat_rank_certify_lu_mod_p.html`) | 1 | «Returns 1 if the rank of A over Q is certified to equal rank, given the echelon structure modulo a prime ... and 0 if the certification failed». B Q2. |
| FLINT 3.7.0-dev, `fmpz_mat_hnf` (`https://flintlib.org/doc/fmpz_mat/hnf.html`) | 1 | HNF clásica, modular y de Pernet–Stein; contexto de formas normales exactas; B Q1. |
| SageMath, `matrix_integer_dense` (`https://doc.sagemath.org/html/en/reference/matrices/sage/matrix/matrix_integer_dense.html`) | 1 | `rank(algorithm='modp')` es el método por defecto: «first check if the matrix has maximum possible rank by working modulo one random prime. If not, call LinBox's rank function.» También `smith_form()`, `elementary_divisors()` («VASTLY faster than this function») y `det(algorithm='padic')` multimodular. B Q1/Q2. |

### 3.8 Fuentes intentadas sin resultados y otras limitaciones

| fuente | consulta / intento | resultado | efecto |
|---|---|---|---|
| Google Scholar | `https://scholar.google.com/scholar?q="Smith normal form" Laplacian 4-polytope` | HTTP 429 y página de CAPTCHA («unusual traffic»); 0 resultados revisados. | No se usa como fuente. La búsqueda web general cubrió los 8 términos, pero no es Google Scholar. |
| Semantic Scholar Graph API | consultas T1, `Smith normal form Z[phi] golden ratio` y `matrix rank certification integer matrix modular` | HTTP 429 «Too Many Requests»; 0 resultados revisados. | Sin evidencia de esa fuente. |
| DBLP | `https://dblp.org/search/publ/api?q=Smith%20normal%20form%20rank%20certificate&format=json&h=8` | HTTP 202 con desafío anti-bot; 0 resultados revisados. | Sin evidencia de esa fuente. |
| MathSciNet | no consultado | Requiere suscripción; no había acceso. | Limitación declarada. |
| Rastreo de citas | referencias de Fernández Paniagua 2026 (8 referencias listadas en Zenodo: Coxeter, Conway–Sloane, Humphreys, Delsarte et al., Bannai–Bannai, Brown y dos depósitos Zenodo) y campos de relación de los registros Zenodo consultados | Revisadas; ninguna es un precedente A del pipeline H1+H2. No se pudo hacer rastreo hacia delante sistemático. | Ronda parcial; pendiente si se quiere una afirmación de novedad más fuerte. |

## 4. Hallazgos y clasificación

Los candidatos D no se listan. La evidencia es la leída efectivamente en
la fuente; no se atribuyen afirmaciones que el trabajo no hace.

| id | trabajo / identificador estable | tipo | Q | clase | evidencia concreta y relación con H1/H2 |
|---|---|---|---|---|---|
| B01 | Roman, A. (2026). *cruce_puentes: perfiles de Smith, truncación de 4-politopos y el par áureo 600/120 en `Z[phi]`*. Zenodo, v1.1.0. DOI 10.5281/zenodo.25721713 (concepto 10.5281/zenodo.25540889). | release público | Q1, Q3 | **B** (misma línea; regla «SNF en `Z[φ]` ya publicado») | Descripción: aritmética exacta sin `float`, anillo de perfiles de Smith y aplicación a la rigidez infinitesimal de 4-politopos; par áureo 600/120 en `Z[phi]`; parte 5-ádica exacta `1^469, pi` (base) y `1^506, pi, pi` (truncada); deja abierto «SNF completa sobre `Z[phi]` con valoraciones 2-ádicas = 2». Es el origen declarado de este repo. La SNF en `Z[φ]` y los valores de 600/120 no son aportación nueva de H1/H2. |
| B02 | Fernández Paniagua, J. (2026). *Rigidez finita y paridad armónica en el 600-cell...* Zenodo, v2.0.0. DOI 10.5281/zenodo.24841069 (concepto 10.5281/zenodo.24639816). | preprint | Q3 | **B** | Metadatos y `.tex`: clasificación constructiva exacta de rigidez finita y paridad en el 600-cell sobre `Q(√5)`; «cero coma flotante»; «censo modular áureo mediante primos inertes y escindidos módulo 5»; cuatro módulos exactos con JSON. El `.tex` no contiene `Smith`, `SNF`, `benchmark`, `SVD` ni `prefiltro`. No es A: no hace SNF de rigidez, certificación de rango ni benchmark G1–G5; sí es precedente parcial de aritmética exacta y censo modular en el 600-cell. |
| B03 | Alfaro, C. A., Medrano, J. U., Serrano, J. P., Téllez Téllez, I., Villagrán, R. R. (2026). *The Smith normal form of Laplacian matrices of simplicial annuli and high dimensional trees*. arXiv:2607.23506. | preprint | Q3 | **B** | Resumen y reseña zbMATH: estudia la SNF de matrices laplacianas de complejos simpliciales, con relaciones con grupos de sandpile de grafos de adyacencia y cálculo para anillos simpliciales y `k`-árboles. No trata 4-politopos ni el 600-cell; es precedente parcial de SNF de Laplacianos de dimensión alta. |
| B04 | Braun, B., Park, A. (2026). *Smith normal forms of graphical Hermite simplices*. Electronic Journal of Linear Algebra. DOI 10.13001/ela.2026.10075; arXiv:2511.03822. | artículo | Q3 | **B** | Resumen zbMATH: introduce simplices gráficos de Hermite y estudia la SNF de sus matrices de vértices (estructura del cokernel) como perturbación de un simplex rectangular. No es 4-politopo regular ni 600-cell; precedente parcial de SNF de matrices simpliciales. |
| B05 | Lorenzini, D. (2008). *Smith normal form and Laplacians*. Journal of Combinatorial Theory, Series B. DOI 10.1016/j.jctb.2008.02.002. | artículo | Q3 | **B** | Título y metadatos zbMATH/Crossref: SNF y Laplacianos (contexto de grupos críticos de grafos). No es el Laplaciano de un 4-politopo ni del 600-cell; precedente parcial del componente Laplaciano/SNF. |
| B06 | Stanley, R. P. (2016). *Smith normal form in combinatorics*. JCTA. DOI 10.1016/j.jcta.2016.06.013; arXiv:1602.00166. | artículo de survey | Q1, Q3 | **B** | Resumen arXiv: survey de aspectos combinatorios de la SNF y formas diagonales; incluye propiedades algebraicas, grupos críticos de grafos, matrices enteras aleatorias y la matriz de Varchenko de un arreglo de hiperplanos. No es un prefiltro modular ni un benchmark exacto vs SVD. |
| B07 | Havas, G., Holt, D. F., Rees, S. (1993). *Recognizing badly presented Z-modules*. DOI 10.1016/0024-3795(93)90241-F; arXiv:math/9406205. | artículo | Q1, Q2 | **B** | Resumen arXiv y reseña zbMATH: algoritmos de SNF para módulos mal presentados; técnicas congruenciales/modulares, pivoteo, Gauss–Jordan, reducción de base; resultados empíricos. Precedente parcial de usar cálculo modular para acelerar la SNF; no es el prefiltro de rango con primos fijos, salida temprana y certificado determinista de H1+H2. |
| B08 | Storjohann, A. (2009). *Integer matrix rank certification*. ISSAC 2009. DOI 10.1145/1576702.1576748. | artículo de congreso | Q1 | **B** | Resumen zbMATH: algoritmo para certificar que el complemento de Schur de un bloque principal es cero en `O~(n^ω log ||M||)` operaciones de bit, certificando rango de una matriz entera. Precedente parcial de certificación de rango entero; no incluye `Z[φ]`, prefiltro `(11,2,3)` ni benchmark G1–G5. |
| B09 | Saunders, B. D., Storjohann, A., Villard, G. (2004). *Matrix rank certification*. Electronic Journal of Linear Algebra. DOI 10.13001/1081-3810.1118. | artículo | Q1 | **B** | Reseña zbMATH: algoritmos aleatorizados que determinan el rango sobre un campo de característica 0 con operador de conjugación, siempre correctos y rápidos con alta probabilidad; usan polinomio mínimo (Wiedemann) y Lanczos. Precedente parcial de certificación de rango; no es aritmética entera/`Z[φ]` ni determinista. |
| B10 | Dumas, J.-G., Kaltofen, E. (2014). *Essentially optimal interactive certificates in linear algebra*. arXiv:1401.4567. | preprint | Q1 | **B** | Resumen arXiv: certificados interactivos de coste casi óptimo para semidefinición, forma de Frobenius, polinomios característico/mínimo y rango de matrices dispersas o estructuradas sobre un campo abstracto; verificación Monte Carlo. Precedente parcial de certificados de rango; no es el pipeline determinista H1+H2 ni su banco. |
| B11 | The FLINT team (2026). Documentación FLINT 3.7.0-dev: `fmpz_mat_rank`, `fmpz_mat_rank_certify_lu_mod_p`, `fmpz_mat_hnf`. | documentación/software | Q1, Q2 | **B** | `fmpz_mat_rank` devuelve el rango exacto sobre `Q` (eliminación entera, `fflu` para matrices pequeñas, RREF multimodular para mayores); `fmpz_mat_rank_certify_lu_mod_p` devuelve 1 si el rango sobre `Q` queda certificado igual a `rank` dada la estructura de escalonamiento módulo un primo, y 0 si falla. Precedente parcial fuerte de rango exacto y certificación modular en enteros; no es `Z[φ]`, no es la CLI/certificado de este repo ni el benchmark. |
| B12 | SageMath (2026). Documentación `matrix_integer_dense`: `rank(algorithm='modp')`, `smith_form()`, `elementary_divisors()`, `det(algorithm='padic')`. | documentación/software | Q1, Q2 | **B** | `rank(algorithm='modp')` (por defecto): «first check if the matrix has maximum possible rank by working modulo one random prime. If not, call LinBox's rank function.» `smith_form()` y `elementary_divisors()` (más rápido) existen; `det(algorithm='padic')` usa algoritmo `p`-ádico/multimodular. Precedente parcial de prefiltro modular de rango con fallback y de SNF en software; usa primo aleatorio y no implementa `Z[φ]` ni la regla G1–G5. |
| C01 | Zunzunegui, D. (2026). *Combinatorial Hodge Laplacians of the 600-cell: computational dataset*. Zenodo. DOI 10.5281/zenodo.22020928 (concepto 10.5281/zenodo.22020927). | dataset | Q3 | **C** | Metadatos: 30 arreglos NumPy con coordenadas, incidencia, operadores frontera, cuatro Laplacianos de Hodge, operador de Dirac 2640×2640, tablas de `2I`, factorizaciones de pseudodeterminantes y bloques de Galois de `Δ1, Δ2, Δ3`. Datos de contexto; no reclama SNF de rango certificado ni benchmark. |
| C02 | Denney, T., Hooker, D., Johnson, D., Robinson, T., Butler, M. (2019). *The Geometry of `H_4` Polytopes*. arXiv:1912.06156. | preprint | Q3 | **C** | Resumen: geometría de 24-celdas inscritas en el 600-cell y relación con `E_8`; contexto geométrico, sin SNF/grupo crítico/torsión de rigidez. |
| C03 | Damle, A., Glas, S., Townsend, A., Yu, A. (2024). *How to reveal the rank of a matrix?*. arXiv:2405.04330. | preprint | Q4 | **C** | Resumen: algoritmos rank-revealers numéricos (QR con pivoteo, eliminación gaussiana con pivoteo de volumen); contexto de rango numérico; no compara con SNF exacta ni usa regla binaria preregistrada. |

**Negativos registrados (no inexistencia):**

- No se encontró en las fuentes consultadas hasta el 2026-12-30 un
  grupo crítico ni la torsión de la matriz de rigidez del 600-cell o del
  120-cell (T2, T6, T8; arXiv, zbMATH, búsqueda web general).
- No se encontró un benchmark preregistrado head-to-head SVD `float64`
  vs SNF exacta vs prefiltro modular con regla binaria G1–G5 (T7, arXiv y
  búsqueda web general).
- No se encontró un prefiltro modular exacto con primos `(11,2,3)`,
  `Z/11^2`, raíces en `F_11[φ]` y `F_p[φ]` sobre `F_{p^2}` seguido de
  fallback a SNF exacta en `Z` y `Z[φ]` con certificado determinista
  (T3, T4; fuentes consultadas). Sí existen sus componentes por separado
  (B07–B12 y B01).

## 5. Decisión y efecto sobre la presentación

### 5.1 Escenario aplicado

Se aplica el escenario **«B parcial en componentes»** de la sección 7 de
`H0_ESQUELETO.md`, junto con la fila **«SNF en `Z[φ]` ya publicado»**:

- La SNF, la SNF en anillos euclídeos/PID, el rango modular, la
  certificación de rango, `Z[φ]` y la SNF de Laplacianos/rigidez de
  4-politopos tienen antecedentes públicos (B01–B12). **No** se presentan
  como nuevos.
- La combinación concreta de H1+H2 (prefiltro exacto de rango con
  certificado determinista + fallback SNF general + banco de 29 casos +
  regla G1–G5 + resultado negativo explícito de `float64` en `Z12`) no
  tiene precedente A localizado en las fuentes consultadas; se presenta
  como **síntesis de ingeniería verificable y evaluación reproducible**,
  no como «algoritmo nuevo» ni «novedad mundial».
- B01 (misma línea) se cita en primer lugar para la SNF en `Z[φ]` de la
  rigidez y los valores 600/120; el paquete actual aporta el certificado
  exacto de rango, el prefiltro modular, la CLI y el benchmark
  reproducible, y extiende el fallback general en `Z[φ]` a primos de
  torsión arbitrarios. No hay discrepancia con B01: la parte 5-ádica de
  `rig_600_base` (`vpi=[469,1]`) y `rig_600_trunc` (`vpi=[506,2]`) es
  coherente con `1^469, pi` y `1^506, pi, pi` publicados allí.
- B02 se cita como trabajo paralelo de aritmética exacta en el 600-cell;
  no se le atribuye SNF ni certificación de rango, porque su texto no los
  contiene. No se observa discrepancia numérica con nuestro certificado,
  ya que sus invariantes son distintos (rigidez/paridad y bloques de
  Galois, no los rangos ni perfiles de H1/H2).
- Las citas de B01–B12 y C01–C03 se harán solo por lo leído
  (metadatos, resúmenes, reseñas o documentación citada arriba), sin
  afirmar que un trabajo hace algo que no figura en la evidencia.

### 5.2 Cambios concretos de presentación

- `README.md`: se sustituye «no se ha ejecutado búsqueda de prior art
  (H0)» por el estado real (H0 ejecutado con limitaciones) y se añade una
  sección de antecedentes H0 con la decisión B parcial; se actualiza la
  estructura y el estado de publicación.
- `RESULTADO_H1_H2.md`: se añade la sección H0 con el escenario B
  parcial, los antecedentes y las limitaciones; se actualiza la frase que
  decía que H0 no se había ejecutado; el veredicto Go y las cifras
  medidas no cambian.
- `NOTICE.md`: H0 pasa de «protocolo no ejecutado» a «ejecutado con
  limitaciones, ver `H0_REGISTRO.md`»; se mantiene la procedencia y se
  añade la aclaración de que la SNF en `Z[φ]` y los valores 600/120 ya
  estaban publicados en el release previo de la línea.
- `H0_ESQUELETO.md`: se añade una nota de estado al inicio que remite a
  este registro; el protocolo fijado se conserva sin reescribirlo.
- `verificar.py`: incluye `H0_REGISTRO.md` en el escaneo de artefactos y
  comprueba de forma determinista la presencia de los identificadores
  estables de los antecedentes y del escenario de decisión.
- `SHA256SUMS.txt`: se regenera el manifiesto tras los cambios.

### 5.3 Lo que no se hace

- No se hace push, release, depósito ni DOI nuevo: requieren autorización
  explícita separada del usuario.
- No se afirma novedad mundial, prioridad ni ausencia de precedentes; la
  conclusión negativa se acota a las fuentes consultadas y a la fecha
  2026-12-30.
- No se abren H3, H4 ni H5, ni P3/P4/P7/P8; no se tocan los perímetros
  sellados ni el árbol MIT padre.
- Si en el futuro se desea una afirmación de novedad más fuerte, deben
  completarse las fuentes bloqueadas (Google Scholar, Semantic Scholar,
  DBLP, MathSciNet, Crossref) y el rastreo de citas hacia delante.
