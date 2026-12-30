# Procedencia y licencia

Este repositorio aislado `cruce_puentes_h1h2` contiene el preregistro y el
benchmark del experimento H1+H2 (certificación exacta de rango frente a SVD
`float64` y SNF exacta).

- **Código:** GPL-3.0-or-later (ver `LICENSE`).
- **Documentación y textos:** CC-BY-4.0 (ver `LICENSE-CC-BY-4.0.txt`).
- **Origen:** funciones exactas adaptadas de la línea `cruce_puentes`
  (commit `86352babfad49d0d5706c4e183f575fe621b567b`, P6) y del release
  v1.1.0 (`10.5281/zenodo.25721713`). Los módulos nuevos de este repositorio
  son autónomos y no escriben en el árbol MIT padre ni en los perímetros
  sellados.
- **Autor de la línea:** Alexis Roman (según `CITATION.cff` del release
  v1.1.0).
- **Alcance:** H1 (certificación exacta como producto), H2
  (descomposición/filtro por perfil de Smith como algoritmo) y H0 (prior
  art) ejecutado el 2026-12-30 con las fuentes y limitaciones declaradas
  en `H0_REGISTRO.md`; `H0_ESQUELETO.md` conserva el protocolo fijado.
  No incluye H3 (códigos topológicos), H4 ni H5.
- **Antecedentes H0:** la búsqueda encontró precedentes parciales para los
  componentes (entre ellos la SNF en `Z[φ]` y los valores 600/120 del
  release previo v1.1.0, `10.5281/zenodo.25721713`); no se encontró
  precedente directo del pipeline completo en las fuentes consultadas
  hasta el 2026-12-30. El paquete se presenta como síntesis verificable y
  evaluación reproducible, no como novedad mundial.

- **Publicación v1.0.0:** el paquete se depositó como registro
  independiente en Zenodo, DOI `10.5281/zenodo.25800244`
  (`https://doi.org/10.5281/zenodo.25800244`), y en el repositorio
  público `https://github.com/alexisromtz-lab/cruce_puentes_h1h2` (tag
  `v1.0.0`). Está relacionado con el release previo de la línea
  (`10.5281/zenodo.25721713`) y no es una nueva versión del concepto
  `25540889`. Ver `PUBLICACION_v1.0.0.md`.
- **Publicación v1.1.0:** versión nueva del mismo concepto Zenodo
  `10.5281/zenodo.25800243`, con DOI de versión `10.5281/zenodo.25803608`
  (`https://doi.org/10.5281/zenodo.25803608`) y tag `v1.1.0`. Aplica la
  enmienda `PREREGISTRO_v1.1.0.md` sin reescribir el veredicto ni las
  cifras de v1.0.0; el depósito v1.0.0 no se muta. Ver
  `PUBLICACION_v1.1.0.md`.
- **Publicación v1.2.0:** versión nueva del mismo concepto Zenodo
  `10.5281/zenodo.25800243`, con DOI de versión `10.5281/zenodo.25808315`
  (`https://doi.org/10.5281/zenodo.25808315`) y tag `v1.2.0`. Aplica la
  enmienda `PREREGISTRO_v1.2.0.md` sin reescribir el veredicto ni las
  cifras de v1.0.0 ni de v1.1.0; los depósitos v1.0.0 y v1.1.0 no se
  mutan. Ver `PUBLICACION_v1.2.0.md`.

No se publican rutas locales en los artefactos ni resultados sin
certificado reproducible.
