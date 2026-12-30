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
- **Alcance:** solo H1 (certificación exacta como producto) y H2
  (descomposición/filtro por perfil de Smith como algoritmo). No incluye
  la ejecución de H0 (prior art): `H0_ESQUELETO.md` es solo un protocolo
  propuesto, no ejecutado. Tampoco incluye H3 (códigos topológicos), H4
  ni H5.

No se publican rutas locales en los artefactos ni resultados sin
certificado reproducible.
