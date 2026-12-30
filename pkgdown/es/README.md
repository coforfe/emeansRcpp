# emeansRcpp <img src="https://raw.githubusercontent.com/coforfe/emeansRcpp/main/man/figures/logo.png" align="right" height="190" alt="Logo de emeansRcpp" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/coforfe/emeansRcpp/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/coforfe/emeansRcpp/actions/workflows/R-CMD-check.yaml)
[![Licencia: MIT](https://img.shields.io/badge/licencia-MIT-1d6f9a.svg)](https://github.com/coforfe/emeansRcpp/blob/main/LICENSE.md)
<!-- badges: end -->

**k-means para muchos datos, en unas pocas pasadas.** emeansRcpp lleva a R *e-means*, el k-means por
lotes que publicó Meta FAIR en 2026
([Bessa et al.](https://doi.org/10.48550/arXiv.2611.09501)). Es un port a R, con motor en C++, de la
implementación de referencia incluida en [Faiss](https://github.com/facebookresearch/faiss).

- **Rápido.** Los centroides se mueven tras cada lote, no una vez por pasada; los problemas grandes necesitan pocas pasadas.
- **Conocido.** El resultado es un objeto `kmeans`: el código escrito para `kmeans()` sigue funcionando.
- **Completo.** Pasadas fraccionarias, similitud del coseno, submuestras y datos que no caben en memoria.
- **Comprobado.** Con los mismos números aleatorios da los mismos resultados que la referencia en Python.

<br clear="right" />

<p align="center">
<img src="https://raw.githubusercontent.com/coforfe/emeansRcpp/main/man/figures/README-hero-1.png" width="100%" alt="Izquierda: recorrido de seis centroides; k-means da pocos saltos largos y e-means muchos pasos cortos, y los dos acaban en el mismo sitio. Derecha: error según las pasadas; e-means baja del error de k-means con 25 pasadas en unas pocas" />
</p>

[Read this page in English](https://github.com/coforfe/emeansRcpp#readme)

## Instalación

```r
# Desde CRAN, cuando esté disponible allí
install.packages("emeansRcpp")

# Desde GitHub
# install.packages("remotes")
remotes::install_github("coforfe/emeansRcpp", build_vignettes = TRUE)
```

El paquete contiene código C++ y necesita un compilador:
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) en Windows o las herramientas de línea de
comandos de Xcode en macOS. Para generar la guía hacen falta también los paquetes sugeridos; sin
`build_vignettes = TRUE` la instalación es más ligera.

## Un primer ejemplo

Se dan los datos, el número de grupos y el número de pasadas. El tamaño del lote y el paso se eligen
solos:

```r
library(emeansRcpp)

set.seed(1)
centers <- rbind(c(-6, -4), c(-5, 5), c(0, 0), c(5, 6), c(6, -5), c(1, -8))
x <- centers[sample.int(6, 3000, replace = TRUE), ] + matrix(rnorm(6000, sd = 1.2), ncol = 2)

set.seed(11)
fit <- emeans(x, k = 6, nepochs = 3)
fit$size                                                  # tamaño de cada grupo
fit$betweenss / fit$totss                                 # variabilidad explicada por los grupos
predict(fit, rbind(c(5, 5), c(0, -8)), distance = TRUE)   # grupo y distancia de filas nuevas
```

## Conviene saber

- **Compensa en problemas grandes.** Con pocas filas, o en dos dimensiones, basta `kmeans()`, que es más sencillo.
- **Tiene mínimos locales, como k-means.** Ayuda empezar con `kmeanspp_init()`, o probar varias
  semillas y quedarse con el ajuste de menor `tot.withinss`.
- **Con valores atípicos muy lejanos**, funciona mejor
  `emeans(x, k, init = kmeanspp_init(x, k), unused_threshold = 0)`.
- **El número de grupos lo eliges tú**, y conviene escalar las columnas si tienen unidades distintas.
- **No incluye** GPU ni almacenamiento en precisión simple.

## La guía

`vignette("emeansRcpp")` abre la guía, en inglés, con dos pestañas: cómo usar el paquete, paso a paso,
y la comparación con la implementación de referencia en Python
([código fuente](https://github.com/coforfe/emeansRcpp/blob/main/vignettes/emeansRcpp.Rmd)).

Preguntas y errores: [abre una incidencia](https://github.com/coforfe/emeansRcpp/issues).

## Créditos

emeansRcpp está escrito por Carlos Ortega. Es un port independiente, sin relación con Meta ni con los
autores de e-means, cuya implementación de referencia tiene licencia MIT
([detalles](https://github.com/coforfe/emeansRcpp/blob/main/inst/COPYRIGHTS)). Si usas el método, cita
su artículo: Bessa et al. (2026), *e-means: outperforming k-means (in one-tenth the epochs)*,
[doi:10.48550/arXiv.2611.09501](https://doi.org/10.48550/arXiv.2611.09501).

MIT © Carlos Ortega y Meta Platforms, Inc. and affiliates.
