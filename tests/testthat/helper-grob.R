#' Drawn outline rings of a plot's mask layer
#'
#' Forces the plot's grobs on a null device of the given size, so the mask's `makeContent()`
#' runs, and returns the rings of the first polygon grob drawn.
#'
#' @param plot A ggplot whose only polygon-drawing layer is the mask.
#' @param width,height Device size in inches.
#' @return A list of rings (`list(x, y)`) in mm, one per drawn polygon.
drawnMarkRings <- function(plot, width = 5, height = 4) {
  pdf(NULL, width = width, height = height)
  on.exit(dev.off())
  forced <- grid::grid.force(ggplot2::ggplotGrob(plot))
  findPolygons <- function(grob) {
    if (inherits(grob, "polygon")) {
      return(list(grob))
    }
    children <- if (is.null(grob$children)) grob$grobs else grob$children
    unlist(lapply(children, findPolygons), recursive = FALSE)
  }
  mark <- findPolygons(forced)[[1]]
  Map(function(x, y) list(x = x, y = y),
      split(as.numeric(mark$x), mark$id),
      split(as.numeric(mark$y), mark$id))
}

#' A dumbbell polygon and a reference square, for outline-splitting tests
#'
#' A big square (height 6) with a small square on top, joined by a neck thinner than a 1pt
#' inward offset, so a negative expand splits it in two; polyclip returns the small piece first.
#' The reference square (height 2) lies to the right of it.
#'
#' @return A data.frame with `x`, `y` and `group` (`"dumbbell"`, `"reference"`).
dumbbellShapes <- function() {
  neckX <- c(0.49, 0.51)
  dumbbell <- data.frame(
    x = c(-2, 3, 3, neckX[2], neckX[2], 1, 1, 0, 0, neckX[1], neckX[1], -2),
    y = c(-6, -6, -1.02, -1.02, -1, -1, 0, 0, -1, -1, -1.02, -1.02),
    group = "dumbbell"
  )
  reference <- data.frame(x = c(10, 12, 12, 10), y = c(-6, -6, -4, -4), group = "reference")
  rbind(dumbbell, reference)
}

#' Drawn height of the dumbbell relative to the reference square
#'
#' @param rings Drawn rings from `drawnMarkRings()` for a plot of `dumbbellShapes()`.
#' @return The ratio of drawn heights; about 3 when the whole dumbbell outline is drawn.
dumbbellHeightRatio <- function(rings) {
  referenceId <- which.max(vapply(rings, function(ring) mean(ring$x), numeric(1)))
  ringHeight <- function(ringList) {
    diff(range(unlist(lapply(ringList, `[[`, "y"))))
  }
  ringHeight(rings[-referenceId]) / ringHeight(rings[referenceId])
}
