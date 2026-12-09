# Changelog

## mascarade 0.4.4

- [`fancyMask()`](https://alserglab.github.io/mascarade/reference/fancyMask.md)
  plot limits now cover all plotted data, not only the mask, so masking
  a subset of clusters no longer clips the remaining points
  ([\#13](https://github.com/alserglab/mascarade/issues/13)).
- Fixed a cluster outline going missing when the inward shape `expand`
  split it at a thin neck: all pieces are now drawn, and the label
  attaches to the largest one.

## mascarade 0.4.0

- Brand new label placement algorithm.
- [`geom_mark_shape()`](https://alserglab.github.io/mascarade/reference/geom_mark_shape.md)
  `label.minwidth` now defaults to `0` (shrink-to-fit labels).

## mascarade 0.3.5

CRAN release: 2026-07-08

- bug fixes

## mascarade 0.3.4

CRAN release: 2026-04-14

- bug fixes

## mascarade 0.3.3

CRAN release: 2026-03-24

- option in fancyMask to label only the largest part of a cluster
  (default)
- bug fixes

## mascarade 0.3.1

CRAN release: 2026-02-13

- bug fixes

## mascarade 0.3.1

CRAN release: 2026-02-13

- fancyMask support setting colors manually or to inherit from the main
  layer.

## mascarade 0.3.0

CRAN release: 2026-01-12

- Significant performance improvements
- Introduced
  [`generateMaskSeurat()`](https://alserglab.github.io/mascarade/reference/generateMaskSeurat.md)
  and
  [`fancyMask()`](https://alserglab.github.io/mascarade/reference/fancyMask.md)
  helper functions.

## mascarade 0.2.0

- Major rewrite of generateMask function, with a change of interface
