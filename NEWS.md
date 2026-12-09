# mascarade 0.4.4
* `fancyMask()` plot limits now cover all plotted data, not only the mask, so masking a subset of clusters no longer clips the remaining points (#13).
* Fixed a cluster outline going missing when the inward shape `expand` split it at a thin neck: all pieces are now drawn, and the label attaches to the largest one.

# mascarade 0.4.0
* Brand new label placement algorithm.
* `geom_mark_shape()` `label.minwidth` now defaults to `0` (shrink-to-fit labels).

# mascarade 0.3.5
* bug fixes

# mascarade 0.3.4
* bug fixes

# mascarade 0.3.3
* option in fancyMask to label only the largest part of a cluster (default)
* bug fixes

# mascarade 0.3.1
* bug fixes

# mascarade 0.3.1
* fancyMask support setting colors manually or to inherit from the main layer.

# mascarade 0.3.0

* Significant performance improvements
* Introduced `generateMaskSeurat()` and `fancyMask()` helper functions.

# mascarade 0.2.0

* Major rewrite of generateMask function, with a change of interface
