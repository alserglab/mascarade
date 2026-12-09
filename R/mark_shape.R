# TODO: remove when https://github.com/thomasp85/ggforce/pull/343 is merged

#' Annotate areas with polygonal shapes
#'
#' This geom lets you annotate sets of points via polygonal shapes.
#' Unlike other `ggforce::geom_mark_*` functions, `geom_mark_shape` should be explicitly
#' provided with the shape coordinates. As in `ggforce::geom_shape`, the polygon can be
#' expanded/contracted and corners can be rounded, which is controlled by `expand` and
#' `radius` parameters.
#'
#' @details
#' `con.type` selects how each label is connected to its cluster:
#' - `"ledge"` — leader from the box corner facing the cluster, plus a short horizontal ledge
#'   along the box edge at the leader's start (the default).
#' - `"line"` — leader from the box corner or edge-midpoint facing the cluster, with no ledge.
#' - `"box"` — placed as for `"line"`, and additionally outlines the label's bounding box.
#' - `"none"` — no connector is drawn; the label is still placed as for `"line"`.
#'
#' @inheritSection ggforce::geom_mark_circle Annotation
#' @inheritSection ggforce::geom_mark_circle Filtering
#' @section Aesthetics:
#' `geom_mark_shape` understand the following aesthetics (required aesthetics are
#' in bold):
#'
#' - **x**
#' - **y**
#' - filter
#' - label
#' - description
#' - color
#' - fill
#' - group
#' - size
#' - linetype
#' - alpha
#'
#' @inheritParams ggforce::geom_mark_circle
#' @param con.type Leader / label-mark style: one of `"ledge"`, `"line"`, `"box"`, or
#'   `"none"` (see Details). Default `"ledge"`.
#' @param label.width Soft target width for wrapping the label (and description). A grid
#'   unit (e.g. `unit(30, "mm")`). The text is balanced across lines so line widths are
#'   even and close to this width, avoiding a short dangling line; a line may slightly
#'   exceed it to prevent an orphan, and an over-long single word is never broken. It is a
#'   soft cap: the box shrinks to fit the wrapped text (never forced to this exact width).
#'   `NULL` (default) leaves the label unwrapped.
#' @param label.buffer Polygon padding: cluster polygons are dilated by this distance and
#'   labels are kept out of the dilated zone, leaving a gap between each label and its
#'   cluster outline. A grid unit; `unit(0, "mm")` disables it. Default `unit(10, 'mm')`.
#' @param label.hardpad Hard box clearance: each label box is grown by this padding for *all*
#'   placement decisions (seed slots, label-label and label-leader conflict tests, and the
#'   polish), so labels keep at least this gap from each other. A grid unit. Defaults to
#'   `unit(0, 'pt')` -- the label margin usually gives enough separation; raise it mainly for
#'   `con.type = 'box'`, where the drawn box outlines would otherwise touch.
#' @param label.softpad Soft box spacing the polish step *additionally* aims for, on top of
#'   `label.hardpad` (it does not tighten the hard conflict tests). A grid unit. Default
#'   `unit(6, 'pt')`.
#' @param simp_ratio Fraction of the polygon bounding-box area used to simplify
#'   cluster polygons before label placement (removes small inward vertices; the
#'   simplified polygon encloses the original, so labels never overlap the real shape).
#'   Speeds up placement geometry. Larger values simplify more; `0` disables.
#'   Default `0.001`.
#' @return A ggplot2 layer (`ggplot2::layer`) that adds polygonal shape annotations to a plot.
#'
#' @family mark geoms
#' @name geom_mark_shape
#' @rdname geom_mark_shape
#'
#' @examples
#' library(ggplot2)
#' shape1 <- data.frame(
#'     x = c(0, 3, 3, 2, 2, 1, 1, 0),
#'     y = c(0, 0, 3, 3, 1, 1, 3, 3),
#'     label = "U-shape",
#'     description = "two prongs on a base"
#' )
#' shape2 <- data.frame(
#'     x = c(0, 3, 3, 0)+4,
#'     y = c(0, 0, 3, 3),
#'     label = "square",
#'     description = "four equal sides"
#' )
#' shape3 <- data.frame(
#'     x = c(0, 1.5, 3, 1.5)+8,
#'     y = c(1.5, 0, 1.5, 3),
#'     label = "diamond",
#'     description = "a square on its corner"
#' )
#' shapes <- rbind(shape1, shape2, shape3)
#'
#' # Label only
#' ggplot(shapes, aes(x=x, y=y, label=label, color=label, fill=label)) +
#'     geom_mark_shape() +
#'     ylim(0, 5)
#'
#' # Label with a secondary description line
#' ggplot(shapes, aes(x=x, y=y, label=label, description=description,
#'                    color=label, fill=label)) +
#'     geom_mark_shape() +
#'     ylim(0, 5)
#'
#'
NULL

#' @rdname geom_mark_shape
#' @export
#' @importFrom ggplot2 margin layer
geom_mark_shape <- function(mapping = NULL, data = NULL, stat = 'identity',
                           position = 'identity', expand = 0,
                           radius = 0,
                           label.margin = margin(2, 2, 2, 2, 'mm'),
                           label.width = NULL,
                           label.minwidth = 0,
                           label.hjust = 0, label.fontsize = 12,
                           label.family = '', label.lineheight = 1,
                           label.fontface = c('bold', 'plain'),
                           label.fill = 'white', label.colour = 'black',
                           label.buffer = unit(10, 'mm'),
                           label.hardpad = unit(0, 'pt'), label.softpad = unit(6, 'pt'),
                           con.colour = 'black',
                           con.size = 0.5, con.type = 'ledge', con.linetype = 1,
                           con.border = 'one', con.cap = unit(3, 'mm'),
                           con.arrow = NULL, simp_ratio = 0.001, ..., na.rm = FALSE,
                           show.legend = NA, inherit.aes = TRUE) {
  con.type <- match.arg(con.type, c('ledge', 'line', 'box', 'none'))
  layer(
    data = data,
    mapping = mapping,
    stat = stat,
    geom = GeomMarkShape,
    position = position,
    show.legend = show.legend,
    inherit.aes = inherit.aes,
    params = list(
      na.rm = na.rm,
      expand = expand,
      radius = radius,
      label.margin = label.margin,
      label.width = label.width,
      label.minwidth = label.minwidth,
      label.fontsize = label.fontsize,
      label.family = label.family,
      label.lineheight = label.lineheight,
      label.fontface = label.fontface,
      label.hjust = label.hjust,
      label.fill = label.fill,
      label.colour = label.colour,
      label.buffer = label.buffer,
      label.hardpad = label.hardpad,
      label.softpad = label.softpad,
      con.colour = con.colour,
      con.size = con.size,
      con.type = con.type,
      con.linetype = con.linetype,
      con.border = con.border,
      con.cap = con.cap,
      con.arrow = con.arrow,
      simp_ratio = simp_ratio,
      ...
    )
  )
}


######
# The code below is a slightly modified version of mark_hull.R from ggforce packge
######

#' @importFrom ggplot2 zeroGrob .pt
GeomMarkShape <- ggplot2::ggproto(
    'GeomMarkShape', ggplot2::GeomPolygon,
    # GeomPolygon keeps NA rows; drop vertices removed by the scale limits instead, as most
    # geoms do, so the outline is drawn from the remaining ones.
    handle_na = function(self, data, params) {
        ggplot2::remove_missing(data, params$na.rm, c("x", "y"), "geom_mark_shape")
    },
    draw_panel = function(self, data, panel_params, coord, expand = unit(5, 'mm'),
                          radius = unit(2.5, 'mm'),
                          label.margin = margin(2, 2, 2, 2, 'mm'),
                          label.width = NULL,
                          label.minwidth = 0,
                          label.hjust = 0, label.buffer = unit(10, 'mm'),
                          label.hardpad = unit(0, 'pt'), label.softpad = unit(6, 'pt'),
                          label.fontsize = 12, label.family = '',
                          label.fontface = c('bold', 'plain'),
                          label.lineheight = 1,
                          label.fill = 'white', label.colour = 'black',
                          con.colour = 'black', con.size = 0.5, con.type = 'ledge',
                          con.linetype = 1, con.border = 'one',
                          con.cap = unit(3, "mm"), con.arrow = NULL,
                          simp_ratio = 0.001) {
        if (nrow(data) == 0) return(ggplot2::zeroGrob())

        coords <- coord$transform(data, panel_params)
        if (!is.integer(coords$group)) {
            coords$group <- match(coords$group, unique0(coords$group))
        }
        coords <- coords[order(coords$group), ]

        # For gpar(), there is one entry per polygon (not one entry per point).
        # We'll pull the first value from each group, and assume all these values
        # are the same within each group.
        first_idx <- !duplicated(coords$group)
        first_rows <- coords[first_idx, ]

        label <- NULL
        ghosts <- NULL
        hasText <- function(column) {
            !is.null(column) && !all(is.na(column))
        }
        if (hasText(coords$label) || hasText(coords$description)) {
            label <- first_rows
            is_ghost <- which(self$removed$PANEL == coords$PANEL[1])
            if (length(is_ghost) > 0) {
                ghosts <- self$removed[is_ghost, ]
                ghosts <- coord$transform(ghosts, panel_params)
                ghosts <- list(x = ghosts$x, y = ghosts$y)
            }
        }

        gp <- gpar(
            col = first_rows$colour,
            fill = ggplot2::fill_alpha(first_rows$fill, first_rows$alpha),
            lwd = (first_rows$linewidth %||% first_rows$size) * .pt,
            lty = first_rows$linetype,
            fontsize = (first_rows$size %||% 4.217518) * .pt
        )

        shapeEncGrob(coords$x, coords$y,
                     default.units = 'native',
                     id = coords$group, expand = expand, radius = radius,
                     label = label, ghosts = ghosts,
                     simp_ratio = simp_ratio,
                     mark.gp = gp,
                     label.gp = inherit_gp(
                         col = label.colour[1],
                         fill = label.fill,
                         fontface = label.fontface[1],
                         fontfamily = label.family[1],
                         fontsize = label.fontsize[1],
                         lineheight = label.lineheight[1],
                         gp = gp
                     ),
                     desc.gp = inherit_gp(
                         col = rep_len(label.colour, 2)[2],
                         fontface = rep_len(label.fontface, 2)[2],
                         fontfamily = rep_len(label.family, 2)[2],
                         fontsize = rep_len(label.fontsize, 2)[2],
                         lineheight = rep_len(label.lineheight, 2)[2],
                         gp = gp
                     ),
                     con.gp = inherit_gp(
                         col = con.colour,
                         fill = con.colour,
                         lwd = if (is.numeric(con.size)) con.size * .pt else con.size,
                         lty = con.linetype,
                         gp = gp
                     ),
                     label.margin = label.margin,
                     label.width = label.width,
                     label.minwidth = label.minwidth,
                     label.hjust = label.hjust,
                     label.buffer = label.buffer,
                     label.hardpad = label.hardpad,
                     label.softpad = label.softpad,
                     con.type = con.type,
                     con.border = con.border,
                     con.cap = con.cap,
                     con.arrow = con.arrow
        )
    },
    default_aes = ggplot2::aes(
        colour = "black",
        fill = NA,
        linewidth = 0.5,
        linetype = 1,
        alpha = NA,
        label = NA,
        description = NA
    )
)

# Helpers -----------------------------------------------------------------

#' @import ggforce
#' @importFrom grid gpar grobWidth grobHeight gTree
shapeEncGrob <- function(x = c(0, 0.5, 1, 0.5), y = c(0.5, 1, 0.5, 0), id = NULL,
                        id.lengths = NULL, expand = 0, radius = 0,
                        label = NULL, ghosts = NULL, default.units = 'npc',
                        name = NULL, mark.gp = gpar(), label.gp = gpar(),
                        desc.gp = gpar(), con.gp = gpar(), label.margin = margin(),
                        label.width = NULL,
                        label.minwidth = 0,
                        label.hjust = 0, label.buffer = unit(10, 'mm'),
                        label.hardpad = unit(0, 'pt'), label.softpad = unit(6, 'pt'),
                        con.type = 'ledge', con.border = 'one',
                        con.cap = unit(3, "mm"), con.arrow = NULL, vp = NULL,
                        simp_ratio = 0.001) {
    # Holds the polygons and their graphical parameters; makeContent.shape_enc() applies
    # `expand` and `radius` and builds the grob that is actually drawn.
    mark <- grid::polygonGrob(
        x = x, y = y, id = id, id.lengths = id.lengths,
        default.units = default.units, name = name, gp = mark.gp, vp = vp
    )
    if (!is.unit(expand)) {
        expand <- unit(expand, default.units)
    }
    if (!is.unit(radius)) {
        radius <- unit(radius, default.units)
    }
    if (!is.null(label)) {
        label <- lapply(seq_len(nrow(label)), function(i) {
            if (is.na(label$label[i] %||% NA) && is.na(label$description[i] %||% NA)) return(zeroGrob())
            grob <- labelboxGrob(
                label$label[i], 0, 0, label$description[i],
                gp = subset_gp(label.gp, i),
                desc.gp = subset_gp(desc.gp, i),
                pad = label.margin,
                width = label.width,
                min.width = label.minwidth, hjust = label.hjust
            )
            if (con.border == 'all') {
                con.gp <- subset_gp(con.gp, i)
                grob$children[[1]]$gp$col <- con.gp$col
                grob$children[[1]]$gp$lwd <- con.gp$lwd
                grob$children[[1]]$gp$lty <- con.gp$lty
            }
            grob
        })
        labeldim <- lapply(label, function(l) {
            c(
                convertWidth(grobWidth(l), 'mm', TRUE),
                convertHeight(grobHeight(l), 'mm', TRUE)
            )
        })
        ghosts <- lapply(ghosts, unit, default.units)
    } else {
        labeldim <- NULL
    }
    gTree(
        mark = mark, expand = expand, radius = radius, label = label, labeldim = labeldim,
        buffer = label.buffer, hardpad = label.hardpad, softpad = label.softpad,
        ghosts = ghosts, con.gp = con.gp, con.type = con.type,
        con.cap = as_mm(con.cap, default.units), con.border = con.border,
        con.arrow = con.arrow,
        simp_ratio = simp_ratio, name = name,
        vp = vp, cl = 'shape_enc'
    )
}
#' @importFrom grid convertX convertY unit makeContent setChildren gList
#' @importFrom vctrs vec_rbind
#' @export
makeContent.shape_enc <- function(x) {
    mark <- x$mark
    x_new <- convertX(mark$x, 'mm', TRUE)
    x_new <- split(x_new, mark$id)
    y_new <- convertY(mark$y, 'mm', TRUE)
    y_new <- split(y_new, mark$id)
    polygons <- Map(function(xx, yy, type) {
        mat <- unique0(cbind(xx, yy))
        # LEGACY (inherited from ggforce's mark_hull): collapse a degenerate part to its
        # extreme points -- a single vertex / two points, an all-vertical column, or a collinear
        # run. These reduced (< 3-point / zero-area) parts are then dropped downstream by
        # degeneratePolygon() in the label branch, so this normalization is largely redundant now;
        # kept because it also feeds the drawn `mark` and predates the degeneracy drop.
        if (nrow(mat) <= 2) {
            return(mat)
        }
        if (length(unique0(xx)) == 1) {
            return(mat[c(which.min(mat[, 2]), which.max(mat[, 2])), ])
        }
        if (length(unique0((yy[-1] - yy[1]) / (xx[-1] - xx[1]))) == 1) {
            return(mat[c(which.min(mat[, 1]), which.max(mat[, 1])), ])
        }

        unname(mat)

    }, xx = x_new, yy = y_new)
    # ensure that all polygons have the same set of column names
    polygons <- lapply(polygons, function(x) {
        colnames(x) <- c("x", "y")
        return(x)
    })
    expand <- convertWidth(x$expand, 'mm', TRUE)
    radius <- convertWidth(x$radius, 'mm', TRUE)
    pieces <- lapply(polygons, function(polygon) {
        offsetPolygon(list(x = polygon[, 1], y = polygon[, 2]), expand, radius)
    })
    if (is.null(x$label)) {
        return(setChildren(x, gList(markPiecesGrob(mark, pieces, seq_along(pieces)))))
    }
    # A negative expand can split a polygon at a thin neck: every piece is drawn, but label
    # placement needs one ring per polygon, so it uses the largest piece.
    surviving <- which(lengths(pieces) > 0)
    polygons <- lapply(pieces[surviving], largestRing)

    # A single keep-set covers both reasons a polygon leaves the drawing:
    #   1. It contracts to nothing under a negative expand (no pieces) -- reflected in
    #      `surviving`.
    #   2. A polygon collapsed to a point, line, or zero-area sliver (degeneratePolygon()) that
    #      the pole / box-fit solvers cannot use. generateMask() never emits these, but a real
    #      cluster can collapse this way after axis-limit cropping or a negative expand.
    # Drop such clusters entirely (no outline, no label) and warn, pruning every
    # positionally-indexed structure through the one keep-set so colours stay aligned.
    is_degenerate <- vapply(polygons, degeneratePolygon, logical(1))
    keep_local <- which(!is_degenerate)
    keep_ids   <- surviving[keep_local]
    if (any(is_degenerate)) {
        n_bad <- sum(is_degenerate)
        cli::cli_warn(c(
            "!" = paste("{n_bad} cluster{?s} collapsed to a point, line, or zero-area",
                        "shape and {cli::qty(n_bad)}{?was/were} dropped."),
            "i" = "This usually means a cluster was cropped by the plot limits or `expand`."
        ))
    }
    mark <- markPiecesGrob(mark, pieces, keep_ids)
    if (length(keep_ids) == 0) {
        # Nothing placeable: draw only the (empty) mark, no labels.
        return(setChildren(x, gList(mark)))
    }
    if (length(keep_ids) < length(x$label)) {
        polygons   <- polygons[keep_local]
        x$label    <- x$label[keep_ids]
        x$labeldim <- x$labeldim[keep_ids]
        x$con.gp   <- subset_gp(x$con.gp, keep_ids)
    }
    labels <- my_make_label(
        labels = x$label, dims = x$labeldim, polygons = polygons,
        ghosts = x$ghosts, buffer = x$buffer, con_type = x$con.type,
        con_cap = x$con.cap, con_gp = x$con.gp, arrow = x$con.arrow,
        simp_ratio = x$simp_ratio, hardpad = x$hardpad, softpad = x$softpad
    )
    setChildren(x, rlang::inject(gList(!!!c(list(mark), labels))))
}

#' Expand or contract a polygon, keeping every resulting piece
#'
#' Applies the same offsets as ggforce's `shapeGrob()` (a mitred `expand - radius`, then a
#' rounded `radius`), but returns all pieces: ggforce keeps only the first one, so a polygon
#' split at a thin neck by a negative expand could lose most of its outline.
#'
#' @param polygon A polygon (`list(x, y)`) in mm.
#' @param expand,radius Offset distance and corner radius in mm.
#' @return A list of rings (`list(x, y)`); empty if the polygon contracts to nothing. A polygon
#'   with fewer than three vertices is returned unchanged.
#' @keywords internal
#' @noRd
offsetPolygon <- function(polygon, expand, radius) {
    if (length(polygon$x) < 3) {
        return(list(polygon))
    }
    pieces <- list(polygon)
    if (expand != radius) {
        pieces <- polyoffset(pieces, delta = expand - radius, jointype = "miter",
                             miterlim = 10)
    }
    if (radius != 0 && length(pieces) > 0) {
        pieces <- polyoffset(pieces, delta = radius, jointype = "round")
    }
    pieces
}

#' The ring with the largest area
#'
#' @param rings A non-empty list of rings (`list(x, y)`).
#' @return The ring with the largest absolute area.
#' @keywords internal
#' @noRd
largestRing <- function(rings) {
    rings[[which.max(vapply(rings, polygonArea, numeric(1)))]]
}

#' Polygon grob drawing every piece of the kept polygons
#'
#' Each piece is drawn as its own polygon, with the graphical parameters of the polygon it came
#' from.
#'
#' @param mark The mark grob, whose per-polygon `gp`, `name` and `vp` are reused.
#' @param pieces Per polygon, a list of rings (`list(x, y)`) in mm.
#' @param keep_ids Indices of the polygons to draw.
#' @return A `grid::polygonGrob()`.
#' @keywords internal
#' @noRd
markPiecesGrob <- function(mark, pieces, keep_ids) {
    keptPieces <- pieces[keep_ids]
    pieceOwner <- rep(keep_ids, lengths(keptPieces))
    rings <- unlist(keptPieces, recursive = FALSE)
    if (length(rings) == 0) {
        return(nullGrob(name = mark$name, vp = mark$vp))
    }
    ringLengths <- vapply(rings, function(ring) length(ring$x), integer(1))
    grid::polygonGrob(
        x = unlist(lapply(rings, `[[`, "x")),
        y = unlist(lapply(rings, `[[`, "y")),
        id = rep(seq_along(rings), ringLengths),
        default.units = "mm",
        gp = subset_gp(mark$gp, pieceOwner),
        name = mark$name,
        vp = mark$vp
    )
}
