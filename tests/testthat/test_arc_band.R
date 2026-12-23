library(testthat)
library(gTrack)
library(GenomicRanges)

context("arc_band")

## synthetic graph: five segments, one deletion-like, one duplication-like and one long junction, a loose end, REF connectors
toy = function(scale = 1, name = "a", ...)
{
  gr = GRanges("1", IRanges(c(1, 2001, 4001, 6001, 8001, 3990), c(2000, 4000, 6000, 8000, 10000, 4000)), strand = "+",
               y = c(2, 40, 3, 150, 2, 0), loose = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE))
  ed = data.frame(from = c(1, 2, 3, 4, 2, 4, 5, 2), to = c(2, 3, 4, 5, 4, 2, 1, 6), type = c(rep("REF", 4), rep("ALT", 3), "loose"),
                  cn = c(2, 2, 2, 2, 1, 100, 25, 3) * scale, lwd = 1, not.flat = c(rep(FALSE, 4), rep(TRUE, 3), FALSE),
                  col = c(rep("grey70", 4), "#2166AC", "#E08214", "#1B7837", "blue"), stringsAsFactors = FALSE)
  gTrack(gr, y.field = "y", edges = ed, name = name, height = 10, y0 = 0, y1 = 150, ...)
}
sty = function(...) pub_style(arc.style = "bell", arc.strand = TRUE, ...)
W = GRanges("1", IRanges(1, 10000))
draw = function(gt, win = W, ..., probe = NULL)
{
  f = tempfile(fileext = ".pdf"); pdf(f, 7, 6); on.exit(dev.off())
  suppressWarnings(plot(gt, win, ...))
}
## the raw line widths and y of what .pub_draw_edges gets back from the lane hook
hook = function(edges, ln, st = sty(arc.lane = 0.4))
{
  f = tempfile(fileext = ".pdf"); pdf(f, 5, 5); on.exit(dev.off())
  plot(0:1, 0:1, type = "n"); gTrack:::.gt_lane_edges(st, edges, c(0, 0.5), ln)
}

test_that("off by default: no lane columns, no lane state left behind", {
  L = draw(toy(), style = sty())
  expect_null(L$arc.lane); expect_null(L$tracks$axis.y1); expect_null(L$tracks$lane.y0)
  expect_null(pub_style()$arc.lane); expect_null(pub_style()$arc.lwd.cn)
  draw(toy(), style = sty(arc.lane = 0.4)); expect_null(gTrack:::.gt_style$lane)
})

test_that("the row is split into axis, gap and lane by the stated fractions", {
  L0 = draw(toy(), style = sty()); L = draw(toy(), style = sty(arc.lane = 0.4, arc.lane.gap = 0.1)); t = L$tracks
  expect_equal(t$y0, L0$tracks$y0); expect_equal(t$y1, L0$tracks$y1) ## the row itself does not move
  H = t$y1 - t$y0
  expect_equal((t$lane.y1 - t$lane.y0) / H, 0.4); expect_equal(t$lane.y1, t$y1)
  expect_equal((t$lane.y0 - t$axis.y1) / H, 0.1); expect_equal((t$axis.y1 - t$y0) / H, 0.5)
  expect_equal(c(t$ydata0, t$ydata1), c(L0$tracks$ydata0, L0$tracks$ydata1))
  expect_true(t$ndc.y0 < t$ndc.axis.y1 && t$ndc.axis.y1 < t$ndc.lane.y0 && t$ndc.lane.y0 < t$ndc.lane.y1)
})

test_that("gt_layout_y maps CN to the drawn segment y, also with log1p, and never into the lane", {
  seen = list(); ns = asNamespace("gTrack"); org = get("draw.ranges", ns)
  assign.in = function(v) { unlockBinding("draw.ranges", ns); assign("draw.ranges", v, ns); lockBinding("draw.ranges", ns) }
  assign.in(function(x, y, ...) { seen[[length(seen) + 1]] <<- y; org(x, y = y, ...) }); on.exit(assign.in(org))
  for (pol in list(NULL, "log1p"))
  {
    seen = list(); L = draw(toy(), style = sty(arc.lane = 0.4), y.policy = pol)
    y = gt_layout_y(L, 1, c(0, 2, 3, 40, 150))
    expect_equal(sort(unique(round(seen[[1]], 9))), round(y, 9))
    expect_true(all(y <= L$tracks$axis.y1))
    expect_equal(gt_layout_y(L, 1, if (is.null(pol)) L$tracks$ydata1 else 10^L$tracks$ydata1 - 1), L$tracks$axis.y1)
    expect_equal(gt_layout_y(L, 1, if (is.null(pol)) L$tracks$ydata1 else 10^L$tracks$ydata1 - 1, units = "ndc"), L$tracks$ndc.axis.y1)
  }
})

test_that("arc width: stated formula, sqrt and linear, cap and missing CN", {
  w = gTrack:::.gt_arc_lwd
  expect_equal(w(c(0, 25, 100), c(0.5, 2.5), 100) * 0.75, c(0.5, 1.5, 2.5))
  expect_equal(w(c(0, 25, 100), c(0.5, 2.5), 100, "linear") * 0.75, c(0.5, 1, 2.5))
  expect_equal(w(c(400, NA), c(0.5, 2.5), 100) * 0.75, c(2.5, 0.5))
})

test_that("one width scale for all rows, with key, rule and counts", {
  L = draw(c(toy(1, "a"), toy(0.25, "b")), style = sty(arc.lane = 0.4, arc.lwd.cn = c(0.5, 2)))
  A = L$arc.lane
  expect_equal(A$cn.max, 100); expect_equal(A$lwd.scale, "sqrt")
  expect_equal(A$tracks$arcs, c(3L, 3L)); expect_equal(A$tracks$hidden, c(0L, 0L)); expect_equal(A$tracks$over.max, c(0L, 0L))
  expect_true(nrow(A$key) %in% 2:3); expect_true(all(A$key$cn >= 0.25 & A$key$cn <= 100))
  expect_equal(A$key$lwd * 0.75, 0.5 + 1.5 * sqrt(A$key$cn / 100))
  expect_match(A$rule, "sqrt(junction CN / 100), the same in all rows", fixed = TRUE)
  B = draw(toy(), style = sty(arc.lane = 0.4, arc.lwd.cn = c(0.5, 2), arc.cn.max = 50))$arc.lane
  expect_equal(B$cn.max, 50); expect_equal(B$tracks$over.max, 1L); expect_match(B$rule, "above that CN get the maximal width")
})

test_that("hidden junctions stay hidden, are counted and do not set the scale; missing CN is counted", {
  g = toy(); g@edges[[1]]$lwd[6] = 0; g@edges[[1]]$cn[5] = NA
  A = draw(g, style = sty(arc.lane = 0.4, arc.lwd.cn = c(0.5, 2)))$arc.lane
  expect_equal(A$tracks[, c("arcs", "hidden", "no.cn")], data.frame(arcs = 2L, hidden = 1L, no.cn = 1L))
  expect_equal(A$cn.max, 25)
})

test_that("only arcs with both ends in the windows are counted and scaled; several windows work", {
  w = GRanges("1", IRanges(c(1, 6500), c(4500, 10000)))
  A = draw(toy(), w, style = sty(arc.lane = 0.4, arc.lwd.cn = c(0.5, 2)))$arc.lane
  expect_equal(A$tracks$arcs, 2L) ## the 2 -> 4 junction (breakend at 6001) dangles
  expect_equal(A$cn.max, 100)
})

test_that("arcs move to the floor; REF, loose and dangling edges do not move", {
  e = data.frame(x.pos.from = 1:4 / 10, x.pos.to = 5:8 / 10, y.pos.from = 0.1, y.pos.to = 0.2, dir.from = "+", dir.to = "-", lwd = 1, cn = c(4, 4, 4, 4),
                 col = "red", not.flat = c(TRUE, FALSE, FALSE, TRUE), dangle = c(FALSE, FALSE, FALSE, TRUE), type = c("ALT", "REF", "loose", "ALT"), stringsAsFactors = FALSE)
  r = hook(e, list(track = 1, bars.mm = 0, label = FALSE, y0 = 0.6, y1 = 1, pt = c(0.75, 1.5), scale = "sqrt", cn.max = 16))
  expect_equal(r$edges$y.pos.from, c(0.6, 0.1, 0.1, 0.1)); expect_equal(r$edges$y.pos.to, c(0.6, 0.2, 0.2, 0.2))
  expect_equal(r$edges$lwd, c(1.5, 1, 1, 1))
  expect_equal(r$edges[2:4, ], e[2:4, ])
  top = 0.6 + r$st$arc.band * diff(r$yr) ## apex of the highest possible arc
  expect_true(top > 0.6 && top <= 1)
})

test_that("rows that share y range and height are split alike; the per-track switch works", {
  cov = gTrack(GRanges("1", IRanges(seq(1, 9901, 100), width = 1), y = 5), y.field = "y", circles = TRUE, name = "cov", height = 10, y0 = 0, y1 = 150)
  g = c(toy(), cov, toy(name = "b"))
  L = draw(g, style = sty(arc.lane = 0.4)); expect_equal(is.na(L$tracks$lane.y0), c(FALSE, TRUE, FALSE))
  expect_equal(L$tracks$axis.y1[2], L$tracks$y1[2])
  L = draw(g, style = sty(arc.lane = 0.4), y.policy = "shared"); expect_false(anyNA(L$tracks$lane.y0))
  per = gt_layout_y(L, 1, 100) - gt_layout_y(L, 1, 0)
  expect_equal(gt_layout_y(L, 2, 100) - gt_layout_y(L, 2, 0), per); expect_equal(gt_layout_y(L, 3, 100) - gt_layout_y(L, 3, 0), per)
  formatting(g)$arc.lane = c(NA, NA, FALSE)
  L = draw(g, style = sty(arc.lane = 0.4)); expect_equal(is.na(L$tracks$lane.y0), c(FALSE, TRUE, TRUE))
})

test_that("classic arcs: a message and no change; bad values stop; the data are not changed", {
  L0 = draw(toy(), style = pub_style())
  expect_message(L <- draw(toy(), style = pub_style(arc.lane = 0.4)), "arc.style")
  expect_equal(L, L0)
  expect_error(draw(toy(), style = sty(arc.lane = 1.2)), "arc.lane")
  expect_error(draw(toy(), style = sty(arc.lwd.cn = 2)), "arc.lwd.cn")
  g = toy(); g0 = g; draw(g, style = sty(arc.lane = 0.4, arc.lwd.cn = c(0.5, 2))); expect_identical(g, g0)
})

test_that("gt_arc_key returns the key and refuses a layout without a scale", {
  f = tempfile(fileext = ".pdf"); pdf(f, 7, 4); on.exit(dev.off())
  L = suppressWarnings(plot(toy(), W, style = sty(arc.lwd.cn = c(0.5, 2), arc.key = "none"))) ## widths without a lane
  expect_true(is.na(L$tracks$lane.y0)); expect_equal(L$tracks$axis.y1, L$tracks$y1)
  expect_identical(gt_arc_key(L), L$arc.lane$key)
  expect_error(gt_arc_key(suppressWarnings(plot(toy(), W, style = sty()))), "no arc width scale")
})

test_that("arc.lane.floor is on by default and can be turned off", {
  expect_true(pub_style()$arc.lane.floor); expect_false(pub_style(arc.lane.floor = FALSE)$arc.lane.floor)
  ink = function(floor) { f = tempfile(fileext = ".pdf"); pdf(f, compress = FALSE); plot.new(); plot.window(c(0, 1), c(0, 1))
    gTrack:::.gt_lane_frame(list(has = TRUE, floor = 0.5, st = pub_style(arc.lane = 0.4, arc.lane.floor = floor)), 1, data.frame(start = 0, end = 1)); dev.off(); sum(grepl(" l( |$)", readLines(f, warn = FALSE), useBytes = TRUE)) }
  expect_gt(ink(TRUE), ink(FALSE))
})

test_that("lane label, shade and short-junction ticks are off by default and change only the drawing", {
  s = pub_style(); expect_null(s$arc.lane.label); expect_null(s$arc.lane.shade); expect_null(s$arc.min.mm); expect_false(s$label.clear.sep); expect_equal(s$dangle.label.pos, "below")
  g = toy(); g0 = g; L0 = draw(g, style = sty(arc.lane = 0.4, arc.lwd.cn = c(0.5, 2)))
  L = draw(g, style = sty(arc.lane = 0.4, arc.lwd.cn = c(0.5, 2), arc.lane.label = "junctions", arc.lane.shade = "#F3F3F3", label.clear.sep = TRUE, dangle.label.pos = "tip"))
  expect_equal(L, L0); expect_identical(g, g0)
  none = draw(g, style = sty(arc.lane = 0.4, arc.lwd.cn = c(0.5, 2), arc.min.mm = 0)); expect_true(all(none$arc.lane$tracks$short == 0))
  all = draw(g, style = sty(arc.lane = 0.4, arc.lwd.cn = c(0.5, 2), arc.min.mm = 1e4)); expect_equal(all$arc.lane$tracks$short, all$arc.lane$tracks$arcs)
  expect_gt(sum(all$arc.lane$tracks$short), 0); expect_match(all$arc.lane$rule, "tick of fixed height"); expect_equal(all$tracks, L0$tracks)
  expect_error(draw(g, style = sty(arc.lane = 0.4, arc.min.mm = -1)), "arc.min.mm")
})

test_that("arc.lane.label is written once per row", {
  f = tempfile(fileext = ".pdf"); pdf(f, 7, 6, compress = FALSE); L = suppressWarnings(plot(toy(), W, style = sty(arc.lane = 0.4, arc.lane.label = "QQQ"))); dev.off()
  x = readLines(f, warn = FALSE); expect_equal(sum(grepl("QQQ", x, useBytes = TRUE)), sum(!is.na(L$tracks$lane.y0)))
})
