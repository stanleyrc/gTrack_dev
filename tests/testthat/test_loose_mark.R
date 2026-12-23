library(testthat)
library(gTrack)
library(GenomicRanges)

context("loose-end marks and masked regions")

## two chromosomes, both strands as gGnome gg$gtrack() builds them. Loose: chr1 node 1 left (chromosome end), node 2 right (5 copies),
## chr2 node left at 2001 (3 copies)
mk_graph = function(name = "graph", y = TRUE)
{
  n = GRanges(c("1", "1", "1", "2"), IRanges(c(1, 3001, 6001, 2001), c(3000, 6000, 10000, 8000)), strand = "+",
              cn = c(2, 7, 2, 3), loose = FALSE, loose.cn.left = c(NA, 0, 0, 3), loose.cn.right = c(0, 5, NA, 0))
  l = GRanges(c("1", "1", "2"), IRanges(c(1, 6000, 2001), width = 1), strand = "+", cn = NA, loose = TRUE, loose.cn.left = NA, loose.cn.right = NA)
  p = c(n, l); m = p; strand(m) = "-"; d = c(p, m)
  f = c(1, 2, 5, 2, 7, 1); t = c(2, 3, 1, 6, 4, 3); ty = c("REF", "REF", "loose", "loose", "loose", "ALT")
  ed = data.frame(from = c(f, t + 7), to = c(t, f + 7), type = ty, col = c("grey", "grey", "#0000FF99", "#0000FF99", "#00880099", "red"),
                  not.flat = ty == "ALT", stringsAsFactors = FALSE)
  d$y = ifelse(is.na(d$cn), 2, d$cn)
  seqlengths(d) = c("1" = 10000, "2" = 9000)
  gTrack(d, y.field = "y", edges = ed, name = name, y0 = 0, y1 = 10)
}
win = GRanges(c("1", "2"), IRanges(c(1, 1), c(10000, 9000)))
bell = function(...) pub_style(arc.style = "bell", arc.strand = TRUE, ...)
draw = function(gt, w = win, style = bell(loose.mark = TRUE), after = NULL, ...)
{
  f = tempfile(fileext = ".pdf"); pdf(f, 7, 4); on.exit(dev.off())
  L = suppressWarnings(plot(gt, w, style = style, ...))
  if (is.null(after)) L else list(L, after(L))
}

test_that("loose ends are found once, with position, side, copies and color", {
  l = draw(mk_graph())$loose
  expect_equal(nrow(l), 3)
  l = l[order(l$seqnames, l$pos), ]
  expect_equal(l$pos, c(1, 6000, 2001))
  expect_equal(l$side, c("left", "right", "left"))
  expect_equal(l$cn, c(NA, 5, 3))
  expect_equal(l$status, c("chromosome end", "mark", "mark"))
  expect_equal(l$drawn, c(FALSE, TRUE, TRUE))
  expect_equal(l$col[3], "#00880099")
})

test_that("off by default, hidden with loose = FALSE and counted", {
  expect_null(draw(mk_graph(), style = bell())$loose)
  gt = mk_graph(); formatting(gt)$loose = FALSE
  for (l in list(draw(gt)$loose, draw(mk_graph(), loose = FALSE)$loose))
  {
    expect_false(any(l$drawn))
    expect_equal(sum(l$status == "hidden (loose = FALSE)"), 2)
  }
  g2 = c(mk_graph("a"), gt); l = draw(g2)$loose ## per row
  expect_equal(sum(l$drawn[l$track == 1]), 2); expect_equal(sum(l$drawn[l$track == 2]), 0)
})

test_that("only loose ends inside the windows are listed; a segment cut by the window edge gets no mark", {
  l = draw(mk_graph(), GRanges("1", IRanges(3500, 5500)))$loose
  expect_equal(nrow(l), 0)
  l = draw(mk_graph(), GRanges("chr2", IRanges(1500, 5500)))$loose
  expect_equal(l$pos, 2001); expect_true(l$drawn)
})

test_that("the mark sits at the segment end and at its copy number, also with log1p", {
  for (lg in c(FALSE, TRUE))
  {
    seen = NULL
    ns = asNamespace("gTrack"); old = get(".loose_glyph", ns)
    unlockBinding(".loose_glyph", ns)
    assign(".loose_glyph", function(shape, x, y, side, col, mm) { seen <<- data.frame(x, y, side); old(shape, x, y, side, col, mm) }, ns)
    L = draw(mk_graph(), y.policy = if (lg) "log1p")
    assign(".loose_glyph", old, ns); lockBinding(".loose_glyph", ns)
    seen = seen[order(seen$x), ]
    expect_equal(nrow(seen), 2)
    expect_equal(seen$x, gt_layout_x(L, c("1", "2"), c(6001, 2001)), tolerance = 1e-3)
    expect_equal(seen$y, gt_layout_y(L, 1, c(7, 3)), tolerance = 1e-6)
    expect_equal(seen$side, c(1, -1))
  }
})

test_that("shapes, classic look and key", {
  expect_equal(sum(draw(mk_graph(), style = bell(loose.mark = "flag"))$loose$drawn), 2)
  expect_error(draw(mk_graph(), style = bell(loose.mark = "star")), "loose.mark")
  expect_message(L <- draw(mk_graph(), style = pub_style(loose.mark = TRUE)), "arc.style")
  expect_null(L$loose)
  k = draw(mk_graph(), after = function(L) gt_loose_key(L))
  expect_equal(unname(k[[2]]["x1"]), max(k[[1]]$windows$x1))
  expect_gt(k[[2]][["y0"]], max(k[[1]]$tracks$y1))
  expect_error(draw(mk_graph(), style = bell(), after = function(L) gt_loose_key(L)), "no loose-end marks")
})

test_that("gt_mask_mark stores regions per row, leaves the data alone and reports what is drawn", {
  gt = c(mk_graph("a"), mk_graph("b"))
  mask = GRanges(c("chr1", "chr1", "chr2"), IRanges(c(1001, 1500, 8500), c(2000, 2500, 8600)))
  g2 = gt_mask_mark(gt, mask, tracks = "b")
  expect_true(is.na(formatting(g2)$mask.region[1]))
  expect_equal(formatting(g2)$mask.region[2], "1:1001-2500;2:8500-8600") ## overlapping regions are one box
  expect_identical(g2@data, gt@data); expect_identical(g2@edges, gt@edges)
  for (st in list(bell(), NULL))
  {
    m = draw(g2, style = st)$mask
    expect_equal(m$track, c(2, 2)); expect_equal(m$start, c(1001, 8500)); expect_equal(m$end, c(2500, 8600)); expect_equal(m$label[1], "masked")
  }
  expect_equal(nrow(draw(g2, GRanges("1", IRanges(1, 5000)))$mask), 1)
  expect_null(draw(gt)$mask)
  expect_equal(formatting(c(gt[1], g2[2]))$mask.region[2], "1:1001-2500;2:8500-8600") ## kept by c()
  big = gt_mask_mark(gt, GRanges("1", IRanges(1e8, 2e8)))
  expect_equal(formatting(big)$mask.region[1], "1:100000000-200000000")
})

test_that("gt_mask_mark checks its input", {
  gt = mk_graph()
  expect_error(gt_mask_mark(gt, "1:1-10"), "GRanges")
  expect_error(gt_mask_mark(gt, GRanges("1", IRanges(1, 10)), tracks = "zz"), "no such track")
  expect_error(gt_mask_mark(gt, GRanges("1", IRanges(1, 10)), tracks = 3), "out of range")
  expect_null(formatting(gt_mask_mark(gt, GRanges()))$mask.region)
  formatting(gt)$raster = TRUE
  expect_error(gt_mask_mark(gt, GRanges("1", IRanges(1, 10)), tracks = 1), "raster")
})

test_that("loose.combine.mm joins neighbors on the page and keeps the table", {
  expect_null(pub_style()$loose.combine.mm)
  n = GRanges("1", IRanges(c(1, 4001, 4201, 7001), c(4000, 4200, 7000, 10000)), strand = "+", cn = c(4, 3, 4, 4), loose = FALSE,
              loose.cn.left = c(NA, 0, 1, 0), loose.cn.right = c(2, 0, 3, NA))
  l = GRanges("1", IRanges(c(4000, 4201, 7000), width = 1), strand = "+", cn = NA, loose = TRUE, loose.cn.left = NA, loose.cn.right = NA)
  d = c(n, l); d$y = ifelse(is.na(d$cn), 4, d$cn); seqlengths(d) = c("1" = 10000)
  ed = data.frame(from = c(1, 6, 3), to = c(5, 3, 7), type = "loose", col = "#0000FF99", not.flat = FALSE, stringsAsFactors = FALSE)
  gt = gTrack(d, y.field = "y", edges = ed, name = "g", y0 = 0, y1 = 10); w = GRanges("1", IRanges(1, 10000))
  a = draw(gt, w); expect_null(a$loose.combined); expect_equal(sum(a$loose$drawn), 3)
  b = draw(gt, w, style = bell(loose.mark = TRUE, loose.combine.mm = 6)); expect_equal(b$loose, a$loose)
  expect_equal(c(b$loose.combined$marks, b$loose.combined$ends), c(1, 2)); expect_match(b$loose.combined$rule, "6 mm")
  f = tempfile(fileext = ".pdf"); pdf(f, 7, 4, compress = FALSE); suppressWarnings(plot(gt, w, style = bell(loose.mark = TRUE, loose.combine.mm = 6, label.halo = FALSE))); dev.off()
  x = paste(readLines(f, warn = FALSE), collapse = ""); expect_true(grepl("2+1", gsub("\\) *-?[0-9.]+ *\\(", "", x), fixed = TRUE, useBytes = TRUE))
  expect_error(draw(gt, w, style = bell(loose.mark = TRUE, loose.combine.mm = 0)), "loose.combine.mm")
})
