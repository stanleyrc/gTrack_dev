library(testthat)
library(gTrack)
library(GenomicRanges)

context("junctions between windows")

## synthetic graph: 3 windows on 3 chromosomes, 3 segments each, CN 2 / 10 / 2; strand copies like a gGnome track
wins = GRanges(c("1", "2", "3"), IRanges(1, 9000))
seg = GRanges(rep(c("1", "2", "3"), each = 3), IRanges(rep(c(1, 3001, 6001), 3), rep(c(3000, 6000, 9000), 3)), strand = "+", cn = rep(c(2, 10, 2), 3))
out = GRanges("4", IRanges(1, 5000), strand = "+", cn = 2)
gr = c(seg, out); gr = c(gr, gr); strand(gr)[11:20] = "-"
E = function(from, to, ...) data.frame(from = from, to = to, type = "ALT", cn = 7, not.flat = TRUE, col = "#2166AC", lwd = 1, lty = 1, stringsAsFactors = FALSE, ...)
rc = function(e) { f = e$from; e$from = (e$to + 9) %% 20 + 1; e$to = (f + 9) %% 20 + 1; e }  ## reverse complement edge
gap1 = E(2, 9)                         ## right end of 1:3001-6000 to left end of 3:6001-9000
trk = function(e, ...) gTrack(gr, y.field = "cn", edges = rbind(e, rc(e)), name = "g", y0 = 0, y1 = 20, ...)
draw = function(gt, gap, w = wins, h = 3, ...)
{
  f = tempfile(fileext = ".pdf"); pdf(f, 7, h); on.exit(dev.off())
  suppressWarnings(plot(gt, w, style = pub_style(arc.style = "bell", arc.strand = TRUE, arc.gap = gap), ...))
}
page = function(gt, style)
{
  f = tempfile(fileext = ".pdf"); pdf(f, 7, 3, compress = FALSE); suppressWarnings(plot(gt, wins, style = style)); dev.off()
  grep("CreationDate|ModDate", readLines(f, warn = FALSE), value = TRUE, invert = TRUE)
}
overlaps = function(b) any(gTrack:::.gap_hits(b$x[b$drawn], b$y[b$drawn], b$w[b$drawn], b$h[b$drawn]))

test_that("arc is the default, unchanged and without a table; wrong values stop", {
  expect_equal(pub_style()$arc.gap, "arc")
  expect_error(pub_style(arc.gap = "loop"))
  expect_null(gt_gap_junctions(draw(trk(gap1), "arc")))
  st = pub_style(arc.style = "bell"); old = st; old$arc.gap = NULL ## style saved before the option existed
  expect_identical(page(trk(gap1), st), page(trk(gap1), old))
  st$arc.gap = "stub"; expect_false(identical(page(trk(gap1), st), page(trk(gap1), old)))
})

test_that("one row per junction with exact breakends, sides, CN and partner text", {
  g = gt_gap_junctions(draw(trk(gap1), "stub"))
  expect_equal(nrow(g), 1)                         ## two strand copies, one junction
  expect_equal(c(g$chr1, g$chr2), c("1", "3"))
  expect_equal(c(g$pos1, g$pos2), c(6000, 6001))
  expect_equal(c(g$side1, g$side2), c("right", "left"))
  expect_equal(c(g$win1, g$win2, g$cn, g$track), c(1, 3, 7, 1))
  expect_true(g$drawn && g$text.drawn)
  expect_equal(c(g$text1, g$text2), c("to chr3:0.0", "to chr1:0.0"))
  expect_equal(gTrack:::.gap_locus(pub_style(), c("13", "chr8"), c(28549945, 127638304)), c("chr13:28.5", "chr8:127.6"))
  expect_equal(gTrack:::.gap_locus(pub_style(arc.gap.digits = 2), "13", 28549945), "chr13:28.55")
  expect_match(attr(g, "rule"), "flag at each breakend")
})

test_that("junctions inside a window, REF edges and edges that leave all windows are not concerned", {
  ref = E(3, 4); ref$type = "REF"; ref$not.flat = FALSE
  e = rbind(E(1, 3), E(5, 10), ref)
  expect_equal(nrow(gt_gap_junctions(draw(trk(e), "stub"))), 0)
  ## and they are drawn as before
  for (m in c("stub", "arch"))
    expect_identical(page(trk(e), pub_style(arc.style = "bell", arc.gap = m)), page(trk(e), pub_style(arc.style = "bell")))
})

test_that("an edge hidden by the caller stays hidden but is reported; the visible strand copy wins", {
  e = rbind(gap1, rc(gap1)); hid = e; hid$lwd = 0; hid$col = "#FFFFFF00"
  half = e; half$lwd[1] = 0; half$col[1] = "#FFFFFF00"
  mk = function(e) gTrack(gr, y.field = "cn", edges = e, name = "g", y0 = 0, y1 = 20)
  for (m in c("stub", "arch"))
  {
    g = gt_gap_junctions(draw(mk(hid), m)); expect_equal(nrow(g), 1); expect_false(g$drawn)
    g = gt_gap_junctions(draw(mk(half), m)); expect_equal(nrow(g), 1); expect_true(g$drawn)
  }
})

test_that("the arch has a level top above every segment, also in log1p and in a full track; several arches are stacked", {
  for (pol in list(NULL, "log1p"))
  {
    L = draw(trk(gap1), "arch", y.policy = pol); g = gt_gap_junctions(L)
    expect_gt(g$top, gt_layout_y(L, 1, 10)); expect_lt(g$top, L$tracks$y1)
  }
  full = gTrack(gr, y.field = "cn", edges = rbind(gap1, rc(gap1)), name = "g", y0 = 0, y1 = 10)
  L = draw(full, "arch"); expect_gt(gt_gap_junctions(L)$top, gt_layout_y(L, 1, 10))
  g = gt_gap_junctions(draw(trk(rbind(gap1, E(5, 8), E(1, 6))), "arch"))
  expect_equal(nrow(g), 3); expect_equal(length(unique(round(g$top, 6))), 3)
  p = gTrack:::.gap_path
  pdf(NULL); plot(0:10, 0:10); q = p(c(1, 1, 9, 9), c(1, 8, 8, 3)); dev.off()
  expect_equal(range(q[, 2]), c(1, 8)); expect_equal(range(q[, 1]), c(1, 9))
})

test_that("stub labels do not collide, with many junctions and own labels, over two tracks", {
  e = rbind(E(1, 5), E(2, 9), E(2, 6), E(4, 8), E(5, 7), E(1, 8), E(3, 6))
  e$label = c("A", "B", "C", "D", "E", "F", "G")
  gt = c(trk(e, height = 10), trk(gap1, height = 10))
  g = gt_gap_junctions(draw(gt, "stub", h = 6)); b = attr(g, "labels")
  expect_equal(as.integer(table(g$track)), c(7L, 1L))
  expect_true(any(grepl("^A to chr2", g$text1)))
  for (t in 1:2) expect_false(overlaps(b[b$track == t, ]))
  expect_true(all(b$drawn))
  ## no room at all: left out and said so, never overprinted
  f = tempfile(fileext = ".pdf"); pdf(f, 3, 1.6)
  expect_warning(L <- plot(trk(e), wins, style = pub_style(arc.style = "bell", arc.gap = "stub", label.size = 9)), "no free place"); dev.off()
  g = gt_gap_junctions(L); expect_true(any(!g$text.drawn)); expect_false(overlaps(attr(g, "labels")))
})

test_that("classic style: a message and the plot of before", {
  st = pub_style(arc.gap = "stub")
  f = tempfile(fileext = ".pdf"); pdf(f, 7, 3)
  expect_message(L <- suppressWarnings(plot(trk(gap1), wins, style = st)), "needs arc.style"); dev.off()
  expect_null(gt_gap_junctions(L))
  expect_identical(suppressMessages(page(trk(gap1), st)), page(trk(gap1), pub_style()))
})

test_that("the track itself is not changed", {
  gt = trk(gap1); d = dat(gt)[[1]]; e = edgs(gt)[[1]]
  draw(gt, "arch"); draw(gt, "stub")
  expect_identical(dat(gt)[[1]], d); expect_identical(edgs(gt)[[1]], e)
})
