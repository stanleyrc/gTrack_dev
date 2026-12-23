library(testthat)
library(gTrack)
library(GenomicRanges)

context("walk rows")

## synthetic toy data only
steps = function(id, chr, start, end, strand, copies = 5, closed = FALSE, end5 = NA, end3 = NA, group = "g1", homolog = NA, phase_set = NA, posterior = NA)
  data.frame(group = group, walk_id = id, step = seq_along(start), chr = chr, start = start, end = end, strand = strand, copies = copies, closed = closed,
             end5 = end5, end3 = end3, homolog = homolog, phase_set = phase_set, posterior = posterior, stringsAsFactors = FALSE)
win = GRanges(c("1", "2"), IRanges(1, c(100000, 50000)))
## closed: 1:10-20k +, 2:5-15k -, 1:10-20k + (second pass), two steps outside
w1 = steps("1", c("1", "2", "1", "3", "1"), c(10001, 5001, 10001, 1, 200001), c(20000, 15000, 20000, 9000, 210000), c("+", "-", "+", "+", "+"), copies = 74, closed = TRUE)
## open: two steps along the reference, then a minus step that goes on past the window edge
w2 = steps("2", "1", c(30001, 40001, 90001), c(40000, 45000, 120000), c("+", "+", "-"), copies = 1, end5 = "telomere", end3 = "cut")
st = pub_style(arc.style = "bell", arc.strand = TRUE)
draw = function(expr) { f = tempfile(fileext = ".pdf"); pdf(f, 7, 4); on.exit(dev.off()); force(expr) }

test_that("counts, lanes and labels", {
  g = gt_walk_rows(rbind(w1, w2), win)
  expect_equal(length(g), 2)
  t = attr(g, "walks"); s = attr(g, "steps")
  expect_equal(t$n.steps, c(5, 3)); expect_equal(t$n.outside, c(2, 0)); expect_equal(t$n.clipped, c(0, 1)); expect_equal(t$n.lanes, c(2, 1))
  expect_equal(t$label, c("walk 1, 74 copies, closed path, +2 steps outside", "walk 2, 1 copy, open, 5' telomere, 3' cut"))
  expect_equal(s$lane, c(1, 1, 2, NA, NA, 1, 1, 1))
  expect_equal(formatting(g)$name, rev(t$label)); expect_equal(t$track, c(2, 1)) ## first walk on top = last track
  expect_match(attr(g, "caption"), "2 walks (1 closed, 1 open), 8 steps, 2 outside the windows and not drawn, 1 drawn in part", fixed = TRUE)
  g = gt_walk_rows(steps("1", "1", c(200001, 1), c(210000, 5000), "+", end5 = "loose"), win)
  expect_equal(attr(g, "walks")$label, "walk 1, 5 copies, open, 5' loose end (outside), 3' unknown, +1 step outside")
  expect_match(attr(gt_walk_rows(steps("1", "3", 1, 10, "+"), win), "walks")$label, "all 1 step outside")
})

test_that("a closed walk cannot be labeled as ecDNA; bad tables stop", {
  expect_error(gt_walk_rows(w1, win, labels = "ecDNA 1"), "must not be labeled")
  x = w1; x$walk_id = "ecDNA1"; expect_error(gt_walk_rows(x, win), "must not be labeled")
  expect_error(gt_walk_rows(w1[-2, ], win), "steps are not")
  x = w1; x$copies[2] = 3; expect_error(gt_walk_rows(x, win), "must be the same")
  x = w2; x$end3 = "end"; expect_error(gt_walk_rows(x, win), "end3 must be one of")
  x = w2; x$strand[1] = "*"; expect_error(gt_walk_rows(x, win), "strand")
  expect_error(gt_walk_rows(w1[, -5], win), "missing column")
})

test_that("steps along the reference are merged only on request, and counted", {
  g = gt_walk_rows(w2, win, merge.ref = TRUE); s = attr(g, "steps")
  expect_equal(attr(g, "walks")$n.merged, 1); expect_equal(s$step.first, c(1, 3)); expect_equal(s$step.last, c(2, 3)); expect_equal(s$end[1], 45000)
  m = w2; m$strand = "-"; m = m[c(2, 1, 3), ]; m$step = 1:3 ## minus strand: runs down the reference
  expect_equal(attr(gt_walk_rows(m, win, merge.ref = TRUE), "steps")$start, c(30001, 90001))
  h = w2; h$homolog = c("A", "B", "A"); h$phase_set = "p1"; h$posterior = 1 ## a change of homolog is never merged
  expect_equal(attr(gt_walk_rows(h, win, color.by = "homolog", merge.ref = TRUE), "walks")$n.merged, 0)
})

test_that("homolog labels follow the rules of the spec", {
  f = gTrack:::.gt_walk_homolog
  expect_equal(f(c("A", "A", "unassigned"), c("p", "p", NA), c(5, 5, 9)), "A")
  expect_equal(f(c("A", "unassigned"), c("p", NA), c(4, 6)), "unassigned")
  expect_equal(f(c("A", "B"), c("p", "p"), c(5, 5)), "mixed")
  expect_equal(f(c("A", "B"), c("p", "q"), c(5, 5)), "unassigned")
  expect_equal(f("unassigned", NA, 5), "unassigned")
  h = w2; h$homolog = c("A", "B", NA); h$phase_set = c("p1", "p1", NA); h$posterior = c(0.95, 0.8, NA)
  g = gt_walk_rows(h, win, color.by = "homolog"); t = attr(g, "walks")
  expect_equal(t$n.low.posterior, 1); expect_equal(attr(g, "steps")$homolog, c("A", "unassigned", "unassigned"))
  expect_equal(dat(g)[[1]]$fill, c("#762A83", "#BDBDBD", "#BDBDBD")); expect_equal(dat(g)[[1]]$dashed, c(FALSE, TRUE, TRUE))
})

test_that("drawn positions match the x axis of the graph; stacked passes do not overlap", {
  graph = gTrack(GRanges(c("1", "2"), IRanges(1, c(100000, 50000)), y = c(2, 50)), y.field = "y", name = "graph", y.log1p = TRUE)
  g = c(gt_walk_rows(rbind(w1, w2), win), graph)
  draw({ L = suppressWarnings(plot(g, win, style = st)); L0 = suppressWarnings(plot(graph, win, style = st)) })
  expect_null(L0$walk.rows)
  expect_equal(L$windows[, c("x0", "x1")], L0$windows[, c("x0", "x1")], tolerance = 1e-4)
  r = L$walk.rows; a = r[r$track == 2, ]
  expect_equal(a$step.first, 1:3); expect_false(any(a$widened))
  expect_equal(a$x0, gt_layout_x(L, c("1", "2", "1"), c(10001, 5001, 10001)), tolerance = 1e-4)
  expect_equal(a$x1, gt_layout_x(L, c("1", "2", "1"), c(20001, 15001, 20001)), tolerance = 1e-4)
  expect_equal(a$x0[1], a$x0[3]); expect_true(a$y0[3] > a$y1[1]) ## the second pass is above the first
  tr = L$tracks[L$tracks$track == 2, ]; expect_true(all(a$y0 > tr$y0 & a$y1 < tr$y1))
  b = r[r$track == 1 & r$step.first == 3, ]; expect_equal(b$x1, L$windows$x1[1], tolerance = 1e-4) ## cut at the window edge
})

test_that("arches over the same place get different heights", {
  expect_equal(gTrack:::.gt_walk_levels(c(0, 2, 20), c(10, 4, 30)), c(2, 1, 1))
  expect_equal(gTrack:::.gt_walk_levels(c(5, 5), c(0, 0)), c(1, 2))
})

test_that("needs a style and the same windows; a file with a build line is read; tiny steps are widened and reported", {
  g = gt_walk_rows(w1, win)
  draw({
    expect_error(suppressWarnings(plot(g, win)), "need a publication style")
    expect_error(suppressWarnings(plot(g, win[1], style = st)), "made for other windows")
    L = suppressWarnings(plot(gt_walk_rows(steps("1", "1", c(1001, 50001), c(1010, 60000), "+"), win), win, style = st))
  })
  expect_equal(L$walk.rows$widened, c(TRUE, FALSE)); expect_equal(L$walk.rows$numbered, c(FALSE, TRUE))
  f = tempfile(); writeLines("# build=hg38", f); suppressWarnings(write.table(w1, f, sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE))
  g2 = gt_walk_rows(f, win); expect_equal(attr(g2, "build"), "hg38"); expect_equal(attr(g2, "steps"), attr(g, "steps"))
})

test_that("links without a junction are counted and drawn, and an open walk with one step in view draws", {
  w = steps("1", c("1", "2"), c(10001, 5001), c(20000, 15000), c("+", "-"), copies = 3, closed = TRUE)
  g0 = gt_walk_rows(w, win); expect_equal(attr(g0, "walks")$n.not.joined, 0); expect_false(grepl("Dotted", attr(g0, "caption")))
  w$joined = c(TRUE, FALSE); g = gt_walk_rows(w, win)
  expect_equal(attr(g, "walks")$n.not.joined, 1); expect_match(attr(g, "caption"), "Dotted connectors have no junction in the graph (1).", fixed = TRUE)
  expect_equal(g@data[[1]]$joined, c(TRUE, FALSE))
  expect_error(draw(plot(g, win, style = st)), NA)
  o = steps("2", "1", 30001, 40000, "+", copies = 1, end5 = "cut", end3 = "cut"); o$joined = FALSE
  h = gt_walk_rows(o, win); expect_equal(attr(h, "walks")$n.not.joined, 0); expect_error(draw(plot(h, win, style = st)), NA)
})
