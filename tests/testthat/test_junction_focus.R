library(testthat)
library(gTrack)
library(GenomicRanges)

context("junction focus")

## synthetic: 10 ranges of 10 kb on chr1 and one on chr2; six ALT edges with known breakends
## A 1->4 (10000 to 30001, CN 40), B 1.2 kb beside nothing, near-copy A2 differs by 500 bp at one end
seg = function() GRanges(c(rep("1", 7), "2"),
  IRanges(c(1, 10001, 10501, 30001, 40001, 50001, 60001, 1), c(10000, 10500, 30000, 40000, 50000, 60000, 90000, 5000)), strand = "+",
  y = c(2, 40, 40, 10, 5, 3, 2, 2))
edg = function() data.frame(
  from = c(1, 2, 1, 2, 5, 4, 6, 7), to = c(2, 3, 4, 4, 1, 7, 8, 5),
  type = c("REF", "REF", rep("ALT", 6)), cn = c(2, 2, 1, 40, 20, 4, 8, 0), edge.id = 1:8,
  not.flat = c(FALSE, FALSE, rep(TRUE, 6)), col = c("grey", "grey", rep("red", 6)), lwd = c(1, 1, 0, 1, 1, 1, 1, 1), stringsAsFactors = FALSE)
toy = function(e = edg(), name = "g") gTrack(seg(), y.field = "y", edges = e, name = name)
J = data.frame(chr1 = c("chr1", "1", "1"), pos1 = c(10000, 30001, 80000), chr2 = "1", pos2 = c(30001, 10500, 20000), label = c("weak", "strong", "none"), col = c("#112233", "#445566", "#778899"))
W = GRanges("1", IRanges(1, 90000))

test_that("each label takes its nearest junction; CN 1 and hidden ones are drawn; absent is reported", {
  g = gt_focus_junctions(toy(), J, windows = W); I = gt_focus_info(g); e = g@edges[[1]]
  expect_equal(I$table$found, c(TRUE, TRUE, FALSE))
  expect_equal(I$table$cn, c(1, 40, NA))
  expect_equal(I$table$drawn, c(TRUE, TRUE, FALSE))
  expect_equal(I$table$status, c("arc", "arc", "absent"))
  expect_equal(I$table$n.within.tol, c(2L, 2L, 0L)) ## both junctions are within 1 kb of both labels
  expect_equal(e$col[3:4], c("#112233", "#445566")); expect_equal(e$label[3:4], c("weak", "strong"))
  expect_true(all(e$lwd[3:4] == 1.4)); expect_true(all(e$col[5:7] == "#D0D0D0")); expect_true(all(is.na(e$label[5:7])))
  expect_equal(e$col[1:2], c("grey", "grey")) ## REF untouched
  expect_true(e$focus.hide[8]); expect_equal(I$rows$n.zero, 1) ## 0 copies: not drawn, counted
  expect_equal(c(I$rows$n.junctions, I$rows$n.focus, I$rows$n.faded, I$rows$n.hidden), c(5, 2, 3, 0))
  ## data and graph are unchanged
  expect_identical(g@data[[1]], toy()@data[[1]])
  expect_equal(e[, c("from", "to", "type", "cn", "edge.id")], edg()[, c("from", "to", "type", "cn", "edge.id")])
})

test_that("one label takes one junction; rule and tol decide which", {
  one = J[1, ]
  expect_equal(gt_focus_info(gt_focus_junctions(toy(), one))$table$cn, 1)
  expect_equal(gt_focus_info(gt_focus_junctions(toy(), one, rule = "strongest"))$table$cn, 40)
  g = gt_focus_junctions(toy(), one, rule = "strongest"); expect_equal(sum(g@edges[[1]]$focus), 1)
  off = transform(one, pos1 = 10000 - 300)
  expect_false(gt_focus_info(gt_focus_junctions(toy(), off, tol = 299))$table$found)
  expect_equal(gt_focus_info(gt_focus_junctions(toy(), off, tol = 300))$table$dist1, 300)
  ## two labels at the same place: the second gets the next junction, never the same one
  two = rbind(one, transform(one, label = "again")); I = gt_focus_info(gt_focus_junctions(toy(), two))
  expect_equal(I$table$cn, c(1, 40)); expect_false(gt_focus_info(gt_focus_junctions(toy(), two, tol = 100))$table$found[2])
})

test_that("strands restrict the match, in both conventions", {
  s = function(a, b, ...) gt_focus_info(gt_focus_junctions(toy(), cbind(J[1, ], strand1 = a, strand2 = b), ...))$table$found
  expect_true(s("+", "-")); expect_false(s("+", "+")); expect_true(s("*", "-"))
  expect_false(s("+", "-", strand.side = "gGnome")); expect_true(s("-", "+", strand.side = "gGnome"))
})

test_that("min.frac hides weak junctions but never a listed one, and counts them", {
  g = gt_focus_junctions(toy(), J, min.frac = 0.25, windows = W); I = gt_focus_info(g); e = g@edges[[1]]
  expect_equal(I$rows$max.cn, 40); expect_equal(I$rows$min.cn.shown, 10)
  expect_equal(I$rows$n.hidden, 2); expect_equal(which(e$focus.hide), 6:8) ## CN 4, 8 and the 0-copy one
  expect_true(I$table$drawn[1]) ## CN 1 is listed
  expect_match(I$rule, "25%"); expect_match(I$rule, "within 1 kb"); expect_match(I$rule, "\\(2 per row\\)")
})

test_that("windows decide status and the row maximum", {
  far = data.frame(chr1 = "1", pos1 = 60000, chr2 = "2", pos2 = 1, label = "tr")
  st = function(w) gt_focus_info(gt_focus_junctions(toy(), far, windows = w))
  I = st(W); expect_equal(I$table$status, "one end outside"); expect_true(I$table$drawn)
  expect_equal(gt_focus_junctions(toy(), far, windows = W)@edges[[1]]$dangle.label[7], "tr to chr2:0.0 Mb")
  I = st(GRanges("1", IRanges(1, 45000))); expect_equal(I$table$status, "outside windows"); expect_false(I$table$drawn); expect_true(I$table$found)
  expect_equal(gt_focus_info(gt_focus_junctions(toy(), far, windows = GRanges("1", IRanges(35000, 90000))))$rows$max.cn, 4)
})

test_that("same rule in several rows; strand copies count once; other tracks untouched", {
  e2 = edg()[-3, ]; rc = edg(); s2 = c(seg(), gr.flipstrand(seg()))
  rc = rbind(rc, transform(edg(), from = edg()$to + 8, to = edg()$from + 8)); both = gTrack(s2, y.field = "y", edges = rc, name = "both")
  gt = c(toy(), toy(e2, "second"), both, gTrack(seg(), y.field = "y", name = "cov"))
  g = gt_focus_junctions(gt, J[1:2, ], windows = W, label.rows = 1); I = gt_focus_info(g)
  expect_equal(I$table$track, rep(1:3, each = 2))
  expect_equal(I$table$cn, c(1, 40, NA, 40, 1, 40)) ## row 2 has no CN-1 junction: the CN-40 one goes to its nearest label only
  expect_equal(I$rows$n.junctions, c(5, 4, 5)); expect_equal(sum(g@edges[[3]]$focus), 4) ## both strand copies are styled
  expect_true(all(is.na(g@edges[[2]]$label))); expect_true("#445566" %in% g@edges[[2]]$col)
  expect_identical(g@edges[[4]], gt@edges[[4]])
  expect_error(gt_focus_junctions(gt, J, tracks = 4), "no graph in track 4")
  expect_error(gt_focus_junctions(gt, rbind(J, J)), "own label")
})

test_that("draws in bell and classic style, listed junctions last, hidden ones not at all", {
  g = gt_focus_junctions(toy(), J, min.frac = 0.25, windows = W); e = gTrack:::.gt_focus_edges(g@edges[[1]])
  expect_equal(e$edge.id, c(1, 2, 5, 3, 4))
  expect_identical(gTrack:::.gt_focus_edges(edg()), edg())
  f = tempfile(fileext = ".pdf"); pdf(f, 4, 3)
  w = c(GRanges("1", IRanges(1, 25000)), GRanges("1", IRanges(26000, 90000)))
  expect_error(suppressWarnings(plot(g, w, style = pub_style(arc.style = "bell", arc.strand = TRUE), y.policy = "log1p")), NA)
  expect_error(suppressWarnings(plot(g, w)), NA)
  dev.off()
})
