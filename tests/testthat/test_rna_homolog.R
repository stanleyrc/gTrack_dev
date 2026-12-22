library(testthat)
library(gTrack)
library(GenomicRanges)

context("RNA by homolog")

## synthetic table: 2 groups x 5 genes, three of them close together, one outside the windows used below
toy = function()
{
  g = data.frame(gene = c("G1", "G2", "G3", "G4", "G5"), chr = c("1", "1", "1", "2", "3"), start = c(5.00e6, 5.02e6, 5.04e6, 3e6, 1e6), stringsAsFactors = FALSE)
  g$end = g$start + 1e4
  one = function(group, A, B) cbind(group = group, g, status = "tested", reason = NA, n_het = 2, n_cells = c(182, 90, 40, 70, 33), reads_A = A, reads_B = B,
    reads_unassigned = c(10, 0, 5, 7, 1), share_A = A / (A + B), lo = pmax(0, A / (A + B) - 0.1), hi = pmin(1, A / (A + B) + 0.1),
    ci_method = "cell_bootstrap_2000", dna_share_A = 0.6, dna_lo = NA, dna_hi = NA, ref_bias_checked = TRUE, stringsAsFactors = FALSE)
  d = rbind(one("a", c(2000, 30, 40, 50, 60), c(310, 30, 10, 50, 20)), one("b", c(20, 30, 40, 50, 60), c(20, 10, 10, 0, 20)))
  i = d$group == "a" & d$gene == "G2"
  d$status[i] = "not_testable"; d$reason[i] = "no_het_snp"; d[i, c("reads_A", "reads_B", "n_cells")] = 0; d[i, c("share_A", "lo", "hi")] = NA
  i = d$group == "b" & d$gene == "G3"; d$status[i] = "low_power"; d$reason[i] = "below_min_cells"
  d
}
win = GRanges(c("1", "2"), IRanges(c(4e6, 2e6), c(6e6, 4e6)))
draw = function(gt, w = win, style = pub_style(arc.style = "bell", arc.strand = TRUE, mar.mm = c(8, 16, 4, 2)), width = 7, height = 5, ...)
{
  f = tempfile(fileext = ".pdf"); pdf(f, width, height, pointsize = 7); on.exit(dev.off()); plot(gt, w, style = style, y.gaps = 0.08, ...)
}

test_that("columns are spread without overlap, in order, near the true positions and inside the limits", {
  s = gTrack:::.rna_spread
  expect_equal(s(c(10, 50), c(4, 4), c(0, 100)), c(10, 50))
  expect_equal(s(c(50, 50), c(4, 4), c(0, 100)), c(48, 52))
  expect_equal(s(c(51, 50), c(4, 4), c(0, 100), gap = 1), c(53, 48))
  expect_equal(s(c(1, 2, 3), c(4, 6, 4), c(0, 100)), c(2, 7, 12))
  expect_equal(s(c(99, 100), c(4, 4), c(0, 100)), c(94, 98))
  expect_null(s(c(1, 2), c(6, 6), c(0, 10)))
})

test_that("counts, reasons and caption are returned; first group is the top row", {
  gt = gt_rna_homolog(toy())
  expect_equal(gt$name, c("b", "a"))
  ct = attr(gt, "counts")
  expect_equal(ct$group, c("a", "b")); expect_equal(ct$tested, c(4, 4)); expect_equal(ct$low_power, c(0, 1)); expect_equal(ct$not_testable, c(1, 0))
  r = attr(gt, "reasons")
  expect_equal(r$n[r$group == "a" & r$reason == "no_het_snp"], 1)
  expect_match(attr(gt, "caption"), "a: 4 genes tested, 0 low power (open), 1 not testable", fixed = TRUE)
  expect_equal(formatting(gt)$rna.key, c(FALSE, TRUE))
  expect_equal(formatting(gt_rna_homolog(toy(), header = "first"))$rna.header, c(FALSE, TRUE))
})

test_that("a file with a build line reads the same as the data.frame", {
  f = tempfile(fileext = ".tsv"); writeLines("# build=hg38", f)
  suppressWarnings(write.table(toy(), f, append = TRUE, sep = "\t", quote = FALSE, row.names = FALSE))
  a = gt_rna_homolog(f); b = gt_rna_homolog(toy())
  expect_equal(attr(a, "build"), "hg38")
  expect_equal(attr(a, "counts"), attr(b, "counts"))
  expect_equal(a@data[[1]]$share_A, b@data[[1]]$share_A)
})

test_that("tables that break the format stop", {
  bad = function(k, v, i = 1) { d = toy(); d[i, k] = v; d }
  expect_error(gt_rna_homolog(toy()[, -2]), "missing column")
  expect_error(gt_rna_homolog(bad("status", "ok")), "status must be")
  expect_error(gt_rna_homolog(bad("reason", NA, 2)), "reason is needed")
  expect_error(gt_rna_homolog(bad("share_A", 0.1)), "share_A is not")
  expect_error(gt_rna_homolog(bad("share_A", NA)), "share_A is needed")
  expect_error(gt_rna_homolog(bad("share_A", 0.5, 2)), "must be NA")
  expect_error(gt_rna_homolog(bad("hi", 1.2)), "between 0 and 1")
  expect_error(gt_rna_homolog(bad("lo", NA)), "both ends")
  expect_error(gt_rna_homolog(rbind(toy(), toy()[1, ])), "more than one line")
  expect_warning(gt_rna_homolog(bad("reason", "odd_reason", 2)), "odd_reason")
  expect_message(gt_rna_homolog(bad("ref_bias_checked", FALSE)), "reference-bias")
})

test_that("a gene missing for one group is shown as not listed, not left out", {
  d = toy(); d = d[!(d$group == "b" & d$gene == "G4"), ]
  expect_warning(gt <- gt_rna_homolog(d), "not listed")
  expect_equal(attr(gt, "counts")$not_listed, c(0, 1))
  L = suppressMessages(draw(gt)); m = L$rna.homolog$marks
  expect_equal(m$status[m$track == 1 & m$gene == "G4"], "not_listed")
})

test_that("marks are drawn at the right share, apart, inside their window; counts per track are in the layout", {
  expect_message(L <- draw(gt_rna_homolog(toy(), height = 25)), "outside all windows")
  m = L$rna.homolog$marks; ct = L$rna.homolog$counts
  expect_equal(ct$outside, c(1, 1)); expect_equal(ct$not_testable, c(0, 1)); expect_equal(ct$low_power, c(1, 0)); expect_equal(ct$tested, c(3, 3))
  expect_equal(L$rna.homolog$outside[["1"]], "G5")
  expect_equal(nrow(m), 8)
  for (j in 1:2)
  {
    k = m[m$track == j, ]
    expect_equal(k$y, gt_layout_y(L, j, k$share_A))
    expect_true(all(diff(k$x[1:3]) >= (k$width[1:2] + k$width[2:3]) / 2 - 1e-6))
    expect_true(all(k$x - k$width / 2 >= L$windows$x0[k$window] - 1e-6 & k$x + k$width / 2 <= L$windows$x1[k$window] + 1e-6))
  }
  expect_equal(m$x[m$track == 1], m$x[m$track == 2]) ## columns line up between groups
  expect_equal(m$x.true[1], gt_layout_x(L, "1", 5.005e6), tolerance = 1e-3)
  expect_equal(L$tracks$type, c("rna", "rna"))
})

test_that("text falls back to the table, then to the whole plot, then warns; low rows warn", {
  d = toy()
  mode = function(...) suppressMessages(draw(gt_rna_homolog(d, height = 25), ...))$rna.homolog
  expect_equal(unname(mode()$mode), c("text", "text"))
  expect_equal(unname(mode(width = 3.2)$mode), c("table", "table"))
  narrow = GRanges(c("1", "2"), IRanges(c(4.9e6, 1e6), c(5.1e6, 9e6)))
  expect_equal(unname(mode(w = narrow)$spread), c("plot", "plot"))
  expect_warning(mode(w = GRanges("1", IRanges(4e6, 6e6)), width = 1.5), "overlap")
  expect_warning(mode(height = 1.8), "raise height")
})

test_that("it combines with a log1p graph track, keeps the CN range out of y.policy, and draws in the classic style", {
  segs = GRanges(c("1", "1", "2"), IRanges(c(4e6, 5e6, 2e6), c(5e6 - 1, 6e6, 4e6)), cn = c(2, 90, 2))
  cn = gTrack(segs, y.field = "cn", name = "cn", y.log1p = TRUE, height = 10)
  gt = c(gt_rna_homolog(toy(), height = 25), cn)
  L0 = suppressMessages(draw(gt)); L1 = suppressMessages(draw(gt, y.policy = "shared.log1p"))
  expect_equal(L0$tracks[1:2, c("ydata0", "ydata1")], L1$tracks[1:2, c("ydata0", "ydata1")])
  expect_equal(L0$tracks$type, c("rna", "rna", "y"))
  expect_equal(nrow(suppressMessages(draw(gt, style = NULL))$rna.homolog$marks), 8)
  expect_null(draw(cn)$rna.homolog)
})
