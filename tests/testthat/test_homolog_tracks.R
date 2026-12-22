library(testthat)
library(gTrack)
library(GenomicRanges)

context("homolog tracks")

## synthetic data only: 4 segments on chr1 (the third without phase), 1 on chr2
seg = function(...) {
  l = function(st, en, h, cn, tot, ps, chr = "1") data.frame(group = "g", chr = chr, start = st, end = en, homolog = h, cn = cn, total_cn = tot,
                                                            phase_set = ps, posterior = ifelse(is.na(ps), NA, 0.95), stringsAsFactors = FALSE)
  rbind(l(1, 1000, c("A", "B"), c(2, 1), 3, "P1"), l(1001, 2000, c("A", "B", "unassigned"), c(5, 1, 2), 8, c("P1", "P1", NA)),
        l(2001, 3000, "unassigned", 4, 4, NA), l(3001, 4000, c("A", "B"), c(3, 0), 3, "P2"), l(1, 1000, c("A", "B"), c(1, 1), 2, "P3", chr = "2"))
}
jx = function(c1, p1, s1, c2, p2, s2, h1, h2, id) data.frame(group = "g", chr1 = c1, pos1 = p1, strand1 = s1, chr2 = c2, pos2 = p2, strand2 = s2,
                                                              cn = 1, homolog1 = h1, homolog2 = h2, junction_id = id, stringsAsFactors = FALSE)
J = rbind(jx("1", 2000, "+", "1", 1001, "-", "A", "A", "dup"), jx("1", 1000, "+", "1", 2000, "+", "A", "B", "ih"),
          jx("1", 1000, "+", "1", 3001, "-", "A", "B", "sets"), jx("1", 3000, "+", "2", 1, "-", "unassigned", "A", "un"))
W = GRanges(c("1", "2"), IRanges(1, c(4000, 1000)))
draw = function(gt, win = W, ...) { f = tempfile(fileext = ".pdf"); pdf(f, 7, 6); on.exit(dev.off()); suppressWarnings(plot(gt, win, ...)) }
bell = pub_style(arc.style = "bell", arc.strand = TRUE)

test_that("colors", {
  expect_equal(gt_homolog_colors(c("B", "A", NA, "unassigned")), c("#C2A5CF", "#762A83", "#BDBDBD", "#BDBDBD"))
  expect_error(gt_homolog_colors("C"), "A, B or unassigned")
})

test_that("input rules stop", {
  s = seg(); s$cn[1] = 3; expect_error(gt_homolog(s), "sum rule")
  s = seg(); s$cn[1] = 2.4; expect_s4_class(gt_homolog(s), "gTrack")
  s = seg(); s$posterior[1] = 0.8; expect_error(gt_homolog(s), "posterior")
  s = seg(); s$phase_set[1] = NA; expect_error(gt_homolog(s), "phase_set")
  s = seg(); s$homolog[5] = "C"; expect_error(gt_homolog(s), "homolog must be")
  s = seg(); s$total_cn[1] = 3.2; expect_error(gt_homolog(s), "total_cn differs")
  s = seg(); s$chr = paste0("chr", s$chr); expect_error(gt_homolog(s), "prefix")
  s = seg(); expect_error(gt_homolog(rbind(s, s[1, ])), "more than one line")
  s = seg(); s$start[6] = 1500; expect_error(gt_homolog(s), "overlap")
})

test_that("rows keep the three states apart and the numbers unchanged", {
  gt = gt_homolog(seg())
  expect_equal(formatting(gt)$homolog.row, c("unassigned", "B", "A", "phase"))
  expect_equal(gt@data[[1]]$cn, c(2, 4)); expect_equal(gt@data[[2]]$cn, c(1, 1, 0, 1)); expect_equal(gt@data[[3]]$cn, c(2, 5, 3, 1))
  s = attr(gt, "summary")
  expect_equal(s$homolog, c("A", "B", "unassigned")); expect_equal(s$copies * 1e6, c(11000, 3000, 6000)); expect_equal(sum(s$copies_share), 1)
  expect_equal(s$width, c(4000, 3000, 2000)); expect_equal(s$n_segments, c(4, 4, 2)) ## B with cn 0 is a line, but no width
  b = attr(gt, "phase_borders"); expect_equal(c(b$left, b$right), c(2000, 3001)); expect_equal(b$set2, "P2")
  w = gt_homolog_summary(seg(), GRanges("chr1", IRanges(501, 1500)))
  expect_equal(w$copies * 1e6, c(3500, 1000, 1000))
})

test_that("inter-homolog only within one phase set; edges join the right segment ends", {
  gt = gt_homolog(seg(), J); j = attr(gt, "junctions")
  expect_equal(j$relation, c("same homolog", "inter-homolog", "between phase sets", "unassigned"))
  e = gt@edges[[3]]; d = gt@data[[3]]
  expect_equal(e$junction_id, "dup")
  expect_equal(end(d)[e$from], 2000); expect_equal(as.character(strand(d))[e$from], "+") ## leaves the right end
  expect_equal(start(d)[e$to], 1001); expect_equal(as.character(strand(d))[e$to], "+")   ## enters the left end
  o = gt_homolog(seg(), J, layout = "offset"); expect_equal(nrow(o@edges[[1]]), 4)
  x = o@edges[[1]]; k = x$junction_id == "ih"; expect_equal(as.character(strand(o@data[[1]]))[x$to[k]], "-") ## + strand mate: right end of a - copy
  expect_equal(o@data[[1]]$homolog[x$to[k]], "B")
  bad = J; bad$pos1[1] = 9e5; expect_warning(g <- gt_homolog(seg(), bad), "1 junction"); expect_equal(sum(!attr(g, "junctions")$placed), 1)
})

test_that("plot: shared y, layout report, survives c(), all styles", {
  gt = gt_homolog(seg(), J); other = gTrack(GRanges("1", IRanges(1, 4000)), name = "x")
  for (st in list(NULL, pub_style(), bell)) for (yp in list(NULL, "log1p"))
  {
    L = draw(c(gt, other), style = st, y.policy = yp); tr = L$tracks[1:3, ]
    expect_equal(length(unique(tr$ydata1)), 1); expect_equal(tr$ydata0, c(0, 0, 0)); expect_true(max(tr$ydata1) >= if (is.null(yp)) 5 else log10(6))
    h = L$homolog
    expect_equal(h$junctions$drawn, c("in row", "between rows", "between rows", "between rows"))
    expect_true(all(h$borders$drawn)); expect_equal(nrow(h$summary), 6)
  }
  L = draw(gt, GRanges("1", IRanges(1, 1500)), style = bell)
  expect_equal(L$homolog$junctions$drawn, c("in row, one end", "between rows, one end", "between rows, one end", "no: both ends outside the windows"))
  expect_equal(L$homolog$borders$drawn, FALSE)
  L = draw(gt_homolog(seg(), J, layout = "offset"), style = bell); expect_true(all(L$homolog$junctions$drawn == "in row"))
  expect_null(draw(other, W)$homolog)
})

test_that("groups without phase, and TSV input with a build line", {
  s = data.frame(group = "u", chr = "1", start = 1, end = 4000, homolog = "unassigned", cn = 2, total_cn = 2, phase_set = NA, posterior = NA)
  gt = gt_homolog(rbind(seg()[, names(s)], s))
  expect_equal(length(gt), 8); expect_error(draw(gt, style = bell), NA); expect_error(draw(gt_homolog(s), style = bell), NA)
  f = tempfile(); writeLines("# build=hg38", f); suppressWarnings(write.table(seg(), f, sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE))
  expect_equal(attr(gt_homolog(f), "summary"), attr(gt_homolog(seg()), "summary"))
  jj = J; attr(jj, "build") = "GRCh37"; expect_error(gt_homolog(f, jj), "GRCh37")
})
