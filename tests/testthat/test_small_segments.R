library(testthat)
library(gTrack)
library(GenomicRanges)

context("small segments: minimum drawn width and display merge")

## synthetic graph, both strand copies as gGnome writes them: 6 abutting segments of chr 1 (CN 10, 11, 10, 20, 21, 2)
sm_nodes = function()
{
  g = GRanges("1", IRanges(c(1, 4001, 4101, 4201, 5201, 5301), c(4000, 4100, 4200, 5200, 5300, 10000)), strand = "+",
              cn = c(10, 11, 10, 20, 21, 2), col = "grey80", border = "grey30", loose = FALSE, snode.id = 1:6)
  m = g; strand(m) = "-"; m$snode.id = -m$snode.id
  c(g, m)
}
sm_ref = function() rbind(data.frame(from = 1:5, to = 2:6), data.frame(from = 8:12, to = 7:11))
sm_edges = function(alt.lwd = 1, alt = data.frame(from = 5, to = 2)) ## default ALT: right end of 5 (5300) -> left end of 2 (4001)
  rbind(cbind(sm_ref(), type = "REF", lwd = 1, col = "grey", not.flat = FALSE),
        if (NROW(alt)) cbind(alt, type = "ALT", lwd = alt.lwd, col = "red", not.flat = TRUE))
sm_gt = function(...) gTrack(sm_nodes(), y.field = "cn", edges = sm_edges(...), name = "graph")
sm_win = c(GRanges("1", IRanges(1, 4600)), GRanges("1", IRanges(5001, 10000)))
bell = function(...) pub_style(arc.style = "bell", arc.strand = TRUE, ...)
## the arguments of a gTrack internal while a plot is drawn
sm_spy = function(what, expr, w = 7)
{
  log = list(); f0 = get(what, asNamespace("gTrack"))
  spy = function(...) { log[[length(log) + 1]] <<- list(...); f0(...) }
  assignInNamespace(what, spy, "gTrack"); on.exit(assignInNamespace(what, f0, "gTrack"))
  pdf(tempfile(fileext = ".pdf"), w, 3); on.exit(dev.off(), add = TRUE)
  lay = suppressWarnings(force(expr))
  list(log = log, lay = lay, mm = NULL)
}

test_that("merging uses the tolerance, the weighted mean and both strand copies", {
  m = gt_merge_segments(sm_gt(alt = NULL), tol = 1, windows = sm_win); i = gt_merge_info(m); d = m@data[[1]]
  expect_equal(i$counts$before, c(6, 4, 3)); expect_equal(i$counts$after, c(3, 2, 2)); expect_equal(i$counts$pieces.merged, c(2, 2, 1))
  expect_equal(length(d), 6); p = d[strand(d) == "+"]
  expect_equal(start(p), c(1, 4201, 5301)); expect_equal(end(p), c(4200, 5300, 10000))
  expect_equal(p$cn, c((4000 * 10 + 100 * 11 + 100 * 10) / 4200, (1000 * 20 + 100 * 21) / 1100, 2))
  expect_equal(sort(p$cn), sort(d$cn[as.logical(strand(d) == "-")])); expect_equal(p$merge.n, c(3, 2, 1))
  expect_equal(p$snode.id, c(NA, NA, 6)) ## an id is kept only where it is one segment
  expect_equal(i$counts$max.dev[1], 11 - p$cn[1])
  e = m@edges[[1]]; expect_equal(nrow(e), 4) ## 2 of 5 REF borders are left, on 2 strands
  expect_true(all(ifelse(as.logical(strand(d)[e$from] == "+"), end(d)[e$from] + 1 == start(d)[e$to], start(d)[e$from] - 1 == end(d)[e$to])))
  expect_equal(nrow(i$map), 12); expect_equal(sort(i$map$orig), 1:12)
  expect_equal(i$map$cn, d$cn[i$map$piece]); expect_equal(i$map$orig.cn, sm_nodes()$cn[i$map$orig])
  expect_match(i$rule, "at most 1 are drawn as one")
})

test_that("tolerance bounds the whole piece, not only neighbors; tol.rel and max.width hold", {
  g = GRanges("1", IRanges(1 + 0:4 * 100, width = 100), cn = 1:5); gt = gTrack(g, y.field = "cn")
  expect_equal(gt_merge_segments(gt, tol = 1)@data[[1]]$merge.n, c(2, 2, 1))
  expect_equal(length(gt_merge_segments(gt)@data[[1]]), 5)
  expect_equal(gt_merge_segments(gt, tol.rel = 0.5)@data[[1]]$merge.n, c(1, 2, 2))
  expect_equal(gt_merge_segments(sm_gt(alt = NULL), tol = 1, max.width = 500)@data[[1]]$merge.n, rep(c(1, 2, 1, 1, 1), 2))
  gap = GRanges("1", IRanges(c(1, 102, 203), width = 100), cn = 1); expect_equal(length(gt_merge_segments(gTrack(gap, y.field = "cn"))@data[[1]]), 3)
  g$cn = 1; g$col = c("red", "red", "blue", "blue", "blue"); expect_equal(gt_merge_segments(gTrack(g, y.field = "cn"))@data[[1]]$merge.n, c(2, 3))
  g$col = NULL; g$cn[3] = NA; expect_equal(gt_merge_segments(gTrack(g, y.field = "cn"))@data[[1]]$merge.n, c(2, 1, 2))
  expect_equal(length(gt_merge_segments(gTrack(c(g[1:2], g[2]), y.field = "cn"))@data[[1]]), 3) ## overlapping segments
  expect_error(gt_merge_segments(gt, tol = -1), "single numbers")
})

test_that("a drawn ALT breakend stops a merge, a hidden one is counted, across.alt keeps the edge at its true place", {
  m = gt_merge_segments(sm_gt(), tol = 1); d = m@data[[1]]; e = m@edges[[1]]; a = e[e$type == "ALT", ]
  expect_equal(d$merge.n, rep(c(1, 2, 2, 1), 2)) ## the - copies are split at the same border as the + copies
  expect_equal(c(end(d)[a$from], start(d)[a$to]), c(5300, 4001)); expect_equal(gt_merge_info(m)$counts$alt.inside, 0)
  for (k in 1:2)
  {
    m = if (k == 1) gt_merge_segments(sm_gt(alt.lwd = 0), tol = 1) else gt_merge_segments(sm_gt(), tol = 1, across.alt = TRUE)
    d = m@data[[1]]; e = m@edges[[1]]; a = e[e$type == "ALT", ]; ct = gt_merge_info(m)$counts
    expect_equal(d$merge.n[!d$merge.anchor], rep(c(3, 2, 1), 2)); expect_equal(sum(d$merge.anchor), 1)
    expect_equal(c(end(d)[a$from], start(d)[a$to]), c(5300, 4001)); expect_true(d$merge.anchor[a$to]); expect_false(d$merge.anchor[a$from])
    expect_equal(d$cn[a$to], d$cn[1]) ## on the drawn level
    expect_equal(c(ct$hidden.inside, ct$alt.inside), if (k == 1) c(1, 0) else c(0, 1))
  }
})

test_that("a loose end stops a merge, by edge or by column", {
  n = c(sm_nodes(), GRanges("1", IRanges(4100, 4100), strand = "+", cn = 11.25, col = "#FFFFFF00", border = "#FFFFFF00", loose = TRUE, snode.id = NA))
  e = rbind(sm_edges(alt = NULL), data.frame(from = 2, to = 13, type = "loose", lwd = 3, col = "blue", not.flat = FALSE))
  gt = gTrack(n, y.field = "cn", edges = e)
  m = gt_merge_segments(gt, tol = 1); d = m@data[[1]]
  expect_equal(d$merge.n[as.logical(strand(d) == "+") & !d$loose], c(2, 1, 2, 1))
  l = m@edges[[1]]; l = l[l$type == "loose", ]; expect_equal(end(d)[l$from], 4100); expect_true(d$loose[l$to])
  expect_equal(d$cn[l$to] - d$cn[l$from], 0.25) ## the mark keeps its distance to the drawn level
  m = gt_merge_segments(gt, tol = 1, across.loose = TRUE)
  expect_equal(gt_merge_info(m)$counts[, c("after", "loose.inside")], data.frame(after = 3, loose.inside = 1))
  n = sm_nodes(); n$loose.right = seq_along(n) == 2; n$loose.left = FALSE
  expect_equal(gt_merge_segments(gTrack(n, y.field = "cn"), tol = 1)@data[[1]]$merge.n, rep(c(2, 1, 2, 1), 2))
})

test_that("other tracks, the input and an unmerged track stay as they are", {
  gt = sm_gt(); b = gt; pts = gTrack(sm_nodes(), y.field = "cn", circles = TRUE); two = c(gt, pts)
  m = gt_merge_segments(two, tol = 1); expect_identical(gt@data, b@data); expect_identical(gt@edges, b@edges)
  expect_identical(m@data[[2]], two@data[[2]]); expect_equal(gt_merge_info(m)$skipped$reason, "drawn as circles")
  u = gt_merge_segments(gt); expect_equal(granges(u@data[[1]]), granges(gt@data[[1]])); expect_equal(u@data[[1]]$cn, gt@data[[1]]$cn)
  expect_equal(u@edges[[1]], gt@edges[[1]], check.attributes = FALSE)
})

test_that("seg.min.mm widens thin boxes only, edges attach to the drawn ends, counts are in the layout", {
  for (pol in list(NULL, "log1p"))
  {
    r0 = sm_spy(".pub_draw_edges", plot(sm_gt(), sm_win, style = bell(), y.policy = pol)); e0 = r0$log[[1]][[2]]
    r = sm_spy(".pub_draw_edges", { L = plot(sm_gt(), sm_win, style = bell(seg.min.mm = 2), y.policy = pol); L$mm = gTrack:::.mm2x(2); L }); e = r$log[[1]][[2]]
    expect_null(r0$lay$seg.min)
    expect_equal(r$lay$seg.min[, c("track", "name", "window", "segments", "widened")],
                 data.frame(track = 1L, name = "graph", window = 1:2, segments = c(4L, 3L), widened = c(2L, 1L)))
    a0 = e0[e0$type == "U" | e0$not.flat, ]; a0 = a0[a0$not.flat, ]; a = e[e$not.flat, ]
    bp = diff(unlist(r$lay$windows[1, c("x0", "x1")])) / 4600
    expect_equal(a$x.pos.from - a0$x.pos.from, unname(r$lay$mm - 100 * bp) / 2, tolerance = 1e-3) ## half of what was added, outward
    expect_equal(a0$x.pos.to - a$x.pos.to, unname(r$lay$mm - 100 * bp) / 2, tolerance = 1e-3)
    expect_equal(a$y.pos.from, a0$y.pos.from)
    ref = function(z) { z = z[!z$not.flat & !z$dangle, ]; z = z[order(z$from, z$to), ]; c(z$x.pos.from, z$x.pos.to) }
    expect_equal(ref(e), ref(e0)); expect_true(length(ref(e)) > 0) ## REF connectors do not move
  }
})

test_that("a widened box stays inside its window and other track types are untouched", {
  ws = data.frame(start = c(0, 60), end = c(50, 100)); st = getFromNamespace(".gt_style", "gTrack")
  pdf(tempfile(fileext = ".pdf"), 4, 3); plot.new(); plot.window(c(0, 100), c(0, 1)); st$style = bell(seg.min.mm = 1); st$seg.min.log = NULL
  x = data.frame(window = c(1, 1, 2, 2), start = 1:4, end = 2:5, y = 1, pos1 = c(0, 10, 99.99, 70), pos2 = c(0.01, 40, 100, 70.01), col = c("red", "red", "red", "#FFFFFF00"), border = c("red", "red", "red", "#FFFFFF00"))
  o = gTrack:::.gt_seg_min(x, ws); w = gTrack:::.mm2x(1); lg = st$seg.min.log; st$style = NULL; st$seg.min.log = NULL; dev.off()
  expect_equal(o$pos1, c(0, 10, 100 - w, 70)); expect_equal(o$pos2, c(w, 40, 100, 70.01)); expect_equal(lg[[1]]$widened, c(1L, 1L)); expect_equal(lg[[1]]$segments, c(2L, 1L))
  r = sm_spy("draw.ranges", plot(gTrack(sm_nodes(), y.field = "cn", circles = TRUE), sm_win, style = bell(seg.min.mm = 2))); expect_null(r$lay$seg.min)
})

test_that("merged tracks draw in bell, classic and shared log1p, with several windows", {
  m = gt_merge_segments(sm_gt(), tol = 1, across.alt = TRUE); pdf(tempfile(fileext = ".pdf"), 6, 3); on.exit(dev.off())
  for (s in list(NULL, pub_style(seg.min.mm = 0.4), bell(seg.min.mm = 0.4))) for (p in list(NULL, "shared.log1p"))
    expect_error(suppressWarnings(plot(c(m, sm_gt()), sm_win, style = s, y.policy = p)), NA)
})

test_that("a merged piece keeps the copies of the loose ends at its two ends", {
  n = sm_nodes(); n$loose.cn.left = seq_along(n); n$loose.cn.right = 10 * seq_along(n)
  gt = gTrack(n, y.field = "cn"); d = gt_merge_segments(gt, tol = 1, across.loose = TRUE)@data[[1]]; expect_true(any(d$merge.n > 1))
  for (i in which(d$merge.n > 1)) {
    same = as.character(seqnames(n)) == as.character(seqnames(d))[i] & as.character(strand(n)) == as.character(strand(d))[i]
    expect_equal(d$loose.cn.left[i], n$loose.cn.left[same & start(n) == start(d)[i]]); expect_equal(d$loose.cn.right[i], n$loose.cn.right[same & end(n) == end(d)[i]])
  }
})
