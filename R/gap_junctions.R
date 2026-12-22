## Junctions between windows (additive): how an ALT junction is drawn when its two ends lie in different windows.
##
## pub_style(arc.style = "bell", arc.gap = ):
##   "arc"  (default) the bell of every other junction, unchanged; between distant windows it is nearly flat and can be
##          read as a slope of the copy number
##   "stub" a short flag at each breakend and the partner in words ("to chr13:28.5"); nothing crosses the gap
##   "arch" one arch with vertical legs and a level top above the segments and bells of the row
## Only drawing changes. Junctions with an end outside all windows keep the dangling arrow. REF edges are not touched.
## Every junction concerned is listed in the layout plot.gTrack returns, see gt_gap_junctions().

## internal: start of a plot: forget earlier records; say so when the setting has no effect
.gap_reset = function(style)
{
  .gt_style$gap = list(); .gt_style$gap.n = 0L
  if (!is.null(style$arc.gap) && !identical(style$arc.gap, 'arc') && !identical(style$arc.style, 'bell'))
    message('arc.gap = "', style$arc.gap, '" needs arc.style = "bell"; junctions between windows are drawn as before')
}

## internal: give the junctions recorded since the last call their track number and name (called once per track)
.gap_note = function(j, name)
{
  n = length(.gt_style$gap)
  for (k in seq_len(n)[seq_len(n) > .gt_style$gap.n])
    .gt_style$gap[[k]] = lapply(.gt_style$gap[[k]], function(d) if (is.null(d)) NULL else
      data.frame(track = j, name = as.character(name), d, row.names = NULL, stringsAsFactors = FALSE))
  .gt_style$gap.n = n
}

## internal: the record of the whole plot (NULL when arc.gap is off)
.gap_report = function(style)
{
  if (is.null(style$arc.gap) || identical(style$arc.gap, 'arc') || !identical(style$arc.style, 'bell')) return(NULL)
  d = if (length(.gt_style$gap)) do.call(rbind, lapply(.gt_style$gap, `[[`, 'junctions')) else data.frame()
  structure(d, labels = do.call(rbind, lapply(.gt_style$gap, `[[`, 'labels')), rule = switch(style$arc.gap,
    stub = 'Junctions between two windows are drawn as a flag at each breakend, pointing to the side it joins, with the partner position (Mb).',
    arch = 'Junctions between two windows are drawn as an arch with a level top; its height does not show copy number.'))
}

## internal: positions in Mb (or st$xaxis.unit) as in the axis, e.g. "chr13:28.5"
.gap_locus = function(st, chr, pos)
{
  add = !is.na(st$xaxis.chr.prefix) & !grepl('^chr', chr)
  paste0(ifelse(add, st$xaxis.chr.prefix, ''), chr, ':', formatC(pos / st$xaxis.unit, format = 'f', digits = st$arc.gap.digits))
}

## internal: which of the ALT edges `a` join two windows. Returns NULL when off or none, else a table with one row per junction
## (gGraph tracks hold both strand copies of an edge; the visible copy is kept): i = row in edges, breakends 1 / 2, drawn
.gap_pick = function(st, edges, a, ws, segs)
{
  if (is.null(st$arc.gap) || identical(st$arc.gap, 'arc') || !length(a) || is.null(ws) || nrow(ws) < 2 || is.null(segs)) return(NULL)
  mid = (segs$pos1 + segs$pos2) / 2
  win = function(g) vapply(mid[g], function(x) which.min(pmax(ws$start - x, x - ws$end, 0)), 1L)
  w1 = win(edges$from.gr[a]); w2 = win(edges$to.gr[a])
  k = which(w1 != w2)
  if (!length(k)) return(NULL)
  a = a[k]
  end = function(g, dir) ifelse(dir == '+', segs$end[g] - 1, segs$start[g])  ## draw.grl draws ranges up to end + 1
  col = as.character(edges$col[a]); alpha = grDevices::col2rgb(col, alpha = TRUE)[4, ]
  d = data.frame(i = a, all.i = I(as.list(a)),
                 chr1 = as.character(segs$seqnames[edges$from.gr[a]]), pos1 = end(edges$from.gr[a], edges$dir.from[a]),
                 side1 = ifelse(edges$dir.from[a] == '+', 'right', 'left'), win1 = w1[k], x1 = edges$x.pos.from[a], y1 = edges$y.pos.from[a],
                 chr2 = as.character(segs$seqnames[edges$to.gr[a]]), pos2 = end(edges$to.gr[a], edges$dir.to[a]),
                 side2 = ifelse(edges$dir.to[a] == '+', 'right', 'left'), win2 = w2[k], x2 = edges$x.pos.to[a], y2 = edges$y.pos.to[a],
                 cn = if (is.null(edges$cn)) NA_real_ else as.numeric(edges$cn[a]),
                 label = if (is.null(edges$label)) NA_character_ else as.character(edges$label[a]),
                 drawn = alpha > 0 & edges$lwd[a] > 0, stringsAsFactors = FALSE)
  ## breakend 1 = the one further left on the page
  sw = d$x1 > d$x2
  for (f in c('chr', 'pos', 'side', 'win', 'x', 'y'))
  {
    p = paste0(f, 1:2); tmp = d[sw, p[1]]; d[sw, p[1]] = d[sw, p[2]]; d[sw, p[2]] = tmp
  }
  key = paste(d$chr1, d$pos1, d$side1, d$win1, d$chr2, d$pos2, d$side2, d$win2)
  o = order(!d$drawn); d = d[o, , drop = FALSE]; key = key[o]
  all.i = split(d$i, key)
  d = d[!duplicated(key), , drop = FALSE]; key = key[!duplicated(key)]
  d$all.i = I(unname(all.i[key]))
  d[order(d$x1, d$x2), , drop = FALSE]
}

## internal: rounded path through corner points (mm radius), so that vertical legs and level tops stay vertical and level
.gap_path = function(x, y, r.mm = 1)
{
  X = x / .mm2x(1); Y = y / .mm2y(1); n = length(X)
  P = cbind(X[1], Y[1])
  for (i in seq_len(n - 2) + 1)
  {
    p = c(X[i], Y[i]); u = c(X[i - 1], Y[i - 1]) - p; v = c(X[i + 1], Y[i + 1]) - p
    lu = sqrt(sum(u^2)); lv = sqrt(sum(v^2)); r = min(r.mm, lu / 2, lv / 2)
    if (r < 1e-6) { P = rbind(P, p); next }
    q0 = p + u / lu * r; q1 = p + v / lv * r; t = seq(0, 1, length.out = 8)
    P = rbind(P, cbind((1 - t)^2 * q0[1] + 2 * t * (1 - t) * p[1] + t^2 * q1[1], (1 - t)^2 * q0[2] + 2 * t * (1 - t) * p[2] + t^2 * q1[2]))
  }
  P = rbind(P, c(X[n], Y[n]))
  cbind(P[, 1] * .mm2x(1), P[, 2] * .mm2y(1))
}

## internal: points every `by` mm along a path (obstacles for the labels)
.gap_dense = function(p, by = 0.4)
{
  do.call(rbind, lapply(seq_len(nrow(p) - 1), function(i)
  {
    n = max(2, ceiling(sqrt((diff(p[i + 0:1, 1]) / .mm2x(1))^2 + (diff(p[i + 0:1, 2]) / .mm2y(1))^2) / by))
    cbind(seq(p[i, 1], p[i + 1, 1], length.out = n), seq(p[i, 2], p[i + 1, 2], length.out = n))
  }))
}

## internal: do label boxes (centre x, bottom y, width, height) overlap an earlier one?
.gap_hits = function(x, y, w, h)
  vapply(seq_along(x), function(k) { o = seq_len(k - 1); any(abs(x[o] - x[k]) < (w[o] + w[k]) / 2 & y[o] < y[k] + h[k] & y[k] < y[o] + h[o]) }, TRUE)

## internal: draw the picked junctions. Returns apex (named by row of edges, arch only: bars and labels are then drawn by .pub_draw_edges as for a
## bell), the obstacle points for later labels, and the highest y a label may use
.gap_draw = function(st, edges, g, yr, ws, segs, obst)
{
  out = list(apex = NULL, obst = obst, ymax = -Inf)
  if (is.null(g)) return(out)
  v = which(g$drawn)
  g$text1 = g$text2 = NA_character_; g$text.drawn = NA; g$top = NA_real_; labels = NULL
  s1 = ifelse(g$side1 == 'right', 1, -1); s2 = ifelse(g$side2 == 'right', 1, -1)
  col = as.character(edges$col[g$i]); lwd = edges$lwd[g$i]; lty = edges$lty[g$i]
  body = segs$y[is.finite(segs$y)]; th = max(c(segs$ywid[is.finite(segs$ywid)], 0)) / 2
  if (length(v) && identical(st$arc.gap, 'arch'))
  {
    hk = if (isTRUE(st$arc.strand)) .mm2x(st$arc.hook.mm) else 0
    ## levels: arches that share a stretch of x get different heights, short ones inside
    lev = rep(0L, nrow(g))
    for (k in v[order(g$x2[v] - g$x1[v])])
    {
      o = v[lev[v] > 0 & g$x1[v] - 2 * hk < g$x2[k] + 2 * hk & g$x2[v] + 2 * hk > g$x1[k] - 2 * hk]
      lev[k] = max(c(0L, lev[o])) + 1L
    }
    ## a floor above every segment and, while there is room, above the bells; never below floor, so a full track is left at its top
    clear = .mm2y(1.2); floor = max(body) + th + clear
    want = max(floor, if (!is.null(out$obst)) max(out$obst[, 2]) + clear else -Inf)
    lab.h = graphics::strheight('J', cex = .pt2cex(st$label.size))
    step = .mm2y(1.3) + (if (any(!is.na(g$label[v]) & nzchar(g$label[v]))) 1.3 * lab.h else 0)
    top.max = yr[2] - 1.5 * lab.h
    base = max(floor, min(want, top.max - (max(lev) - 1) * step))
    if (max(lev) > 1) step = max(.mm2y(0.6), min(step, (max(top.max, base) - base) / (max(lev) - 1)))
    top = base + (lev - 1) * step
    for (k in v)
    {
      p = .gap_path(c(g$x1[k], g$x1[k] + s1[k] * hk, g$x1[k] + s1[k] * hk, g$x2[k] + s2[k] * hk, g$x2[k] + s2[k] * hk, g$x2[k]),
                    c(g$y1[k], g$y1[k], top[k], top[k], g$y2[k], g$y2[k]))
      graphics::lines(p[, 1], p[, 2], col = col[k], lwd = lwd[k], lty = lty[k], lend = 1)
      out$obst = rbind(out$obst, .gap_dense(p))
    }
    g$top[v] = top[v]
    out$apex = stats::setNames(top[v], g$i[v])
    out$ymax = max(top) + 3 * lab.h
  }
  if (length(v) && identical(st$arc.gap, 'stub'))
  {
    own = ifelse(is.na(g$label) | !nzchar(g$label), '', paste0(g$label, ' '))
    g$text1[v] = paste0(own, 'to ', .gap_locus(st, g$chr2, g$pos2))[v]
    g$text2[v] = paste0(own, 'to ', .gap_locus(st, g$chr1, g$pos1))[v]
    lab.col = if (is.null(edges$label.col)) col else as.character(edges$label.col[g$i])
    b = data.frame(k = rep(v, 2), end = rep(1:2, each = length(v)), x = c(g$x1[v], g$x2[v]), y = c(g$y1[v], g$y2[v]), s = c(s1[v], s2[v]),
                   win = c(g$win1[v], g$win2[v]), text = c(g$text1[v], g$text2[v]), stringsAsFactors = FALSE)
    b = b[order(b$x, b$y), , drop = FALSE]
    w = .mm2x(st$arc.gap.mm[1]); b$tip = b$x + b$s * w; b$top = NA_real_
    cexl = .pt2cex(st$label.size); lab.h = graphics::strheight('J', cex = cexl)
    lw = graphics::strwidth(b$text, cex = cexl) * 1.08; lh = rep(lab.h * 1.15, nrow(b))
    for (i in seq_len(nrow(b))) ## flags at (nearly) the same breakend are stacked, one text line apart
    {
      t = b$y[i] + .mm2y(st$arc.gap.mm[2]); o = seq_len(i - 1)
      while (any(abs(b$x[o] - b$x[i]) < 2 * w & abs(b$top[o] - t) < 1.25 * lab.h)) t = t + 0.3 * lab.h
      b$top[i] = t
    }
    for (i in seq_len(nrow(b)))
    {
      k = b$k[i]
      graphics::lines(c(b$x[i], b$x[i]), c(b$y[i], b$top[i]), col = col[k], lwd = lwd[k], lend = 1)
      graphics::arrows(b$x[i], b$top[i], b$tip[i], b$top[i], length = 0.03, angle = 25, col = col[k], lwd = lwd[k])
      out$obst = rbind(out$obst, .gap_dense(cbind(c(b$x[i], b$x[i], b$tip[i]), c(b$y[i], b$top[i], b$top[i]))))
      .gt_edge_bars(edges[g$i[k], ], b$tip[i], b$top[i])
    }
    ## flags, support bars and the segments of the row are obstacles too
    sg = segs[is.finite(segs$y), , drop = FALSE]
    ob = out$obst
    for (i in seq_len(nrow(b))) if ((bh <- .gt_bars_h(edges, g$i[b$k[i]])) > 0)
      ob = rbind(ob, .gap_dense(cbind(b$tip[i], b$top[i] + c(0, bh))))
    if (nrow(sg)) ob = rbind(ob, do.call(rbind, lapply(seq_len(nrow(sg)), function(i)
    {
      p = .gap_dense(cbind(c(sg$pos1[i], sg$pos2[i]), sg$y[i]), 1); n = nrow(p); h = if (is.finite(sg$ywid[i])) sg$ywid[i] / 2 else 0
      cbind(p[rep(seq_len(n), 3), 1], rep(p[, 2], 3) + rep(c(-h, 0, h), each = n))
    })))
    ## a label stays inside the window of its breakend; a window too narrow for it lends space from the plot
    lim = range(c(ws$start, ws$end)); xr = cbind(ws$start[b$win], ws$end[b$win])
    nar = lw > xr[, 2] - xr[, 1]; xr[nar, ] = rep(lim, each = sum(nar))
    ly = b$top - lab.h / 2; ymax = max(yr[2] + lab.h, ly + lh)
    p = .repel(b$tip + b$s * (.mm2x(0.6) + lw / 2), ly, lw, lh, ymax = ymax, xr = xr, obst = ob, vert = rep(TRUE, nrow(b)))
    ## labels .repel could not free: the nearest place on a grid over the window that covers nothing, else the nearest one off the other labels,
    ## else the text is left out and reported
    ok = rep(TRUE, nrow(b))
    clash = function(i, x, y) { o = setdiff(which(ok), i); any(abs(p$x[o] - x) < (lw[o] + lw[i]) / 2 & p$y[o] < y + lh[i] & y < p$y[o] + lh[o]) }
    covers = function(i, x, y) any(abs(ob[, 1] - x) < lw[i] / 2 + .mm2x(0.4) & ob[, 2] > y & ob[, 2] < y + lh[i])
    for (i in seq_len(nrow(b)))
    {
      if (!(cl <- clash(i, p$x[i], p$y[i])) && !covers(i, p$x[i], p$y[i])) next
      cd = expand.grid(x = seq(xr[i, 1] + lw[i] / 2, max(xr[i, 1] + lw[i] / 2, xr[i, 2] - lw[i] / 2), length.out = 25),
                       y = seq(yr[1], max(yr[1], ymax - lh[i]), by = lh[i] / 2))
      cd = cd[order((pmax(abs(cd$x - b$tip[i]) - lw[i] / 2, 0) / .mm2x(1))^2 + ((cd$y + lh[i] / 2 - b$top[i]) / .mm2y(1))^2), ]
      free = Filter(function(m) !clash(i, cd$x[m], cd$y[m]), seq_len(nrow(cd)))
      hit = Find(function(m) !covers(i, cd$x[m], cd$y[m]), free)
      if (is.null(hit) && cl && length(free)) hit = free[1]
      if (!is.null(hit)) { p$x[i] = cd$x[hit]; p$y[i] = cd$y[hit] } else if (cl) ok[i] = FALSE
    }
    for (i in which(ok))
    {
      ## thin leader when the label had to move away from its flag
      from = b$top[i] + .gt_bars_h(edges, g$i[b$k[i]]) * (p$y[i] > b$top[i])  ## from the top of the support bars, if any
      nx = min(max(b$tip[i], p$x[i] - lw[i] / 2), p$x[i] + lw[i] / 2); ny = min(max(from, p$y[i]), p$y[i] + lh[i])
      if (sqrt(((nx - b$tip[i]) / .mm2x(1))^2 + ((ny - from) / .mm2y(1))^2) > 1.5)
        graphics::segments(b$tip[i], from, nx, ny, col = lab.col[b$k[i]], lwd = 0.4)
    }
    q = which(ok); cl = lab.col[b$k]
    if (isTRUE(st$label.halo)) .halo_text(p$x[q], p$y[q], b$text[q], col = cl[q], cex = cexl, adj = c(0.5, 0))
    else graphics::text(p$x[q], p$y[q], b$text[q], col = cl[q], cex = cexl, adj = c(0.5, 0))
    ## later (bell) labels keep off these boxes
    for (i in q) out$obst = rbind(out$obst, as.matrix(expand.grid(p$x[i] + lw[i] * seq(-0.5, 0.5, 0.1), p$y[i] + lh[i] * seq(0, 1, 0.25)))[, 1:2])
    labels = data.frame(text = b$text, x = p$x, y = p$y, w = lw, h = lh, drawn = ok, stringsAsFactors = FALSE)
    g$text.drawn[v] = vapply(v, function(k) all(ok[b$k == k]), TRUE)
    if (any(!ok)) warning(sum(!ok), ' label(s) of junctions between windows had no free place and were left out; see gt_gap_junctions()', call. = FALSE)
  }
  g$mode = st$arc.gap
  g = g[, c('chr1', 'pos1', 'side1', 'win1', 'chr2', 'pos2', 'side2', 'win2', 'cn', 'label', 'mode', 'drawn', 'top', 'text1', 'text2', 'text.drawn')]
  .gt_style$gap = c(.gt_style$gap, list(list(junctions = g, labels = labels)))
  out
}

#' @name gt_gap_junctions
#' @title Junctions between windows, as drawn
#' @description
#' Table of the ALT junctions whose two ends lie in different windows of a plot drawn with
#' \code{pub_style(arc.style = "bell", arc.gap = "stub")} or \code{"arch"}: one row per junction and track.
#' Breakend 1 is the one further left on the page.
#' @param layout the value returned by \code{plot.gTrack}
#' @return data.frame with track, name, chr1, pos1, side1, win1, chr2, pos2, side2, win2 (side: the end of the segment that
#'   is joined, "right" or "left"; win: window number), cn, label, mode, drawn (FALSE when the edge itself is invisible,
#'   lwd 0 or a transparent color, set by the caller), top (y of the arch top in user coordinates), text1, text2 (partner labels of a stub) and text.drawn (FALSE when
#'   a label had no free place). attr "rule" is a sentence for the caption; attr "labels" holds the box of every stub label
#'   (center x, bottom y, width, height in user coordinates). Without such junctions the table has no rows. NULL when arc.gap is "arc".
#' @export
gt_gap_junctions = function(layout) layout$gap.junctions
