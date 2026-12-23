## Small segments (additive): dense runs of tiny copy number segments.
##
## Two separate tools, both off by default:
##   * pub_style(seg.min.mm = 0.4): every copy number segment is drawn at least this wide (mm). Only the drawn box changes:
##     it grows evenly to both sides of its true position (shifted back at a window edge). Junctions attach to its drawn ends;
##     REF connectors stay at the true borders, so they are vertical.
##     plot.gTrack() returns the number of widened segments per track and window in layout$seg.min.
##   * gt_merge_segments(gt, tol, max.width): a display copy of a track in which neighboring segments of similar copy number
##     are one drawn piece. The counts, the table piece -> original segments and the rule are returned with it.
## Neither one changes the input graph.

## internal: called by draw.grl just before the boxes are drawn. x: segment table with pos1 / pos2 in plot units
.gt_seg_min = function(x, window.segs)
{
  mm = .gts()$seg.min.mm
  if (is.null(mm) || !length(mm) || is.na(mm[1]) || mm[1] <= 0 || !NROW(x)) return(x)
  vis = !(.gt_transparent(x$col) & .gt_transparent(x$border)) ## loose-end ranges and merge anchors are not drawn, so not widened
  if (!is.null(x$loose)) vis = vis & !(x$loose %in% TRUE)
  need = .mm2x(mm[1]); w = x$pos2 - x$pos1
  thin = vis & !is.na(w) & w < need
  ## both strand copies of a node count once
  key = paste(x$window, x$start, x$end, signif(x$y, 9)); one = vis & !duplicated(paste(key, vis))
  n = nrow(window.segs); wf = factor(x$window, levels = seq_len(n))
  .gt_style$seg.min.log = c(.gt_style$seg.min.log, list(data.frame(track = NA_integer_, window = seq_len(n), segments = as.integer(table(wf[one])),
                                                                  widened = as.integer(table(wf[one & thin])), min.mm = mm[1])))
  if (any(thin))
  {
    x$pos1.true = x$pos1; x$pos2.true = x$pos2
    ws = window.segs$start[x$window[thin]]; we = window.segs$end[x$window[thin]]
    half = pmin(need, we - ws) / 2
    mid = pmin(pmax((x$pos1[thin] + x$pos2[thin]) / 2, ws + half), we - half)
    x$pos1[thin] = mid - half; x$pos2[thin] = mid + half
  }
  x
}

## internal: REF connectors (edges that are not $not.flat, between two segments that are both drawn) go back to the true border,
## which lies inside the widened box; from the widened ends they would be slanted
.gt_seg_min_ref = function(edges, x)
{
  if (is.null(x$pos1.true)) return(edges)
  k = which(!edges$dangle & !(if (is.null(edges$not.flat)) FALSE else edges$not.flat %in% TRUE))
  a = edges$from.gr[k]; b = edges$to.gr[k]
  edges$x.pos.from[k] = ifelse(x$strand[a] != '-', x$pos2.true[a], x$pos1.true[a])
  edges$x.pos.to[k] = ifelse(x$strand[b] != '-', x$pos1.true[b], x$pos2.true[b])
  edges
}

## internal: the records written since the last call belong to track j
.gt_seg_min_tag = function(j)
  .gt_style$seg.min.log = lapply(.gt_style$seg.min.log, function(d) { d$track[is.na(d$track)] = j; d })

## internal: add the counts to the layout plot.gTrack returns
.gt_seg_min_layout = function(lay)
{
  d = do.call(rbind, .gt_style$seg.min.log)
  if (is.null(d)) return(lay)
  d$name = lay$tracks$name[match(d$track, lay$tracks$track)]
  lay$seg.min = d[, c('track', 'name', 'window', 'segments', 'widened', 'min.mm')]
  lay
}

## internal: fully transparent colors (NA is a color gTrack fills in later, so it is drawn)
.gt_transparent = function(col)
{
  out = rep(FALSE, length(col)); ok = !is.na(col)
  if (any(ok)) out[ok] = grDevices::col2rgb(as.character(col[ok]), alpha = TRUE)['alpha', ] == 0
  out
}

## internal: greedy grouping, left to right, of consecutive values: a value joins the open piece while
## max - min of the piece stays within max(tol, tol.rel * min). `ok`[i]: value i may join value i - 1
.gt_merge_runs = function(v, ok, tol, tol.rel)
{
  id = integer(length(v)); g = 0L; lo = hi = NA_real_
  for (i in seq_along(v))
  {
    l = min(lo, v[i]); h = max(hi, v[i])
    if (i > 1 && ok[i] && h - l <= max(tol, tol.rel * l) + 1e-9) { lo = l; hi = h }
    else { g = g + 1L; lo = hi = v[i] }
    id[i] = g
  }
  id
}

#' @name gt_merge_segments
#' @title Draw neighboring segments of similar copy number as one, for display only
#' @description
#' Returns a copy of a gTrack in which runs of neighboring segments with similar copy number are one drawn piece. This is a
#' drawing aid for dense runs of tiny segments. The input and the graph it came from are not changed, and the result must not
#' be used for analysis.
#'
#' The rule: segments are read from left to right. A segment joins the piece before it when the two abut on the same strand,
#' both are at most \code{max.width} wide, they have the same color, border and label, and the largest and smallest copy
#' number in the piece differ by no more than \code{max(tol, tol.rel * smallest)}. So no drawn level is further than that from
#' any of its segments. A piece never crosses the breakend of a drawn ALT junction or a loose end, unless
#' \code{across.alt} / \code{across.loose} is TRUE. A junction is drawn when its \code{lwd} is above 0 and its color is not
#' fully transparent; breakends of junctions that are not drawn do not stop a merge, and those inside a piece are counted.
#' Segments that overlap others on the same strand, or that have no copy number, are never merged.
#'
#' The copy number of a piece is the width-weighted mean of its segments (whole segments, also when a window cuts them).
#' Edges are renumbered. An edge at the end of a piece attaches to the piece. An edge that ends inside a piece keeps its true
#' position: it attaches to an invisible anchor range (\code{merge.anchor}) at the height of the piece. Only the REF
#' connectors between two segments of the same piece are removed.
#' @param gt gTrack; tracks of segments with a y.field are merged, all others (points, lines, bars, matrices, walks) are
#'   returned as they are
#' @param tol largest copy number difference inside one piece (0: only equal copy number)
#' @param tol.rel the same as a fraction of the smallest copy number in the piece (0.1 = 10 percent); the larger of the two
#'   limits holds. Useful on a log1p axis, where a difference of 5 copies matters at 10 copies and not at 300.
#' @param max.width segments wider than this (bp) are never merged
#' @param windows GRanges to count in (the plotted windows); NULL: only the whole track is counted
#' @param tracks track numbers to merge (default: all that can be)
#' @param across.alt,across.loose TRUE: also merge across drawn ALT breakends / loose ends
#' @return gTrack with the attribute "seg.merge" (read it with \code{gt_merge_info}; combining with c() or subsetting drops it),
#' a list of
#' \describe{
#'   \item{counts}{per track and window (window NA = whole track): segments before and after, pieces made of several segments,
#'     the largest distance between a drawn and an original copy number (max.dev), and the breakends inside pieces of drawn
#'     (alt.inside) and not drawn (hidden.inside) ALT junctions and loose ends (loose.inside)}
#'   \item{map}{one row per original segment and strand copy: track, piece (index in the returned track), its position and
#'     drawn copy number, n (segments in the piece), and index, position and copy number of the original segment}
#'   \item{rule}{one sentence for the caption}
#'   \item{skipped}{tracks that were not merged, with the reason}
#' }
#' The drawn ranges carry merge.n (number of segments) and merge.anchor.
#' @export
gt_merge_segments = function(gt, tol = 0, max.width = Inf, tol.rel = 0, windows = NULL, tracks = NULL, across.alt = FALSE,
                             across.loose = FALSE)
{
  if (!inherits(gt, 'gTrack')) stop('gt must be a gTrack')
  for (a in list(tol, max.width, tol.rel)) if (!is.numeric(a) || length(a) != 1 || is.na(a) || a < 0) stop('tol, tol.rel and max.width must be single numbers >= 0')
  if (!is.null(windows) && !inherits(windows, 'GRanges')) stop('windows must be a GRanges')
  if (!is.null(tracks) && !all(tracks %in% seq_along(gt@data))) stop('tracks must be track numbers of gt')
  f = formatting(gt)
  flag = function(k, j) !is.null(f[[k]]) && isTRUE(as.logical(f[[k]][j]))
  counts = map = skipped = list()
  for (j in if (is.null(tracks)) seq_along(gt@data) else unique(tracks))
  {
    d = gt@data[[j]]; yf = f$y.field[j]
    odd = Filter(function(k) flag(k, j), c('circles', 'lines', 'bars', 'triangle', 'raster', 'draw.paths', 'sashimi'))
    why = if (!inherits(d, 'GRanges')) 'data is not a GRanges'
          else if (length(yf) != 1 || is.na(yf) || !yf %in% names(GenomicRanges::values(d))) 'no y.field'
          else if (length(odd)) paste('drawn as', paste(odd, collapse = ', '))
          else if (!length(d)) 'empty' else NA
    if (!is.na(why)) { skipped[[length(skipped) + 1]] = data.frame(track = j, reason = why, stringsAsFactors = FALSE); next }
    m = .gt_merge_track(d, gt@edges[[j]], yf, tol, tol.rel, max.width, windows, across.alt, across.loose, f$gr.colorfield[j], f$gr.labelfield[j])
    gt@data[[j]] = m$data; if (!is.null(m$edges)) gt@edges[[j]] = m$edges
    nm = if (is.null(f$name)) NA_character_ else as.character(f$name[j])
    counts[[length(counts) + 1]] = cbind(track = j, name = nm, m$counts, stringsAsFactors = FALSE)
    map[[length(map) + 1]] = cbind(track = j, m$map)
  }
  counts = do.call(rbind, counts)
  num = function(x) format(x, big.mark = ',', scientific = FALSE, trim = TRUE)
  lim = c(if (tol > 0 || tol.rel == 0) num(tol), if (tol.rel > 0) paste0(num(100 * tol.rel), '% of the smallest'))
  no = c(if (!across.alt) 'a drawn junction breakend', if (!across.loose) 'a loose end')
  rule = paste0('For display only, neighboring segments', if (is.finite(max.width)) paste0(' of at most ', num(max.width), ' bp'),
                if (tol == 0 && tol.rel == 0) ' with equal copy number' else paste0(' whose copy numbers differ by at most ', paste(lim, collapse = ' or '), if (length(lim) > 1) ' (the larger limit)'),
                ' are drawn as one at their width-weighted mean', if (length(no)) paste0(', never across ', paste(no, collapse = ' or ')), '.')
  attr(gt, 'seg.merge') = list(counts = counts, map = do.call(rbind, map), rule = rule,
                               skipped = if (length(skipped)) do.call(rbind, skipped) else data.frame(track = integer(0), reason = character(0)))
  gt
}

#' @rdname gt_merge_segments
#' @export
gt_merge_info = function(gt) attr(gt, 'seg.merge')

## internal: one track of gt_merge_segments
.gt_merge_track = function(d, ed, yf, tol, tol.rel, max.width, windows, across.alt, across.loose, colorfield = NA, labelfield = NA)
{
  n = length(d); v = GenomicRanges::values(d); y = as.numeric(v[[yf]])
  chr = as.character(GenomicRanges::seqnames(d)); s = GenomicRanges::start(d); e = GenomicRanges::end(d); str = as.character(GenomicRanges::strand(d))
  loose = if (is.null(v$loose)) rep(FALSE, n) else v$loose %in% TRUE
  has.ed = !is.null(ed) && NROW(ed) > 0 && all(c('from', 'to') %in% names(ed))
  E = if (has.ed) as.data.frame(ed, stringsAsFactors = FALSE) else data.frame(from = integer(0), to = integer(0))

  ## borders are keyed by the base to their left: the right end of a segment is e, its left end is s - 1. Strand copies share them
  bk = function(i, right) paste(chr[i], as.integer(ifelse(rep_len(right, length(i)), e[i], s[i] - 1L)))
  from.right = str[E$from] != '-'; to.right = str[E$to] == '-' ## the ends draw.grl attaches to
  bf = bk(E$from, from.right); bt = bk(E$to, to.right)
  type = if (is.null(E$type)) rep(NA_character_, nrow(E)) else as.character(E$type)
  abut = bf == bt & from.right != to.right & !loose[E$from] & !loose[E$to]
  is.loose = type %in% 'loose' | loose[E$from] | loose[E$to]
  is.ref = !is.loose & (type %in% 'REF' | (is.na(type) & abut)) & !(if (is.null(E$not.flat)) FALSE else E$not.flat %in% TRUE)
  alt = !is.loose & !is.ref
  shown = !(if (is.null(E$lwd)) FALSE else E$lwd %in% 0) & !(if (is.null(E$col)) FALSE else .gt_transparent(E$col))
  b.alt = unique(c(bf[alt & shown], bt[alt & shown])); b.hid = setdiff(c(bf[alt & !shown], bt[alt & !shown]), b.alt)
  ## a loose end sits on the segment, not on the invisible loose range
  b.loose = c(bf[is.loose & !loose[E$from]], bt[is.loose & !loose[E$to]])
  if (!is.null(v$loose.left)) b.loose = c(b.loose, bk(which(v$loose.left %in% TRUE & !loose), FALSE))
  if (!is.null(v$loose.right)) b.loose = c(b.loose, bk(which(v$loose.right %in% TRUE & !loose), TRUE))
  b.loose = unique(b.loose)
  stop.at = c(if (!across.alt) b.alt, if (!across.loose) b.loose)

  ## pieces
  look = do.call(paste, c(lapply(setdiff(intersect(c('col', 'border', 'label', colorfield, labelfield), names(v)), yf), function(k) as.character(v[[k]])),
                          list(rep('', n)), sep = '\r'))
  o = order(loose, chr, str, s, e); p = o[-1]; q = o[-n] ## q is the left neighbor of p
  grp = paste(chr, str, loose)
  over = rep(FALSE, n) ## overlaps another segment on its strand
  if (n > 1) for (ix in split(o, grp[o])) if (length(ix) > 1 && !loose[ix[1]])
  {
    k = length(ix); cm = cummax(as.numeric(e[ix]))
    over[ix[-1]] = s[ix[-1]] <= cm[-k]
    over[ix[-k]] = over[ix[-k]] | rev(cummin(rev(as.numeric(s[ix[-1]])))) <= e[ix[-k]]
  }
  can = !loose & !over & is.finite(y) & (e - s + 1) <= max.width
  ok = c(FALSE, grp[p] == grp[q] & can[p] & can[q] & s[p] == e[q] + 1 & look[p] == look[q] & !(bk(q, TRUE) %in% stop.at))
  pc = integer(n); pc[o] = .gt_merge_runs(y[o], ok, tol, tol.rel)
  pc = match(pc, unique(pc)) ## pieces in the order of their first segment, so an unmerged track keeps its order
  size = tabulate(pc, max(pc)); wd = as.numeric(e - s + 1)
  wmean = function(z) { z = as.numeric(z); m = as.vector(rowsum(z * wd, pc, reorder = TRUE)) / as.vector(rowsum(wd, pc, reorder = TRUE)); m[size == 1] = z[match(which(size == 1), pc)]; m }
  first = as.vector(tapply(seq_len(n), pc, function(i) i[which.min(s[i])])); last = as.vector(tapply(seq_len(n), pc, function(i) i[which.max(e[i])]))
  wide = as.vector(tapply(seq_len(n), pc, function(i) i[which.max(wd[i])]))
  out = d[wide]; GenomicRanges::ranges(out) = IRanges::IRanges(s[first], e[last])
  multi = size > 1
  ## columns of a merged piece: drawing fields from its widest segment, copy number = weighted mean, other fields NA unless all equal
  keep = c('col', 'border', 'label', 'lwd.border', 'ywid', 'loose', 'type', colorfield, labelfield)
  for (k in names(v))
  {
    z = GenomicRanges::values(out)[[k]]
    if (k %in% c(yf, 'cn') && is.numeric(v[[k]])) z = wmean(v[[k]])
    else if (k %in% c('loose.left', 'loose.cn.left')) z = v[[k]][first] else if (k %in% c('loose.right', 'loose.cn.right')) z = v[[k]][last]
    else if (!k %in% keep && is.atomic(v[[k]]) && any(multi))
    {
      same = vapply(split(v[[k]], pc), function(u) length(unique(u)) == 1, TRUE)
      z[multi & !same] = NA
    }
    GenomicRanges::values(out)[[k]] = z
  }
  yp = as.numeric(GenomicRanges::values(out)[[yf]])
  out$merge.n = size; out$merge.anchor = FALSE

  inside = function(b) { k = bk(seq_len(n), TRUE); hit = e < e[last[pc]] & k %in% b; unique(data.frame(chr = chr[hit], pos = e[hit], stringsAsFactors = FALSE)) }
  if (has.ed)
  {
    ## edge ends that sit at the end of their piece attach to it, the others to an invisible anchor at their true position
    at.f = ifelse(from.right, e[E$from] == e[last[pc[E$from]]], s[E$from] == s[first[pc[E$from]]])
    at.t = ifelse(to.right, e[E$to] == e[last[pc[E$to]]], s[E$to] == s[first[pc[E$to]]])
    drop = is.ref & abut & pc[E$from] == pc[E$to] & !at.f & !at.t
    a = sort(unique(c(E$from[!drop & !at.f], E$to[!drop & !at.t])))
    if (length(a))
    {
      an = d[a]; GenomicRanges::values(an)[[yf]] = yp[pc[a]]; an$col = an$border = '#FFFFFF00'
      for (k in intersect(c('label', labelfield), names(v))) GenomicRanges::values(an)[[k]] = NA
      an$merge.n = 1L; an$merge.anchor = TRUE
      if (is.null(out$col)) out$col = NA_character_
      if (is.null(out$border)) out$border = NA_character_
      GenomicRanges::values(an) = GenomicRanges::values(an)[, names(GenomicRanges::values(out)), drop = FALSE]
    }
    ## the invisible range of a loose end moves with the level of its segment
    for (k in which(is.loose))
    {
      l = if (loose[E$from[k]]) E$from[k] else if (loose[E$to[k]]) E$to[k] else next
      sg = if (l == E$from[k]) E$to[k] else E$from[k]
      if (!loose[sg] && size[pc[sg]] > 1) GenomicRanges::values(out)[[yf]][pc[l]] = y[l] + yp[pc[sg]] - y[sg]
    }
    new = E
    new$from = ifelse(at.f, pc[E$from], length(out) + match(E$from, a)); new$to = ifelse(at.t, pc[E$to], length(out) + match(E$to, a))
    new = new[!drop, , drop = FALSE]
    if (length(a)) out = c(out, an)
    if (data.table::is.data.table(ed)) new = data.table::as.data.table(new)
  }

  ## counts: strand copies of a segment count once
  seg = function(i, ps) i[!duplicated(paste(chr[i], ps[1, i], ps[2, i]))]
  so = seg(which(!loose), rbind(s, e)); dev = abs(y - yp[pc])
  pz = which(!loose[wide]); pz = pz[!duplicated(paste(chr[wide[pz]], s[first[pz]], e[last[pz]]))]
  ins = list(alt.inside = inside(b.alt), hidden.inside = inside(b.hid), loose.inside = inside(b.loose))
  cnt = function(w)
  {
    ov = function(c0, a, b) if (is.null(w)) rep(TRUE, length(c0)) else sub('^chr', '', c0) == sub('^chr', '', w$chr) & b >= w$s & a <= w$e
    i = so[ov(chr[so], s[so], e[so])]; k = pz[ov(chr[wide[pz]], s[first[pz]], e[last[pz]])]
    dv = dev[i]; dv = dv[is.finite(dv)]
    cbind(data.frame(window = if (is.null(w)) NA_character_ else paste0(w$chr, ':', w$s, '-', w$e), before = length(i), after = length(k), pieces.merged = sum(size[k] > 1),
                     max.dev = if (length(dv)) max(dv) else NA_real_, stringsAsFactors = FALSE),
          as.data.frame(lapply(ins, function(b) sum(ov(b$chr, b$pos, b$pos)))))
  }
  W = c(list(NULL), if (!is.null(windows)) lapply(seq_along(windows), function(i) list(chr = as.character(GenomicRanges::seqnames(windows))[i],
                                                                                    s = GenomicRanges::start(windows)[i], e = GenomicRanges::end(windows)[i])))
  i = which(!loose)
  list(data = out, edges = if (has.ed) new else NULL, counts = do.call(rbind, lapply(W, cnt)),
       map = data.frame(piece = pc[i], chr = chr[i], strand = str[i], start = s[first[pc[i]]], end = e[last[pc[i]]], cn = yp[pc[i]], n = size[pc[i]],
                        orig = i, orig.start = s[i], orig.end = e[i], orig.cn = y[i], stringsAsFactors = FALSE))
}
