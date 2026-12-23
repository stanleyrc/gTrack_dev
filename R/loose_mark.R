## Clear loose-end marks for the bell style, and boxes over regions where copy number was not measured (both additive, off by default).
##
## pub_style(loose.mark = TRUE): every loose end of a gGraph track (edges of type "loose") gets a small open circle or a flag at the
## segment end it belongs to, in the edge color, with its copies written beside it when the track data hold them (node columns
## loose.cn.left / loose.cn.right, else the loose range's or the edge's cn). gGnome also adds a "loose" edge at the two ends of every
## chromosome; these are not breakends, so they get no mark, but they are counted. plot() returns the table of all loose ends inside
## the windows as layout$loose (track, seqnames, pos, side, cn, col, status, drawn).
##
## gt_mask_mark(): regions as formatting fields mask.region / mask.label / mask.type, drawn behind the segments of the chosen rows.
## plot() returns what was drawn as layout$mask.

## internal: before drawing, give each loose edge that is to be marked an id (edges$loose.id, loose.end, loose.cn) and keep the table
.gt_loose_prep = function(.Object, loose.arg = NULL)
{
  .gt_style$loose = .gt_style$loose.drawn = .gt_style$loose.groups = NULL
  st = .gts()
  if (is.null(st) || is.null(st$loose.mark) || identical(st$loose.mark, FALSE)) return(.Object)
  if (!identical(st$arc.style, 'bell'))
  {
    message('gTrack: loose.mark needs arc.style = "bell"; the classic loose-end marks are drawn')
    return(.Object)
  }
  .loose_shape(st) ## stops on an unknown shape
  f = formatting(.Object)
  lz = if (!is.null(loose.arg)) rep_len(as.logical(loose.arg), length(.Object))
       else if (!is.null(f$loose)) as.logical(f$loose) else rep(NA, length(.Object))
  tab = list()
  for (j in seq_len(length(.Object)))
  {
    d = .Object@data[[j]]; ed = .Object@edges[[j]]
    if (!inherits(d, 'GRanges') || is.null(ed) || NROW(ed) == 0 || !all(c('from', 'to') %in% names(ed))) next
    ed = as.data.frame(ed, stringsAsFactors = FALSE)
    isl = if (is.null(d$loose)) rep(FALSE, length(d)) else d$loose %in% TRUE
    lf = isl[ed$from] %in% TRUE; lt = isl[ed$to] %in% TRUE
    k = which((lf | lt) & !(lf & lt)) ## exactly one end is a loose range
    if (!length(k)) next
    node = ifelse(lf[k], ed$to[k], ed$from[k]); lr = ifelse(lf[k], ed$from[k], ed$to[k])
    neg = as.character(GenomicRanges::strand(d))[node] == '-'
    ## an edge leaves the right end of a + range and enters its left end (reversed for -)
    right = ifelse(lf[k], neg, !neg)
    pos = ifelse(right, GenomicRanges::end(d)[node], GenomicRanges::start(d)[node])
    num = function(v, i) if (is.null(v)) rep(NA_real_, length(i)) else suppressWarnings(as.numeric(v[i]))
    cn = ifelse(right, num(d$loose.cn.right, node), num(d$loose.cn.left, node))
    cn = ifelse(is.na(cn), num(d$cn, lr), cn)
    cn = ifelse(is.na(cn), num(ed$cn, k), cn)
    sl = GenomeInfoDb::seqlengths(d)[as.character(GenomicRanges::seqnames(d))[node]]
    tel = (!right & pos <= 1) | (right & !is.na(sl) & pos >= sl)
    col = if (is.null(ed$col)) rep(NA_character_, length(k)) else as.character(ed$col[k])
    col = ifelse(is.na(col), 'black', col)
    status = ifelse(tel, 'chromosome end', if (lz[j] %in% FALSE) 'hidden (loose = FALSE)' else 'mark')
    if (!is.null(ed$lwd)) status[status == 'mark' & ed$lwd[k] %in% 0] = 'hidden (lwd = 0)'
    t1 = data.frame(track = j, seqnames = as.character(GenomicRanges::seqnames(d))[node], pos = pos,
                    side = ifelse(right, 'right', 'left'), cn = cn, col = col, status = status, stringsAsFactors = FALSE)
    key = paste(t1$seqnames, t1$pos, t1$side)
    t1$id = paste(j, key)
    m = t1$status == 'mark'
    ed$loose.id = NA_character_; ed$loose.end = NA_character_; ed$loose.cn = NA_real_
    ed$loose.id[k[m]] = t1$id[m]
    ed$loose.end[k[m]] = ifelse(lf[k], 'to', 'from')[m] ## the end of the edge that is the segment
    ed$loose.cn[k[m]] = cn[m]
    .Object@edges[[j]] = ed
    tab[[length(tab) + 1]] = t1[!duplicated(key), , drop = FALSE] ## a gGraph track holds both strand copies
  }
  .gt_style$loose = if (length(tab)) do.call(rbind, tab) else
    data.frame(track = integer(), seqnames = character(), pos = numeric(), side = character(), cn = numeric(), col = character(),
               status = character(), id = character(), stringsAsFactors = FALSE)
  .Object
}

## internal: shape name from loose.mark (TRUE = circle)
.loose_shape = function(st)
{
  s = if (isTRUE(st$loose.mark)) 'circle' else st$loose.mark
  if (!is.character(s) || length(s) != 1 || !s %in% c('circle', 'flag')) stop('loose.mark must be FALSE, TRUE, "circle" or "flag"')
  s
}

## internal: one mark per element; (x, y) = segment end, side = +1 right end, -1 left end, size in mm. The circle touches the segment end
## from outside; the flag stands on it and its pennant points away from the segment.
.loose_glyph = function(shape, x, y, side, col, mm)
{
  col = grDevices::rgb(t(grDevices::col2rgb(col)), maxColorValue = 255) ## the edge color, opaque
  if (shape == 'circle')
    graphics::symbols(x + side * .mm2x(mm / 2), y, circles = rep(1, length(x)), inches = mm / 2 / 25.4, add = TRUE, fg = col, bg = 'white', lwd = 1)
  else
  {
    h = .mm2y(1.6 * mm)
    graphics::segments(x, y, x, y + h, col = col, lwd = 1, lend = 1)
    for (i in seq_along(x))
      graphics::polygon(x[i] + side[i] * c(0, .mm2x(0.9 * mm), 0), y[i] + h * c(1, 0.75, 0.5), col = col[i], border = col[i], lwd = 0.5)
  }
}

## internal: marks and copies of the loose ends of one track; edges as positioned by draw.grl, labs = boxes (center x, bottom y, w, h) of
## the edge labels already written, obst = points on the drawn arcs
.gt_loose_marks = function(st, edges, yr, ws = NULL, obst = NULL, labs = NULL)
{
  if (is.null(edges$loose.id)) return(invisible())
  to = edges$loose.end %in% 'to'
  k = which(!is.na(edges$loose.id) & ifelse(to, edges$to.ix, edges$from.ix)) ## the segment end itself is inside a window
  if (!length(k)) return(invisible())
  m = data.frame(id = edges$loose.id[k], x = ifelse(to, edges$x.pos.to, edges$x.pos.from)[k], y = ifelse(to, edges$y.pos.to, edges$y.pos.from)[k],
                 side = ifelse(ifelse(to, edges$dir.to, edges$dir.from)[k] == '+', 1, -1), cn = edges$loose.cn[k], col = as.character(edges$col[k]),
                 stringsAsFactors = FALSE)
  m = m[!duplicated(data.frame(m$id, round(m$x, 3))), , drop = FALSE]
  shape = .loose_shape(st); mm = st$loose.mm
  all.id = m$id; m$n = 1L; m$lab = ifelse(is.na(m$cn), NA_character_, vapply(m$cn, function(v) format(signif(v, 3), trim = TRUE), ''))
  if (!is.null(st$loose.combine.mm)) m = .loose_combine(m, st$loose.combine.mm, mm, ws)
  .loose_glyph(shape, m$x, m$y, m$side, m$col, mm)
  .gt_style$loose.drawn = c(.gt_style$loose.drawn, all.id)
  l = m[!is.na(m$cn), , drop = FALSE]
  if (!isTRUE(st$loose.label) || !nrow(l)) return(invisible())
  cex = .pt2cex(st$label.size)
  lab = l$lab
  w = graphics::strwidth(lab, cex = cex); h = rep(graphics::strheight('0', cex = cex), nrow(l))
  yc = l$y + if (shape == 'flag') .mm2y(1.2 * mm) else 0
  x = l$x + l$side * (.mm2x(mm + 0.5) + w / 2)
  box = function(cx, y0, w, h) as.matrix(expand.grid(cx + seq(-0.5, 0.5, length.out = 9) * w, y0 + seq(0, 1, length.out = 5) * h))
  o = rbind(if (!is.null(obst)) unname(obst[, 1:2, drop = FALSE]),
            if (!is.null(labs)) do.call(rbind, lapply(seq_len(nrow(labs)), function(i) unname(box(labs[i, 1], labs[i, 2], labs[i, 3], labs[i, 4])))),
            do.call(rbind, lapply(seq_len(nrow(m)), function(i) unname(box(m$x[i] + m$side[i] * .mm2x(mm / 2), m$y[i] - .mm2y(mm / 2), .mm2x(mm), .mm2y(mm))))))
  ## the copies stay beside the window they belong to: not further out than the gap to the next window
  u = graphics::par('usr')[1:2]; xr = matrix(u + c(1, -1) * diff(u) * 0.04 / 1.08, nrow = nrow(l), ncol = 2, byrow = TRUE)
  if (!is.null(ws) && nrow(ws)) for (i in seq_len(nrow(l)))
  {
    q = which(ws$start <= l$x[i] + 1e-6 & ws$end >= l$x[i] - 1e-6)[1]
    if (!is.na(q)) xr[i, ] = c(ws$start[q], ws$end[q]) + c(1, -1) * .mm2x(st$loose.pad.mm)
  }
  up = !is.null(st$loose.combine.mm) & l$n > 1 ## a combined mark: number above its middle
  x[up] = (l$x + l$side * .mm2x(mm / 2))[up]
  ## no room on the outer side: write above the mark
  out = x - w / 2 < xr[, 1] | x + w / 2 > xr[, 2] | up
  y0 = ifelse(out, yc + .mm2y(mm / 2 + 0.4), yc - if (shape == 'flag') h / 2 else .mm2y(0.2)) ## circle: a little up, off a lower neighboring segment
  p = .repel(x, y0, w * 1.05, h * 1.1, ymax = yr[2] + h[1], xr = xr, obst = o)
  .halo_text(p$x, p$y, lab, col = grDevices::rgb(t(grDevices::col2rgb(l$col)), maxColorValue = 255), cex = cex, adj = c(0.5, 0))
  invisible()
}

## internal: marks of one window at the same height whose outer edges span no more than max.mm become one mark at their middle; its label
## joins the copies with "+" ("1+1" = two ends of one copy each). Runs are built from left to right. The members stay in layout$loose
.loose_combine = function(m, max.mm, mm, ws = NULL)
{
  if (!is.numeric(max.mm) || length(max.mm) != 1 || is.na(max.mm) || max.mm <= 0) stop('loose.combine.mm must be one number above 0 (mm on the page)')
  m$cx = m$x + m$side * .mm2x(mm / 2)
  w = if (is.null(ws) || !nrow(ws)) rep(1L, nrow(m)) else vapply(m$x, function(x) which(ws$start <= x + 1e-6 & ws$end >= x - 1e-6)[1], 1L)
  m = m[o <- order(w, m$y, m$cx), , drop = FALSE]; w = w[o]
  g = integer(nrow(m)); k = 0L; x0 = NA
  for (i in seq_len(nrow(m)))
  {
    if (i == 1 || !identical(w[i], w[i - 1]) || abs(m$y[i] - m$y[i - 1]) > .mm2y(0.05) || m$cx[i] - x0 > .mm2x(max.mm)) { k = k + 1L; x0 = m$cx[i] }
    g[i] = k
  }
  r = lapply(split(seq_len(nrow(m)), g), function(i)
  {
    if (length(i) == 1) return(m[i, , drop = FALSE])
    a = m[i[1], , drop = FALSE]; a$n = length(i); a$side = m$side[i[length(i)]]
    a$x = mean(range(m$cx[i])) - a$side * .mm2x(mm / 2)
    if (anyNA(m$cn[i])) { a$cn = NA_real_; a$lab = NA_character_ } else { a$cn = sum(m$cn[i]); a$lab = paste(m$lab[i], collapse = '+') }
    a
  })
  r = do.call(rbind, r); r$cx = NULL
  .gt_style$loose.groups = c(.gt_style$loose.groups, r$n[r$n > 1])
  r
}

## internal: add layout$loose and layout$mask (only when used) to the value of plot.gTrack
.gt_layout_marks = function(lay, .Object)
{
  inwin = function(chr, s, e)
  {
    w = lay$windows; ch = sub('^chr', '', chr)
    vapply(seq_along(ch), function(i) any(sub('^chr', '', w$seqnames) == ch[i] & w$start <= e[i] & w$end >= s[i]), TRUE)
  }
  if (!is.null(tab <- .gt_style$loose))
  {
    tab = tab[inwin(tab$seqnames, tab$pos, tab$pos), , drop = FALSE]
    tab$drawn = tab$id %in% .gt_style$loose.drawn
    tab$status[tab$status == 'mark' & !tab$drawn] = 'not drawn'
    tab$id = NULL; rownames(tab) = NULL
    st = .gts()
    if (!is.null(st$loose.combine.mm)) lay$loose.combined = list(marks = length(.gt_style$loose.groups), ends = sum(.gt_style$loose.groups), mm = st$loose.combine.mm,
      rule = sprintf('Loose ends of one row at the same height within %g mm on the page are one mark; "1+1" is two ends with one copy each.', st$loose.combine.mm))
    lay$loose = structure(tab, mark = list(shape = .loose_shape(st), mm = st$loose.mm, label.size = st$label.size))
  }
  mk = .gt_mask_table(.Object)
  if (!is.null(mk))
  {
    mk = mk[inwin(mk$seqnames, mk$start, mk$end), , drop = FALSE]; rownames(mk) = NULL
    lay$mask = mk
  }
  lay
}

#' @name gt_loose_key
#' @title Key entry for the loose-end marks
#' @description
#' Draws one key entry (the mark of pub_style(loose.mark = TRUE) and its meaning) on the current plot, right after plot().
#' @param layout value returned by plot.gTrack (drawn with loose.mark on)
#' @param x,y left edge and vertical center of the entry; default: above the top track, right-aligned with the last window
#' @param label text; NULL = "loose end", with "(number: copies without a partner)" when copies were available
#' @param col mark color; NULL = the color of the marks drawn
#' @param units units of x and y: "user" or "ndc" (0-1 over the device)
#' @param cex text size; NULL = the label size of the style
#' @return invisibly, c(x0, y0, x1, y1) of the entry in user coordinates, to place further entries
#' @export
gt_loose_key = function(layout, x = NULL, y = NULL, label = NULL, col = NULL, units = c('user', 'ndc'), cex = NULL)
{
  units = match.arg(units)
  a = attr(layout$loose, 'mark')
  if (is.null(a)) stop('no loose-end marks in this layout: plot with style = pub_style(arc.style = "bell", loose.mark = TRUE)')
  l = layout$loose[layout$loose$drawn, , drop = FALSE]
  if (is.null(label)) label = if (any(!is.na(l$cn))) 'loose end (number: copies without a partner)' else 'loose end'
  if (is.null(col)) col = if (nrow(l)) l$col[1] else 'blue'
  if (is.null(cex)) cex = .pt2cex(a$label.size)
  if (units == 'ndc')
  {
    if (!is.null(x)) x = graphics::grconvertX(x, 'ndc', 'user')
    if (!is.null(y)) y = graphics::grconvertY(y, 'ndc', 'user')
  }
  gw = .mm2x(a$mm + 0.6); w = gw + graphics::strwidth(label, cex = cex); h = max(graphics::strheight(label, cex = cex), .mm2y(a$mm))
  if (is.null(x)) x = max(layout$windows$x1) - w
  if (is.null(y)) y = max(layout$tracks$y1) + .mm2y(2)
  op = graphics::par(xpd = NA); on.exit(graphics::par(op))
  .loose_glyph(a$shape, x, if (a$shape == 'flag') y - .mm2y(0.8 * a$mm) else y, 1, col, a$mm)
  graphics::text(x + gw, y, label, adj = c(0, 0.5), cex = cex)
  invisible(c(x0 = x, y0 = y - h / 2, x1 = x + w, y1 = y + h / 2))
}

#' @name gt_mask_mark
#' @title Mark regions where copy number was not measured
#' @description
#' Draws a hatched (or plain gray) box with a word over the given regions, behind the segments of the chosen rows. The data are not
#' changed. Touching or overlapping regions are drawn as one box. The plot returns the boxes inside the windows as layout$mask.
#' Works with and without a style; not available for triangle and raster rows.
#' @param gt gTrack
#' @param mask GRanges of regions ("chr6" and "6" are the same)
#' @param tracks rows to mark (index or name); NULL = all rows except triangle and raster rows
#' @param label word in the box ("" for none); turned by 90 degrees in a narrow box and left out when it does not fit
#' @param type "hatch" or "box"
#' @return gt with the formatting fields mask.region, mask.label and mask.type
#' @export
gt_mask_mark = function(gt, mask, tracks = NULL, label = 'masked', type = c('hatch', 'box'))
{
  type = match.arg(type)
  if (!inherits(gt, 'gTrack')) stop('gt must be a gTrack')
  if (!inherits(mask, 'GRanges')) stop('mask must be a GRanges')
  f = formatting(gt); n = length(gt)
  flag = function(k) if (is.null(f[[k]])) rep(FALSE, n) else as.logical(f[[k]]) %in% TRUE
  no = flag('triangle') | flag('raster')
  if (is.null(tracks)) ix = which(!no)
  else
  {
    ix = if (is.character(tracks)) which(f$name %in% tracks) else tracks
    if (is.character(tracks) && !all(tracks %in% f$name)) stop('no such track: ', paste(setdiff(tracks, f$name), collapse = ', '))
    if (any(!ix %in% seq_len(n))) stop('tracks out of range')
    if (any(no[ix])) stop('masks cannot be drawn in triangle or raster rows')
  }
  if (!length(mask) || !length(ix)) return(gt)
  r = GenomicRanges::reduce(GenomicRanges::GRanges(sub('^chr', '', as.character(GenomicRanges::seqnames(mask))), IRanges::ranges(mask)))
  s = paste0(as.character(GenomicRanges::seqnames(r)), ':', format(GenomicRanges::start(r), scientific = FALSE, trim = TRUE), '-',
             format(GenomicRanges::end(r), scientific = FALSE, trim = TRUE), collapse = ';')
  put = function(k, v)
  {
    x = if (is.null(f[[k]])) rep(NA_character_, n) else as.character(f[[k]])
    x[ix] = v; x
  }
  formatting(gt)$mask.region = put('mask.region', s)
  formatting(gt)$mask.label = put('mask.label', label)
  formatting(gt)$mask.type = put('mask.type', type)
  gt
}

## internal: "6:150000-550000;8:1-10" -> data.frame
.mask_parse = function(s)
{
  p = regmatches(s <- strsplit(s, ';', fixed = TRUE)[[1]], regexec('^(.*):([0-9]+)-([0-9]+)$', s))
  data.frame(seqnames = vapply(p, `[`, '', 2), start = as.numeric(vapply(p, `[`, '', 3)), end = as.numeric(vapply(p, `[`, '', 4)), stringsAsFactors = FALSE)
}

.gt_mask_table = function(.Object)
{
  f = formatting(.Object)
  if (is.null(f$mask.region) || all(is.na(f$mask.region))) return(NULL)
  do.call(rbind, lapply(which(!is.na(f$mask.region)), function(j) cbind(track = j, .mask_parse(f$mask.region[j]), label = f$mask.label[j], stringsAsFactors = FALSE)))
}

## internal, called by draw.grl after the window background and before the segments: boxes of one row. args = the row's formatting fields,
## segs = the row's segments as positioned (pos1, pos2, y), used only to put the word where no segment runs
.gt_mask_draw = function(args, windows, ws, yr, segs = NULL)
{
  if (is.null(args$mask.region) || is.na(args$mask.region)) return(invisible())
  m = .mask_parse(args$mask.region); st = .gts()
  chr = sub('^chr', '', as.character(GenomicRanges::seqnames(windows)))
  cex = if (is.null(st)) 0.7 else .pt2cex(st$label.size)
  lab = args$mask.label; if (is.null(lab) || is.na(lab)) lab = ''
  for (k in seq_along(chr)) for (i in which(m$seqnames == chr[k]))
  {
    s = GenomicRanges::start(windows)[k]; e = GenomicRanges::end(windows)[k] ## end is already + 1 (draw.grl), as for the segments
    a = max(m$start[i], s); b = min(m$end[i] + 1, e)
    if (a >= b) next
    x = ws$start[k] + (c(a, b) - s) / (e - s) * (ws$end[k] - ws$start[k])
    graphics::rect(x[1], yr[1], x[2], yr[2], col = '#EFEFEF', border = NA)
    if (!identical(args$mask.type, 'box'))
      graphics::rect(x[1], yr[1], x[2], yr[2], density = 14, angle = 45, col = '#C4C4C4', border = NA, lwd = 0.4)
    if (!nzchar(lab)) next
    tw = graphics::strwidth(lab, cex = cex, units = 'inches') * 25.4; th = graphics::strheight(lab, cex = cex, units = 'inches') * 25.4
    bw = diff(x) / .mm2x(1); bh = diff(yr) / .mm2y(1); pad = 0.5
    rot = tw + 2 * pad > bw
    if (rot) { q = tw; tw = th; th = q }
    if (tw + 2 * pad > bw || th + 2 * pad > bh) next ## does not fit: hatching only
    hy = .mm2y(th / 2 + pad)
    yy = seq(yr[1] + hy, yr[2] - hy, length.out = 21); yy = yy[order(abs(yy - mean(yr)))]
    if (!is.null(segs) && NROW(segs) && !is.null(segs$y))
    {
      sy = segs$y[segs$pos1 < x[2] & segs$pos2 > x[1]]; sy = sy[is.finite(sy)]
      if (length(sy)) yy = yy[order(vapply(yy, function(v) sum(abs(sy - v) < hy + .mm2y(0.4)), 1))] ## fewest segments behind; ties: nearest the middle
    }
    xm = mean(x)
    graphics::rect(xm - .mm2x(tw / 2 + pad), yy[1] - hy, xm + .mm2x(tw / 2 + pad), yy[1] + hy, col = '#EFEFEF', border = NA)
    graphics::text(xm, yy[1], lab, adj = c(0.5, 0.5), srt = if (rot) 90 else 0, cex = cex, col = '#4D4D4D')
  }
  invisible()
}
