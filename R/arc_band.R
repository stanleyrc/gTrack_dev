## Junction arcs in their own band above the segments (additive; off unless pub_style(arc.lane = ) or arc.lwd.cn is set).
##
## With arc.style = "bell" an arc normally rises from the segment ends inside the copy-number axis, so its height can be read
## as copy number. With pub_style(arc.lane = 0.4) the row of every graph track is split: the y axis and the segments use the
## lower part, then comes an empty gap, and the top 40 % is the arc lane. Arcs start and end on the lane's floor; a thin light
## leader joins each foot to its segment end. REF connectors, loose ends and dangling edges stay with the segments.
## pub_style(arc.lwd.cn = c(0.4, 2)) makes the arc width a function of junction CN, on one scale for all rows of the plot.
## arc.lane.label / arc.lane.shade name the lane and give it a light background; arc.min.mm draws a junction that is narrower than this
## on the page as a tick of fixed height (at chromosome scale such an arc is only a spike).
## Only the drawing changes: segments, copy numbers and edges are not touched. What was drawn, and on which scale, is
## returned in layout$arc.lane.

## internal: arc width (R lwd units) for junction CN. scale "sqrt": min + (max - min) * sqrt(CN / cn.max); "linear": the same
## without the root. pt = c(min, max) in pt; R's lwd = 1 is 1/96 inch = 0.75 pt. CN NA -> min
.gt_arc_lwd = function(cn, pt, cn.max, scale = 'sqrt')
{
  f = pmin(pmax(as.numeric(cn) / cn.max, 0), 1)
  f[is.na(f)] = 0
  if (identical(scale, 'sqrt')) f = sqrt(f)
  (pt[1] + (pt[2] - pt[1]) * f) / 0.75
}

## internal: the junctions of track j that are drawn as arcs (both breakends inside the windows), one row per junction
.gt_lane_arcs = function(.Object, j, windows)
{
  none = data.frame(cn = numeric(0), hidden = logical(0), bars.mm = numeric(0), label = logical(0))
  ed = .Object@edges[[j]]
  if (is.null(ed) || !NROW(ed) || !all(c('from', 'to', 'not.flat') %in% names(ed))) return(none)
  ed = as.data.frame(ed, stringsAsFactors = FALSE)
  ed = ed[ed$not.flat %in% TRUE & !is.na(ed$from) & !is.na(ed$to), , drop = FALSE]
  if (!nrow(ed)) return(none)
  id = if (!is.null(ed$edge.id)) as.character(ed$edge.id) else NULL
  d = .Object@data[[j]]
  if (inherits(d, 'GRanges'))
  {
    neg = as.character(GenomicRanges::strand(d)) == '-'
    s = GenomicRanges::start(d); e = GenomicRanges::end(d); chr = sub('^chr', '', as.character(GenomicRanges::seqnames(d)))
    ## an edge leaves the right end of a + segment (left end of a -) and enters the left end of a + segment (right end of a -)
    p1 = ifelse(neg[ed$from], s[ed$from], e[ed$from]); p2 = ifelse(neg[ed$to], e[ed$to], s[ed$to])
    wc = sub('^chr', '', as.character(GenomicRanges::seqnames(windows))); ws = GenomicRanges::start(windows); we = GenomicRanges::end(windows)
    inw = function(ch, p) { o = rep(FALSE, length(p)); for (k in seq_along(wc)) o = o | (ch == wc[k] & p >= ws[k] - 1 & p <= we[k] + 1); o } ## 1 bp slack, as the window mapping has
    ok = inw(chr[ed$from], p1) & inw(chr[ed$to], p2)
    a = paste(chr[ed$from], p1, ifelse(neg[ed$from], 'l', 'r')); b = paste(chr[ed$to], p2, ifelse(neg[ed$to], 'r', 'l'))
    if (is.null(id)) id = paste(pmin(a, b), pmax(a, b)) ## gGraph tracks hold both strand copies of every edge
    ed = ed[ok, , drop = FALSE]; id = id[ok]
  }
  if (is.null(id)) id = seq_len(nrow(ed))
  ed = ed[!duplicated(id), , drop = FALSE]
  data.frame(cn = if (is.null(ed$cn)) rep(NA_real_, nrow(ed)) else as.numeric(ed$cn),
             hidden = if (is.null(ed$lwd)) rep(FALSE, nrow(ed)) else ed$lwd %in% 0,
             bars.mm = if (is.null(ed$bars)) rep(0, nrow(ed)) else
               ifelse(vapply(seq_len(nrow(ed)), function(i) any(!is.na(ed$bars[[i]])), TRUE),
                      0.3 + (if (is.null(ed$bars.h.mm)) 2.5 else ifelse(is.na(ed$bars.h.mm), 2.5, ed$bars.h.mm)), 0),
             label = if (is.null(ed$label)) rep(FALSE, nrow(ed)) else !is.na(ed$label) & nzchar(as.character(ed$label)))
}

## internal: two or three round CN values that span the drawn junctions
.gt_lane_key_cn = function(cn, cn.max, scale)
{
  lo = min(cn); hi = min(max(cn), cn.max)
  v = as.vector(outer(c(1, 2, 5), 10^(-2:6))); v = sort(v[v >= lo & v <= hi])
  if (length(v) < 2) return(unique(signif(c(lo, hi), 3)))
  if (length(v) == 2) return(v)
  g = if (identical(scale, 'sqrt')) sqrt else identity
  mid = v[-c(1, length(v))]
  c(v[1], mid[which.min(abs(g(mid) - (g(v[1]) + g(v[length(v)])) / 2))], v[length(v)])
}

## internal: which rows get a lane and where; called once per plot, before the tracks are drawn. NULL = feature off
.gt_lane_setup = function(.Object, ylim.subplot, windows, st)
{
  .gt_style$lane.drawn = list(); .gt_style$lane.short = list(); .gt_style$lane.shaded = integer(0)
  if (is.null(st) || (is.null(st$arc.lane) && is.null(st$arc.lwd.cn))) return(NULL)
  if (!identical(st$arc.style, 'bell'))
  {
    message('gTrack: arc.lane and arc.lwd.cn need pub_style(arc.style = "bell"); ignored')
    return(NULL)
  }
  lane = st$arc.lane; gap = st$arc.lane.gap; if (is.null(gap)) gap = 0.08
  if (!is.null(lane) && (!is.numeric(lane) || length(lane) != 1 || is.na(lane) || lane <= 0 || gap < 0 || lane + gap >= 0.9))
    stop('arc.lane must be one number above 0, with arc.lane + arc.lane.gap below 0.9 (fractions of the track height)')
  pt = st$arc.lwd.cn; scale = if (is.null(st$arc.lwd.scale)) 'sqrt' else st$arc.lwd.scale
  if (!is.null(pt) && (!is.numeric(pt) || length(pt) != 2 || anyNA(pt) || pt[1] <= 0 || pt[2] < pt[1]))
    stop('arc.lwd.cn must be c(min, max) in pt, with 0 < min <= max')
  if (!scale %in% c('sqrt', 'linear')) stop('arc.lwd.scale must be "sqrt" or "linear"')

  f = formatting(.Object); n = length(.Object)
  flag = function(k) if (is.null(f[[k]])) rep(FALSE, n) else as.logical(f[[k]]) %in% TRUE
  special = flag('triangle') | flag('raster') | flag('sashimi') | flag('draw.paths')
  graph = !special & vapply(seq_len(n), function(j) { e = .Object@edges[[j]]; !is.null(e) && NROW(e) > 0 && all(c('from', 'to') %in% names(e)) }, TRUE)
  has = graph
  ## a row that shares its y range (y.group) and height with a graph row is split too, so one copy is the same height in both
  if (!is.null(f$y.group))
    has = has | (!special & !is.na(f$y.group) & paste(f$y.group, f$height) %in% paste(f$y.group, f$height)[graph])
  ## per-track override: formatting(gt)$arc.lane = TRUE / FALSE (NA = automatic)
  if (!is.null(f$arc.lane)) { o = as.logical(f$arc.lane); has[!is.na(o)] = o[!is.na(o)] & !special[!is.na(o)] }
  if (is.null(lane)) has[] = FALSE

  full = ylim.subplot; H = full$end - full$start
  floor = full$end - (if (is.null(lane)) 0 else lane) * H
  ylim.subplot$end[has] = (floor - gap * H)[has]

  arcs = lapply(seq_len(n), function(j) if (graph[j]) .gt_lane_arcs(.Object, j, windows) else NULL)
  cn = unlist(lapply(arcs[graph], function(a) a$cn[!a$hidden])); cn = cn[is.finite(cn) & cn > 0]
  cn.max = if (!is.null(st$arc.cn.max)) st$arc.cn.max else if (length(cn)) max(cn) else NA_real_
  width = !is.null(pt) && !is.na(cn.max)
  info = list(lane = lane, gap = if (!is.null(lane)) gap, lwd.pt = pt, lwd.scale = if (width) scale, cn.max = if (width) cn.max)
  if (width)
  {
    k = if (length(cn)) .gt_lane_key_cn(cn, cn.max, scale) else cn.max
    info$key = data.frame(cn = k, lwd = .gt_arc_lwd(k, pt, cn.max, scale))
  }
  ## arcs drawn, junctions hidden by lwd 0, arcs without a CN (minimal width), arcs above cn.max: counted while drawing
  info$tracks = data.frame(track = which(graph), lane = has[graph], arcs = 0L, hidden = 0L, no.cn = 0L, over.max = 0L)
  info$rule = paste0(
    if (!is.null(lane)) 'Junction arcs are drawn in a lane above the copy-number axis; arc height shows junction span, not copy number.',
    if (width) sprintf('%sArc width is %g pt + %g pt x %s, the same in all rows.', if (is.null(lane)) '' else ' ', pt[1], pt[2] - pt[1],
                       if (scale == 'sqrt') sprintf('sqrt(junction CN / %g)', cn.max) else sprintf('junction CN / %g', cn.max)))
  mn = st$arc.min.mm
  if (!is.null(mn))
  {
    if (!is.numeric(mn) || length(mn) != 1 || is.na(mn) || mn < 0) stop('arc.min.mm must be one number >= 0 (mm on the page)')
    info$min.mm = mn; info$tracks$short = 0L
    if (!is.null(lane)) info$rule = trimws(paste0(info$rule, sprintf(' A junction whose ends are less than %g mm apart on the page is a tick of fixed height at its midpoint, not an arc.', mn)))
  }
  info$style = list(fontsize = st$fontsize, family = st$family)
  ## room above the arcs for support bars and labels: the same in every lane, so one span has one arc height in all rows
  shown = do.call(rbind, lapply(arcs[graph & has], function(a) a[!a$hidden, , drop = FALSE]))
  bars.mm = if (NROW(shown)) max(shown$bars.mm) else 0; label = NROW(shown) > 0 && any(shown$label)
  rows = lapply(seq_len(n), function(j) if (graph[j]) list(track = j, bars.mm = bars.mm, label = label, y0 = if (has[j]) floor[j], y1 = if (has[j]) full$end[j],
                                                          pt = if (width) pt, scale = scale, cn.max = cn.max))
  list(ylim = ylim.subplot, full = full, has = has, floor = floor, rows = rows, info = info, st = st)
}

## internal: called at the top of .pub_draw_edges(): sets the arc widths, draws the leaders and moves the feet of the arcs to
## the lane's floor. REF, loose and dangling edges are returned unchanged. ln = one element of .gt_lane_setup()$rows
.gt_lane_edges = function(st, edges, yr, ln)
{
  a = which((if (is.null(edges$not.flat)) FALSE else edges$not.flat %in% TRUE) & !(edges$dangle %in% TRUE))
  vis = a[!(edges$lwd[a] %in% 0)] ## lwd 0 = hidden by the caller, stays hidden
  if (!is.null(ln$pt) && length(vis))
  {
    edges$lwd[vis] = .gt_arc_lwd(if (is.null(edges$cn)) rep(NA_real_, length(vis)) else edges$cn[vis], ln$pt, ln$cn.max, ln$scale)
    foc = if (is.null(edges$focus)) rep(FALSE, length(a)) else edges$focus[a] %in% TRUE ## listed junctions (gt_focus_junctions) go on top
    edges[a, ] = edges[a[order(foc, -edges$lwd[a])], ] ## wide arcs first, so that thin ones stay visible on top of them
    vis = a[!(edges$lwd[a] %in% 0)]
  }
  ## what is drawn, for layout$arc.lane$tracks (both strand copies of a junction count once)
  k1 = paste(edges$x.pos.from[a], edges$dir.from[a]); k2 = paste(edges$x.pos.to[a], edges$dir.to[a])
  u = a[!duplicated(paste(pmin(k1, k2), pmax(k1, k2), if (is.null(edges$cn)) '' else edges$cn[a]))]; hid = edges$lwd[u] %in% 0
  cn = if (is.null(edges$cn)) rep(NA_real_, length(u)) else as.numeric(edges$cn[u])
  .gt_style$lane.drawn[[as.character(ln$track)]] = c(sum(!hid), sum(hid), sum(!hid & is.na(cn)),
                                                     if (is.null(ln$pt)) 0L else sum(!hid & !is.na(cn) & cn > ln$cn.max))
  if (!is.null(ln$y0))
  {
    .gt_lane_shade(st, ln)
    if (!is.null(st$arc.min.mm))
    {
      edges$lane.short = FALSE; edges$lane.foot = pmax(edges$y.pos.from, edges$y.pos.to)
      edges$lane.short[vis] = abs(edges$x.pos.to[vis] - edges$x.pos.from[vis]) < .mm2x(st$arc.min.mm)
      .gt_style$lane.short[[as.character(ln$track)]] = sum(edges$lane.short[u] & !hid)
      sh = vis[edges$lane.short[vis]]; vis = vis[!edges$lane.short[vis]]
      if (length(sh)) ## one leader at the midpoint, from the higher of the two segment ends
      {
        m = 0.45 * grDevices::col2rgb(edges$col[sh]) + 0.55 * 255; xm = (edges$x.pos.from[sh] + edges$x.pos.to[sh]) / 2
        graphics::segments(xm, pmax(edges$y.pos.from[sh], edges$y.pos.to[sh]), xm, ln$y0, lwd = 0.35, lend = 1,
                           col = grDevices::rgb(m[1, ], m[2, ], m[3, ], maxColorValue = 255))
      }
    }
    if (length(vis))
    {
      L = data.frame(x = c(edges$x.pos.from[vis], edges$x.pos.to[vis]), y = c(edges$y.pos.from[vis], edges$y.pos.to[vis]),
                     col = rep(as.character(edges$col[vis]), 2), stringsAsFactors = FALSE)
      L = L[!duplicated(L), , drop = FALSE]
      m = 0.45 * grDevices::col2rgb(L$col) + 0.55 * 255 ## the edge color, lightened
      graphics::segments(L$x, L$y, L$x, ln$y0, col = grDevices::rgb(m[1, ], m[2, ], m[3, ], maxColorValue = 255), lwd = 0.35, lend = 1)
    }
    edges$y.pos.from[a] = ln$y0; edges$y.pos.to[a] = ln$y0
    ## arc heights: the lane less the room for bars and labels at the apex, by span as in the classic bells
    lab.h = graphics::strheight('J', cex = .pt2cex(st$label.size))
    H = ln$y1 - ln$y0
    top = H - (if (ln$label) 1.4 * lab.h + .mm2y(0.35) else .mm2y(0.3)) - .mm2y(ln$bars.mm)
    yr = c(yr[1], ln$y1 - lab.h)
    st$arc.band = max(top, 0.3 * H) / diff(yr)
  }
  list(st = st, edges = edges, yr = yr)
}

## internal: light background of the lane over all windows of the row and its label in the left margin; once per row
.gt_lane_shade = function(st, ln)
{
  if (ln$track %in% .gt_style$lane.shaded) return(invisible(NULL))
  .gt_style$lane.shaded = c(.gt_style$lane.shaded, ln$track)
  u = graphics::par('usr')[1:2]; x = u + c(1, -1) * diff(u) * 0.04 / 1.08 ## plot() pads x by 4 %
  if (!is.null(st$arc.lane.shade)) graphics::rect(x[1], ln$y0, x[2], ln$y1, col = st$arc.lane.shade, border = NA, xpd = NA)
  if (!is.null(st$arc.lane.label) && !is.na(st$arc.lane.label))
    graphics::text(x[1] - .mm2x(st$tick.mm + st$ylab.gap.mm), (ln$y0 + ln$y1) / 2, st$arc.lane.label, adj = c(1, 0.5),
                   cex = .pt2cex(st$label.size), col = 'grey35', xpd = NA)
  invisible(NULL)
}

## internal: the floor line of the lane in each window, and the window separators carried on through the lane
.gt_lane_frame = function(lane, j, ws)
{
  if (is.null(lane) || !lane$has[j]) return(invisible(NULL))
  st = lane$st
  .gt_lane_shade(st, list(track = j, y0 = lane$floor[j], y1 = lane$full$end[j])) ## a row without edges in the windows
  if (!isFALSE(st$arc.lane.floor)) graphics::segments(ws$start, lane$floor[j], ws$end, lane$floor[j], col = 'grey80', lwd = 0.4, lend = 1)
  if (nrow(ws) > 1)
    graphics::segments(ws$start[-1], lane$ylim$end[j], ws$start[-1], lane$full$end[j], lty = st$sep.lty, lwd = st$sep.lwd, col = st$sep.col)
  invisible(NULL)
}

## internal: adds the lane to the returned layout and draws the key
.gt_lane_finish = function(lay, lane)
{
  if (is.null(lane)) return(lay)
  tr = lay$tracks; j = tr$track; h = lane$has[j]
  ndc = function(y) ifelse(is.na(y), NA_real_, graphics::grconvertY(y, 'user', 'ndc'))
  tr$axis.y1 = lane$ylim$end[j]; tr$lane.y0 = ifelse(h, lane$floor[j], NA); tr$lane.y1 = ifelse(h, lane$full$end[j], NA)
  tr$ndc.axis.y1 = ndc(tr$axis.y1); tr$ndc.lane.y0 = ndc(tr$lane.y0); tr$ndc.lane.y1 = ndc(tr$lane.y1)
  lay$tracks = tr
  info = lane$info
  n = t(vapply(as.character(info$tracks$track), function(k) { v = .gt_style$lane.drawn[[k]]; if (is.null(v)) rep(0L, 4) else as.integer(v) }, integer(4)))
  info$tracks[, c('arcs', 'hidden', 'no.cn', 'over.max')] = n
  if (!is.null(info$min.mm)) info$tracks$short = vapply(as.character(info$tracks$track), function(k) { v = .gt_style$lane.short[[k]]; if (is.null(v)) 0L else as.integer(v) }, 1L, USE.NAMES = FALSE)
  if (!is.null(info$cn.max) && any(info$tracks$over.max > 0)) info$rule = sub('[.]$', '; junctions above that CN get the maximal width.', info$rule)
  lay$arc.lane = info
  if (!is.null(lane$info$key) && identical(lane$st$arc.key, 'top'))
  {
    ## above the highest track, right-aligned; one line higher when that track's title would run into it
    k = which.max(tr$y1); y = tr$y1[k] + .mm2y(0.8)
    nm = tr$name[k]; f = lane$st
    if (!is.na(nm) && identical(f$title.pos, 'top') &&
        min(lay$windows$x0) + graphics::strwidth(nm, cex = .pt2cex(f$title.size)) > max(lay$windows$x1) - .gt_arc_key_size(lane$info)$w - .mm2x(2))
      y = y + 1.4 * graphics::strheight('Mg', cex = .pt2cex(f$title.size))
    gt_arc_key(lay, y = y)
  }
  lay
}

## internal: entries of the key and its width (user units)
.gt_arc_key_size = function(info, title = 'Junction CN')
{
  cex = .pt2cex(info$style$fontsize)
  lab = vapply(info$key$cn, function(v) format(v, scientific = FALSE), '')
  tw = graphics::strwidth(title, cex = cex); lw = graphics::strwidth(lab, cex = cex)
  list(cex = cex, lab = lab, tw = tw, lw = lw, line = .mm2x(4), pad = .mm2x(0.7), sep = .mm2x(2),
       w = tw + sum(lw) + length(lab) * (.mm2x(4) + .mm2x(0.7) + .mm2x(2)))
}

#' @name gt_arc_key
#' @title Key of the junction arc widths
#' @description
#' Draws two or three line widths with their junction CN, for a plot made with \code{pub_style(arc.lwd.cn = c(min, max))}.
#' plot.gTrack draws it above the top track by default; use \code{pub_style(arc.key = "none")} and this function to put it
#' somewhere else on the same plot. The widths and CN values are in \code{layout$arc.lane$key}.
#' @param layout the value returned by \code{plot.gTrack}
#' @param x right end of the key in user coordinates (default: right end of the last window)
#' @param y bottom of the key in user coordinates (default: 0.8 mm above the highest track)
#' @param title text in front of the lines
#' @param col line color
#' @return the key table (cn, lwd), invisibly
#' @export
gt_arc_key = function(layout, x = NULL, y = NULL, title = 'Junction CN', col = 'grey30')
{
  info = layout$arc.lane
  if (is.null(info$key)) stop('this layout has no arc width scale; plot with pub_style(arc.style = "bell", arc.lwd.cn = c(min, max))')
  if (is.null(x)) x = max(layout$windows$x1)
  if (is.null(y)) y = max(layout$tracks$y1) + .mm2y(0.8)
  s = .gt_arc_key_size(info, title)
  ym = y + graphics::strheight('0', cex = s$cex) / 2
  at = x - s$w
  graphics::text(at, ym, title, adj = c(0, 0.5), cex = s$cex, xpd = NA)
  at = at + s$tw
  for (k in seq_along(s$lab))
  {
    at = at + s$sep
    graphics::segments(at, ym, at + s$line, ym, lwd = info$key$lwd[k], col = col, lend = 1, xpd = NA)
    graphics::text(at + s$line + s$pad, ym, s$lab[k], adj = c(0, 0.5), cex = s$cex, xpd = NA)
    at = at + s$line + s$pad + s$lw[k]
  }
  invisible(info$key)
}
