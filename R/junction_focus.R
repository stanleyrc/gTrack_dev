## Focus on a few junctions (additive; nothing changes unless gt_focus_junctions() is called on the gTrack).
##
## In a dense amplicon every row holds tens of junctions. gt_focus_junctions() colors and labels a few listed ones and fades all
## others to light gray, with one rule for all rows. It only sets display columns of the track's edges (col, lwd, lty, label,
## dangle.label, focus, focus.hide); the ranges, the edges' ends and their copy numbers stay as they are.

## internal: chromosome name without "chr"
.gt_nochr = function(x) sub('^chr', '', as.character(x))

## internal: the two breakends of every edge of a GRanges track, as draw.grl places them (from: right end of a + range, left end of a
## - range; to: the reverse). side "+" = right end of a range, "-" = left end
.gt_edge_ends = function(d, e)
{
  st = as.character(GenomicRanges::strand(d)) != '-'; sq = .gt_nochr(GenomicRanges::seqnames(d))
  s = GenomicRanges::start(d); en = GenomicRanges::end(d); f = e$from; t = e$to
  data.frame(c1 = sq[f], p1 = ifelse(st[f], en[f], s[f]), s1 = ifelse(st[f], '+', '-'),
             c2 = sq[t], p2 = ifelse(st[t], s[t], en[t]), s2 = ifelse(st[t], '-', '+'), stringsAsFactors = FALSE)
}

## internal: which edges are junctions (ALT edges of a gGraph track; $not.flat, or all edges, when the edges have no $type)
.gt_edge_alt = function(e)
{
  if (!is.null(e$type)) e$type %in% 'ALT' else if (!is.null(e$not.flat)) e$not.flat %in% TRUE else rep(TRUE, nrow(e))
}

## internal: check and complete the table of listed junctions
.gt_focus_table = function(junctions, strand.side)
{
  J = as.data.frame(junctions, stringsAsFactors = FALSE)
  miss = setdiff(c('chr1', 'pos1', 'chr2', 'pos2'), names(J))
  if (length(miss)) stop('gt_focus_junctions: junctions has no column ', paste(miss, collapse = ', '))
  if (!nrow(J)) stop('gt_focus_junctions: junctions has no rows')
  J$pos1 = as.numeric(J$pos1); J$pos2 = as.numeric(J$pos2)
  if (anyNA(J[, c('chr1', 'pos1', 'chr2', 'pos2')])) stop('gt_focus_junctions: missing chromosome or position in junctions')
  J$label = if (is.null(J$label)) paste0('J', seq_len(nrow(J))) else as.character(J$label)
  if (anyNA(J$label) || any(!nzchar(J$label)) || anyDuplicated(J$label)) stop('gt_focus_junctions: every listed junction needs its own label')
  pal = c('#2166AC', '#1B7837', '#E08214', '#8073AC', '#B2182B', '#01665E', '#8C510A', '#C51B7D')
  if (is.null(J$col)) J$col = pal[(seq_len(nrow(J)) - 1) %% length(pal) + 1]
  J$col = as.character(J$col)
  if (anyNA(J$col)) stop('gt_focus_junctions: missing color in junctions')
  for (k in c('strand1', 'strand2'))
  {
    s = if (is.null(J[[k]])) rep(NA_character_, nrow(J)) else as.character(J[[k]])
    s[s %in% c('*', '', '.')] = NA
    if (!all(s %in% c('+', '-', NA))) stop('gt_focus_junctions: ', k, " must be '+', '-' or missing")
    if (strand.side == 'gGnome') s = unname(c('+' = '-', '-' = '+')[s])
    J[[k]] = s
  }
  J
}

## internal: match listed junctions J to graph junctions U (one row per junction: c1, p1, s1, c2, p2, s2, cn). Candidates have both
## breakends within tol, in either order; every label takes one junction and every junction goes to one label
.gt_focus_match = function(J, U, rule, tol)
{
  nJ = nrow(J); out = data.frame(ix = rep(NA_integer_, nJ), dist1 = NA_real_, dist2 = NA_real_, n.within.tol = 0L)
  if (!nrow(U)) return(out)
  okst = function(a, b) is.na(a) | a == b
  C = do.call(rbind, lapply(seq_len(nJ), function(i)
  {
    a = .gt_nochr(J$chr1[i]); b = .gt_nochr(J$chr2[i]); s1 = J$strand1[i]; s2 = J$strand2[i]
    d1 = abs(U$p1 - J$pos1[i]); d2 = abs(U$p2 - J$pos2[i]); r1 = abs(U$p2 - J$pos1[i]); r2 = abs(U$p1 - J$pos2[i])
    fw = U$c1 == a & U$c2 == b & okst(s1, U$s1) & okst(s2, U$s2) & d1 <= tol & d2 <= tol
    rv = U$c2 == a & U$c1 == b & okst(s1, U$s2) & okst(s2, U$s1) & r1 <= tol & r2 <= tol
    use.fw = fw & (!rv | d1 + d2 <= r1 + r2); k = which(fw | rv)
    if (!length(k)) return(NULL)
    data.frame(i = i, ix = k, dist1 = ifelse(use.fw, d1, r1)[k], dist2 = ifelse(use.fw, d2, r2)[k], cn = U$cn[k])
  }))
  if (is.null(C)) return(out)
  n = table(factor(C$i, seq_len(nJ))); out$n.within.tol = as.integer(n)
  cn = ifelse(is.na(C$cn), -1, C$cn); ds = C$dist1 + C$dist2
  ## a junction with 0 copies is taken only when no fitted one is within tol
  C = C[if (rule == 'nearest') order(cn == 0, ds, -cn, C$i) else order(cn == 0, -cn, ds, C$i), , drop = FALSE]
  while (nrow(C))
  {
    out[C$i[1], c('ix', 'dist1', 'dist2')] = C[1, c('ix', 'dist1', 'dist2')]
    C = C[C$i != C$i[1] & C$ix != C$ix[1], , drop = FALSE]
  }
  out
}

#' @name gt_focus_junctions
#' @title Color a few listed junctions and fade the others
#' @description
#' For dense amplicons: colors and labels the listed junctions and draws all other junctions in light gray, with the same rule in
#' every row. Only what is drawn changes; ranges, junctions and copy numbers in the track are not touched. REF connectors and loose
#' ends stay as they are.
#'
#' Matching: a listed junction is found in a row when a junction of that row's graph has both breakends within \code{tol} bp of the
#' listed ones (in either order, and on the listed strands when these are given). Every label takes one junction and every junction
#' goes to one label; one with 0 copies is taken only when no other is within tol. A listed junction that is in the graph is always drawn, also when it is below \code{min.frac}. One that is not
#' in the graph is reported as "absent". A junction that the graph holds with 0 copies (a candidate that the fit did not use) is
#' never drawn, listed or not, and is reported as "0 copies".
#'
#' The rule covers all junctions of the row, so colors, widths, labels and hiding that were set on junctions before are replaced
#' (mate positions in edges$dangle.label and support bars with their own group colors are kept).
#' It works with pub_style(arc.style = "bell") and in the classic style.
#' @param gt gTrack with one or more graph rows (tracks with edges, eg gGnome gg$gtrack())
#' @param junctions data.frame of the listed junctions: chr1, pos1, chr2, pos2 and optionally strand1, strand2, label (unique), col
#' @param rule which junction a label takes when several are within tol: "nearest" (smallest summed distance of the two breakends,
#'   then highest CN) or "strongest" (highest CN, then nearest)
#' @param fade color of all other junctions
#' @param tol largest distance (bp) at each breakend
#' @param min.frac hide other junctions with a CN below this share of the row's strongest junction (NULL = hide none); the number
#'   hidden is returned
#' @param windows GRanges, the windows that will be plotted: the strongest junction is then the strongest one with both ends in
#'   the windows, and counts are for junctions with an end in the windows. NULL = the whole graph
#' @param tracks indices of the rows to change (NULL = all rows with junctions)
#' @param label.rows indices of the rows in which the labels are written (NULL = all); the colors are the same in all rows
#' @param lwd line widths of the listed and of the other junctions
#' @param strand.side what "+" means in strand1 / strand2: "bedpe" (the junction leaves the right end of a segment, as in pub_style)
#'   or "gGnome" (the joined segment lies to the right of the breakend)
#' @return the gTrack, with the attribute "junction.focus"; read it with \code{gt_focus_info()}
#' @export
gt_focus_junctions = function(gt, junctions, rule = c('nearest', 'strongest'), fade = '#D0D0D0', tol = 1000, min.frac = NULL,
                              windows = NULL, tracks = NULL, label.rows = NULL, lwd = c(1.4, 0.5), strand.side = c('bedpe', 'gGnome'))
{
  rule = match.arg(rule); strand.side = match.arg(strand.side)
  if (!inherits(gt, 'gTrack')) stop('gt_focus_junctions: gt must be a gTrack')
  if (length(tol) != 1 || is.na(tol) || tol < 0) stop('gt_focus_junctions: tol must be one number >= 0')
  if (!is.null(min.frac) && (length(min.frac) != 1 || is.na(min.frac) || min.frac < 0 || min.frac > 1)) stop('gt_focus_junctions: min.frac must be between 0 and 1')
  J = .gt_focus_table(junctions, strand.side)
  lwd = rep_len(lwd, 2)
  is.graph = vapply(seq_along(gt@data), function(j) inherits(gt@data[[j]], 'GRanges') && !is.null(gt@edges[[j]]) && NROW(gt@edges[[j]]) > 0 &&
                      all(c('from', 'to') %in% names(gt@edges[[j]])), TRUE)
  if (is.null(tracks)) tracks = which(is.graph)
  else if (length(bad <- setdiff(tracks, which(is.graph)))) stop('gt_focus_junctions: no graph in track ', paste(bad, collapse = ', '))
  if (!length(tracks)) stop('gt_focus_junctions: gt has no track with a graph (edges)')
  if (is.null(label.rows)) label.rows = tracks
  inwin = function(chr, pos)
  {
    if (is.null(windows)) return(rep(TRUE, length(pos)))
    o = rep(FALSE, length(pos)); w = .gt_nochr(GenomicRanges::seqnames(windows))
    for (k in seq_along(windows)) o = o | (chr == w[k] & pos >= GenomicRanges::start(windows)[k] & pos <= GenomicRanges::end(windows)[k])
    o
  }
  nm = formatting(gt)$name
  tab = list(); rows = list()
  for (j in tracks)
  {
    e0 = gt@edges[[j]]; e = as.data.frame(e0, stringsAsFactors = FALSE)
    b = .gt_edge_ends(gt@data[[j]], e); a = which(.gt_edge_alt(e)); b = b[a, , drop = FALSE]
    b$cn = if (is.null(e$cn)) rep(NA_real_, length(a)) else as.numeric(e$cn[a])
    ## gGraph tracks can hold both strand copies of an edge: one junction = one edge.id, else one pair of breakends
    x1 = paste(b$c1, b$p1, b$s1); x2 = paste(b$c2, b$p2, b$s2)
    key = if (is.null(e$edge.id)) ifelse(x1 < x2, paste(x1, x2), paste(x2, x1)) else as.character(abs(e$edge.id[a]))
    U = b[!duplicated(key), , drop = FALSE]; u = match(key, unique(key))
    in1 = inwin(U$c1, U$p1); in2 = inwin(U$c2, U$p2); shown = in1 | in2; zero = U$cn %in% 0
    m = .gt_focus_match(J, U, rule, tol)
    lab = rep(NA_integer_, nrow(U)); lab[m$ix[!is.na(m$ix)]] = which(!is.na(m$ix))
    ref = U$cn[in1 & in2 & !zero & !is.na(U$cn)]; top = if (length(ref)) max(ref) else NA_real_
    if (!is.null(min.frac) && is.na(top) && any(shown & !zero)) warning('gt_focus_junctions: track ', j, ' has no junction CN to apply min.frac to; none hidden')
    low = if (is.null(min.frac) || is.na(top)) rep(FALSE, nrow(U)) else is.na(lab) & !zero & !is.na(U$cn) & U$cn < min.frac * top
    hide = zero | low
    ## display columns of the edges
    n = nrow(e); L = lab[u]; f = !is.na(L); H = hide[u]
    for (k in c('col', 'label', 'label.col', 'dangle.label')) e[[k]] = if (is.null(e[[k]])) rep(NA_character_, n) else as.character(e[[k]])
    for (k in c('lwd', 'lty')) if (is.null(e[[k]])) e[[k]] = rep(NA_real_, n)
    ## support bars in the junction's own color keep following it; bars with group colors stay
    if (is.character(e$bars.col)) follow = !is.na(e$bars.col[a]) & e$bars.col[a] == e$col[a] & !is.na(e$col[a])
    e$focus = FALSE; e$focus.hide = FALSE; e$focus[a] = f & !H; e$focus.hide[a] = H
    e$col[a] = ifelse(H, '#FFFFFF00', ifelse(f, J$col[L], fade)); e$lwd[a] = ifelse(H, 0, ifelse(f, lwd[1], lwd[2])); e$lty[a] = 1
    write = f & !H & j %in% label.rows
    e$label[a] = ifelse(write, J$label[L], NA); e$label.col[a] = ifelse(f, J$col[L], NA)
    ## one end outside the windows: the name of a listed junction is written at the dangling arrow, with its mate's position
    mate = if (is.null(windows)) '' else ifelse(inwin(b$c1, b$p1), sprintf(' to chr%s:%.1f Mb', b$c2, b$p2 / 1e6), sprintf(' to chr%s:%.1f Mb', b$c1, b$p1 / 1e6))
    e$dangle.label[a] = ifelse(write, paste0(J$label[L], mate), e$dangle.label[a])
    if (is.character(e$bars.col)) e$bars.col[a][follow] = e$col[a][follow]
    gt@edges[[j]] = if (data.table::is.data.table(e0)) data.table::as.data.table(e) else e
    ## what was found and drawn
    ix = m$ix; found = !is.na(ix)
    status = ifelse(!found, 'absent', ifelse(zero[ix], '0 copies', ifelse(!shown[ix], 'outside windows', ifelse(in1[ix] & in2[ix], 'arc', 'one end outside'))))
    tab[[length(tab) + 1]] = data.frame(track = j, name = if (is.null(nm)) NA_character_ else as.character(nm[j]), label = J$label, found = found, cn = U$cn[ix],
                                        drawn = status %in% c('arc', 'one end outside'), status = status, dist1 = m$dist1, dist2 = m$dist2,
                                        n.within.tol = m$n.within.tol, stringsAsFactors = FALSE)
    rows[[length(rows) + 1]] = data.frame(track = j, name = if (is.null(nm)) NA_character_ else as.character(nm[j]), n.junctions = sum(shown & !zero),
                                          n.focus = sum(shown & !hide & !is.na(lab)), n.faded = sum(shown & !hide & is.na(lab)), n.hidden = sum(shown & low),
                                          n.zero = sum(shown & zero), max.cn = top, min.cn.shown = if (is.null(min.frac)) NA_real_ else min.frac * top,
                                          stringsAsFactors = FALSE)
  }
  tab = do.call(rbind, tab); rows = do.call(rbind, rows)
  bp = if (tol >= 1000) paste(format(tol / 1000), 'kb') else paste(tol, 'bp')
  txt = paste0('In every row, the ', if (nrow(J) == 1) 'listed junction is' else paste(nrow(J), 'listed junctions are'), ' colored wherever the graph has a junction with both breakends within ', bp,
               ' (the ', if (rule == 'nearest') 'nearest' else 'one with the highest copy number', ' if several), whatever its copy number, and all other junctions are light gray',
               if (!is.null(min.frac)) paste0(', except that those below ', format(100 * min.frac), '% of the row\'s strongest junction are not drawn (',
                                              if (diff(range(rows$n.hidden)) == 0) rows$n.hidden[1] else paste(range(rows$n.hidden), collapse = ' to '), ' per row)'),
               if (any(rows$n.zero > 0)) '; candidate junctions with 0 copies are not drawn', '.')
  attr(gt, 'junction.focus') = list(table = tab, rows = rows, rule = txt)
  gt
}

#' @name gt_focus_info
#' @title What gt_focus_junctions() found, drew and hid
#' @description Take it from the result of \code{gt_focus_junctions()} itself: \code{c()} and \code{[} make a new gTrack without it.
#' @param gt the gTrack returned by \code{gt_focus_junctions()}
#' @return list: \code{table} (one line per row and label: found, cn, drawn, status = "arc", "one end outside", "outside windows",
#'   "0 copies" or "absent", distance at each breakend, number of graph junctions within tol), \code{rows} (per row: junctions with an
#'   end in the windows and at least 1 copy, how many are listed, faded and hidden by min.frac, those with 0 copies (not drawn), the
#'   strongest CN and the smallest CN shown), \code{rule} (one sentence for the figure legend)
#' @export
gt_focus_info = function(gt) attr(gt, 'junction.focus')

## internal, called by draw.grl: leave out hidden junctions and draw the listed ones last (on top); no-op without gt_focus_junctions()
.gt_focus_edges = function(edges)
{
  if (is.null(edges$focus.hide)) return(edges)
  edges = edges[!edges$focus.hide %in% TRUE, , drop = FALSE]
  edges[order(edges$focus %in% TRUE), , drop = FALSE]
}
