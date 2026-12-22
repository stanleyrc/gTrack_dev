## Homolog tracks (additive): a genome graph split into homolog A, homolog B and "unassigned".
##
## gt_homolog() takes the homolog copy-number table (one line per group x segment x homolog) and an optional junction table, checks
## them, and returns ordinary gTrack rows. Unassigned copies are a third state with a row and a color of their own; they are never
## added to A or B. What the rows cannot draw by themselves (phase-set bars and borders, junctions between two rows, "none" /
## "not phased" notes) is drawn by .gt_draw_homolog() from the layout, after all tracks. The payload sits in
## metadata() of each row's GRanges, so the rows can be combined with c() and subset with [.

.gt_hom_states = c('A', 'B', 'unassigned')

#' @name gt_homolog_colors
#' @title Colors of homolog A, homolog B and unassigned
#' @description
#' The one color set for homolog tracks, walk rows and RNA by homolog. Unassigned (gray) is a state, not a missing value: draw it with a
#' dashed outline in \code{attr(gt_homolog_colors(), "outline")}, so that it also reads in gray print.
#' @param homolog NULL (returns the named color vector) or a vector of 'A', 'B', 'unassigned'; NA counts as unassigned
#' @return named character vector of colors, or one color per element of homolog
#' @export
gt_homolog_colors = function(homolog = NULL)
{
  col = c(A = '#762A83', B = '#C2A5CF', unassigned = '#BDBDBD')
  if (is.null(homolog)) return(structure(col, outline = '#6E6E6E'))
  h = as.character(homolog); h[is.na(h)] = 'unassigned'
  if (length(bad <- setdiff(h, names(col)))) stop('homolog must be A, B or unassigned, not: ', paste(bad, collapse = ', '))
  unname(col[h])
}

## internal: a table given as a data.frame or as the path of a TSV whose first line may be "# build=..."
.gt_hom_read = function(x, need, what)
{
  build = attr(x, 'build')
  if (is.character(x) && length(x) == 1)
  {
    l1 = readLines(x, 1)
    if (length(l1) && grepl('^#\\s*build=', l1)) build = trimws(sub('^#\\s*build=', '', l1))
    x = utils::read.delim(x, comment.char = '#', stringsAsFactors = FALSE, na.strings = 'NA', colClasses = 'character')
  }
  x = as.data.frame(x, stringsAsFactors = FALSE)
  if (length(miss <- setdiff(need, names(x)))) stop(what, ' table lacks the column(s): ', paste(miss, collapse = ', '))
  for (k in names(x)) if (is.factor(x[[k]])) x[[k]] = as.character(x[[k]])
  for (k in intersect(names(x), c('start', 'end', 'cn', 'total_cn', 'posterior', 'n_het', 'pos1', 'pos2')))
  {
    v = suppressWarnings(as.numeric(x[[k]]))
    if (any(is.na(v) & !is.na(x[[k]]))) stop(what, ' table: column ', k, ' is not numeric')
    x[[k]] = v
  }
  for (k in intersect(names(x), c('group', 'chr', 'chr1', 'chr2', 'homolog', 'homolog1', 'homolog2', 'phase_set', 'strand1', 'strand2')))
    x[[k]] = as.character(x[[k]])
  for (k in intersect(names(x), c('chr', 'chr1', 'chr2')))
    if (any(grepl('^chr', x[[k]]))) stop(what, ' table: ', k, ' must have no "chr" prefix')
  attr(x, 'build') = build
  x
}

## internal: read and check the segment table; stops at the first broken rule, never repairs
.gt_hom_segments = function(segments, tol = 0.5, min.posterior = 0.9)
{
  s = .gt_hom_read(segments, c('group', 'chr', 'start', 'end', 'homolog', 'cn', 'total_cn', 'phase_set', 'posterior'), 'segment')
  if (!nrow(s)) stop('segment table has no lines')
  show = function(i) { i = which(i); paste0(paste0(s$group[i], ' ', s$chr[i], ':', s$start[i], '-', s$end[i])[seq_len(min(3, length(i)))], collapse = '; ') }
  chk = function(bad, msg) if (any(bad)) stop('segment table: ', msg, ' (', sum(bad), ' line(s), e.g. ', show(bad), ')', call. = FALSE)
  chk(is.na(s$group) | is.na(s$chr) | is.na(s$start) | is.na(s$end), 'group, chr, start and end are required')
  chk(s$start < 1 | s$end < s$start, 'positions must be 1-based with start <= end')
  chk(!s$homolog %in% .gt_hom_states, 'homolog must be A, B or unassigned')
  chk(is.na(s$cn) | is.na(s$total_cn) | s$cn < 0 | s$total_cn < 0, 'cn and total_cn must be numbers >= 0')
  ab = s$homolog != 'unassigned'
  chk(ab & is.na(s$phase_set), 'A and B need a phase_set')
  chk(ab & (is.na(s$posterior) | s$posterior < min.posterior), paste0('A and B need posterior >= ', min.posterior, '; below that the label is unassigned'))
  key = paste(s$group, s$chr, s$start, s$end, sep = '\r')
  chk(duplicated(paste(key, s$homolog)), 'more than one line for the same group, segment and homolog')
  first = match(key, key)
  chk(abs(s$total_cn - s$total_cn[first]) > 1e-6, 'total_cn differs between the lines of one segment')
  ps1 = tapply(seq_along(key)[ab], factor(key[ab]), function(i) length(unique(s$phase_set[i])))
  chk(key %in% names(ps1)[ps1 > 1], 'A and B of one segment are in different phase sets')
  tot = rowsum(s$cn, key)[, 1][key]
  chk(abs(tot - s$total_cn) > tol + 1e-9, paste0('sum rule: the cn of all lines of a segment must add up to total_cn within ', tol))
  u = !duplicated(key); o = order(s$group[u], s$chr[u], s$start[u]); g = s$group[u][o]; h = s$chr[u][o]; st = s$start[u][o]; en = s$end[u][o]; n = length(g)
  if (n > 1 && any(ov <- g[-1] == g[-n] & h[-1] == h[-n] & st[-1] <= en[-n]))
    stop('segment table: segments of one group overlap (', sum(ov), ' pair(s), e.g. ', g[-1][ov][1], ' ', h[-1][ov][1], ':', st[-1][ov][1], ')', call. = FALSE)
  s
}

#' @name gt_homolog_summary
#' @title Width and copies in each homolog state
#' @description
#' Per group (and per window when windows are given), how much of the graph is on homolog A, on homolog B and unassigned. All three states are
#' always listed, also at zero.
#' @param segments homolog segment table, see \code{\link{gt_homolog}}
#' @param windows optional GRanges; segments are clipped to each window
#' @param tol,min.posterior see \code{\link{gt_homolog}}
#' @return data.frame: group, window, homolog, n_segments (segments with a line in this state), width (bp with cn > 0 in this state; one
#'   segment can count in several states), copies (sum of cn x width, in copy-Mb), copies_share (of the three states of the group), mean_cn
#'   (copies over the width of all segments of the group)
#' @export
gt_homolog_summary = function(segments, windows = NULL, tol = 0.5, min.posterior = 0.9)
  .gt_hom_summary(.gt_hom_segments(segments, tol, min.posterior), windows)

.gt_hom_summary = function(s, windows = NULL)
{
  W = if (is.null(windows)) data.frame(name = NA_character_, chr = NA, start = NA, end = NA) else
    data.frame(chr = sub('^chr', '', as.character(GenomicRanges::seqnames(windows))), start = GenomicRanges::start(windows), end = GenomicRanges::end(windows), stringsAsFactors = FALSE)
  if (!is.null(windows)) W$name = paste0(W$chr, ':', W$start, '-', W$end)
  out = list()
  for (g in unique(s$group)) for (w in seq_len(nrow(W)))
  {
    d = s[s$group == g, , drop = FALSE]
    if (!is.na(W$name[w])) { d = d[d$chr == W$chr[w] & d$end >= W$start[w] & d$start <= W$end[w], , drop = FALSE]; d$start = pmax(d$start, W$start[w]); d$end = pmin(d$end, W$end[w]) }
    wd = d$end - d$start + 1; all.w = sum(wd[!duplicated(paste(d$chr, d$start))]); tot = sum(d$cn * wd)
    out[[length(out) + 1]] = do.call(rbind, lapply(.gt_hom_states, function(h) { i = d$homolog == h
      data.frame(group = g, window = W$name[w], homolog = h, n_segments = sum(i), width = sum(wd[i & d$cn > 0]), copies = sum((d$cn * wd)[i]) / 1e6,
                 copies_share = if (tot > 0) sum((d$cn * wd)[i]) / tot else NA_real_, mean_cn = if (all.w > 0) sum((d$cn * wd)[i]) / all.w else NA_real_, stringsAsFactors = FALSE) }))
  }
  do.call(rbind, out)
}

## internal: runs of phased segments with the same phase set, per chromosome (unassigned segments in between do not break a run)
.gt_hom_runs = function(d)
{
  d = d[d$homolog != 'unassigned', , drop = FALSE]
  d = d[!duplicated(d[, c('chr', 'start')]), , drop = FALSE]; d = d[order(d$chr, d$start), , drop = FALSE]
  if (!nrow(d)) return(data.frame(chr = character(), start = numeric(), end = numeric(), phase_set = character(), stringsAsFactors = FALSE))
  r = cumsum(c(TRUE, d$chr[-1] != d$chr[-nrow(d)] | d$phase_set[-1] != d$phase_set[-nrow(d)])); f = !duplicated(r)
  data.frame(chr = d$chr[f], start = d$start[f], end = as.numeric(tapply(d$end, r, max)), phase_set = d$phase_set[f], stringsAsFactors = FALSE)
}

## internal: borders between neighboring runs: the end of one set and the start of the next (one position when they touch)
.gt_hom_borders = function(runs)
{
  k = which(runs$chr[-1] == runs$chr[-nrow(runs)])
  data.frame(chr = runs$chr[k], left = runs$end[k], right = runs$start[k + 1], set1 = runs$phase_set[k], set2 = runs$phase_set[k + 1], stringsAsFactors = FALSE)
}

## internal: read the junction table, find the segment end of each breakend, and say what is known about the two homologs
.gt_hom_junctions = function(junctions, s, tol)
{
  if (is.null(junctions)) return(NULL)
  j = .gt_hom_read(junctions, c('group', 'chr1', 'pos1', 'strand1', 'chr2', 'pos2', 'strand2', 'cn', 'homolog1', 'homolog2'), 'junction')
  if (!is.null(attr(j, 'build')) && !is.null(attr(s, 'build')) && attr(j, 'build') != attr(s, 'build'))
    stop('segments are ', attr(s, 'build'), ' but junctions are ', attr(j, 'build'))
  if (!nrow(j)) return(NULL)
  if (any(!c(j$homolog1, j$homolog2) %in% .gt_hom_states)) stop('junction table: homolog1 and homolog2 must be A, B or unassigned')
  if (any(!c(j$strand1, j$strand2) %in% c('+', '-'))) stop('junction table: strands must be + or -')
  if (any(is.na(j$pos1) | is.na(j$pos2))) stop('junction table: pos1 and pos2 are required')
  if (is.null(j$junction_id)) j$junction_id = as.character(seq_len(nrow(j)))
  end = function(k)
  {
    h = j[[paste0('homolog', k)]]; pos = j[[paste0('pos', k)]]; plus = j[[paste0('strand', k)]] == '+'
    t(vapply(seq_len(nrow(j)), function(i)
    {
      ix = which(s$group == j$group[i] & s$chr == j[[paste0('chr', k)]][i] & s$homolog == h[i])
      d = abs((if (plus[i]) s$end[ix] else s$start[ix]) - pos[i])  ## + : the kept sequence is left of the breakend = a right segment end
      if (!length(d) || min(d) > tol) c(NA_real_, NA_real_) else c(ix[which.min(d)], min(d))
    }, c(0, 0)))
  }
  e1 = end(1); e2 = end(2)
  j$seg1 = e1[, 1]; j$seg2 = e2[, 1]; j$snap1 = e1[, 2]; j$snap2 = e2[, 2]
  p1 = s$phase_set[j$seg1]; p2 = s$phase_set[j$seg2]
  un = j$homolog1 == 'unassigned' | j$homolog2 == 'unassigned'; same = !is.na(p1) & !is.na(p2) & p1 == p2
  j$relation = ifelse(un, 'unassigned', ifelse(is.na(j$seg1) | is.na(j$seg2), 'not placed', ifelse(!same, 'between phase sets',
                      ifelse(j$homolog1 == j$homolog2, 'same homolog', 'inter-homolog'))))
  j$placed = !is.na(j$seg1) & !is.na(j$seg2)
  if (any(!j$placed)) warning(sum(!j$placed), ' junction(s) have no segment end of the stated homolog within ', tol, ' bp and are not drawn: ',
                              paste(utils::head(j$junction_id[!j$placed], 5), collapse = ', '), call. = FALSE)
  j
}

#' @name gt_homolog
#' @title Genome graph split into homolog A, homolog B and unassigned
#' @description
#' Returns gTrack rows that show the copies of each segment on homolog A, on homolog B, and the copies that could not be placed. Unassigned is a
#' third state with its own row and color; it is never added to A or B. All rows share one y range, so the three states can be compared.
#'
#' A row above the states shows the phase sets as bars. Homologs are only defined inside one phase set: A of one set is not known to be the
#' same chromosome copy as A of the next. Borders between sets are dotted lines through the A and B rows.
#'
#' Junctions with both ends in the same state are arcs in that row. A junction between two states runs through the gap between their rows
#' (straight down, along the gap, straight down), so it cannot be read as copy number. It is called inter-homolog ("A/B") only when both
#' ends are in the same phase set. Junctions where that is not known (another phase set, or an unassigned end) are dashed.
#'
#' plot() returns the layout with an extra element \code{homolog}: width and copies per state and window, the phase-set borders, and one line per
#' junction that says whether and how it was drawn.
#' @param segments data.frame, or path of a TSV, with one line per group x segment x homolog: group, chr (no "chr"), start, end (1-based,
#'   closed), homolog (A / B / unassigned), cn, total_cn, phase_set, posterior, n_het (optional). The function stops when the cn of a segment do
#'   not add up to total_cn within tol, when A or B has a posterior below min.posterior or no phase_set, or when segments of a group overlap.
#' @param junctions optional data.frame or TSV path: group, chr1, pos1, strand1, chr2, pos2, strand2, cn, homolog1, homolog2, junction_id;
#'   optional label, col. Strand "+": the kept sequence is left of the breakend.
#' @param layout "stacked" (default: rows A, B, unassigned) or "offset" (one row; A is drawn offset.mm above and B offset.mm below its true
#'   height, so that equal copy numbers do not hide each other; unassigned is at its true height)
#' @param groups groups to draw, top to bottom (default: all, in table order)
#' @param y.group rows with the same id share a y range. Default "homolog": all states of all groups. Give a vector named by group for other sets
#' @param y.log1p log10(1 + cn) axis with ticks in copies
#' @param height,phase.height,ygap relative heights of a state row, of the phase-set row, and of the gap between rows
#' @param seg.mm segment thickness in mm
#' @param offset.mm see layout
#' @param junction.col,junction.lwd color (when the table has no col) and line width of junctions
#' @param junction.tol largest distance in bp between a breakend and the segment end it is drawn at
#' @param tol tolerance of the sum rule
#' @param min.posterior smallest posterior of an A or B label
#' @param ... further formatting fields for all rows
#' @return gTrack, to be combined with c() (the first track is drawn lowest). attr(, "summary"): \code{\link{gt_homolog_summary}};
#'   attr(, "junctions"): the junctions with relation, placed, and distance to the segment end; attr(, "phase_borders"). Attributes are
#'   lost by c(); the layout returned by plot() keeps the same information for the drawn windows.
#' @export
gt_homolog = function(segments, junctions = NULL, layout = c('stacked', 'offset'), groups = NULL, y.group = 'homolog', y.log1p = FALSE,
                      height = 10, phase.height = 2.5, ygap = 6, seg.mm = 0.9, offset.mm = seg.mm, junction.col = '#D6604D', junction.lwd = 1,
                      junction.tol = 1000, tol = 0.5, min.posterior = 0.9, ...)
{
  layout = match.arg(layout)
  s = .gt_hom_segments(segments, tol, min.posterior)
  if (is.null(groups)) groups = unique(s$group)
  if (length(miss <- setdiff(groups, s$group))) stop('groups not in the segment table: ', paste(miss, collapse = ', '))
  j = .gt_hom_junctions(junctions, s, junction.tol)
  if (!is.null(j) && length(miss <- setdiff(j$group, s$group))) stop('junction groups not in the segment table: ', paste(miss, collapse = ', '))
  b = s; b$row = seq_len(nrow(s)); s = b[b$group %in% groups, , drop = FALSE]
  if (!is.null(j))
  {
    j = j[j$group %in% groups, , drop = FALSE]
    if (is.null(j$col)) j$col = NA
    j$col[is.na(j$col)] = junction.col
    if (is.null(j$label)) j$label = NA_character_
    j$label = as.character(j$label); j$lty = ifelse(j$relation %in% c('same homolog', 'inter-homolog'), 1, 2)
    if (!nrow(j)) j = NULL
  }
  col = gt_homolog_colors()
  seqs = unique(c(s$chr, j$chr1, j$chr2))
  ug = function(g) if (!is.null(names(y.group))) unname(y.group[g]) else y.group[1]
  states = if (layout == 'stacked') .gt_hom_states else 'offset'
  row = function(g, st)
  {
    d = if (st == 'offset') s[s$group == g, , drop = FALSE] else s[s$group == g & s$homolog == st, , drop = FALSE]
    if (st == 'offset') d = d[order(match(d$homolog, c('unassigned', 'B', 'A'))), , drop = FALSE]
    un = d$homolog == 'unassigned'
    gr = GenomicRanges::GRanges(factor(d$chr, seqs), IRanges::IRanges(d$start, d$end), strand = rep('+', nrow(d)))
    S4Vectors::mcols(gr) = S4Vectors::DataFrame(cn = d$cn, total_cn = d$total_cn, homolog = d$homolog, phase_set = d$phase_set, posterior = d$posterior,
      anchor = rep(FALSE, nrow(d)), col = unname(col[d$homolog]), border = unname(col[d$homolog]), lwd.border = rep(0.5, nrow(d)),
      border.lty = ifelse(un, '22', NA_character_), border.dash = ifelse(un, attr(col, 'outline'), NA_character_),
      ywid.mm = rep(seg.mm, nrow(d)), yoff.mm = if (st == 'offset') offset.mm * c(A = 1, B = -1, unassigned = 0)[d$homolog] else rep(0, nrow(d)))
    ed = NULL
    k = if (is.null(j)) integer() else which(j$group == g & j$placed & (st == 'offset' | (j$homolog1 == st & j$homolog2 == st)))
    if (length(k))
    {
      ## gTrack edges leave the right end of a + range and enter the left end of one; the other two cases need a - copy of the range
      ## (transparent, anchor = TRUE), as in the tracks gGnome makes
      m = nrow(d); minus = gr; S4Vectors::mcols(minus)$anchor = rep(TRUE, m); S4Vectors::mcols(minus)$col = rep('#FFFFFF00', m)
      S4Vectors::mcols(minus)$border = rep('#FFFFFF00', m); S4Vectors::mcols(minus)$border.lty = rep(NA_character_, m)
      GenomicRanges::strand(minus) = '-'; gr = c(gr, minus)
      i1 = match(j$seg1[k], d$row); i2 = match(j$seg2[k], d$row)
      lab = j$label[k]
      if (st == 'offset') { t = .gt_hom_tag(j[k, ]); lab = ifelse(is.na(lab), t, ifelse(is.na(t), lab, paste(lab, t))) }
      ed = data.frame(from = i1 + ifelse(j$strand1[k] == '+', 0, m), to = i2 + ifelse(j$strand2[k] == '-', 0, m), type = 'ALT', cn = j$cn[k],
                      col = j$col[k], lwd = junction.lwd, lty = j$lty[k], label = lab, not.flat = TRUE, cex.arrow = 0,
                      span = ifelse(j$chr1[k] == j$chr2[k], abs(j$pos2[k] - j$pos1[k]), Inf), dangle.label = NA_character_,
                      junction_id = j$junction_id[k], chr1 = j$chr1[k], pos1 = j$pos1[k], chr2 = j$chr2[k], pos2 = j$pos2[k], stringsAsFactors = FALSE)
    }
    S4Vectors::metadata(gr)$homolog = list(segments = s[s$group == g, , drop = FALSE], junctions = if (!is.null(j)) j[j$group == g, , drop = FALSE],
                                           lwd = junction.lwd, below.mm = offset.mm + seg.mm / 2)
    list(gr = gr, ed = ed)
  }
  one = function(g)
  {
    runs = .gt_hom_runs(s[s$group == g, , drop = FALSE])
    ## phase-set row: one transparent range per segment (it only reserves the place); bars and names are drawn by .gt_draw_homolog()
    d = s[s$group == g, , drop = FALSE]
    ph = GenomicRanges::GRanges(factor(d$chr, seqs), IRanges::IRanges(d$start, d$end), strand = '*')
    S4Vectors::mcols(ph) = S4Vectors::DataFrame(col = rep('#FFFFFF00', length(ph)), border = rep('#FFFFFF00', length(ph)))
    S4Vectors::metadata(ph)$homolog = list(runs = runs, borders = .gt_hom_borders(runs))
    rows = lapply(states, function(st) row(g, st))
    ## first track is drawn lowest: unassigned, B, A, phase sets
    gt = gTrack(rev(c(list(ph), lapply(rows, `[[`, 'gr'))), y.field = c(rep('cn', length(states)), NA), stack.gap = 0, angle = 0, ygap = ygap,
                name = rev(c(g, if (layout == 'stacked') states else 'CN')), height = rev(c(phase.height, rep(height, length(states)))))
    f = formatting(gt); y = !is.na(f$y.field)
    f$homolog.row = rev(c('phase', states)); f$homolog.group = g
    f$name.pos = rev(c('top', rep('left', length(states)))); f$yaxis = y
    f$y0 = ifelse(y, 0, NA); f$y1 = if (max(s$cn) == 0) ifelse(y, 1, NA) else NA_real_; f$y.quantile = 0
    f$y.group = ifelse(y, ug(g), NA); f$y.log1p = y.log1p & y
    f$labels.suppress = TRUE; f$legend = FALSE
    for (n in names(list(...))) f[[n]] = list(...)[[n]]
    gt@formatting = f
    gt@edges = rev(c(list(data.frame()), lapply(rows, function(r) if (is.null(r$ed)) data.frame() else r$ed)))
    gt
  }
  gl = lapply(rev(groups), one)
  gt = if (length(gl) == 1) gl[[1]] else do.call('c', gl)
  attr(gt, 'summary') = .gt_hom_summary(s[order(match(s$group, groups)), , drop = FALSE])
  attr(gt, 'junctions') = j
  attr(gt, 'phase_borders') = do.call(rbind, lapply(groups, function(g) { b = .gt_hom_borders(.gt_hom_runs(s[s$group == g, , drop = FALSE])); if (nrow(b)) cbind(group = g, b, stringsAsFactors = FALSE) }))
  gt
}

## internal: the two states of a junction as text; NA when both ends are on the same known homolog
.gt_hom_tag = function(j)
{
  sh = function(h) ifelse(h == 'unassigned', '?', h)
  ifelse(j$homolog1 == j$homolog2, NA_character_, paste0(sh(j$homolog1), '/', sh(j$homolog2)))
}

.gt_hom_locus = function(chr, pos) sprintf('chr%s:%.1f', chr, pos / 1e6)

## internal hook of draw.grl: segment thickness (ywid.mm) and vertical shift (yoff.mm) given in mm; ranges without these columns are unchanged
.gt_seg_mm = function(x)
{
  if (!is.null(x$ywid.mm)) x$ywid = ifelse(is.na(x$ywid.mm), x$ywid, x$ywid.mm * .mm2y(1))
  if (!is.null(x$yoff.mm)) x$y = x$y + ifelse(is.na(x$yoff.mm), 0, x$yoff.mm) * .mm2y(1)
  x
}

## internal hook of draw.ranges: dashed outline (border.lty, border.dash) over the drawn boxes
.gt_dash_border = function(x)
{
  k = which(!is.na(x$border.lty))
  if (length(k)) graphics::rect(x$pos1[k], x$y[k] - x$lwd[k] / 2, x$pos2[k], x$y[k] + x$lwd[k] / 2, col = NA, border = x$border.dash[k], lty = x$border.lty[k], lwd = x$lwd.border[k])
}

.gt_hom_in = function(windows, chr, pos)
  vapply(seq_along(chr), function(i) any(sub('^chr', '', as.character(GenomicRanges::seqnames(windows))) == chr[i] & GenomicRanges::start(windows) <= pos[i] & GenomicRanges::end(windows) >= pos[i]), TRUE)

## internal hook of plot.gTrack, before drawing: name the partner of in-row junctions that have one end outside the windows
.gt_homolog_windows = function(.Object, windows)
{
  r = formatting(.Object)$homolog.row
  if (is.null(r)) return(.Object)
  for (i in which(!is.na(r) & r != 'phase'))
  {
    e = .Object@edges[[i]]
    if (is.null(e) || !NROW(e) || is.null(e$chr1)) next
    in1 = .gt_hom_in(windows, e$chr1, e$pos1); in2 = .gt_hom_in(windows, e$chr2, e$pos2)
    e$dangle.label = ifelse(in1 & !in2, paste('to', .gt_hom_locus(e$chr2, e$pos2)), ifelse(in2 & !in1, paste('to', .gt_hom_locus(e$chr1, e$pos1)), NA))
    if (r[i] == 'offset') e$dangle.label = NA_character_  ## B lies below the axis there: .gt_draw_homolog() writes the names lower
    .Object@edges[[i]] = e
  }
  .Object
}

## internal hook of plot.gTrack, after drawing: phase sets, junctions between rows, notes for empty rows. Returns the layout with $homolog.
.gt_draw_homolog = function(.Object, lay, windows)
{
  f = formatting(.Object)
  if (is.null(f$homolog.row) || all(is.na(f$homolog.row))) return(lay)
  st = .gts(); cex = if (is.null(st)) 0.8 else .pt2cex(st$label.size); lh = graphics::strheight('0', cex = cex); mx = .mm2x(1); my = .mm2y(1)
  tr = lay$tracks; W = lay$windows; W$chr = sub('^chr', '', W$seqnames)
  Y = function(i, end) tr[[if (end == 0) 'y0' else 'y1']][match(i, tr$track)]
  xw = function(k, pos) W$x0[k] + (pos - W$start[k]) / (W$end[k] - W$start[k] + 1) * (W$x1[k] - W$x0[k])
  col = gt_homolog_colors()
  res = list(summary = NULL, borders = NULL, junctions = NULL, phase_names_hidden = 0L, junction_labels_hidden = 0L)
  ## one block = the consecutive rows of one group (a group can be drawn twice)
  hr = which(!is.na(f$homolog.row)); blk = cumsum(c(TRUE, diff(hr) != 1 | f$homolog.group[hr][-1] != f$homolog.group[hr][-length(hr)] | f$homolog.row[hr][-length(hr)] == 'phase'))
  for (ii in split(hr, blk))
  {
    rows = structure(ii, names = f$homolog.row[ii]); g = f$homolog.group[ii[1]]
    sr = rows[names(rows) != 'phase']; ph = rows[names(rows) == 'phase']
    M = if (length(sr)) S4Vectors::metadata(.Object@data[[sr[1]]])$homolog
    P = if (length(ph)) S4Vectors::metadata(.Object@data[[ph[1]]])$homolog
    ## ---- phase sets
    if (!is.null(P))
    {
      y = (Y(ph, 0) + Y(ph, 1)) / 2; R = P$runs
      if (!is.null(st)) graphics::text(min(W$x0) - 2.2 * mx, y, 'phase set', adj = c(1, 0.5), cex = cex)
      for (k in seq_len(nrow(W)))
      {
        i = which(R$chr == W$chr[k] & R$end >= W$start[k] & R$start <= W$end[k])
        if (!length(i)) { graphics::text((W$x0[k] + W$x1[k]) / 2, y, if (graphics::strwidth('no phase set', cex = cex) < W$x1[k] - W$x0[k]) 'no phase set' else '-', cex = cex, col = 'grey40'); next }
        for (q in i)
        {
          a = xw(k, max(R$start[q], W$start[k])); b = xw(k, min(R$end[q] + 1, W$end[k] + 1))
          graphics::segments(a, y, b, y, lwd = 0.8, col = 'grey30', lend = 1)
          if (R$start[q] >= W$start[k]) graphics::segments(a, y - 0.7 * my, a, y + 0.7 * my, lwd = 0.8, col = 'grey30')  ## a tick is a real end; none where the window cuts the set
          if (R$end[q] <= W$end[k]) graphics::segments(b, y - 0.7 * my, b, y + 0.7 * my, lwd = 0.8, col = 'grey30')
          w = graphics::strwidth(R$phase_set[q], cex = cex)
          if (w + 1.6 * mx < b - a) { graphics::rect((a + b - w) / 2 - 0.5 * mx, y - 0.6 * lh, (a + b + w) / 2 + 0.5 * mx, y + 0.6 * lh, col = 'white', border = NA)
            graphics::text((a + b) / 2, y, R$phase_set[q], adj = c(0.5, 0.5), cex = cex, col = 'grey30') }
          else res$phase_names_hidden = res$phase_names_hidden + 1L
        }
      }
      B = P$borders
      if (nrow(B))
      {
        B$drawn = FALSE; ab = rows[names(rows) %in% c('A', 'B', 'offset')]
        for (q in seq_len(nrow(B))) for (p in unique(c(if (B$right[q] - B$left[q] > 1) B$left[q], B$right[q]))) for (k in which(W$chr == B$chr[q] & W$start <= p & W$end >= p))
        {
          if (length(ab)) graphics::segments(xw(k, p), min(Y(ab, 0)), xw(k, p), Y(ph, 0), lty = '13', lwd = 0.9, col = 'grey30')
          B$drawn[q] = TRUE
        }
        res$borders = rbind(res$borders, cbind(group = g, B, stringsAsFactors = FALSE))
      }
    }
    if (is.null(M)) next
    s = M$segments; res$summary = rbind(res$summary, .gt_hom_summary(s, windows))
    if ('offset' %in% names(sr) && length(ph))  ## one row: key at the right end of the title line
    {
      x = max(W$x1); y = Y(ph, 1) + 0.8 * my
      for (h in rev(.gt_hom_states))
      {
        graphics::text(x, y, h, adj = c(1, 0), cex = cex); x = x - graphics::strwidth(h, cex = cex) - 0.8 * mx
        graphics::rect(x - 3 * mx, y + 0.1 * lh, x, y + 0.9 * lh, col = col[h], border = if (h == 'unassigned') attr(col, 'outline') else col[h], lty = if (h == 'unassigned') '22' else 1, lwd = 0.5)
        x = x - 5 * mx
      }
    }
    ## ---- a row that is empty in a window says why
    for (h in setdiff(names(sr), 'offset')) for (k in seq_len(nrow(W)))
    {
      d = s[s$chr == W$chr[k] & s$end >= W$start[k] & s$start <= W$end[k], , drop = FALSE]
      if (any(d$homolog == h)) next
      txt = if (!nrow(d)) 'no segments' else if (all(d$homolog == 'unassigned')) 'not phased' else 'none'
      if (graphics::strwidth(txt, cex = cex) > W$x1[k] - W$x0[k]) txt = '-'
      graphics::text((W$x0[k] + W$x1[k]) / 2, (Y(sr[h], 0) + Y(sr[h], 1)) / 2, txt, cex = cex, col = 'grey40')
    }
    ## ---- junctions
    j = M$junctions
    if (is.null(j) || !nrow(j)) next
    in1 = .gt_hom_in(windows, j$chr1, j$pos1); in2 = .gt_hom_in(windows, j$chr2, j$pos2)
    r1 = if ('offset' %in% names(sr)) rep('offset', nrow(j)) else j$homolog1; r2 = if ('offset' %in% names(sr)) r1 else j$homolog2
    has = r1 %in% names(sr) & r2 %in% names(sr)
    j$drawn = ifelse(!j$placed, 'no: no segment end', ifelse(!in1 & !in2, 'no: both ends outside the windows', ifelse(!has, 'no: row not in the plot',
              paste0(ifelse(r1 == r2, 'in row', 'between rows'), ifelse(in1 & in2, '', ', one end')))))
    k = if ('offset' %in% names(sr)) which(j$drawn == 'in row, one end') else integer()
    if (length(k)) ## one row: partner names under the shifted B segments, in lanes
    {
      ot = ifelse(in1[k], 2, 1); at = ifelse(in1[k], j$pos1[k], j$pos2[k]); ch = ifelse(in1[k], j$chr1[k], j$chr2[k])
      lab = paste('to', ifelse(ot == 2, .gt_hom_locus(j$chr2[k], j$pos2[k]), .gt_hom_locus(j$chr1[k], j$pos1[k])))
      x = gt_layout_x(lay, ch, at); w = graphics::strwidth(lab, cex = cex) / 2; last = c(-Inf, -Inf, -Inf)
      for (i in order(x))
      {
        cx = min(max(x[i], min(W$x0) + w[i]), max(W$x1) - w[i]); l = which(last < cx - w[i] - mx)[1]; if (is.na(l)) l = which.min(last)
        cx = max(cx, last[l] + mx + w[i]); last[l] = cx + w[i]
        .halo_text(cx, Y(sr, 0) - (M$below.mm + 0.5) * my - (l - 1) * 1.2 * lh, lab[i], col = j$col[k[i]], cex = cex, adj = c(0.5, 1))
      }
    }
    k = which(grepl('^between', j$drawn))
    if (length(k))
    {
      ## channel in the gap above the lower of the two rows; one lane per junction where they would overlap
      yy = function(h, seg) { i = sr[h]; v = gt_layout_y(lay, unname(i), b.cn[as.character(seg)]); min(max(v, Y(i, 0)), Y(i, 1)) }
      b.cn = structure(s$cn, names = s$row)
      L = lapply(k, function(q)
      {
        x1 = if (in1[q]) gt_layout_x(lay, j$chr1[q], j$pos1[q]) else NA; x2 = if (in2[q]) gt_layout_x(lay, j$chr2[q], j$pos2[q]) else NA
        h1 = 0.6 * mx * ifelse(j$strand1[q] == '+', 1, -1); h2 = 0.6 * mx * ifelse(j$strand2[q] == '+', 1, -1)
        lab = j$label[q]; tag = .gt_hom_tag(j[q, ]); lab = if (is.na(lab)) tag else paste(lab, tag)
        lower = sr[c(r1[q], r2[q])[which.min(Y(sr[c(r1[q], r2[q])], 0))]]; upper = min(tr$y0[tr$y0 > Y(lower, 1)], Inf)
        o = list(q = q, x1 = x1 + h1, x2 = x2 + h2, bx1 = x1, bx2 = x2, y1 = if (in1[q]) yy(r1[q], j$seg1[q]), y2 = if (in2[q]) yy(r2[q], j$seg2[q]), floor = Y(lower, 1), top = upper)
        if (in1[q] && in2[q]) { o$a = min(o$x1, o$x2); o$b = max(o$x1, o$x2); o$lx = (o$a + o$b) / 2; w = graphics::strwidth(lab, cex = cex) / 2 + 0.4 * mx
          if (2 * w + 2 * mx > o$b - o$a) { o$lx = o$b + w + 0.4 * mx; if (o$lx + w > max(W$x1)) o$lx = o$a - w - 0.4 * mx } }
        else
        {
          ot = if (in1[q]) 2 else 1; sd = sign(if (in1[q]) h1 else h2); x = if (in1[q]) o$x1 else o$x2
          lab = paste0(lab, ' to ', .gt_hom_locus(j[[paste0('chr', ot)]][q], j[[paste0('pos', ot)]][q])); w = graphics::strwidth(lab, cex = cex) / 2 + 0.4 * mx
          wk = which(W$x0 <= x + mx & W$x1 >= x - mx)[1]
          if (sd > 0 && x + 2.2 * mx + 2 * w > max(W$x1)) sd = -1 else if (sd < 0 && x - 2.2 * mx - 2 * w < min(W$x0)) sd = 1
          o$a = min(x, x + sd * 1.8 * mx); o$b = max(x, x + sd * 1.8 * mx); o$lx = x + sd * (1.8 * mx + w)
        }
        o$lab = lab; o$lo = min(o$a, o$lx - w); o$hi = max(o$b, o$lx + w); o
      })
      gap = vapply(L, function(o) paste(o$floor), '')
      for (z in unique(gap))
      {
        G = L[gap == z]; G = G[order(vapply(G, function(o) o$hi - o$lo, 0))]; lane.end = list()
        ln = vapply(G, function(o) 0L, 1L)
        for (i in seq_along(G)) { l = 1L; while (length(lane.end) >= l && any(lane.end[[l]][, 1] < G[[i]]$hi + mx & lane.end[[l]][, 2] > G[[i]]$lo - mx)) l = l + 1L
          lane.end[[l]] = rbind(if (length(lane.end) >= l) lane.end[[l]], c(G[[i]]$lo, G[[i]]$hi)); ln[i] = l }
        room = min(G[[1]]$top, G[[1]]$floor + 1e6 * my) - G[[1]]$floor - 1.6 * my; full = 1.25 * lh; step = min(full, room / max(ln))
        show = step >= 0.95 * lh
        if (!show) res$junction_labels_hidden = res$junction_labels_hidden + length(G)
        ych = G[[1]]$floor + 0.8 * my + (ln - 0.5) * step
        for (i in seq_along(G))
        {
          o = G[[i]]; q = o$q; cl = j$col[q]; lt = if (j$lty[q] == 1) 1 else '42'; y = ych[i]
          for (e in 1:2) { v = o[[paste0('y', e)]]; if (is.null(v)) next; bx = o[[paste0('bx', e)]]; x = o[[paste0('x', e)]]
            graphics::lines(c(bx, x, x), c(v, v, y), col = cl, lwd = M$lwd, lty = lt, lend = 1, ljoin = 1); graphics::points(bx, v, pch = 21, bg = 'white', col = cl, cex = 0.45, lwd = 0.8) }
          graphics::segments(o$a, y, o$b, y, col = cl, lwd = M$lwd, lty = lt, lend = 1)
        }
        if (show) for (i in seq_along(G)) .halo_text(G[[i]]$lx, ych[i], G[[i]]$lab, col = j$col[G[[i]]$q], cex = cex, adj = c(0.5, 0.5))
      }
    }
    res$junctions = rbind(res$junctions, j[, c('group', 'junction_id', 'chr1', 'pos1', 'strand1', 'chr2', 'pos2', 'strand2', 'cn', 'homolog1', 'homolog2', 'relation', 'drawn')])
  }
  lay$homolog = res
  lay
}
