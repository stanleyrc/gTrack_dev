## Walk rows (additive): each walk of a genome graph is one track, a row of ordered segments with direction, drawn on the
## same genomic x axis as the graph. Input: the walk table of SPEC_homolog_rna_tracks.md, section 3 (one line per walk x step).
## The tracks carry formatting walk.rows = TRUE, and plot.gTrack hands them to draw.walk_rows() instead of draw.grl().

.gt_homolog_cols = c(A = '#762A83', B = '#C2A5CF', unassigned = '#BDBDBD')

## read a walk table (data.frame or path to a TSV with "# build=" on top) and check it; steps in walking order
.gt_walk_table = function(walks, homolog = FALSE, min.posterior = 0.9)
{
  build = attr(walks, 'build')
  if (is.character(walks) && length(walks) == 1)
  {
    if (!file.exists(walks)) stop('walk table not found: ', walks)
    top = readLines(walks); hd = grep('^#', top)
    b = regmatches(top[hd], regexpr('build=[^[:space:]]+', top[hd]))
    build = if (length(b)) sub('build=', '', b[1]) else NULL
    walks = utils::read.delim(text = top[setdiff(seq_along(top), hd)], header = TRUE, sep = '\t', quote = '', na.strings = 'NA',
                              colClasses = 'character', check.names = FALSE)
  }
  d = as.data.frame(walks, stringsAsFactors = FALSE)
  need = c('group', 'walk_id', 'step', 'chr', 'start', 'end', 'strand', 'copies', 'closed', if (homolog) c('homolog', 'phase_set', 'posterior'))
  miss = setdiff(need, names(d))
  if (length(miss)) stop('walk table: missing column(s) ', paste(miss, collapse = ', '))
  if (!nrow(d)) stop('walk table: no rows')
  for (k in c('step', 'start', 'end', 'copies')) d[[k]] = as.numeric(as.character(d[[k]]))
  for (k in c('group', 'walk_id', 'chr', 'strand')) d[[k]] = as.character(d[[k]])
  d$chr = sub('^chr', '', d$chr); d$closed = as.logical(as.character(d$closed))
  for (k in c('end5', 'end3')) d[[k]] = if (is.null(d[[k]])) NA_character_ else as.character(d[[k]])
  d$joined = if (is.null(d$joined)) TRUE else !(as.logical(as.character(d$joined)) %in% FALSE) ## optional: FALSE = no junction from this step to the next
  if (anyNA(d[, c('group', 'walk_id', 'step', 'chr', 'start', 'end', 'closed')])) stop('walk table: NA in group, walk_id, step, chr, start, end or closed')
  if (any(d$start > d$end)) stop('walk table: start > end')
  if (!all(d$strand %in% c('+', '-'))) stop('walk table: strand must be + or -')
  key = paste(d$group, d$walk_id, sep = '\r'); key = factor(key, unique(key))
  d = d[order(as.integer(key), d$step), , drop = FALSE]; key = sort(key); d$walk = as.integer(key)
  one = function(x) length(unique(x)) == 1
  for (w in split(d, d$walk))
  {
    id = paste0('walk ', w$walk_id[1], ' of ', w$group[1])
    if (!isTRUE(all.equal(w$step, as.numeric(seq_len(nrow(w)))))) stop(id, ': steps are not 1, 2, 3 ...')
    if (!one(w$copies) || !one(w$closed)) stop(id, ': copies and closed must be the same on all lines')
    if (!one(w$end5) || !one(w$end3)) stop(id, ': end5 and end3 must be the same on all lines')
  }
  ok = c('telomere', 'loose', 'cut', 'unknown')
  for (k in c('end5', 'end3'))
  {
    d[[k]][!d$closed & is.na(d[[k]])] = 'unknown'; d[[k]][d$closed] = NA
    if (!all(d[[k]][!d$closed] %in% ok)) stop('walk table: ', k, ' must be one of ', paste(ok, collapse = ', '))
  }
  d$low.posterior = FALSE
  if (homolog)
  {
    d$homolog = as.character(d$homolog); d$phase_set = as.character(d$phase_set); d$posterior = as.numeric(as.character(d$posterior))
    d$homolog[is.na(d$homolog)] = 'unassigned'
    if (!all(d$homolog %in% names(.gt_homolog_cols))) stop('walk table: homolog must be A, B or unassigned')
    d$low.posterior = d$homolog != 'unassigned' & !(d$posterior >= min.posterior) %in% TRUE
    d$homolog[d$low.posterior] = 'unassigned'
    if (any(d$homolog != 'unassigned' & is.na(d$phase_set))) stop('walk table: a step labeled A or B needs a phase_set')
  } else d$homolog = d$phase_set = NA_character_
  attr(d, 'build') = build
  d
}

## label of a whole walk from its steps, by width (SPEC section 3); steps of different phase sets do not make a walk mixed
.gt_walk_homolog = function(homolog, phase_set, width)
{
  a = homolog %in% c('A', 'B')
  if (any(tapply(homolog[a], phase_set[a], function(x) length(unique(x))) > 1)) return('mixed')
  if (any(a) && length(unique(homolog[a])) == 1 && sum(width[a]) >= 0.5 * sum(width)) return(homolog[a][1])
  'unassigned'
}

## TRUE where step i runs on into step j along the reference
.gt_walk_ref = function(d, i, j)
  d$chr[i] == d$chr[j] & d$strand[i] == d$strand[j] & ifelse(d$strand[i] == '+', d$start[j] == d$end[i] + 1, d$end[j] == d$start[i] - 1)

## parts of the steps inside the windows, in walking order. d: chr, start, end, strand; win: data.frame chr, start, end
.gt_walk_pieces = function(d, win)
{
  p = do.call(rbind, lapply(seq_len(nrow(d)), function(i)
  {
    w = which(win$chr == d$chr[i] & win$start <= d$end[i] & win$end >= d$start[i])
    if (!length(w)) return(NULL)
    w = w[order(win$start[w], decreasing = d$strand[i] == '-')]
    data.frame(i = i, window = w, start = pmax(d$start[i], win$start[w]), end = pmin(d$end[i], win$end[w]), strand = d$strand[i],
               cut.left = win$start[w] > d$start[i], cut.right = win$end[w] < d$end[i], stringsAsFactors = FALSE)
  }))
  if (is.null(p)) p = data.frame(i = integer(), window = integer(), start = numeric(), end = numeric(), strand = character(), cut.left = logical(), cut.right = logical())
  p
}

## stacking: each step goes to the lowest lane where it neither overlaps nor comes within pad bp of a step already there
## (steps of one run along the reference may touch); NA for steps outside the windows
.gt_walk_lanes = function(d, pieces, pad = 0)
{
  n = nrow(d); lane = rep(NA_integer_, n)
  run = cumsum(c(TRUE, if (n > 1) !.gt_walk_ref(d, seq_len(n - 1), 2:n)))
  for (i in unique(pieces$i))
  {
    me = pieces[pieces$i == i, ]; l = 1L
    repeat
    {
      o = pieces[pieces$i %in% which(lane == l), ]
      hit = any(vapply(seq_len(nrow(me)), function(m)
      {
        g = ifelse(run[o$i] == run[i], 0, pad)
        any(o$window == me$window[m] & o$start <= me$end[m] + g & o$end >= me$start[m] - g)
      }, TRUE))
      if (!hit) break
      l = l + 1L
    }
    lane[i] = l
  }
  lane
}

.gt_win_df = function(windows)
  data.frame(chr = sub('^chr', '', as.character(GenomicRanges::seqnames(windows))), start = as.numeric(GenomicRanges::start(windows)),
             end = as.numeric(GenomicRanges::end(windows)), stringsAsFactors = FALSE)

.gt_win_key = function(win) paste(sort(sprintf('%s:%.0f-%.0f', win$chr, win$start, win$end)), collapse = ',')

#' @name gt_walk_rows
#' @title Walks through a genome graph as rows under the graph
#' @description
#' Makes one track per walk: its segments in walking order on the genomic x axis of the graph, an arrowhead for the direction of
#' each step, connectors from each step to the next, step numbers where they fit, and a row label with the copies, the kind of
#' walk and the number of steps outside the windows ("walk 1, 74 copies, closed path, +3 steps outside").
#'
#' How it is drawn (plot with \code{style = pub_style(...)}; without a style plot.gTrack stops with a message):
#' \itemize{
#' \item A place that the walk passes twice is stacked in a second lane, never overprinted.
#' \item Steps that follow each other along the reference are joined by a straight line, all other steps by an arch above the row
#'   that leaves and enters each segment at its true side. The height of an arch only keeps arches apart; it has no meaning.
#' \item A dashed connector means that the walk leaves the windows between the two steps; "+n" on it is the number of steps outside.
#' \item With the optional column joined, a connector whose step has joined = FALSE is dotted: the walk needs this link, but the graph has no junction for it.
#' \item A closed walk has a thicker connector \emph{below} the row, from the last step back to the first. The label says "closed path":
#'   it is a closed path in a graph and says nothing about the molecule. A label that names a closed walk as ecDNA is refused.
#' \item The ends of an open walk are marked: telomere = solid bar, loose = open circle, cut = two slashes, unknown = "?". An end
#'   that is outside the windows has no mark; the row label says so.
#' \item A segment that goes on past the window edge has no outline and no arrowhead on that side.
#' }
#' plot.gTrack draws the first track at the bottom, so the walks are returned in reverse: \code{plot(c(gt_walk_rows(...), graph))} shows
#' them under the graph with the first walk of the table on top. One track is one walk; formatting columns walk.group and walk.id
#' select rows, e.g. \code{gw[gw$walk.group == "c1"]}.
#' The number of steps outside depends on the windows, so the tracks must be plotted with the windows given here (checked).
#' @param walks walk table (data.frame, or path of a TSV): group, walk_id, step, chr, start, end, strand, copies, closed, end5, end3, and
#'   for \code{color.by = "homolog"} also homolog, phase_set, posterior. One line per walk and step, steps 1, 2, 3 ... in walking order
#' @param windows windows the tracks will be plotted in (GRanges)
#' @param color.by "none", or "homolog": segments colored A, B or unassigned (dashed gray outline)
#' @param col segment color for color.by = "none"; one color, or a vector named by walk_id
#' @param homolog.col named colors for A, B, unassigned
#' @param min.posterior a homolog label with a posterior below this (or NA) is drawn as unassigned; the number is returned
#' @param merge.ref TRUE: draw consecutive steps that run along the reference (same strand, homolog and phase set) as one piece,
#'   numbered "2-5". For display only; the number is returned
#' @param numbers draw step numbers where they fit
#' @param connector.col color of connectors and end marks
#' @param lane.height height of one lane, in the units of gTrack heights; a row is higher by 1.8 to 3 lanes, for the connectors
#' @param lane.pad steps closer than this (bp) go to different lanes, so that short ones do not touch; default 0.3 percent of the window width
#' @param ygap gap between rows (gTrack ygap); the row label is written there
#' @param name.pos position of the row label, see \code{pub_style} title.pos
#' @param labels optional row labels, one per walk in table order (replace the generated ones; the state of steps outside is still added)
#' @param ... further formatting for \code{gTrack}
#' @return gTrack with one track per walk. Attributes (lost by \code{c()}, so read them first):
#' \describe{
#' \item{walks}{one line per walk: track, group, walk_id, copies, closed, end5, end3, n.steps, n.outside, n.clipped (steps that go on past a
#'   window edge), n.pieces (after merge.ref), n.merged, n.lanes, homolog, n.phase.sets, n.low.posterior, label}
#' \item{steps}{one line per drawn piece: walk, piece, first and last step, position, lane (NA = outside), homolog}
#' \item{caption}{sentence with the counts and rules, ready for a caption}
#' }
#' The layout returned by plot.gTrack has \code{$walk.rows}: for each piece in view its x and y, and whether it was widened to the minimum
#' drawn width (0.5 mm) and numbered.
#' @export
gt_walk_rows = function(walks, windows, color.by = c('none', 'homolog'), col = '#CFCFCF', homolog.col = NULL, min.posterior = 0.9,
                        merge.ref = FALSE, numbers = TRUE, connector.col = '#4D4D4D', lane.height = 3, lane.pad = NULL, ygap = 5,
                        name.pos = 'top', labels = NULL, ...)
{
  color.by = match.arg(color.by); hom = color.by == 'homolog'
  d = .gt_walk_table(walks, hom, min.posterior); build = attr(d, 'build')
  hcol = .gt_homolog_cols; if (!is.null(homolog.col)) hcol[names(homolog.col)] = homolog.col
  gr = GenomicRanges::GRanges(d$chr, IRanges::IRanges(d$start, d$end), strand = d$strand)
  win = .gt_win_df(format_windows(windows, gTrack(gr)))
  if (is.null(lane.pad)) lane.pad = 0.003 * sum(win$end - win$start + 1)
  nw = max(d$walk)
  if (!is.null(labels) && length(labels) != nw) stop('labels: need one per walk (', nw, ')')
  if (!is.null(names(col)) && !all(d$walk_id %in% names(col))) stop('col: no color for walk ', paste(setdiff(d$walk_id, names(col)), collapse = ', '))
  s1 = function(n, x) paste0(n, ' ', x, if (n != 1) 's')
  res = lapply(split(d, d$walk), function(w)
  {
    n = nrow(w)
    out = !(seq_len(n) %in% .gt_walk_pieces(w, win)$i)
    pc = if (merge.ref && n > 1)
      cumsum(c(TRUE, !(.gt_walk_ref(w, seq_len(n - 1), 2:n) & mapply(identical, w$homolog[-n], w$homolog[-1], USE.NAMES = FALSE) &
                       mapply(identical, w$phase_set[-n], w$phase_set[-1], USE.NAMES = FALSE)))) else seq_len(n)
    g = w[!duplicated(pc), ]
    g$start = as.vector(tapply(w$start, pc, min)); g$end = as.vector(tapply(w$end, pc, max))
    g$step0 = as.vector(tapply(w$step, pc, min)); g$step1 = as.vector(tapply(w$step, pc, max)); g$joined = w$joined[g$step1]
    p = .gt_walk_pieces(g, win)
    g$lane = .gt_walk_lanes(g, p, lane.pad)
    seen = function(pos, chr) any(win$chr == chr & win$start <= pos & win$end >= pos)
    p5 = seen(if (w$strand[1] == '+') w$start[1] else w$end[1], w$chr[1]); p3 = seen(if (w$strand[n] == '+') w$end[n] else w$start[n], w$chr[n])
    h = if (hom) .gt_walk_homolog(w$homolog, w$phase_set, w$end - w$start + 1) else NA_character_
    nps = length(unique(w$phase_set[!is.na(w$phase_set) & w$homolog %in% c('A', 'B')])); no = sum(out)
    id = if (grepl('^walk', w$walk_id[1], ignore.case = TRUE)) w$walk_id[1] else paste('walk', w$walk_id[1])
    cp = w$copies[1]; cpt = if (is.na(cp)) 'copies not available' else { cp = format(round(cp, 1), trim = TRUE, drop0trailing = TRUE); paste(cp, if (cp == '1') 'copy' else 'copies') }
    kind = if (w$closed[1]) 'closed path' else paste0("open, 5' ", sub('loose', 'loose end', w$end5[1]), if (!p5) ' (outside)', ", 3' ", sub('loose', 'loose end', w$end3[1]), if (!p3) ' (outside)')
    lab = if (!is.null(labels)) as.character(labels[w$walk[1]]) else paste(c(if (length(unique(d$group)) > 1) paste0(w$group[1], ':'), paste(c(id, cpt, kind,
      if (hom) paste0(switch(h, mixed = 'mixed homologs', unassigned = 'homolog unassigned', paste('homolog', h)), if (nps > 1) paste0(' (', nps, ' phase sets)'))), collapse = ', ')), collapse = ' ')
    if (no) lab = paste0(lab, if (no == n) paste0(', all ', s1(n, 'step'), ' outside') else paste0(', +', s1(no, 'step'), ' outside'))
    if (w$closed[1] && grepl('ec[- ]?dna|double[- ]?minute|extrachromosomal', lab, ignore.case = TRUE))
      stop('row label "', lab, '": a closed walk is a closed path in a graph and must not be labeled as ecDNA')
    clip = vapply(seq_len(n), function(i) { q = .gt_walk_pieces(w[i, ], win); nrow(q) > 0 && sum(q$end - q$start + 1) < w$end[i] - w$start[i] + 1 }, TRUE)
    list(g = g, row = data.frame(track = nw + 1L - w$walk[1], group = w$group[1], walk_id = w$walk_id[1], copies = w$copies[1], closed = w$closed[1], end5 = w$end5[1],
                                 end3 = w$end3[1], n.steps = n, n.outside = no, n.clipped = sum(clip), n.pieces = nrow(g), n.merged = n - nrow(g),
                                 n.lanes = max(1L, g$lane, na.rm = TRUE), homolog = h, n.phase.sets = if (hom) nps else NA_integer_,
                                 n.low.posterior = sum(w$low.posterior), n.not.joined = sum(!w$joined[if (w$closed[1]) seq_len(n) else seq_len(n - 1)]), label = lab, stringsAsFactors = FALSE))
  })
  tab = do.call(rbind, lapply(res, `[[`, 'row')); rownames(tab) = NULL
  ## room above the lanes for the arches (in lanes): more when many steps are joined by one
  arc = vapply(res, function(z) { v = z$g[!is.na(z$g$lane), ]; m = nrow(v); 1.1 + 0.25 * min(5, if (m > 1) max(0, sum(!.gt_walk_ref(v, seq_len(m - 1), 2:m)) - 1) else 0) }, 0)
  gts = lapply(rev(seq_len(nw)), function(k)
  {
    g = res[[k]]$g; r = tab[k, ]
    x = GenomicRanges::GRanges(g$chr, IRanges::IRanges(g$start, g$end), strand = g$strand)
    S4Vectors::mcols(x) = S4Vectors::DataFrame(step0 = g$step0, step1 = g$step1, lane = g$lane, joined = g$joined, closed = g$closed, end5 = g$end5, end3 = g$end3, homolog = g$homolog,
      fill = if (hom) unname(hcol[g$homolog]) else if (is.null(names(col))) rep_len(col, nw)[k] else unname(col[r$walk_id]),
      outline = if (hom) ifelse(g$homolog == 'unassigned', '#7F7F7F', '#4D4D4D') else '#4D4D4D', dashed = g$homolog %in% 'unassigned')
    gt = gTrack(x, name = r$label, height = lane.height * (r$n.lanes + 0.7 + arc[k]), ygap = ygap, ...)
    f = formatting(gt); f$walk.rows = TRUE; f$walk.group = r$group; f$walk.id = r$walk_id; f$walk.windows = .gt_win_key(win)
    f$walk.numbers = numbers; f$walk.arc = arc[k]; f$walk.col = connector.col; f$name.pos = name.pos
    formatting(gt) = f; gt
  })
  gt = if (nw > 1) do.call('c', gts) else gts[[1]]
  st = do.call(rbind, lapply(res, function(z) data.frame(group = z$g$group, walk_id = z$g$walk_id, piece = seq_len(nrow(z$g)), step.first = z$g$step0, step.last = z$g$step1,
                                                        z$g[, c('chr', 'start', 'end', 'strand', 'lane', 'homolog', 'phase_set')], stringsAsFactors = FALSE)))
  rownames(st) = NULL
  nc = sum(tab$closed); tot = sum(tab$n.steps)
  capt = paste0(s1(nw, 'walk'), ' (', nc, ' closed, ', nw - nc, ' open), ', s1(tot, 'step'), ', ', sum(tab$n.outside), ' outside the windows and not drawn, ', sum(tab$n.clipped),
                ' drawn in part. A place passed more than once is stacked. Dashed connectors leave the windows.',
                if (any(!d$joined)) paste0(' Dotted connectors have no junction in the graph (', sum(tab$n.not.joined), ').'),
                ' Closed means a closed path in the graph, nothing more.',
                if (merge.ref) paste0(' ', tot, ' steps are drawn as ', sum(tab$n.pieces), ' pieces: steps that follow each other along the reference are joined.'),
                if (hom) { ws = tapply(d$homolog, factor(d$homolog, names(.gt_homolog_cols)), length); ws[is.na(ws)] = 0
                  wt = table(factor(tab$homolog, c('A', 'B', 'mixed', 'unassigned')))
                  paste0(' Steps on homolog A: ', ws[['A']], ', B: ', ws[['B']], ', unassigned: ', ws[['unassigned']], ' (', sum(d$low.posterior), ' of these had a posterior below ', min.posterior,
                         ' or none). Walks A: ', wt[['A']], ', B: ', wt[['B']], ', mixed: ', wt[['mixed']], ', unassigned: ', wt[['unassigned']],
                         '. A in one phase set is not known to be the same chromosome copy as A in another.') })
  attr(gt, 'walks') = tab; attr(gt, 'steps') = st; attr(gt, 'caption') = capt; attr(gt, 'build') = build
  gt
}

## mark of an open walk end at (x, y); s = +1 / -1: the side that points away from the walk; h = segment height (user units)
.gt_walk_end = function(type, x, y, s, h, col, st)
{
  mm = .mm2x(1); lw = 0.8
  if (type == 'telomere')
    graphics::rect(x + s * 0.2 * mm, y - h / 2, x + s * 1.1 * mm, y + h / 2, col = 'black', border = NA)
  else if (type == 'loose')
  {
    graphics::segments(x, y, x + s * 0.8 * mm, y, col = col, lwd = lw, lend = 1)
    th = seq(0, 2 * pi, length.out = 25)
    graphics::polygon(x + s * 1.4 * mm + 0.6 * mm * cos(th), y + .mm2y(0.6) * sin(th), col = 'white', border = col, lwd = lw)
  }
  else if (type == 'cut')
  {
    graphics::segments(x, y, x + s * 0.9 * mm, y, col = col, lwd = lw, lend = 1)
    for (o in c(0.8, 1.5)) graphics::segments(x + (s * o - 0.35) * mm, y - .mm2y(0.9), x + (s * o + 0.35) * mm, y + .mm2y(0.9), col = col, lwd = lw, lend = 1)
  }
  else
    graphics::text(x + s * 0.4 * mm, y, '?', adj = c(if (s > 0) 0 else 1, 0.5), cex = .pt2cex(st$label.size), col = col)
}

## one piece: pentagon that points in the walking direction; no outline and no head on a side that goes on past the window edge
.gt_walk_seg = function(xl, xr, y, h, strand, cut.left, cut.right, fill, border, lty = 1, lwd = 0.5)
{
  f = strand == '+'; head = !(if (f) cut.right else cut.left)
  hd = if (head) min(.mm2x(1.1), 0.6 * (xr - xl)) else 0
  t = if (f) xr else xl; b = if (f) xl else xr; n = t - (if (f) hd else -hd)  ## tip, back, neck
  graphics::polygon(c(b, n, t, n, b), y + h / 2 * c(1, 1, 0, -1, -1), col = fill, border = NA)
  graphics::segments(b, y + h / 2 * c(1, -1), n, y + h / 2 * c(1, -1), col = border, lwd = lwd, lty = lty, lend = 1)
  if (head) graphics::segments(n, y + h / 2 * c(1, -1), t, y, col = border, lwd = lwd, lty = lty, lend = 1)
  if (!(if (f) cut.left else cut.right)) graphics::segments(b, y - h / 2, b, y + h / 2, col = border, lwd = lwd, lty = lty, lend = 1)
}

## one level per arch so that arches over the same place lie at different heights; short ones lowest
.gt_walk_levels = function(xa, xb, pad = 0)
{
  a = pmin(xa, xb) - pad; b = pmax(xa, xb) + pad; lev = rep(0L, length(a))
  for (q in order(b - a)) { l = 1L; while (any(lev == l & a < b[q] & b > a[q])) l = l + 1L; lev[q] = l }
  lev
}

## connector with rounded corners: sideways out of (x0, y0) by hook, up or down to y = apex, across, and back into (x1, y1); s0, s1 = the side
## (+1 right, -1 left) on which it leaves and enters
.gt_walk_arch = function(x0, y0, s0, x1, y1, s1, apex, hook, col, lwd, lty)
{
  if (s0 * (x1 - x0) > 0 && s1 * (x0 - x1) > 0) hook = min(hook, 0.4 * abs(x1 - x0)) ## ends that face each other: hooks do not cross
  px = c(x0, x0 + s0 * hook, x0 + s0 * hook, x1 + s1 * hook, x1 + s1 * hook, x1); py = c(y0, y0, apex, apex, y1, y1)
  ux = .mm2x(1); uy = .mm2y(1); t = seq(0, 1, length.out = 8); X = x0; Y = y0
  for (m in 2:5)
  {
    a = c(px[m - 1] - px[m], py[m - 1] - py[m]) / c(ux, uy); b = c(px[m + 1] - px[m], py[m + 1] - py[m]) / c(ux, uy) ## in mm
    la = sqrt(sum(a^2)); lb = sqrt(sum(b^2)); r = min(0.7, la / 2, lb / 2)
    if (r <= 0) next
    A = a / la * r; B = b / lb * r
    X = c(X, px[m] + ux * ((1 - t)^2 * A[1] + t^2 * B[1])); Y = c(Y, py[m] + uy * ((1 - t)^2 * A[2] + t^2 * B[2]))
  }
  graphics::lines(c(X, x1), c(Y, y1), col = col, lwd = lwd, lty = lty, lend = 1)
}

.gt_dark = function(col) sum(grDevices::col2rgb(col)[, 1] * c(0.299, 0.587, 0.114)) < 128

## called by plot.gTrack for tracks with formatting walk.rows = TRUE; returns the window segments (as draw.raster does)
draw.walk_rows = function(grl, y, windows, win.gap = NULL, walk.windows = NA, walk.numbers = TRUE, walk.arc = 1.1, walk.col = '#4D4D4D', xlim = c(0, 20000), ...)
{
  st = .gts()
  if (is.null(st)) stop('walk rows need a publication style: plot(gt, windows, style = pub_style())')
  if (is.null(win.gap)) win.gap = mean(GenomicRanges::width(windows)) * 0.2
  ws = gr.flatmap(GenomicRanges::GRanges(), windows, win.gap)$window.segs
  lim = range(c(ws$start, ws$end + 1))
  ws$start = affine.map(ws$start, lim, ylim = xlim); ws$end = affine.map(ws$end + 1, lim, ylim = xlim)
  win = .gt_win_df(windows)
  d = data.frame(chr = sub('^chr', '', as.character(GenomicRanges::seqnames(grl))), start = GenomicRanges::start(grl), end = GenomicRanges::end(grl),
                 strand = as.character(GenomicRanges::strand(grl)), as.data.frame(S4Vectors::mcols(grl)), stringsAsFactors = FALSE)
  p = .gt_walk_pieces(d, win); n = nrow(d); size = d$step1 - d$step0 + 1
  vis = sort(unique(p$i))
  if (!is.na(walk.windows) && walk.windows != .gt_win_key(win))
    stop('walk rows were made for other windows: the row labels would be wrong; call gt_walk_rows() with the windows of this plot')
  yr = if (is.list(y)) c(y$start[1], y$end[1]) else c(y[[1]], y[[2]])
  nl = max(1, d$lane, na.rm = TRUE); lh = diff(yr) / (nl + 0.7 + walk.arc); h = 0.8 * lh
  ylane = function(l) yr[1] + 0.7 * lh + (l - 0.5) * lh
  if (!nrow(p)) return(ws)
  sc = (ws$end - ws$start) / (win$end - win$start + 1)
  p$x0 = ws$start[p$window] + (p$start - win$start[p$window]) * sc[p$window]
  p$x1 = ws$start[p$window] + (p$end + 1 - win$start[p$window]) * sc[p$window]
  p$widened = p$x1 - p$x0 < .mm2x(0.5)
  if (any(p$widened)) { m = (p$x0 + p$x1)[p$widened] / 2; p$x0[p$widened] = m - .mm2x(0.25); p$x1[p$widened] = m + .mm2x(0.25) }
  p$y = ylane(d$lane[p$i])
  fw = p$strand == '+'
  a = p[!duplicated(p$i), ]; z = p[!duplicated(p$i, fromLast = TRUE), ]  ## first and last piece in view of each step
  af = a$strand == '+'
  E = data.frame(i = a$i, y = a$y, s = ifelse(af, 1, -1), xin = ifelse(af, a$x0, a$x1), xout = ifelse(af, z$x1, z$x0),
                 in.ok = !ifelse(af, a$cut.left, a$cut.right), out.ok = !ifelse(af, z$cut.right, z$cut.left))
  k = nrow(E); cexn = .pt2cex(st$label.size); th = graphics::strheight('0', cex = cexn); lw = 0.7
  ## connectors: from, to (rows of E), number of steps outside on the way, below = closing connector
  J = data.frame(f = seq_len(k - 1), t = seq_len(k)[-1], below = rep(FALSE, k - 1))
  J$skip = vapply(seq_len(k - 1), function(q) { g = seq_len(n); sum(size[g > E$i[q] & g < E$i[q + 1]]) }, 0)
  if (d$closed[1]) J = rbind(J, data.frame(f = k, t = 1, below = TRUE, skip = sum(size[seq_len(n) > E$i[k] | seq_len(n) < E$i[1]])))
  top = ylane(nl) + h / 2; bot = ylane(1) - h / 2; plab = NULL
  J$ref = vapply(seq_len(nrow(J)), function(q) !J$below[q] && J$skip[q] == 0 && E$out.ok[J$f[q]] && E$in.ok[J$t[q]] && .gt_walk_ref(d, E$i[J$f[q]], E$i[J$t[q]]), TRUE)
  J$joined = if (is.null(d$joined)) rep(TRUE, nrow(J)) else d$joined[E$i[J$f]]
  J$level = rep(0L, nrow(J)); o = which(!J$ref & !J$below)
  if (length(o)) J$level[o] = .gt_walk_levels(E$xout[J$f[o]], E$xin[J$t[o]], pad = .mm2x(2.5))
  nlev = max(1, J$level)
  for (q in seq_len(nrow(J)))
  {
    f = J$f[q]; t = J$t[q]; whole = J$skip[q] == 0 && E$out.ok[f] && E$in.ok[t]
    miss = whole && !J$joined[q] ## both ends in view, but no junction: dotted
    if (J$ref[q])
    {
      graphics::segments(E$xout[f], E$y[f], E$xin[t], E$y[t], col = walk.col, lwd = lw, lend = 1); next
    }
    apex = if (J$below[q]) bot - 0.4 * lh else top + (walk.arc - 0.2) * lh * J$level[q] / nlev
    .gt_walk_arch(E$xout[f], E$y[f], E$s[f], E$xin[t], E$y[t], -E$s[t], apex, hook = .mm2x(0.8 + 0.35 * max(0, J$level[q] - 1)), col = walk.col,
                  lwd = if (J$below[q]) 2 * lw else lw, lty = if (miss) '11' else if (whole) 1 else '43')
    if (J$skip[q] > 0) plab = rbind(plab, data.frame(x = (E$xout[f] + E$xin[t]) / 2, y = apex, lab = paste0('+', J$skip[q])))
  }
  if (!d$closed[1]) ## open walk whose first or last steps are outside: dashed stub
  {
    if (E$i[1] > 1) graphics::segments(E$xin[1], E$y[1], E$xin[1] - E$s[1] * .mm2x(2.5), E$y[1], col = walk.col, lwd = lw, lty = '43', lend = 1)
    if (E$i[k] < n) graphics::segments(E$xout[k], E$y[k], E$xout[k] + E$s[k] * .mm2x(2.5), E$y[k], col = walk.col, lwd = lw, lty = '43', lend = 1)
  }
  ## one step in several windows: dotted line between its pieces
  if (nrow(p) > 1) for (q in which(p$i[-1] == p$i[-nrow(p)]))
    graphics::segments(if (fw[q]) p$x1[q] else p$x0[q], p$y[q], if (fw[q]) p$x0[q + 1] else p$x1[q + 1], p$y[q], col = walk.col, lwd = lw, lty = 3, lend = 1)
  for (q in seq_len(nrow(p)))
    .gt_walk_seg(p$x0[q], p$x1[q], p$y[q], h, p$strand[q], p$cut.left[q], p$cut.right[q], d$fill[p$i[q]], d$outline[p$i[q]], lty = if (d$dashed[p$i[q]]) '22' else 1)
  if (!d$closed[1])
  {
    if (E$i[1] == 1 && E$in.ok[1]) .gt_walk_end(d$end5[1], E$xin[1], E$y[1], -E$s[1], h, walk.col, st)
    if (E$i[k] == n && E$out.ok[k]) .gt_walk_end(d$end3[1], E$xout[k], E$y[k], E$s[k], h, walk.col, st)
  }
  ## step numbers in the widest piece of a step, when they fit
  p$numbered = FALSE
  if (isTRUE(as.logical(walk.numbers)) && th <= 0.95 * h) for (i in vis)
  {
    q = which(p$i == i); q = q[which.max(p$x1[q] - p$x0[q])]; lab = if (size[i] == 1) d$step0[i] else paste0(d$step0[i], '-', d$step1[i])
    hd = min(.mm2x(1.1), 0.6 * (p$x1[q] - p$x0[q]))
    if (graphics::strwidth(lab, cex = cexn) + .mm2x(0.3) > p$x1[q] - p$x0[q] - hd) next
    graphics::text((p$x0[q] + p$x1[q] - E$s[match(i, E$i)] * hd * 0.6) / 2, p$y[q], lab, cex = cexn, adj = c(0.5, 0.5), col = if (.gt_dark(d$fill[i])) 'white' else 'black')
    p$numbered[q] = TRUE
  }
  if (!is.null(plab)) ## "+n" on dashed connectors; left out where two would overlap (the row label has the total)
  {
    w = graphics::strwidth(plab$lab, cex = cexn); keep = rep(TRUE, nrow(plab))
    for (q in seq_len(nrow(plab))[-1]) { o = which(keep[seq_len(q - 1)])
      keep[q] = !any(abs(plab$x[o] - plab$x[q]) < (w[o] + w[q]) / 2 + .mm2x(0.4) & abs(plab$y[o] - plab$y[q]) < 1.2 * th) }
    plab = plab[keep, ]; w = w[keep] / 2 + .mm2x(0.4)
    graphics::rect(plab$x - w, plab$y - 0.65 * th, plab$x + w, plab$y + 0.65 * th, col = 'white', border = NA)
    graphics::text(plab$x, plab$y, plab$lab, col = walk.col, cex = cexn, adj = c(0.5, 0.5))
  }
  attr(ws, 'walk.rows') = data.frame(step.first = d$step0[p$i], step.last = d$step1[p$i], window = p$window, lane = d$lane[p$i], strand = p$strand, x0 = p$x0, x1 = p$x1,
                                     y0 = p$y - h / 2, y1 = p$y + h / 2, widened = p$widened, numbered = p$numbered, stringsAsFactors = FALSE)
  ws
}

## walk rows of all tracks for the layout (NULL when there are none); rows = the per-track layout rows
.gt_walk_layout = function(rows)
  do.call(rbind, lapply(rows, function(r) { w = attr(r, 'walk.rows'); if (is.null(w)) NULL else cbind(track = r$track, w) }))

#' @name gt_walk_key
#' @title Key for walk rows
#' @description
#' Draws the key of \code{gt_walk_rows} in one line, on the current plot after plot.gTrack: direction, closing connector, dashed
#' connector, the marks of open ends, and the homolog colors.
#' @param x,y left end and middle of the key, in user coordinates (see the layout returned by plot.gTrack)
#' @param items which entries to draw
#' @param homolog.col named colors for A, B, unassigned
#' @param style pub_style() list of the plot, for the text size
#' @param col color of connectors and marks
#' @return x of the right end (invisibly)
#' @export
gt_walk_key = function(x, y, items = c('step', 'closed', 'outside', 'telomere', 'loose', 'cut', 'unknown'), homolog.col = NULL,
                       style = pub_style(), col = '#4D4D4D')
{
  hcol = .gt_homolog_cols; if (!is.null(homolog.col)) hcol[names(homolog.col)] = homolog.col
  txt = c(step = 'step, in walking direction', closed = 'closes the path', outside = 'leaves the windows', missing = 'no junction in the graph', telomere = 'telomere', loose = 'loose end',
          cut = 'cut', unknown = 'end unknown', A = 'homolog A', B = 'homolog B', unassigned = 'unassigned')
  if (!all(items %in% names(txt))) stop('items: choose from ', paste(names(txt), collapse = ', '))
  mm = .mm2x(1); h = .mm2y(2); cex = .pt2cex(style$label.size)
  for (k in items)
  {
    w = switch(k, step = 5, closed = 5, outside = 5, missing = 5, telomere = 1.2, loose = 2, cut = 2, unknown = 1.6, 3.5) * mm
    if (k == 'step') .gt_walk_seg(x, x + w, y, h, '+', FALSE, FALSE, '#CFCFCF', '#4D4D4D')
    else if (k == 'closed') .gt_walk_arch(x + mm, y + h / 3, -1, x + w - mm, y + h / 3, 1, y - h / 3, mm, col = col, lwd = 1.4, lty = 1)
    else if (k == 'outside') graphics::segments(x, y, x + w, y, col = col, lwd = 0.7, lty = '43', lend = 1)
    else if (k == 'missing') graphics::segments(x, y, x + w, y, col = col, lwd = 0.7, lty = '11', lend = 1)
    else if (k %in% names(hcol)) .gt_walk_seg(x, x + w, y, h, '+', FALSE, FALSE, hcol[[k]], if (k == 'unassigned') '#7F7F7F' else '#4D4D4D', lty = if (k == 'unassigned') '22' else 1)
    else .gt_walk_end(k, x, y, 1, h, col, style)
    graphics::text(x + w + mm, y, txt[[k]], adj = c(0, 0.5), cex = cex, xpd = NA)
    x = x + w + mm + graphics::strwidth(txt[[k]], cex = cex) + 3 * mm
  }
  invisible(x - 3 * mm)
}
