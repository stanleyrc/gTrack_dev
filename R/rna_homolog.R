## RNA by homolog (additive): the share of a gene's reads that come from homolog A, one track per group (cell, clone, sample),
## under the same x axis as the genome graph. gt_rna_homolog() builds the tracks from the rna_homolog table; plot.gTrack draws a
## track with formatting rna.homolog = TRUE through .draw_rna_homolog(). Nothing here runs for other tracks.
##
## Every gene of the table is shown in one of the states tested, low_power, not_testable (or not_listed, when the table has the gene
## for another group only). Genes that lie close together are moved apart, with a leader to their true position.

.RNA_COLS = c('group', 'gene', 'chr', 'start', 'end', 'status', 'reason', 'n_het', 'n_cells', 'reads_A', 'reads_B', 'reads_unassigned',
              'share_A', 'lo', 'hi', 'ci_method', 'dna_share_A', 'dna_lo', 'dna_hi', 'ref_bias_checked')
.RNA_REASONS = c(no_het_snp = 'no het SNP', no_reads = 'no reads', LOH = 'LOH', unphased = 'unphased', mapping_bias = 'mapping bias',
                 below_min_cells = 'too few cells')
.RNA_STATUS = c('tested', 'low_power', 'not_testable', 'not_listed')

## internal: read the table (path or data.frame) and check it against the format; problems stop, nothing is repaired
.rna_read = function(rna)
{
  build = NA_character_
  if (is.character(rna) && length(rna) == 1)
  {
    top = readLines(rna, n = 50); k = 0
    while (k < length(top) && grepl('^#', top[k + 1])) k = k + 1
    b = grep('build=', top[seq_len(k)], value = TRUE)
    if (length(b)) build = sub('.*build=\\s*(\\S+).*', '\\1', b[1])
    rna = utils::read.delim(rna, skip = k, na.strings = 'NA', quote = '', comment.char = '', stringsAsFactors = FALSE,
                            colClasses = c(group = 'character', gene = 'character', chr = 'character'))
  }
  if (!is.null(attr(rna, 'build'))) build = as.character(attr(rna, 'build'))
  d = as.data.frame(rna, stringsAsFactors = FALSE)
  if (length(miss <- setdiff(.RNA_COLS, names(d)))) stop('rna table: missing column(s) ', paste(miss, collapse = ', '))
  if (!nrow(d)) stop('rna table: no rows')
  d = d[, .RNA_COLS]
  for (k in c('group', 'gene', 'chr', 'status', 'reason', 'ci_method')) d[[k]] = as.character(d[[k]])
  for (k in setdiff(.RNA_COLS, c('group', 'gene', 'chr', 'status', 'reason', 'ci_method', 'ref_bias_checked')))
  {
    v = suppressWarnings(as.numeric(as.character(d[[k]])))
    if (any(is.na(v) & !is.na(d[[k]]))) stop('rna table: column ', k, ' is not numeric')
    d[[k]] = v
  }
  d$ref_bias_checked = as.logical(d$ref_bias_checked)
  id = paste(d$group, d$gene, sep = ' / ')
  chk = function(bad, what) if (any(bad %in% TRUE)) stop('rna table: ', what, ' (', paste(utils::head(id[bad %in% TRUE], 5), collapse = '; '), ')')
  chk(is.na(d$group) | is.na(d$gene) | is.na(d$chr) | is.na(d$start) | is.na(d$end), 'group, gene, chr, start and end must be given')
  chk(d$end < d$start, 'end is before start')
  chk(duplicated(d[, c('group', 'gene')]), 'more than one line for a group and gene')
  chk(!d$status %in% .RNA_STATUS[1:3], 'status must be tested, low_power or not_testable')
  chk(d$status != 'tested' & (is.na(d$reason) | !nzchar(d$reason)) , 'reason is needed unless status is tested')
  nt = d$status == 'not_testable'
  chk(!nt & is.na(d$share_A), 'share_A is needed for tested and low_power')
  chk(nt & !is.na(d$share_A), 'share_A must be NA for not_testable')
  chk(!nt & (is.na(d$reads_A) | is.na(d$reads_B) | is.na(d$n_cells)), 'reads_A, reads_B and n_cells are needed for tested and low_power')
  for (k in c('share_A', 'lo', 'hi', 'dna_share_A', 'dna_lo', 'dna_hi')) chk(d[[k]] < 0 | d[[k]] > 1, paste(k, 'must be between 0 and 1'))
  for (k in c('n_cells', 'reads_A', 'reads_B', 'reads_unassigned')) chk(d[[k]] < 0, paste(k, 'must not be negative'))
  chk(!nt & abs(d$share_A - d$reads_A / (d$reads_A + d$reads_B)) > 0.01, 'share_A is not reads_A / (reads_A + reads_B)')
  chk(is.na(d$lo) != is.na(d$hi) | is.na(d$dna_lo) != is.na(d$dna_hi), 'an interval needs both ends')
  chk(d$lo > d$hi | d$dna_lo > d$dna_hi, 'an interval has its lower end above its upper end')
  pos = unique(d[, c('gene', 'chr', 'start', 'end')])
  if (anyDuplicated(pos$gene)) stop('rna table: different positions for one gene (', paste(unique(pos$gene[duplicated(pos$gene)]), collapse = '; '), ')')
  attr(d, 'build') = build
  d
}

.rna_num = function(x) ifelse(is.na(x), 'n/a', format(x, big.mark = ',', trim = TRUE, scientific = FALSE))

## internal: the words of the gray box, one per line
.rna_box_lines = function(status, reason)
{
  if (status == 'not_listed') return(c('not', 'listed'))
  r = if (reason %in% names(.RNA_REASONS)) .RNA_REASONS[[reason]] else gsub('_', ' ', reason)
  c('not', 'testable:', if (r == 'too few cells') c('too few', 'cells') else if (r == 'no het SNP') c('no het', 'SNP') else strsplit(r, ' +')[[1]])
}

## internal: the count lines under a gene; NA = line not written (the gray box takes the place of cells and reads)
.rna_count_lines = function(d, mode)
{
  shown = d$status %in% c('tested', 'low_power')
  cells = .rna_num(d$n_cells); reads = .rna_num(d$reads_A + d$reads_B); un = .rna_num(d$reads_unassigned)
  if (mode == 'text') { cells = paste(cells, 'cells /'); reads = paste(reads, 'reads'); un = paste(un, 'unassigned') }
  cells[!shown] = NA; reads[!shown] = NA; un[d$status == 'not_listed'] = NA
  data.frame(cells = cells, reads = reads, unassigned = un, stringsAsFactors = FALSE)
}

## internal: centers of boxes of width w (with gap between them) closest to x (least squares), in order of x, inside lim.
## NULL when they do not fit.
.rna_spread = function(x, w, lim, gap = 0)
{
  n = length(x)
  if (!n) return(numeric(0))
  o = order(x); w = w[o]
  off = c(0, cumsum((w[-n] + w[-1]) / 2 + gap))[seq_len(n)]
  lo = lim[1] + w[1] / 2; hi = lim[2] - w[n] / 2 - off[n]
  if (hi < lo - 1e-9) return(NULL)
  y = pmin(pmax(stats::isoreg(x[o] - off)$yf, lo), hi) + off
  out = numeric(n); out[o] = y
  out
}

#' @name gt_rna_homolog
#' @title RNA read share by homolog, per gene, under the genome graph
#' @description
#' Builds one gTrack per group from the table rna_homolog.tsv. For each gene the track shows, on the genomic x axis of the plot:
#' the share of its assigned reads that come from homolog A as a point with its interval; the share expected from DNA copies as a
#' short bar (with its own interval as a light box, when given); a dashed line at 0.5; the number of cells, of assigned reads (A + B)
#' and of unassigned reads as text. An open point is a gene with low power. A gene that cannot be tested is a gray box with
#' "not testable" and the reason, never a blank. Unassigned reads are only counted, they are not part of the share.
#'
#' Genes that lie close together are moved apart, with a thin leader to the true position (a tick over the gene body). The marks stay
#' inside their window when they fit; else they are spread over the whole plot (\code{$spread} of the layout says "plot"), and only the leaders tie
#' them to the axis, so the window borders are left out below them. Columns are the same for all groups of one call.
#'
#' Homolog A of one phase set is not known to be the same chromosome copy as A of another set: do not compare the side
#' (above or below 0.5) between genes of different phase sets.
#'
#' The tracks draw the same way in the classic style (style = NULL), with the text sizes of \code{pub_style()}.
#' @param rna path of rna_homolog.tsv, or a data.frame with the same columns: group, gene, chr, start, end, status, reason, n_het,
#'   n_cells, reads_A, reads_B, reads_unassigned, share_A, lo, hi, ci_method, dna_share_A, dna_lo, dna_hi, ref_bias_checked. A table that
#'   breaks the format is an error.
#' @param groups groups to draw, top row first (default: all, in the order of the table). plot() draws the first track of a gTrack at the bottom,
#'   so the returned object holds the groups in reverse order: \code{plot(c(gt_rna_homolog(rna), graph), windows)} has the graph on top
#' @param name track names (default: the group names)
#' @param counts "text" ("182 cells / 2,310 reads" and "40 unassigned" under each gene), "table" (numbers only, with the row names cells, reads,
#'   unassigned at the left) or "auto" (text when it fits inside every window, else table)
#' @param key draw a key line above the genes of the top track
#' @param header "all": gene names and leaders in every track; "first": only in the top one (the columns line up below it)
#' @param col color of the RNA point and interval (default: homolog A)
#' @param col.dna color of the DNA bar
#' @param height,ygap track height (one value, or one per group) and gap, as in \code{gTrack()}. A row needs about 23 mm (3 mm more with the key); a warning says when it is less
#' @return gTrack with one track per group; combine it with others by c(). Attributes (dropped by c(), so read them first):
#'   "counts" = data.frame group x number of genes tested, low_power, not_testable, not_listed, and of the shown genes without
#'   interval, without DNA share, and without reference-bias check; "reasons" = number of genes per group and reason; "caption" = a sentence with these
#'   numbers; "build". \code{plot()} returns the marks as drawn in \code{$rna.homolog} of its layout: \code{$marks} (track, gene, status, true x, drawn x,
#'   share), \code{$counts} (per track: genes per status in the windows, and outside all windows) \code{$mode} and \code{$spread}. \code{gt_layout_y()} maps a share to its y.
#' @export
gt_rna_homolog = function(rna, groups = NULL, name = NULL, counts = c('auto', 'text', 'table'), key = TRUE, header = c('all', 'first'),
                          col = '#762A83', col.dna = 'grey25', height = 25, ygap = 4)
{
  counts = match.arg(counts); header = match.arg(header)
  d = .rna_read(rna); build = attr(d, 'build')
  if (is.null(groups)) groups = unique(d$group)
  if (length(miss <- setdiff(groups, d$group))) stop('group(s) not in the rna table: ', paste(miss, collapse = ', '))
  if (anyDuplicated(groups)) stop('groups must be unique')
  if (is.null(name)) name = groups
  if (length(name) != length(groups)) stop('name needs one value per group')
  d = d[d$group %in% groups, ]
  if (length(odd <- setdiff(d$reason[d$status != 'tested'], names(.RNA_REASONS))))
    warning('reason(s) not in the format, written as they are: ', paste(odd, collapse = ', '))
  ## a gene listed for some groups only is shown as "not listed" in the others
  pos = unique(d[, c('gene', 'chr', 'start', 'end')])
  full = merge(data.frame(group = groups, stringsAsFactors = FALSE), pos, by = NULL)
  new = full[!paste(full$group, full$gene, sep = '\001') %in% paste(d$group, d$gene, sep = '\001'), , drop = FALSE]
  if (nrow(new))
  {
    warning(nrow(new), ' group x gene line(s) are missing from the rna table and drawn as "not listed"')
    add = d[rep(NA_integer_, nrow(new)), ]; add[, names(new)] = new; add$status = 'not_listed'
    d = rbind(d, add)
  }
  d = d[order(match(d$group, groups), match(d$gene, pos$gene)), ]
  ## the widest text of each gene over all groups sets its column, so columns line up between tracks
  box = vapply(seq_len(nrow(d)), function(i) if (d$status[i] %in% c('not_testable', 'not_listed')) paste(.rna_box_lines(d$status[i], d$reason[i]), collapse = '\n') else '', '')
  slot = function(mode)
  {
    l = .rna_count_lines(d, mode)
    s = apply(cbind(as.matrix(l), box), 1, function(v) paste(v[!is.na(v) & nzchar(v)], collapse = '\n'))
    vapply(split(s, factor(d$gene, unique(d$gene))), paste, '', collapse = '\n')[d$gene]
  }
  d$slot.text = slot('text'); d$slot.table = slot('table')
  gr = GenomicRanges::GRanges(d$chr, IRanges::IRanges(d$start, d$end))
  S4Vectors::mcols(gr) = S4Vectors::DataFrame(d[, setdiff(names(d), c('chr', 'start', 'end'))], row.names = NULL)
  ## plot.gTrack puts the first track at the bottom: build in reverse, so the first group is the top row
  up = rev(seq_along(groups))
  out = gTrack(lapply(groups[up], function(g) gr[gr$group == g]), name = name[up], height = rep_len(height, length(groups))[up], ygap = ygap)
  first = up == 1
  f = formatting(out)
  f$rna.homolog = TRUE; f$rna.counts = counts; f$rna.key = isTRUE(key) & first; f$rna.header = header == 'all' | first
  f$rna.col = col; f$rna.col.dna = col.dna
  formatting(out) = f

  shown = d$status %in% c('tested', 'low_power'); fg = factor(d$group, groups)
  n = function(w) as.integer(table(fg[w]))
  ct = data.frame(group = groups, tested = n(d$status == 'tested'), low_power = n(d$status == 'low_power'),
                  not_testable = n(d$status == 'not_testable'), not_listed = n(d$status == 'not_listed'),
                  no_interval = n(shown & is.na(d$lo)), no_dna_share = n(shown & is.na(d$dna_share_A)),
                  ref_bias_unchecked = n(shown & !d$ref_bias_checked %in% TRUE), stringsAsFactors = FALSE)
  if (any(ct$ref_bias_unchecked > 0)) message('gt_rna_homolog: ', sum(ct$ref_bias_unchecked), ' shown share(s) without a reference-bias check; say so in the caption')
  k = d$status %in% c('low_power', 'not_testable')
  rs = as.data.frame(table(group = fg[k], status = d$status[k], reason = d$reason[k]), responseName = 'n', stringsAsFactors = FALSE)
  attr(out, 'counts') = ct
  attr(out, 'reasons') = rs[rs$n > 0, , drop = FALSE]
  ci = unique(d$ci_method[shown & !is.na(d$lo) & !is.na(d$ci_method)])
  attr(out, 'caption') = paste0(
    'Share of assigned RNA reads from homolog A (point, 95% interval', if (length(ci)) paste0(', ', paste(ci, collapse = ', ')), ') and share expected from DNA copies (bar). ',
    paste0(ct$group, ': ', ct$tested, ' genes tested, ', ct$low_power, ' low power (open), ', ct$not_testable, ' not testable',
           ifelse(ct$not_listed > 0, paste0(', ', ct$not_listed, ' not listed'), ''), collapse = '; '), '.',
    if (any(ct$no_interval > 0)) paste0(' ', sum(ct$no_interval), ' without interval.'),
    if (any(ct$no_dna_share > 0)) paste0(' ', sum(ct$no_dna_share), ' without DNA share.'),
    if (any(ct$ref_bias_unchecked > 0)) paste0(' ', sum(ct$ref_bias_unchecked), ' not checked for reference bias.'))
  attr(out, 'build') = build
  out
}

## internal: draw one RNA track; returns the window segments (as draw.grl does) with attributes gt.row (fields of the layout row),
## y.grid (tick positions, for the title offset) and rna (marks and counts)
.draw_rna_homolog = function(grl, y, windows, win.gap = NULL, rna.counts = 'auto', rna.key = FALSE, rna.header = TRUE,
                             rna.col = '#762A83', rna.col.dna = 'grey25', xlim = c(0, 20000), ...)
{
  st = .gts(); if (is.null(st)) st = pub_style(family = graphics::par('family'))
  row = if (is.list(y)) c(y$start[1], y$end[1]) else c(y[[1]], y[[2]])
  if (is.null(win.gap)) win.gap = mean(GenomicRanges::width(windows)) * 0.2
  ws = gr.flatmap(GenomicRanges::GRanges(), windows, win.gap)$window.segs
  winlim = range(c(ws$start, ws$end + 1))
  ws$start = affine.map(ws$start, winlim, ylim = xlim); ws$end = affine.map(ws$end + 1, winlim, ylim = xlim)
  mx = function(mm) .mm2x(1) * mm; my = function(mm) .mm2y(1) * mm ## linear, so one factor each
  cexl = .pt2cex(st$label.size); cexn = .pt2cex(st$fontsize); ptmm = 25.4 / 72
  lh = my(st$label.size * ptmm * 1.12); nh = my(st$fontsize * ptmm * 1.2)

  ## the window of each gene (largest overlap) and the visible part of its body
  d = as.data.frame(S4Vectors::mcols(grl), stringsAsFactors = FALSE)
  s = GenomicRanges::start(grl); e = GenomicRanges::end(grl)
  bare = function(z) sub('^chr', '', as.character(GenomicRanges::seqnames(z)))
  wc = bare(windows); w0 = GenomicRanges::start(windows); w1 = GenomicRanges::end(windows)
  ov = vapply(seq_along(windows), function(k) ifelse(bare(grl) == wc[k], pmin(e, w1[k]) - pmax(s, w0[k]) + 1, 0), numeric(length(grl)))
  ov = matrix(pmax(ov, 0), nrow = length(grl))
  d$window = if (length(grl)) max.col(ov, ties.method = 'first') else integer(0)
  inside = if (length(grl)) ov[cbind(seq_len(nrow(d)), d$window)] > 0 else logical(0)
  outside = d$gene[!inside]
  cnt = c(stats::setNames(lapply(.RNA_STATUS, function(z) sum(d$status[inside] == z)), .RNA_STATUS), list(outside = length(outside)))
  if (length(outside)) message('RNA by homolog: ', length(outside), ' gene(s) outside all windows, not drawn: ', paste(utils::head(outside, 10), collapse = ', '))
  s = s[inside]; e = e[inside]; d = d[inside, , drop = FALSE]
  k = d$window; g2x = function(p) ws$start[k] + (p - w0[k]) / (w1[k] - w0[k] + 1) * (ws$end[k] - ws$start[k])
  d$x0 = g2x(pmax(s, w0[k])); d$x1 = g2x(pmin(e, w1[k]) + 1); d$x.true = (d$x0 + d$x1) / 2

  ## columns: inside each window when they fit, else over the whole plot
  xr = c(min(ws$start), max(ws$end)); gap = mx(1); bar = mx(3.6)
  width.of = function(mode) if (!nrow(d)) numeric(0) else pmax(graphics::strwidth(d[[paste0('slot.', mode)]], cex = cexl) + mx(0.8), graphics::strwidth(d$gene, cex = cexn, font = 3), bar)
  by.window = function(w)
  {
    out = rep(NA_real_, nrow(d))
    for (z in unique(d$window)) { i = which(d$window == z); p = .rna_spread(d$x.true[i], w[i], c(ws$start[z], ws$end[z]), gap); if (is.null(p)) return(NULL); out[i] = p }
    out
  }
  modes = if (rna.counts == 'auto') c('text', 'table') else rna.counts
  xc = NULL; spread = 'window'
  for (mode in modes) { w = width.of(mode); if (!is.null(xc <- by.window(w))) break }
  if (is.null(xc))
  {
    spread = 'plot'; xc = .rna_spread(d$x.true, w, xr, gap)
    if (is.null(xc)) ## even spacing; the caller is told
    {
      warning('RNA by homolog: ', nrow(d), ' genes need ', ceiling((sum(w) + gap * (nrow(d) - 1)) / mx(1)), ' mm but the plot is ', floor(diff(xr) / mx(1)),
              ' mm wide; the texts overlap. Use a wider plot, fewer genes or a smaller window')
      sc = max(0, diff(xr) - w[which.min(d$x.true)] / 2 - w[which.max(d$x.true)] / 2)
      xc = xr[1] + w[which.min(d$x.true)] / 2 + sc * (rank(d$x.true, ties.method = 'first') - 1) / max(1, nrow(d) - 1)
    }
  }
  d$x = xc; d$w = w

  ## vertical layout, from the top: key, gene bodies, leaders, gene names, share panel, count lines
  top = row[2]
  if (isTRUE(as.logical(rna.key)))
  {
    has.di = any(!is.na(d$dna_lo) & d$status %in% .RNA_STATUS[1:2])
    items = c('RNA, share of homolog A (95% interval)', 'low power', if (has.di) 'DNA share of A (box: 95% interval)' else 'DNA share of A')
    iw = mx(4.6) + graphics::strwidth(items, cex = cexl) + mx(4)
    line = integer(3); cur = 0; ln = 0
    for (i in 1:3) { if (i > 1 && cur + iw[i] - mx(4) > diff(xr)) { ln = ln + 1; cur = 0 }; line[i] = ln; cur = cur + iw[i] }
    ix = xr[1] + stats::ave(iw, line, FUN = function(z) cumsum(z) - z); iy = top - lh / 2 - line * lh * 1.1
    px = ix + mx(1.8)
    graphics::segments(px[1], iy[1] - lh * 0.45, px[1], iy[1] + lh * 0.45, col = rna.col, lwd = 0.8, lend = 1)
    graphics::points(px[1:2], iy[1:2], pch = 21, col = rna.col, bg = c(rna.col, 'white'), cex = 4.2 / (0.75 * graphics::par('ps')), lwd = 0.8)
    if (has.di) graphics::rect(px[3] - bar / 2, iy[3] - lh * 0.3, px[3] + bar / 2, iy[3] + lh * 0.3, col = 'grey85', border = NA)
    graphics::segments(px[3] - bar / 2, iy[3], px[3] + bar / 2, iy[3], col = rna.col.dna, lwd = 1.6, lend = 1)
    graphics::text(ix + mx(4.6), iy, items, adj = c(0, 0.5), cex = cexl)
    top = top - (max(line) + 1) * lh * 1.1 - my(0.8)
  }
  if (isTRUE(as.logical(rna.header)))
  {
    yt = top - my(0.8); yn = yt - my(2.6)
    if (nrow(d))
    {
      hw = pmax((d$x1 - d$x0) / 2, mx(0.15)) ## a gene body is at least 0.3 mm wide
      graphics::rect(d$x.true - hw, yt, d$x.true + hw, top, col = 'grey30', border = NA)
      graphics::segments(d$x.true, yt, d$x, yn, col = 'grey55', lwd = 0.4)
      graphics::text(d$x, yn - my(0.3), d$gene, adj = c(0.5, 1), cex = cexn, font = 3)
    }
    y.name = yn; top = yn - my(0.3) - nh
  }
  lines.y = row[1] + (3:1) * lh ## top of the cells, reads, unassigned lines
  b1 = top - my(0.9); b0 = lines.y[1] + my(1.9) ## room for the lower half of the tick label at 0
  if (b1 - b0 < my(5.5))
  {
    warning('RNA by homolog: the row is ', round(diff(row) / my(1), 1), ' mm high, it needs ', ceiling((diff(row) - (b1 - b0)) / my(1) + 5.5), ' mm; raise height')
    if (b1 - b0 < my(1)) b1 = b0 + my(1)
  }
  sy = function(v) b0 + v * (b1 - b0)

  if (nrow(ws) > 1 && spread == 'window' && !is.na(st$sep.col)) ## window separators, as in the other tracks
    graphics::segments(ws$start[-1], row[1], ws$start[-1], if (isTRUE(as.logical(rna.header))) y.name else row[2], col = st$sep.col, lty = st$sep.lty, lwd = st$sep.lwd)
  pw = if (spread == 'window') ws else data.frame(start = xr[1], end = xr[2]) ## spread over the plot: below the leaders x is not genomic, so no window borders there
  graphics::segments(pw$start, sy(0.5), pw$end, sy(0.5), col = 'grey55', lty = 2, lwd = 0.5)
  grid = stats::setNames(sy(c(0, 0.5, 1)), c('0 (all B)', '0.5', '1 (all A)'))
  .pub_yaxis(st, grid, xr[1])
  graphics::segments(pw$start, rep(sy(c(0, 1)), each = nrow(pw)), pw$end, rep(sy(c(0, 1)), each = nrow(pw)), col = 'grey85', lwd = 0.4)
  sh = which(d$status %in% c('tested', 'low_power'))
  if (length(sh))
  {
    z = d[sh, ]
    graphics::rect(z$x - bar / 2, sy(z$dna_lo), z$x + bar / 2, sy(z$dna_hi), col = ifelse(is.na(z$dna_lo), NA, 'grey85'), border = NA)
    graphics::segments(z$x - bar / 2, sy(z$dna_share_A), z$x + bar / 2, sy(z$dna_share_A), col = rna.col.dna, lwd = 1.6, lend = 1)
    graphics::segments(z$x, sy(z$lo), z$x, sy(z$hi), col = rna.col, lwd = 0.8, lend = 1)
    graphics::segments(z$x - mx(0.5), sy(c(z$lo, z$hi)), z$x + mx(0.5), sy(c(z$lo, z$hi)), col = rna.col, lwd = 0.8, lend = 1)
    graphics::points(z$x, sy(z$share_A), pch = 21, col = rna.col, bg = ifelse(z$status == 'tested', rna.col, 'white'),
                     cex = 4.2 / (0.75 * graphics::par('ps')), lwd = 0.8)
  }
  cl = .rna_count_lines(d, mode)
  for (i in which(!d$status %in% c('tested', 'low_power')))
  {
    yb = lines.y[3] + my(0.3) ## the box also covers the cells and reads lines, which such a gene does not have
    graphics::rect(d$x[i] - d$w[i] / 2, yb, d$x[i] + d$w[i] / 2, b1, col = 'grey88', border = 'grey60', lwd = 0.4)
    tx = .rna_box_lines(d$status[i], d$reason[i])
    graphics::text(d$x[i], (yb + b1) / 2 + ((length(tx) + 1) / 2 - seq_along(tx)) * lh, tx, adj = c(0.5, 0.5), cex = cexl, col = 'grey15')
  }
  for (q in 1:3) { has = which(!is.na(cl[[q]])); if (length(has)) graphics::text(d$x[has], lines.y[q], cl[[q]][has], adj = c(0.5, 1), cex = cexl, col = if (q == 3) 'grey35' else 'black') }
  if (mode == 'table')
  {
    graphics::text(xr[1] - mx(st$tick.mm + st$ylab.gap.mm), lines.y, names(cl), adj = c(1, 1), cex = cexl, col = c('black', 'black', 'grey35'))
    grid = c(grid, unassigned = NA) ## a title at the left stays clear of the row names
  }
  ## the share scale as a linear map of the whole row, so that gt_layout_y(layout, track, share) is right
  attr(ws, 'gt.row') = list(type = 'rna', ydata0 = (row[1] - b0) / (b1 - b0), ydata1 = (row[2] - b0) / (b1 - b0))
  attr(ws, 'y.grid') = grid
  attr(ws, 'rna') = list(marks = data.frame(gene = d$gene, status = d$status, window = d$window, x.true = d$x.true, x = d$x, width = d$w,
                                           share_A = d$share_A, y = sy(d$share_A), stringsAsFactors = FALSE),
                         counts = data.frame(cnt), mode = mode, spread = spread, outside = outside)
  ws
}

## internal: add the RNA tracks' marks and counts to the layout of plot.gTrack (untouched when there is no such track)
.rna_layout = function(lay, rows)
{
  r = lapply(rows, attr, 'rna'); js = which(!vapply(r, is.null, TRUE))
  if (!length(js)) return(lay)
  tab = function(k) do.call(rbind, lapply(js, function(j) if (nrow(r[[j]][[k]])) cbind(track = j, r[[j]][[k]])))
  lay$rna.homolog = list(marks = tab('marks'), counts = tab('counts'),
                         mode = stats::setNames(vapply(js, function(j) r[[j]]$mode, ''), js), spread = stats::setNames(vapply(js, function(j) r[[j]]$spread, ''), js),
                         outside = stats::setNames(lapply(js, function(j) r[[j]]$outside), js))
  lay
}
