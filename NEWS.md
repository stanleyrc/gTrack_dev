gTrack 0.1.0.9000 (feature/pub-style)
----------------------------------------------------------

* `pub_style()` / `plot(gt, win, style = pub_style())` / `options(gTrack.style = pub_style())`: publication style
  (font family, absolute pt sizes, thin axes with outward ticks of fixed mm length, no grey background or y grid,
  one clean Mb x axis with the chromosome name, left-aligned track titles with optional `name.col`, edge labels
  coloured like their edge at the arc apex, margins in mm, multi-window plots without the empty space reserved per window).
* `gtrack_grob()`: render a gTrack plot as a vector grid grob (gridGraphics) for grid / patchwork layouts.
* `font.label` formatting field (eg 3 = italic gene names).
* `pub_style(win.widths = )`: fixed display share per window (data stay linear inside a window); `xaxis.chr.merge`: one chromosome label per run of windows.
* `pub_style(arc.style = "bell")`: one renderer for every junction in a multi-window plot: ALT edges are bells from both segment ends with height ~ log10(`edges$span`),
  kept inside the track; REF edges straight; edges to segments outside the windows are short arrows labelled `edges$dangle.label` in a row under the track;
  edge labels above the apex with a white halo, moved off other labels and arcs; walk paths on one line joined by bells.
* `pub_style(arc.strand = TRUE, arc.hook.mm = )`: strand-aware bells: each end leaves its breakend sideways towards the joined segment end (dup-like hooks outward, deletion-like arches between inner edges, inversions same side); walk-path bells likewise.
* `name.pos = "right"` formatting: track title right of the windows. `pub_window_layout()`: window positions (fraction of the plot width) for overlays / hit regions.
* `edges$type.override` ("U" / "S", NA = automatic): connector type per edge, so a junction between segments at different CN can be drawn as an arc
  ("U", shaped by `v.override` / `h.override`) instead of the automatic "S" step that gTrack picks whenever the two ends differ by more than the segment height.
* `pub_style(arc.style = "bell", arc.gap = "stub" | "arch")`: junctions whose ends are in different windows, as a flag at each breakend with the partner named
  ("to chr13:28.5") or as one arch with a level top above the segments; `gt_gap_junctions(layout)` lists them. Default "arc" draws as before.
* `pub_style(seg.min.mm = )`: minimum drawn width of copy number segments; counts of widened segments in `layout$seg.min`.
* `gt_merge_segments()` / `gt_merge_info()`: display copy of a track with neighboring segments of similar copy number drawn as one; counts, piece table and caption rule returned.
* `gt_walk_rows(walks, windows)`: one row per walk through a genome graph, under the graph on the same x axis: direction, connectors in walking order, stacked repeats, marked open ends, steps outside the windows counted in the row label; `gt_walk_key()` draws the key.
* Without a style gTrack draws exactly as before.

gTrack 0.1.0 2016-3-18
----------------------------------------------------------

* Initial stable release to Github
* Arc lane: `arc.lane.label` and `arc.lane.shade` name the lane and give it a light background; `arc.min.mm` draws junctions narrower than this on the page as a tick of fixed height (`arc.tick.mm`), counted in `layout$arc.lane$tracks$short`; `label.clear.sep` keeps junction labels off window separators; `dangle.label.pos = "tip"` writes the partner beside the arrow. All off by default.
* `pub_style(loose.combine.mm = )`: loose ends of one row at the same height that lie close together on the page are one mark labeled with the copies of each ("1+1"); `loose.pad.mm`: distance of the number from the window edge. Off by default.
