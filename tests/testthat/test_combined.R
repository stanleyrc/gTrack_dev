context("features used together")
library(gUtils)

test_that("listed junctions are drawn after the faded ones in the arc lane", {
  ed = data.frame(from = 1:3, to = 2:4, not.flat = TRUE, lwd = 1, col = c("red", "grey", "grey"), cn = c(1, 100, 50), focus = c(TRUE, FALSE, FALSE),
                  dangle = FALSE, x.pos.from = 0, x.pos.to = 1, y.pos.from = 0, y.pos.to = 0, dir.from = "+", dir.to = "-", stringsAsFactors = FALSE)
  ed2 = ed; ed2$focus = NULL
  f = gTrack:::.gt_lane_edges; ln = list(track = 1, pt = c(0.2, 2), scale = "sqrt", cn.max = 100, y0 = NULL)
  ed$cn[1] = 200 ## widest: would be drawn first without the focus rule
  expect_equal(f(pub_style(arc.style = "bell"), ed, c(0, 1), ln)$edges$col, c("grey", "grey", "red"))
  expect_equal(f(pub_style(arc.style = "bell"), ed2, c(0, 1), ln)$edges$cn, c(100, 50, 1))
})
