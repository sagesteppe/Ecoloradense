## Workflow schematic: which data sources feed which modelling iteration.
## Boxes + arrows only. Solid arrow = data train the model; dashed = evaluation only.
## Sample sizes to be added to the box labels later (edit `lab`).

library(ggplot2)
library(dplyr)
library(tibble)

## ---- layout constants ----------------------------------------------------
iter_x <- c(i0 = 3.5, i1 = 6.5, i1a = 9.5, i2 = 12.5)
iter_y <- 0;  iter_h <- 1.6; iter_w <- 2.4
top_y  <- 3.2                       # public-records chain row
bw     <- 2.6; bh <- 1.1            # source box size

## ---- boxes ----------------------------------------------------------------
boxes <- tribble(
  ~id,     ~x,    ~y,     ~w,     ~h,      ~kind,    ~lab,
  'pr',    0,     top_y,  bw,     1.5,     'public', 'Public Records\n(iNaturalist,\nherbaria)\n110 presences',
  'c1',    4.8,   top_y,  bw,     1.3,     'public', 'Public Records\n(Cleaning 1, 2024)\n88 presences',
  'c2',    7.8,   top_y,  bw,     1.3,     'public', 'Public Records\n(Cleaning 2, 2026)\n79 presences',
  'upd',   10.8,  top_y,  bw,     1.3,     'public', 'Public Records\n(2026 Update)\n112 presences',
  'sv',    4.8,   -2.35,  bw,     1.7,     'survey', 'Survey (2024)\n265 presences\n326 field absences\n66 computer absences',
  'gt',    7.8,   -2.35,  bw,     1.7,     'gt',     'Ground-Truth (2026)\n109 presences\n86 field absences\n46 computer absences',
  'i0',    iter_x[['i0']],  iter_y, iter_w, iter_h, 'iter', 'Iteration 0\nENM\n110 presences\n0 field absences',
  'i1',    iter_x[['i1']],  iter_y, iter_w, iter_h, 'iter', 'Iteration 1\nENM, Density\n353 presences\n326 field absences',
  'i1a',   iter_x[['i1a']], iter_y, iter_w, iter_h, 'iter', 'Iteration 1a\nENM, Density\n353 presences\n326 field absences',
  'i2',    iter_x[['i2']],  iter_y, iter_w, iter_h, 'iter', 'Iteration 2\nENM, Density\n486 presences\n412 field absences'
) |>
  mutate(xmin = x - w/2, xmax = x + w/2, ymin = y - h/2, ymax = y + h/2)

b <- \(id) filter(boxes, .data$id == !!id)

## ---- routes (elbow arrows) -----------------------------------------------
## From above: down from source bottom to `bus`, across to target x, down to iteration top.
from_top <- function(src, targets, bus, dx, eval = character(), tag = src) {
  s <- b(src)
  purrr::map_dfr(targets, \(t) {
    tx <- b(t)$x + dx; ty <- b(t)$ymax
    tibble(route = paste(tag, t), eval = t %in% eval,
           x = c(s$x, s$x, tx, tx), y = c(s$ymin, bus, bus, ty))
  })
}
## From below: out of source right edge to target x, up to iteration bottom.
from_bot <- function(src, targets, dx, eval = character(), tag = src, dy = 0) {
  s <- b(src)
  purrr::map_dfr(targets, \(t) {
    tx <- b(t)$x + dx; ty <- b(t)$ymin
    tibble(route = paste(tag, t), eval = t %in% eval,
           x = c(s$xmax, tx, tx), y = c(s$y + dy, s$y + dy, ty))
  })
}

## From source top: up to `bus`, across to target x, up to iteration bottom.
from_up <- function(src, targets, bus, x0, dx = 0, tag = src) {
  s <- b(src)
  purrr::map_dfr(targets, \(t) {
    tx <- b(t)$x + dx; ty <- b(t)$ymin
    tibble(route = paste(tag, t), eval = FALSE,
           x = c(x0, x0, tx, tx), y = c(s$ymax, bus, bus, ty))
  })
}

routes <- bind_rows(
  from_top('pr',  'i0',                 bus = 1.6,  dx = 0),
  from_top('c1',  c('i1', 'i1a'),       bus = 1.45, dx = -0.25),
  from_top('upd', 'i2',                 bus = 1.85, dx = -0.25),
  from_up('sv',   c('i1', 'i1a', 'i2'), bus = -1.25, x0 = b('sv')$x + 0.7),
  from_bot('gt',  'i1a',                            dx =  0.25, eval = 'i1a', dy =  0.2),
  from_bot('gt',  'i2',                             dx =  0.25, dy = -0.2, tag = 'gt2')
)

## solid stub (last 0.02 units of a path) so arrowheads on dotted/dashed paths stay crisp
heads <- function(d) {
  d |> group_by(route) |> slice_tail(n = 2) |>
    mutate(x = c(x[1] + 0.02 * sign(x[2] - x[1]) * (x[2] != x[1]) * -1 + 0, x[2]),
           y = c(y[2] - 0.02 * sign(y[2] - y[1]), y[2])) |> ungroup()
}

## ---- guidance arrows (fine dots): earlier data/model guided where the next survey sampled
guide <- bind_rows(
  tibble(route = 'pr-sv', x = c(-0.6, -0.6, b('sv')$x - 0.8, b('sv')$x - 0.8),
         y = c(b('pr')$ymin, -1.1, -1.1, b('sv')$ymax)),
  tibble(route = 'i1-gt', x = rep(b('gt')$x - 0.4, 2), y = c(b('i1')$ymin, b('gt')$ymax))
)

## ---- thread: public records chain ----------------------------------------
thread <- tribble(
  ~x,                 ~xend,             ~y,
  b('pr')$xmax,       b('c1')$xmin,      top_y,
  b('c1')$xmax,       b('c2')$xmin,      top_y,
  b('c2')$xmax,       b('upd')$xmin,     top_y
)

## split labels: name lines (regular) vs record-count lines (smaller, italic)
lh_n <- 0.30; lh_c <- 0.27           # approx line heights in data units
lab_parts <- boxes |>
  rowwise() |>
  mutate(lines = list(strsplit(lab, '\n')[[1]]),
         is_cnt = list(grepl('^[0-9]', lines)),
         nn = sum(!is_cnt), nc = sum(is_cnt),
         tot = nn * lh_n + nc * lh_c,
         top = y + tot / 2,
         txt_n = paste(lines[!is_cnt], collapse = '\n'),
         txt_c = paste(lines[is_cnt],  collapse = '\n'),
         y_n = top - nn * lh_n / 2,
         y_c = top - nn * lh_n - nc * lh_c / 2) |>
  ungroup()
lab_names  <- transmute(lab_parts, x, y = y_n, txt = txt_n)
lab_counts <- lab_parts |> filter(nc > 0) |> transmute(x, y = y_c, txt = txt_c)

## rounded-corner box outline as polygon vertices (chamfer = TRUE gives cut corners instead)
rrect <- function(xmin, xmax, ymin, ymax, r = 0.22, n = 8, chamfer = FALSE, id = 1) {
  k <- if (chamfer) 1 else n
  th <- seq(0, pi / 2, length.out = k + 1)
  corner <- function(cx, cy, a0) tibble(x = cx + r * cos(th + a0), y = cy + r * sin(th + a0))
  bind_rows(corner(xmax - r, ymax - r, 0), corner(xmin + r, ymax - r, pi / 2),
            corner(xmin + r, ymin + r, pi), corner(xmax - r, ymin + r, 3 * pi / 2)) |>
    mutate(id = id)
}
iter_poly <- boxes |> filter(kind == 'iter') |>
  rowwise() |> reframe(rrect(xmin, xmax, ymin, ymax, id = id))

season_cols <- c(`2024` = '#BA2D0B', `2026` = '#143109')
fills <- c(public = '#cdc1c5', survey = '#d3dadb', gt = '#d3dadb', iter = '#ECECEC')

leg_y   <- c(-1.85, -2.18, -2.51, -2.84)
leg_lab <- c('Modelling', 'Evaluation Only', 'Guided Sampling', 'Field Season')
leg_lines <- tibble(y = leg_y[1:3], lt = c('FALSE', 'TRUE', 'dot'))

p <- ggplot() +
  geom_path(data = routes, aes(x, y, group = route, linetype = eval),
            colour = 'grey25', linewidth = 0.55) +
  geom_path(data = heads(routes), aes(x, y, group = route),
            colour = 'grey25', linewidth = 0.55,
            arrow = arrow(length = unit(2.4, 'mm'), type = 'closed')) +
  geom_path(data = guide, aes(x, y, group = route), colour = 'grey25', linewidth = 0.45,
            linetype = '11') +
  geom_path(data = heads(guide), aes(x, y, group = route), colour = 'grey25', linewidth = 0.45,
            arrow = arrow(length = unit(2.4, 'mm'), type = 'closed')) +
  geom_segment(data = thread, aes(x = x, xend = xend, y = y, yend = y),
               linewidth = 0.9, colour = '#12355B',
               arrow = arrow(length = unit(3, 'mm'), type = 'closed')) +
  geom_polygon(data = iter_poly, aes(x, y, group = id), fill = fills[['iter']],
               colour = 'black', linewidth = 0.5) +
  geom_rect(data = filter(boxes, kind != 'iter'), aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = kind),
            colour = 'black', linewidth = 0.5) +
  ## season links: matching heavy outline on cleaning + fieldwork of the same vintage
  geom_rect(data = filter(boxes, id %in% c('c1', 'sv')), aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = NA, colour = season_cols[['2024']], linewidth = 1.6) +
  geom_rect(data = filter(boxes, id %in% c('c2', 'gt')), aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = NA, colour = season_cols[['2026']], linewidth = 1.6) +
  geom_text(data = lab_names, aes(x = x, y = y, label = txt), size = 3.3, lineheight = 0.95) +
  geom_text(data = lab_counts, aes(x = x, y = y, label = txt), size = 2.8, lineheight = 0.95,
            fontface = 'italic') +
  ## legend: faint container, lower left
  geom_rect(data = tibble(xmin = -1.35, xmax = 1.875, ymin = b('gt')$ymin, ymax = -1.3),
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = 'grey97', colour = 'grey80', linewidth = 0.4) +
  geom_segment(data = leg_lines, aes(x = -1.1, xend = -0.45, y = y, yend = y, linetype = lt),
               colour = 'grey25', linewidth = 0.55) +
  geom_rect(data = tibble(xmin = c(-1.1, -0.75), xmax = c(-0.8, -0.45)),
            aes(xmin = xmin, xmax = xmax, ymin = leg_y[4] - 0.14, ymax = leg_y[4] + 0.14),
            fill = NA, colour = unname(season_cols), linewidth = 0.9) +
  geom_text(data = tibble(y = leg_y, label = leg_lab), aes(x = -0.2, y = y, label = label),
            hjust = 0, size = 2.9) +
  scale_fill_manual(values = fills, guide = 'none') +
  scale_linetype_manual(values = c(`FALSE` = 'solid', `TRUE` = '42', dot = '11'), guide = 'none') +
  coord_equal(xlim = c(-1.5, 13.9), ylim = c(-3.45, 4.1), expand = FALSE) +
  theme_void() +
  theme(plot.margin = margin(6, 6, 6, 6))

#setwd('~/Documents/Ecoloradense/scripts/Figures')

if (sys.nframe() == 0) {
  out <- '../Manuscript/figures/fig_workflow_data_models.png'
  ggsave(out, p, width = 9, height = 4.8, dpi = 200, bg = 'white')
  message('wrote ', out)
}