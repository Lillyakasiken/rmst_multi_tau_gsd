################################################################################
# Combined plotting script for the simulation studies and the case study
#
# Layout: each block defines its plot function(s), loads its result(s), and
# writes its plot(s) to res/. Blocks are independent.
################################################################################
rm(list = ls())

library(tidyverse)
library(patchwork)
library(cowplot) # plot_grid assembly for the two-scenario figures

################################################################################
# Greyscale house style: no colour anywhere. Series are distinguished by point
# SHAPE (shown in the legend); simulated vs theoretical by LINE TYPE.
################################################################################
shape_pal <- c(16, 17, 15, 3, 8, 4, 0, 2)
ref_line_col <- "grey40"
# Simulated / estimated: grey solid.  Calculated: black dashed.
# Wording follows the manuscript: "calculated" (not theoretical/analytic),
# "truncation time", "diminishing-/delayed-effect family".
type_cols <- c("Simulated" = "grey55", "Calculated" = "black")
type_cols_est <- c("Estimated (mean)" = "grey55", "Calculated" = "black")

# Labels "prefix value" as a factor in numeric order (no zero padding needed).
num_factor <- function(prefix, x) {
  lv <- sort(unique(x))
  factor(paste0(prefix, x), levels = paste0(prefix, lv))
}
# Same, as plotmath strings for label_parsed, e.g. pm_factor("t[1]", 4) is
# "t[1] == 4".
pm_factor <- function(lhs, x) num_factor(paste0(lhs, " == "), x)
# Simulated before Calculated, so the dashed calculated line is drawn on top
# and is listed second in the legend.
sim_calc <- function(x) factor(x, levels = c("Simulated", "Calculated"))
# Base font size of every panel (theme_minimal default: 11, too small once
# the panels are tiled into one figure). Every figure is at most 11 in wide
# with at most two panel columns, so 15 pt stays legible at A4 text width.
base_font <- 15
fig_width <- 11
# Point size of the plotted series.
pt_size <- 2.2
# Bold figure title of a single-ggplot figure, the size of fig_title().
# (plotmath titles ignore fontface: wrap them in bold() as well.)
title_bold <- theme(plot.title = element_text(face = "bold", size = rel(1.2),
                                              colour = "black"))
# Bottom legend of a single-ggplot figure, starting at the plot's left edge.
legend_left <- theme(legend.justification = "left", legend.location = "plot")
# Legend titles say what each guide is coded by, e.g. "Type (line):".
type_lab <- "Type (line):"

# Journal rule: line types and symbols are explained in the figure (legend or
# a label next to the line), never only in the caption. The dotted nominal-
# level line is therefore one more level of the "Type (line)" scale, so it
# gets a legend key next to Simulated and Calculated. Other reference lines
# (80% power, N = 700, change point t1, ...) carry a text label in the panel.
alpha_lab <- "Nominal α = 0.025"
ref_levels <- function(lab = alpha_lab) c("Simulated", "Calculated", lab)
# Line-type and colour scales of Simulated / Calculated / reference line.
type_scales <- function(lab = alpha_lab) {
  lv <- ref_levels(lab)
  list(
    scale_linetype_manual(values = setNames(c(1, 2, 3), lv), breaks = lv),
    scale_color_manual(values = setNames(c(type_cols, ref_line_col), lv),
                       breaks = lv)
  )
}
# The reference line itself; data may carry a panel column and its own yint
# (e.g. alpha = 0.025 or 0.05 by column). colour = FALSE maps the line type
# only, for figures whose colour scale codes something else.
alpha_hline <- function(data = data.frame(yint = 0.025), lab = alpha_lab,
                        colour = TRUE) {
  data$type <- factor(lab, levels = ref_levels(lab))
  if (colour) {
    geom_hline(data = data, aes(yintercept = yint, linetype = type, color = type),
               inherit.aes = FALSE)
  } else {
    geom_hline(data = data, aes(yintercept = yint, linetype = type),
               color = ref_line_col, inherit.aes = FALSE)
  }
}
# Grey text label written along a reference line (size in mm, as geom_text).
ref_text_size <- 4.5

# Every manuscript figure is written three times: PNG (for the working draft
# and Overleaf), EPS (vector; cairo, so Unicode and plotmath glyphs are
# embedded) and TIFF (600 dpi, LZW) for the journal. No manuscript figure uses
# transparency, so the EPS has no rasterised parts.
save_fig <- function(file, plot, width, height, dpi = 300) {
  stem <- sub("\\.png$", "", file)
  ggsave(paste0(stem, ".png"), plot, width = width, height = height,
         dpi = dpi, bg = "white")
  ggsave(paste0(stem, ".eps"), plot, width = width, height = height,
         device = grDevices::cairo_ps, fallback_resolution = 600, bg = "white")
  ggsave(paste0(stem, ".tiff"), plot, width = width, height = height,
         dpi = 600, device = "tiff", compression = "lzw",
         bg = "white")
}
# House theme: panel titles, facet strips and legend text at the base size
# (theme_minimal shrinks strips and legend text to 0.8x). Panel titles are
# grey, so in stacked panels they are not read as the x title of the panel
# above (single-panel figures restore a black title via title_bold). Facet
# strips look the same as panel titles: grey and left-aligned.
theme_house <- function() {
  theme_minimal(base_size = base_font) +
    theme(
      plot.title = element_text(size = rel(1), colour = "grey40"),
      strip.text = element_text(size = rel(1), colour = "grey40", hjust = 0),
      legend.text = element_text(size = rel(1)),
      legend.title = element_text(size = rel(1))
    )
}

# Shared axes: a panel stacked above another with the same x axis drops its
# x tick labels, and a panel beside another with the same y axis drops its
# y tick labels; only the outer panels of the block carry the numbers.
no_x_text <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
no_y_text <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

################################################################################
# The Dunnett and GSD blocks show BOTH scenario families in one
# figure, assembled with cowplot::plot_grid: an overall title, one NUMBERED
# sub-grid per scenario ("1." diminishing, "2." delayed) carrying its own
# subtitle, and a single shared legend at the bottom. Each sub-grid has its own
# x label -- HR1 in sub-grid 1, HR2 in sub-grid 2 -- so no panel needs to spell
# out which hazard ratio it varies.
################################################################################
scen_levels <- c("S1_hr1_varies", "S2_hr2_varies")

# plotmath, not Unicode subscripts (\u03BB\u2081), which render too small to read.
# idx = NULL drops the "1." / "2." numbering.
scen_row_title <- function(idx, scen, suffix = "") {
  num <- if (is.null(idx)) "" else paste0(idx, ". ")
  if (scen == "S1_hr1_varies") {
    bquote(bold(.(paste0(num, "Diminishing-effect family (")) * HR[2] *
      " = 1)" * .(suffix)))
  } else {
    bquote(bold(.(paste0(num, "Delayed-effect family (")) * HR[1] *
      " = 1)" * .(suffix)))
  }
}

# Hypothesis panel titles of the group sequential figures (Studies 3-5).
hyp_title <- function(hyp, tau) {
  switch(hyp,
    H01 = bquote(H["01"] * " (primary, " * tau[1] == .(tau) * ")"),
    H02_A = bquote(H["02"] * ", strategy A (secondary, " * tau[2] == .(tau) * ")"),
    H02_B = bquote(H["02"] * ", strategy B (secondary, " * tau[2] == .(tau) * ")")
  )
}

# The HR that varies is HR1 in scenario 1 and HR2 in scenario 2.
scen_xlab <- function(scen) {
  if (scen == "S1_hr1_varies") expression(HR[1]) else expression(HR[2])
}

# Bold left-aligned band heading one scenario's sub-grid.
scen_header <- function(idx, scen, suffix = "", size = 16) {
  cowplot::ggdraw() +
    cowplot::draw_label(
      scen_row_title(idx, scen, suffix),
      size = size,
      x = 0.005,
      hjust = 0
    )
}

# Overall title band.
fig_title <- function(txt, size = 20) {
  cowplot::ggdraw() +
    cowplot::draw_label(txt, fontface = "bold", size = size, x = 0.005, hjust = 0)
}

# ggplot centres each key glyph in a key box that is wide enough for the
# dashed line type, which parks the glyph far from its OWN label while the
# next entry's glyph sits right after that label -- so the eye pairs the
# wrong glyph and text. Shrink the key box until the glyph hugs its label,
# then put the space back BETWEEN entries instead.
legend_tight <- theme(
  legend.key.width = unit(2, "lines"),
  legend.key.spacing.x = unit(22, "pt"),
  legend.text = element_text(margin = margin(l = 1, r = 0)),
  legend.title = element_text(margin = margin(r = 4))
)

# Legend key of a point-shape series: the point drawn on a line segment, so
# each shape names a curve. The segment is drawn only where the guide sets a
# linetype (shape guides, via shape_key); elsewhere it is blank.
draw_key_pointpath <- function(data, params, size) {
  grid::grobTree(
    draw_key_path(data, params, size),
    draw_key_point(data, params, size)
  )
}
# override.aes of the shape guides: black point on a neutral black line
shape_key <- list(color = "black", linetype = 1, linewidth = 0.5)

# Legend of a donor plot built on the FULL data, so it lists every level that
# occurs in either scenario (the tau pair and the t1 grid differ between them).
# Each guide gets its own row, so the legend fits the 11 in figure width.
shared_legend <- function(p) {
  cowplot::get_legend(
    p +
      theme(
        legend.position = "bottom",
        legend.box = "vertical",
        legend.box.just = "left",
        legend.spacing.y = unit(2, "pt")
      ) +
      legend_tight
  )
}

# Legend of one plot as a single horizontal row (for legend_grid).
# (extra: theme applied last, e.g. a tighter key spacing)
one_guide <- function(p, extra = NULL) {
  cowplot::get_legend(p + theme(legend.position = "bottom") + legend_tight + extra)
}

# Left edge of every legend, as a fraction of the figure width: legends start
# at the left of the figure, not centred under it.
legend_x0 <- 0.01

# Lay legend grobs out on a grid: rows is a list of rows, each a list of
# grobs; every column is as wide as its widest grob, columns gap inches apart,
# each grob left-aligned in its cell. The grid starts at the figure's left
# edge (fig_w: figure width in inches).
legend_grid <- function(rows, gap = 0.4, fig_w = fig_width) {
  w_in <- function(l) grid::convertWidth(sum(l$widths), "in", valueOnly = TRUE)
  h_in <- function(l) grid::convertHeight(sum(l$heights), "in", valueOnly = TRUE)
  nc <- max(lengths(rows))
  col_w <- sapply(seq_len(nc), function(j) {
    max(sapply(rows, function(r) if (j <= length(r)) w_in(r[[j]]) else 0))
  })
  row_h <- sapply(rows, function(r) max(sapply(r, h_in)))
  widths <- as.vector(rbind(col_w, gap))[-2 * nc]
  g <- gtable::gtable(widths = unit(widths, "in"), heights = unit(row_h, "in"))
  for (i in seq_along(rows)) {
    for (j in seq_along(rows[[i]])) {
      l <- rows[[i]][[j]]
      cell <- gtable::gtable(widths = unit(c(w_in(l), 1), c("in", "null")),
                             heights = unit(1, "null"))
      cell <- gtable::gtable_add_grob(cell, l, t = 1, l = 1)
      g <- gtable::gtable_add_grob(g, cell, t = i, l = 2 * j - 1)
    }
  }
  cowplot::ggdraw() +
    cowplot::draw_grob(g, x = legend_x0, y = 0,
                       width = sum(widths) / fig_w, height = 1)
}

# Legend of one plot, every guide on its own row, at the figure's left edge.
left_legend <- function(p) legend_grid(list(list(shared_legend(p))))

# Stack legend grobs in rows with their left edges aligned at the figure's
# left edge (fig_w: figure width in inches).
stack_legends <- function(legs, fig_w = fig_width, rel_heights = NULL) {
  n <- length(legs)
  if (is.null(rel_heights)) rel_heights <- rep(1, n)
  h <- rel_heights / sum(rel_heights)
  top <- 1 - c(0, cumsum(h)[-n])
  w <- sapply(legs, function(l) grid::convertWidth(sum(l$widths), "in", valueOnly = TRUE))
  x0 <- legend_x0
  out <- cowplot::ggdraw()
  for (i in seq_len(n)) {
    out <- out + cowplot::draw_grob(legs[[i]], x = x0, y = top[i] - h[i],
                                    width = w[i] / fig_w, height = h[i])
  }
  out
}

# Heading of one scenario column, with an optional second line.
scen_col_header <- function(idx, scen, line2 = NULL, size = 16) {
  g <- cowplot::ggdraw() +
    cowplot::draw_label(scen_row_title(idx, scen), size = size, x = 0.01,
                        hjust = 0, y = if (is.null(line2)) 0.5 else 0.72)
  if (!is.null(line2)) {
    g <- g + cowplot::draw_label(line2, size = size, x = 0.01, hjust = 0,
                                 y = 0.25)
  }
  g
}

# Shared axis titles: when several panels have the same axis title, the
# panels drop it and the figure shows it once, at the left (y) or at the
# bottom (x) of the panel block, at the panels' axis-title size.
axis_strip_w <- 0.03 # width of the shared y-title strip, fraction of 11 in

axis_label <- function(lab, angle = 0) {
  cowplot::ggdraw() + cowplot::draw_label(lab, angle = angle, size = base_font)
}

# ylab: a title (string/expression), or a ready-made strip (e.g. two titles
# stacked for rows with different y axes); x_h: height of the x-title strip
# relative to the panel block.
with_axes <- function(panels, ylab = NULL, xlab = NULL, x_h = 0.03) {
  out <- panels
  if (!is.null(ylab)) {
    strip <- if (inherits(ylab, "gg")) ylab else axis_label(ylab, 90)
    out <- cowplot::plot_grid(strip, out, nrow = 1,
                              rel_widths = c(axis_strip_w, 1))
  }
  if (!is.null(xlab)) {
    out <- cowplot::plot_grid(out, axis_label(xlab), ncol = 1,
                              rel_heights = c(1, x_h))
  }
  out
}

# title / column headings / [scenario 1 column | scenario 2 column] / legend.
# Two columns side by side keep every panel wide enough at A4 text width.
# ylab / xlab: axis titles shared by the panels of both columns (see
# with_axes); the column headings shift right with the y-title strip.
combine_columns <- function(title,
                            col1,
                            col2,
                            legend,
                            line2 = list(NULL, NULL),
                            rel_heights = c(0.035, 0.035, 1, 0.08),
                            title_size = 18,
                            header_size = 16,
                            ylab = NULL,
                            xlab = NULL,
                            body = NULL) {
  # body: the panel block, ready-made (col1 / col2 are then ignored)
  if (is.null(body)) body <- cowplot::plot_grid(col1, col2, nrow = 1)
  headers <- cowplot::plot_grid(
    scen_col_header(1, scen_levels[1], line2[[1]], header_size),
    scen_col_header(2, scen_levels[2], line2[[2]], header_size),
    nrow = 1
  )
  if (!is.null(ylab)) {
    headers <- cowplot::plot_grid(NULL, headers, nrow = 1,
                                  rel_widths = c(axis_strip_w, 1))
  }
  cowplot::plot_grid(
    fig_title(title, title_size),
    headers,
    with_axes(body, ylab, xlab),
    legend,
    ncol = 1,
    rel_heights = rel_heights
  ) +
    theme(plot.background = element_rect(fill = "white", color = NA))
}

# title / scenario heading / panels / legend: one scenario per figure.
combine_single <- function(title, scen, panels, legend,
                           rel_heights = c(0.04, 0.035, 1, 0.12),
                           suffix = "") {
  cowplot::plot_grid(
    fig_title(title, 18),
    scen_header(NULL, scen, suffix, 16),
    panels,
    legend,
    ncol = 1,
    rel_heights = rel_heights
  ) +
    theme(plot.background = element_rect(fill = "white", color = NA))
}

# title / header 1 / sub-grid 1 / header 2 / sub-grid 2 / shared legend
combine_scenarios <- function(title,
                              row1,
                              row2,
                              legend,
                              suffix = c("", ""),
                              rel_heights = c(0.07, 0.05, 1, 0.05, 1, 0.10),
                              title_size = 20,
                              header_size = 16) {
  cowplot::plot_grid(
    fig_title(title, title_size),
    scen_header(1, scen_levels[1], suffix[1], header_size),
    row1,
    scen_header(2, scen_levels[2], suffix[2], header_size),
    row2,
    legend,
    ncol = 1,
    rel_heights = rel_heights
  ) +
    # cowplot leaves the assembled canvas transparent; paint it so the title,
    # headings and legend bands are not saved as see-through strips.
    theme(plot.background = element_rect(fill = "white", color = NA))
}

################################################################################
# Block 1b: One-sided vs two-sided simple RMST
# One figure per scenario: rows = t1, columns = one-sided / two-sided.
# `theo_kind` picks the theoretical columns: "2p" = rmstpow(), "mp" =
# rmstpow_multi().  Simulated / theoretical are distinguished by BOTH line type
# and colour, and the two scales share a title so they merge into one legend
# whose keys carry the actual line colours.
################################################################################
plot_sides_grid <- function(results_df, scen, theo_kind = c("2p", "mp")) {
  theo_kind <- match.arg(theo_kind)
  x_var <- if (scen == "S1_hr1_varies") "hr1" else "hr2"
  theo_suffix <- if (theo_kind == "2p") "" else "_mp"

  cols <- c(
    onesided_sim = "sim_onesided",
    onesided_theo = paste0("theo_onesided", theo_suffix),
    twosided_sim = "sim_twosided",
    twosided_theo = paste0("theo_twosided", theo_suffix)
  )

  plot_data <- results_df %>%
    filter(scenario == scen) %>%
    select(all_of(c(x_var, "t1", "tau", unname(cols)))) %>%
    rename(all_of(cols)) %>%
    pivot_longer(
      cols = all_of(names(cols)),
      names_to = c("sided", "type"),
      names_sep = "_",
      values_to = "power"
    ) %>%
    mutate(
      type = sim_calc(ifelse(type == "sim", "Simulated", "Calculated")),
      sided_label = factor(
        ifelse(
          sided == "onesided",
          "One-sided (\u03B1 = 0.025)",
          "Two-sided (\u03B1 = 0.05)"
        ),
        levels = c("One-sided (\u03B1 = 0.025)", "Two-sided (\u03B1 = 0.05)")
      ),
      tau_label = num_factor("\u03C4 = ", tau),
      # one grey title per panel, as in the other figures (plotmath):
      # rows = t1, columns = one-/two-sided
      side_txt = ifelse(sided == "onesided", '"One-sided ("', '"Two-sided ("'),
      alpha_txt = ifelse(sided == "onesided", "0.025", "0.05"),
      panel = paste0(side_txt, ' * alpha * " = ', alpha_txt,
                     '), " * t[1] == ', t1),
      panel = factor(panel, levels = unique(panel[order(t1, sided)])),
      # nominal level differs by column, so the reference line does too
      yint = ifelse(sided == "onesided", 0.025, 0.05)
    )

  ref_lines <- distinct(plot_data, panel, yint)

  ggplot(
    plot_data,
    aes(
      x = as.factor(.data[[x_var]]),
      y = power,
      group = interaction(tau_label, type)
    )
  ) +
    # the level differs by column (stated in the panel titles)
    alpha_hline(ref_lines, lab = "Nominal α") +
    geom_line(aes(linetype = type, color = type)) +
    geom_point(aes(shape = tau_label, color = type), size = pt_size, key_glyph = draw_key_pointpath) +
    guides(
      # linetype + colour share the title "Type", so ggplot merges them into a
      # single legend whose keys carry the real line colour and line type.
      linetype = guide_legend(order = 1, override.aes = list(shape = NA)),
      color = guide_legend(order = 1),
      shape = guide_legend(order = 2, override.aes = shape_key)
    ) +
    facet_wrap(~panel, ncol = 2, labeller = label_parsed) +
    theme_house() +
    type_scales("Nominal α") +
    scale_shape_manual(values = shape_pal) +
    labs(
      title = if (scen == "S1_hr1_varies") {
        expression(bold("Study 1: diminishing-effect family (" * HR[2] * " = 1)"))
      } else {
        expression(bold("Study 1: delayed-effect family (" * HR[1] * " = 1)"))
      },
      x = if (scen == "S1_hr1_varies") {
        expression(HR[1])
      } else {
        expression(HR[2])
      },
      y = "Power",
      shape = "Truncation time (shape):",
      linetype = type_lab,
      color = type_lab
    ) +
    # Type first, then the shapes, one left-aligned row each
    theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.box.just = "left",
      legend.spacing.y = unit(2, "pt")
    ) +
    legend_tight +
    legend_left +
    title_bold
}

results_sides_path <- "res/results_onesided_vs_twosided.rds"
if (file.exists(results_sides_path)) {
  results_sides <- readRDS(results_sides_path)
  for (sc in c("S1_hr1_varies", "S2_hr2_varies")) {
    tag <- if (sc == "S1_hr1_varies") "s1" else "s2"
    save_fig(
      sprintf("res/plot_sides_%s.png", tag),
      plot_sides_grid(results_sides, sc, "2p"),
      width = 11,
      height = 11,
      dpi = 300
    )
    ggsave(
      sprintf("res/plot_sides_%s_multipiece.png", tag),
      plot_sides_grid(results_sides, sc, "mp"),
      width = 11,
      height = 11,
      dpi = 300
    )
  }
}

################################################################################
# Block 2: Dunnett Test Multiple Tau
# Two columns, one per scenario; within a column the rows are that
# scenario's t1 grid. The tau pair is scenario-specific, so the Method legend
# names the actual restriction times and a given tau keeps the same shape in
# both sub-grids.
################################################################################
plot_dunnett <- function(results_df) {
  taus_all <- sort(unique(c(results_df$tau1, results_df$tau2)))
  method_levels <- c("Dunnett", paste0("Single \u03C4 = ", taus_all))

  plot_data <- results_df %>%
    pivot_longer(
      cols = c(
        sim_dunnett,
        theo_dunnett,
        sim_single_tau1,
        theo_single_tau1,
        sim_single_tau2,
        theo_single_tau2
      ),
      names_to = "measure",
      values_to = "power"
    ) %>%
    mutate(
      type = sim_calc(ifelse(grepl("^sim_", measure), "Simulated", "Calculated")),
      method = factor(
        case_when(
          grepl("dunnett", measure) ~ "Dunnett",
          grepl("tau1", measure) ~ paste0("Single \u03C4 = ", tau1),
          grepl("tau2", measure) ~ paste0("Single \u03C4 = ", tau2)
        ),
        levels = method_levels
      ),
      t1_label = pm_factor("t[1]", t1)
    )

  panel <- function(df, xlab) {
    ggplot(
      df,
      aes(
        x = as.factor(hr),
        y = power,
        group = interaction(method, type)
      )
    ) +
      alpha_hline() +
      geom_line(aes(linetype = type, color = type)) +
      geom_point(aes(shape = method, color = type), size = pt_size, key_glyph = draw_key_pointpath) +
      guides(
        # linetype + colour share the title "Type", so ggplot merges them into
        # a single legend whose keys carry the real line colour and line type.
        linetype = guide_legend(override.aes = list(shape = NA)),
        shape = guide_legend(override.aes = shape_key)
      ) +
      facet_wrap(~t1_label, ncol = 1, labeller = label_parsed) +
      theme_house() +
      type_scales() +
      scale_shape_manual(values = shape_pal, drop = FALSE) +
      labs(
        x = xlab,
        y = NULL, # shared, see combine_columns
        shape = "Method (shape):",
        linetype = type_lab,
        color = type_lab
      ) +
      # same y range in both columns, so they share one y axis
      coord_cartesian(ylim = c(0, 1)) +
      theme(legend.position = "none")
  }

  scen_panel <- function(scen) {
    panel(plot_data %>% filter(scenario == scen), scen_xlab(scen))
  }

  combine_columns(
    title = "Study 2: Dunnett test at two truncation times",
    # y tick labels in the left column only; patchwork keeps the panels of
    # both columns the same width
    body = patchwork::wrap_plots(
      scen_panel("S1_hr1_varies"),
      scen_panel("S2_hr2_varies") + no_y_text,
      nrow = 1
    ),
    legend = left_legend(panel(plot_data, NULL)),
    ylab = "Rejection probability"
  )
}

# Two-piece dunnett results.
results_dunnett <- readRDS("res/results_dunnett_multi_tau.rds")
save_fig(
  "res/plot_dunnett.png",
  plot_dunnett(results_dunnett),
  width = fig_width,
  height = 13,
  dpi = 300
)

# Multi-piece dunnett results (same schema as two-piece).
results_dunnett_mp_path <- "res/results_dunnett_multi_tau_multipiece.rds"
if (file.exists(results_dunnett_mp_path)) {
  results_dunnett_mp <- readRDS(results_dunnett_mp_path)
  ggsave(
    "res/plot_dunnett_multipiece.png",
    plot_dunnett(results_dunnett_mp),
    width = fig_width,
    height = 13,
    dpi = 300
  )
}

################################################################################
# Block 4: GSD Multiple RMST (H01 and H02 strategies)
# Two columns, one per scenario; within a column the rows are the three
# hypotheses. tau1/tau2 are scenario-specific, so each column's panel titles
# carry that scenario's values.
################################################################################
plot_gsd_multi <- function(results_df) {
  t1_levels <- paste0("t\u2081 = ", sort(unique(results_df$t1)))
  # plotmath legend labels: Unicode subscripts (t\u2081) render too small to read
  t1_expr <- as.expression(lapply(
    sort(unique(results_df$t1)),
    function(v) bquote(t[1] == .(v))
  ))

  prep <- function(df, sim_col, theo_col) {
    df %>%
      pivot_longer(
        cols = all_of(c(sim_col, theo_col)),
        names_to = "type",
        values_to = "power"
      ) %>%
      mutate(
        type = sim_calc(ifelse(type == sim_col, "Simulated", "Calculated")),
        t1_label = factor(
          paste0("t\u2081 = ", t1),
          levels = t1_levels
        )
      )
  }

  power_panel <- function(df, sim_col, theo_col, title, xlab) {
    ggplot(
      prep(df, sim_col, theo_col),
      aes(
        x = as.factor(hr),
        y = power,
        group = interaction(t1_label, type)
      )
    ) +
      alpha_hline() +
      geom_line(aes(linetype = type, color = type)) +
      geom_point(aes(shape = t1_label, color = type), size = pt_size, key_glyph = draw_key_pointpath) +
      guides(
        # linetype + colour share the title "Type", so ggplot merges them into
        # a single legend whose keys carry the real line colour and line type.
        linetype = guide_legend(override.aes = list(shape = NA)),
        shape = guide_legend(override.aes = shape_key)
      ) +
      theme_house() +
      type_scales() +
      scale_shape_manual(values = shape_pal, labels = t1_expr, drop = FALSE) +
      labs(
        title = title,
        x = xlab,
        y = NULL, # shared, see with_axes
        shape = "Change point (shape):",
        linetype = type_lab,
        color = type_lab
      ) +
      # same y range in every panel, so the two columns share one y axis
      coord_cartesian(ylim = c(0, 1)) +
      theme(legend.position = "none")
  }

  # x label and x tick labels only under the bottom panel of a column;
  # y tick labels only in the left column (ytext = FALSE drops them)
  scen_col <- function(scen, ytext = TRUE) {
    yt <- if (ytext) NULL else no_y_text
    df <- results_df %>% filter(scenario == scen)
    tau1 <- unique(df$tau1)
    tau2 <- unique(df$tau2)
    xlab <- scen_xlab(scen)
    list(
      power_panel(
        df, "sim_H01", "theo_H01",
        hyp_title("H01", tau1), NULL
      ) + no_x_text + yt,
      power_panel(
        df, "sim_H02_A", "theo_H02_A",
        hyp_title("H02_A", tau2), NULL
      ) + no_x_text + yt,
      power_panel(
        df, "sim_H02_B", "theo_H02_B",
        hyp_title("H02_B", tau2), xlab
      ) + yt
    )
  }

  combine_columns(
    title = "Study 3: design-stage operating characteristics",
    # patchwork gives all six panels the same width, although only the
    # left column carries y tick labels
    body = patchwork::wrap_plots(
      c(scen_col("S1_hr1_varies"), scen_col("S2_hr2_varies", ytext = FALSE)),
      ncol = 2, byrow = FALSE
    ),
    # Type first, then the six t1 shapes on one row
    legend = left_legend(
      power_panel(results_df, "sim_H01", "theo_H01", NULL, NULL) +
        guides(
          linetype = guide_legend(order = 1, override.aes = list(shape = NA)),
          color = guide_legend(order = 1),
          shape = guide_legend(order = 2, nrow = 1,
                               override.aes = shape_key)
        )
    ),
    rel_heights = c(0.035, 0.035, 1, 0.12),
    ylab = "Rejection probability"
  )
}

results_gsd_multi <- readRDS("res/results_gsd_multi_rmst_accrual.rds")
save_fig(
  "res/plot_gsd_multi_accrual.png",
  plot_gsd_multi(results_gsd_multi),
  width = fig_width,
  height = 13,
  dpi = 300
)

################################################################################
# Block 5: Worked example -- RMST designs (THEORETICAL; checked by
# sim_case_study.R). Power across a grid of total sample sizes for the two
# scenarios (sustained: tau = 30 is the better single choice; waning: tau = 18
# is), with N = 700 marked. The two-tau Dunnett designs stay close to the
# better single-tau design in both. Produced by example_trial_designs.R.
################################################################################
tau_levels <- c("\u03c4 = 18", "\u03c4 = 30", "\u03c4 = 18 and 30")
tau_shapes <- setNames(c(16, 15, 17), tau_levels)
tau_cols <- setNames(c("black", "grey40", "grey65"), tau_levels)

plot_example_designs <- function(results_grid) {
  plot_data <- results_grid %>%
    mutate(
      `Truncation times` = factor(tau_set, levels = tau_levels),
      Design = ifelse(group_sequential, "Group sequential", "Fixed"),
      scenario = factor(scenario, levels = c("sustained", "waning"),
                        labels = c("Sustained benefit, HR = (0.73, 0.67, 0.62)",
                                   "Waning benefit, HR = (0.60, 0.90, 1.10)"))
    )

  ggplot(
    plot_data,
    aes(
      x = n_total,
      y = power,
      shape = `Truncation times`,
      color = `Truncation times`,
      linetype = Design,
      group = design_label
    )
  ) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.8) +
    theme_house() +
    guides(
      # shape + colour share the title "Truncation times", so ggplot merges
      # them into one legend whose keys carry the real line colour; the Design
      # keys show line type only, in neutral black. Their key box is widened
      # (and only theirs) so a long-dash key reads as dashed rather than as a
      # short solid stub.
      linetype = guide_legend(
        theme = theme(legend.key.width = unit(2.6, "lines")),
        override.aes = list(shape = NA, color = "black", linewidth = 0.8)
      )
    ) +
    scale_linetype_manual(
      values = c("Fixed" = "solid", "Group sequential" = "longdash")
    ) +
    scale_shape_manual(values = tau_shapes) +
    scale_color_manual(values = tau_cols) +
    facet_wrap(~scenario, nrow = 1) +
    scale_x_continuous(breaks = seq(300, 1000, 100)) +
    geom_vline(xintercept = 700, linetype = "dotted", color = ref_line_col) +
    geom_hline(yintercept = 0.8, linetype = "dotted", color = ref_line_col) +
    # the reference lines are named in the panel, not in the caption: N = 700
    # in both panels, 80% power only in the waning panel (where the space
    # next to it is empty; the 0.8 gridline is obvious in the other panel)
    geom_text(
      data = tibble(scenario = factor(levels(plot_data$scenario)[c(1, 2, 2)],
                                      levels = levels(plot_data$scenario)),
                    x = c(700, 700, -Inf), y = c(-Inf, -Inf, 0.8),
                    angle = c(90, 90, 0),
                    hjust = c(-0.05, -0.05, -0.05), vjust = c(-0.6, -0.6, -0.5),
                    lab = c("N = 700", "N = 700", "80% power")),
      aes(x = x, y = y, label = lab, angle = angle, hjust = hjust, vjust = vjust),
      size = ref_text_size, color = ref_line_col, inherit.aes = FALSE
    ) +
    labs(
      title = "Case study: three-piece PFS trial",
      x = "Total sample size (1:1 allocation)",
      y = "Power",
      shape = "Truncation times (shade, shape):",
      color = "Truncation times (shade, shape):",
      linetype = "Design (line):"
    ) +
    # as in plot_example_sweep: the two legends on two rows
    theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.box.just = "left",
      legend.spacing.y = unit(2, "pt")
    ) +
    legend_tight +
    legend_left +
    title_bold
}

results_example_grid_path <- "res/results_example_grid.rds"
if (file.exists(results_example_grid_path)) {
  results_example_grid <- readRDS(results_example_grid_path)
  save_fig(
    "res/plot_example_designs.png",
    plot_example_designs(results_example_grid),
    width = fig_width,
    height = 6.5,
    dpi = 300
  )
}

# Assumed PFS curves of the case study (design assumptions, no results file
# needed): three-piece exponential with change points at 6 and 12 months,
# constant control hazard with median 12, and the two sets of hazard ratios of
# example_trial_designs.R. The two truncation times are marked.
plot_example_survival <- function() {
  t_breaks <- c(6, 12)
  lmd0 <- log(2) / 12
  hrs <- list(
    "Sustained benefit" = c(0.73, 0.67, 0.62),
    "Waning benefit" = c(0.60, 0.90, 1.10)
  )
  # piecewise exponential survival function
  pe_surv <- function(t, lmd) {
    cuts <- c(0, t_breaks, Inf)
    sapply(t, function(u) {
      exp(-sum(lmd * pmax(0, pmin(u, cuts[-1]) - cuts[-length(cuts)])))
    })
  }
  t_grid <- seq(0, 36, by = 0.1)
  arm_levels <- c("Control", "Active")
  plot_data <- bind_rows(lapply(names(hrs), function(s) {
    bind_rows(
      tibble(scenario = s, arm = "Control", t = t_grid,
             surv = pe_surv(t_grid, rep(lmd0, 3))),
      tibble(scenario = s, arm = "Active", t = t_grid,
             surv = pe_surv(t_grid, lmd0 * hrs[[s]]))
    )
  })) %>%
    mutate(
      scenario = factor(scenario, levels = names(hrs)),
      arm = factor(arm, levels = arm_levels)
    )

  ggplot(plot_data, aes(x = t, y = surv, linetype = arm, color = arm)) +
    geom_vline(xintercept = c(18, 30), linetype = "dotted",
               color = ref_line_col) +
    geom_line(linewidth = 0.9) +
    geom_text(
      data = tibble(t = c(18, 30), surv = 1,
                    lab = c("tau[1] == 18", "tau[2] == 30")),
      aes(x = t, y = surv, label = lab),
      # written vertically along its line, just left of it
      parse = TRUE, size = 5, angle = 90, hjust = 1, vjust = -0.4,
      inherit.aes = FALSE
    ) +
    facet_wrap(~scenario, nrow = 1) +
    scale_linetype_manual(values = c("Control" = "solid",
                                     "Active" = "longdash")) +
    scale_color_manual(values = c("Control" = "grey55", "Active" = "black")) +
    scale_x_continuous(breaks = seq(0, 36, 6)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    labs(
      title = "Case study: assumed PFS curves",
      x = "Time since randomization (months)",
      y = "Progression-free survival",
      linetype = "Arm (line):",
      color = "Arm (line):"
    ) +
    theme_house() +
    theme(legend.position = "bottom") +
    legend_tight +
    legend_left +
    title_bold +
    theme(legend.key.width = unit(2.6, "lines"))
}

save_fig(
  "res/plot_example_survival.png",
  plot_example_survival(),
  width = fig_width,
  height = 5.5,
  dpi = 300
)

# Generic sweep plot for the worked example: power of the four designs against
# a single varying parameter (HR or t_1), with the design value marked.
plot_example_sweep <- function(
  results_sweep,
  xvar,
  xlab,
  title,
  design_x,
  draw_alpha = FALSE,
  design_lab = NULL,
  design_lab_top = FALSE
) {
  plot_data <- results_sweep %>%
    mutate(
      `Truncation times` = factor(tau_set, levels = tau_levels),
      Design = ifelse(group_sequential, "Group sequential", "Fixed"),
      x = .data[[xvar]]
    )

  p <- ggplot(
    plot_data,
    aes(
      x = x,
      y = power,
      shape = `Truncation times`,
      color = `Truncation times`,
      linetype = Design,
      group = design_label
    )
  ) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.8) +
    theme_house() +
    guides(
      # As in plot_example_designs: shape + colour merge into one legend with
      # the real line colours; Design keys carry the line type only, in a wider
      # key box so the long dash is visible.
      linetype = guide_legend(
        theme = theme(legend.key.width = unit(2.6, "lines")),
        override.aes = list(shape = NA, color = "black", linewidth = 0.8)
      )
    ) +
    scale_linetype_manual(
      values = c("Fixed" = "solid", "Group sequential" = "longdash")
    ) +
    scale_shape_manual(values = tau_shapes) +
    scale_color_manual(values = tau_cols) +
    geom_vline(xintercept = design_x, linetype = "dotted", color = ref_line_col) +
    geom_hline(yintercept = 0.8, linetype = "dotted", color = ref_line_col) +
    # every reference line is named in the panel, not in the caption:
    # design_lab along the vertical line (plotmath; at the top of the panel if
    # design_lab_top, else at the bottom), "80% power" above the horizontal one
    annotate("text", x = design_x, y = if (design_lab_top) Inf else -Inf,
             label = design_lab, parse = TRUE, angle = 90,
             hjust = if (design_lab_top) 1.05 else -0.05, vjust = -0.6,
             size = ref_text_size, color = ref_line_col) +
    annotate("text", x = -Inf, y = 0.8, label = "80% power", hjust = -0.05,
             vjust = -0.5, size = ref_text_size, color = ref_line_col) +
    labs(
      title = title,
      x = xlab,
      y = "Power",
      shape = "Truncation times (shade, shape):",
      color = "Truncation times (shade, shape):",
      linetype = "Design (line):"
    ) +
    # the figure is narrower than plot_example_designs, so the two legends go
    # on two rows instead of being cut off at the right edge
    theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.box.just = "left",
      legend.spacing.y = unit(2, "pt")
    ) +
    legend_tight +
    legend_left +
    title_bold

  if (draw_alpha) {
    p <- p +
      geom_hline(yintercept = 0.025, linetype = "dotted", color = ref_line_col) +
      annotate("text", x = -Inf, y = 0.025, label = "alpha == 0.025",
               parse = TRUE, hjust = -0.05, vjust = -0.5,
               size = ref_text_size, color = ref_line_col)
  }
  p
}

# Sweep over the hazard ratio (constant/proportional HR), N = 700.
results_example_grid_hr_path <- "res/results_example_grid_hr.rds"
if (file.exists(results_example_grid_hr_path)) {
  results_example_grid_hr <- readRDS(results_example_grid_hr_path)
  save_fig(
    "res/plot_example_designs_hr.png",
    plot_example_sweep(
      results_example_grid_hr,
      xvar = "hr",
      xlab = "Hazard ratio (constant across pieces)",
      title = "Case study: constant hazard ratio",
      design_x = 1,
      draw_alpha = TRUE,
      # all curves meet at alpha at HR = 1, so this label goes at the top
      design_lab = '"HR = 1"',
      design_lab_top = TRUE
    ),
    width = 10,
    height = 6,
    dpi = 300
  )
}

# Sweep over the first change-point t_1, N = 700, design HRs fixed.
results_example_grid_t1_path <- "res/results_example_grid_t1.rds"
if (file.exists(results_example_grid_t1_path)) {
  results_example_grid_t1 <- readRDS(results_example_grid_t1_path)
  save_fig(
    "res/plot_example_designs_t1.png",
    plot_example_sweep(
      results_example_grid_t1,
      xvar = "t1",
      xlab = expression("First change point " * t[1] * " (months)"),
      title = expression(bold("Case study: first change point " * t[1] * " (sustained benefit)")),
      design_x = 6,
      draw_alpha = FALSE,
      design_lab = '"design value " * t[1] == 6'
    ),
    width = 10,
    height = 6,
    dpi = 300
  )
}

################################################################################
# Block 7: GSD estimation of RMST (analysis-stage plug-in, gsdEstimationRMST.R)
# Three panels:
#   A. The 10 unique entries of the 4x4 covariance matrix of
#      (delta_I(tau1), delta_I(tau2), delta_F(tau1), delta_F(tau2)):
#      empirical vs Greenwood plug-in vs analytic PWE, grouped by block.
#      The cross block sitting on the final block is the independent-increments
#      property cov(interim, final) = var(final).
#   B. Interim vs final RMST difference per replication, with the empirical
#      cross-stage correlation against sqrt(fhat) = sqrt(V_final / V_interim).
#   C. Mature-cohort interim estimator: enrollment-based (unbiased) vs
#      outcome-based cohort definition (selection bias), control arm.
################################################################################

plot_gsd_estimation <- function(out) {
  tau1_lab <- paste0("\u03c4\u2081 = ", out$pars$taus[1])
  tau2_lab <- paste0("\u03c4\u2082 = ", out$pars$taus[2])

  # --- Panel A: covariance entries, three estimates side by side -------------
  nm <- c("I(\u03c4\u2081)", "I(\u03c4\u2082)", "F(\u03c4\u2081)", "F(\u03c4\u2082)")
  pairs <- rbind(
    c(1, 1), c(1, 2), c(2, 2), # interim block
    c(1, 3), c(1, 4), c(2, 3), c(2, 4), # cross block
    c(3, 3), c(3, 4), c(4, 4) # final block
  )
  block <- rep(
    c("Interim block V\u2081", "Cross block", "Final block V\u2082"),
    c(3, 4, 3)
  )
  mats <- list(
    "Empirical (4000 reps)" = out$emp_cov,
    "Greenwood plug-in (mean)" = out$plug_block$Sigma,
    "Analytic PWE" = out$theo_block$Sigma
  )
  dfA <- purrr::map_dfr(names(mats), function(k) {
    tibble(
      method = k,
      entry = paste0(nm[pairs[, 1]], " \u00b7 ", nm[pairs[, 2]]),
      block = block,
      value = mats[[k]][pairs] * 1e3
    )
  }) %>%
    mutate(
      entry = factor(entry, levels = unique(entry)),
      block = factor(block, levels = unique(block)),
      method = factor(method, levels = names(mats))
    )

  pA <- ggplot(dfA, aes(entry, value, shape = method)) +
    geom_point(position = position_dodge(width = 0.55), size = 2.4) +
    facet_grid(~block, scales = "free_x", space = "free_x") +
    theme_house() +
    scale_shape_manual(values = c(16, 17, 3)) +
    labs(
      x = NULL,
      y = expression("Covariance " %*% 10^3),
      shape = NULL,
      title = "Covariance structure of the interim/final RMST differences"
    ) +
    theme(
      legend.position = "bottom",
      axis.text.x = element_text(angle = 30, hjust = 1)
    ) +
    legend_tight

  # --- Panel B: interim vs final scatter, corr vs sqrt(fhat) -----------------
  dfB <- bind_rows(
    tibble(
      tau = tau1_lab,
      interim = out$reps$delta_I1,
      final = out$reps$delta_F1
    ),
    tibble(
      tau = tau2_lab,
      interim = out$reps$delta_I2,
      final = out$reps$delta_F2
    )
  )
  annB <- out$corr_comparison %>%
    mutate(
      tau = c(tau1_lab, tau2_lab),
      label = sprintf(
        "r == %.3f~~~sqrt(hat(f)) == %.3f",
        empirical, sqrt_fhat
      )
    )

  pB <- ggplot(dfB, aes(interim, final)) +
    geom_point(alpha = 0.15, size = 0.6, color = "grey30") +
    geom_text(
      data = annB,
      aes(x = -Inf, y = Inf, label = label),
      hjust = -0.08, vjust = 1.6, parse = TRUE, size = 4.2,
      inherit.aes = FALSE
    ) +
    facet_wrap(~tau, scales = "free") +
    theme_house() +
    labs(
      x = expression("Interim " * hat(delta)[1](tau)),
      y = expression("Final " * hat(delta)[2](tau)),
      title = "Cross-stage dependence and estimated information fraction"
    )

  # --- Panel C: mature-cohort definitions ------------------------------------
  dfC <- bind_rows(
    tibble(
      cohort = "Enrollment-based (correct)",
      est = out$reps$est_mature
    ),
    tibble(
      cohort = "Outcome-based (selection bias)",
      est = out$reps$est_biased
    )
  )
  pC <- ggplot(dfC, aes(est, fill = cohort, linetype = cohort)) +
    geom_density(alpha = 0.35, color = "black") +
    geom_vline(
      xintercept = out$mature$theta_true,
      linetype = "dashed", color = "black"
    ) +
    annotate(
      "text",
      x = out$mature$theta_true, y = Inf,
      label = paste0(" true \u03b8(\u03c4\u2081) = ",
                     sprintf("%.2f", out$mature$theta_true)),
      hjust = -0.05, vjust = 1.6, size = 4.2
    ) +
    theme_house() +
    scale_fill_manual(values = c("grey30", "grey80")) +
    scale_linetype_manual(values = c(1, 2)) +
    labs(
      x = paste0(
        "Interim control-arm RMST estimate (", tau1_lab, ")"
      ),
      y = "Density",
      fill = NULL,
      linetype = NULL,
      title = "Mature-cohort interim estimator: cohort definition matters"
    ) +
    theme(legend.position = "bottom") +
    legend_tight +
    # two long labels under half the page: one per row
    guides(fill = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1))

  pA / (pB | pC) +
    plot_annotation(tag_levels = "A") &
    theme(plot.title = element_text(size = base_font - 2))
}

results_gsd_est_path <- "res/results_gsd_estimation_rmst.rds"
if (file.exists(results_gsd_est_path)) {
  results_gsd_est <- readRDS(results_gsd_est_path)
  if (!is.null(results_gsd_est$reps)) {
    ggsave(
      "res/plot_gsd_estimation.png",
      plot_gsd_estimation(results_gsd_est),
      width = 12,
      height = 8,
      dpi = 300
    )
  }
}

################################################################################
# Block 8: GSD with analysis-stage estimated joint distribution
# (sim_gsd_estimation_accrual.R). One figure per scenario. Left column:
# rejection probabilities of the GSD run entirely on estimated quantities
# (Greenwood plug-in Z, per-replicate fhat, recalibrated boundaries; solid) vs
# the analytical operating characteristics of that same procedure (dashed:
# interim boundary at the plug-in limit of fstar, final boundary at the true
# f; columns theo_proc_*), so the gap is pure estimation error. Right column:
# accuracy of the plug-in ingredients -- mean fhat_k vs the true variance-ratio
# f_k, and mean interim/final cross-tau correlation estimates vs their
# analytic values.
################################################################################
plot_gsd_estimation_sweep <- function(results_df, scen) {
  # the t1 grid differs between scenarios: list only this scenario's values
  results_df <- results_df %>% filter(scenario == scen)
  t1_levels <- paste0("t\u2081 = ", sort(unique(results_df$t1)))
  t1_fct <- function(t1) {
    factor(paste0("t\u2081 = ", t1), levels = t1_levels)
  }
  # plotmath legend labels: Unicode subscripts (t\u2081) render too small to read
  t1_expr <- as.expression(lapply(
    sort(unique(results_df$t1)),
    function(v) bquote(t[1] == .(v))
  ))

  power_panel <- function(df, sim_col, theo_col, title, xlab) {
    dd <- df %>%
      pivot_longer(
        cols = all_of(c(sim_col, theo_col)),
        names_to = "type",
        values_to = "power"
      ) %>%
      mutate(
        type = sim_calc(ifelse(type == sim_col, "Simulated", "Calculated")),
        t1_label = t1_fct(t1)
      )
    ggplot(
      dd,
      aes(
        x = as.factor(hr),
        y = power,
        group = interaction(t1_label, type)
      )
    ) +
      alpha_hline() +
      geom_line(aes(linetype = type, color = type)) +
      geom_point(aes(shape = t1_label, color = type), size = pt_size, key_glyph = draw_key_pointpath) +
      guides(
        # linetype + colour share the title "Type", so ggplot merges them into
        # a single legend whose keys carry the real line colour and line type.
        linetype = guide_legend(override.aes = list(shape = NA)),
        shape = guide_legend(override.aes = shape_key)
      ) +
      theme_house() +
      type_scales() +
      scale_shape_manual(values = shape_pal, labels = t1_expr, drop = FALSE) +
      labs(
        title = title,
        x = xlab,
        y = NULL, # shared, see with_axes
        shape = "Change point (shape):",
        linetype = type_lab,
        color = type_lab
      ) +
      theme(legend.position = "none")
  }

  # Accuracy of the plug-in ingredients: estimated (solid) vs analytic (dashed)
  # information fractions and cross-tau correlations.
  acc_panel <- function(df, est_col, true_col, title, ylab, xlab) {
    dd <- df %>%
      pivot_longer(
        cols = all_of(c(est_col, true_col)),
        names_to = "type",
        values_to = "value"
      ) %>%
      mutate(
        type = ifelse(type == est_col, "Estimated (mean)", "Calculated"),
        t1_label = t1_fct(t1)
      )
    ggplot(
      dd,
      aes(
        x = as.factor(hr),
        y = value,
        group = interaction(t1_label, type)
      )
    ) +
      geom_line(aes(linetype = type, color = type)) +
      geom_point(aes(shape = t1_label, color = type), size = pt_size) +
      guides(
        linetype = guide_legend(override.aes = list(shape = NA)),
        shape = "none"
      ) +
      theme_house() +
      scale_linetype_manual(
        values = c("Estimated (mean)" = 1, "Calculated" = 2),
        breaks = c("Estimated (mean)", "Calculated")
      ) +
      scale_color_manual(
        values = type_cols_est, breaks = c("Estimated (mean)", "Calculated")
      ) +
      scale_shape_manual(values = shape_pal, drop = FALSE) +
      labs(
        title = title,
        x = xlab,
        y = ylab,
        linetype = "Right column (line):",
        color = "Right column (line):"
      ) +
      theme(legend.position = "none")
  }

  # Left column: rejection probabilities of H01, H02 (A), H02 (B). Right
  # column: accuracy of f1, f2 and rho1.
  df <- results_df %>% filter(scenario == scen)
  tau1 <- unique(df$tau1)
  tau2 <- unique(df$tau2)
  xlab <- scen_xlab(scen)
  panels <- cowplot::plot_grid(
    power_panel(
      df, "sim_H01", "theo_proc_H01",
      hyp_title("H01", tau1), NULL
    ) + no_x_text,
    acc_panel(
      df, "mean_f1_obs", "f1",
      bquote("Information fraction at " * tau[1] == .(tau1)),
      expression(hat(f)[1] * " vs " * f[1]), NULL
    ) + no_x_text,
    power_panel(
      df, "sim_H02_A", "theo_proc_H02_A",
      hyp_title("H02_A", tau2), NULL
    ) + no_x_text,
    acc_panel(
      df, "mean_f2_obs", "f2",
      bquote("Information fraction at " * tau[2] == .(tau2)),
      expression(hat(f)[2] * " vs " * f[2]), NULL
    ) + no_x_text,
    power_panel(
      df, "sim_H02_B", "theo_proc_H02_B",
      hyp_title("H02_B", tau2), NULL
    ),
    acc_panel(
      df, "mean_rho1_hat", "rho1",
      bquote("Interim cross-" * tau * " correlation"),
      expression(hat(rho)[1] * " vs " * rho[1]), NULL
    ),
    ncol = 2,
    align = "hv"
  )
  # one y title for the left column (the right column's differ), one x
  # title for both; x tick labels on the bottom row only
  panels <- with_axes(panels, "Rejection probability", xlab, x_h = 0.025)

  # Row 1: lines of the left column; row 2: lines of the right column;
  # row 3: the t1 shapes, shared by both columns.
  p_leg <- power_panel(df, "sim_H01", "theo_proc_H01", NULL, NULL) +
    labs(linetype = "Left column (line):", color = "Left column (line):")
  legend <- legend_grid(list(
    list(one_guide(p_leg + guides(shape = "none"))),
    list(one_guide(acc_panel(df, "mean_f1_obs", "f1", NULL, NULL, NULL))),
    list(
      one_guide(
        p_leg + guides(linetype = "none", color = "none",
                       shape = guide_legend(override.aes = shape_key))
      )
    )
  ))

  combine_single(
    title = "Study 4: analysis-stage estimation",
    scen = scen,
    panels = panels,
    legend = legend,
    suffix = sprintf(", \u03C4 = (%d, %d)", tau1, tau2),
    rel_heights = c(0.04, 0.035, 1, 0.13)
  )
}

results_gsd_est_sweep_path <- "res/results_gsd_estimation_accrual.rds"
if (file.exists(results_gsd_est_sweep_path)) {
  results_gsd_est_sweep <- readRDS(results_gsd_est_sweep_path)
  # One figure per scenario: s1 = diminishing, s2 = delayed effect.
  for (i in seq_along(scen_levels)) {
    save_fig(
      sprintf("res/plot_gsd_estimation_accrual_s%d.png", i),
      plot_gsd_estimation_sweep(results_gsd_est_sweep, scen_levels[i]),
      width = fig_width,
      height = 13,
      dpi = 300
    )
  }
}

################################################################################
# Block 9: GSD under ACCRUAL MISSPECIFICATION (sim_gsd_accrual_misspec.R).
# Data are generated under uniform / increasing / decreasing accrual while the
# DESIGN assumes uniform accrual. Every replicate is analyzed twice on the same
# Greenwood plug-in statistics: with the boundaries fixed from the design
# (uniform-accrual) f_k, and with per-replicate boundaries from the estimated
# fhat_k. Panels 1-3 per scenario: rejection probabilities across the HR grid,
# simulated (solid) vs the analytical prediction under the TRUE pattern-
# specific f_k (dashed) -- for the design-f analysis the prediction evaluates
# the design boundaries under the true joint distribution, so the alpha drift
# is itself predicted. One figure per scenario, 2 x 2. Panel 4: the null
# (HR = 1) magnified, with 95% binomial intervals: the design-f analysis is
# anticonservative under increasing and conservative under decreasing accrual;
# the estimated-f analysis holds the level under all three patterns.
################################################################################
plot_gsd_accrual_misspec <- function(results_df, scen) {
  alpha_nom <- 0.025
  nsim <- 1e5
  shape_levels <- c("uniform", "increasing", "decreasing")
  # Names used in the manuscript (Study 5): increasing = ramp-up accrual,
  # decreasing = front-loaded accrual.
  shape_labels <- c("uniform", "ramp-up", "front-loaded")
  mode_levels <- c("design", "est")
  mode_labels <- c(design = "Design f", est = "Estimated f")
  mode_labels_expr <- c(
    expression("Planned " * f[k]),
    expression("Estimated " * hat(f)[k])
  )
  # Greyscale house style: the misspecified (design-f) analysis in grey, the
  # self-correcting (estimated-f) analysis in black; sim/theory by line type.
  mode_cols <- c("Design f" = "grey55", "Estimated f" = "black")
  accrual_shapes <- setNames(c(16, 17, 15), shape_labels)

  prep <- function(df, hyp) {
    cols <- c(
      paste0("sim_design_", hyp), paste0("theo_design_", hyp),
      paste0("sim_est_", hyp), paste0("theo_true_", hyp)
    )
    df %>%
      pivot_longer(all_of(cols), names_to = "series", values_to = "power") %>%
      mutate(
        type = sim_calc(ifelse(grepl("^sim_", series), "Simulated", "Calculated")),
        mode = mode_labels[ifelse(grepl("design", series), "design", "est")],
        mode = factor(mode, levels = mode_labels),
        shape = factor(shape, levels = shape_levels, labels = shape_labels)
      )
  }

  power_panel <- function(df, hyp, title, xlab) {
    ggplot(
      prep(df, hyp),
      aes(
        x = as.factor(hr),
        y = power,
        group = interaction(shape, mode, type)
      )
    ) +
      # colour codes the analysis here, so the reference line maps line type only
      alpha_hline(colour = FALSE) +
      geom_line(aes(linetype = type, color = mode)) +
      geom_point(
        data = function(d) d[d$type == "Simulated", ],
        aes(shape = shape, color = mode),
        size = pt_size,
        key_glyph = draw_key_pointpath
      ) +
      guides(
        linetype = guide_legend(override.aes = list(shape = NA)),
        color = guide_legend(override.aes = list(shape = NA)),
        shape = guide_legend(override.aes = shape_key)
      ) +
      theme_house() +
      scale_linetype_manual(values = setNames(c(1, 2, 3), ref_levels()),
                            breaks = ref_levels()) +
      scale_color_manual(values = mode_cols, labels = mode_labels_expr) +
      scale_shape_manual(values = accrual_shapes, drop = FALSE) +
      labs(
        title = title,
        x = xlab,
        y = NULL, # shared, see with_axes
        shape = "Accrual (shape):",
        linetype = "Type (line):",
        color = "Analysis (colour):"
      ) +
      # same y range in every line panel, so the top row can share one y axis
      coord_cartesian(ylim = c(0, 1)) +
      theme(legend.position = "none")
  }

  # The null magnified: empirical alpha of H01 with 95% binomial intervals,
  # simulated (solid points) vs the analytical prediction (crosses).
  # Legend key of the simulated points: the point on its capped CI bar.
  draw_key_point_ci <- function(data, params, size) {
    pt <- draw_key_point(data, params, size)
    if (!identical(as.numeric(data$shape), 16)) return(pt)
    gp <- grid::gpar(col = data$colour, lwd = 0.5 * .pt, lineend = "butt")
    grid::grobTree(
      grid::segmentsGrob(0.5, 0.1, 0.5, 0.9, gp = gp),
      grid::segmentsGrob(c(0.3, 0.3), c(0.1, 0.9), c(0.7, 0.7), c(0.1, 0.9), gp = gp),
      pt
    )
  }
  null_panel <- function(df, xlab) {
    dd <- df %>%
      filter(hr == 1) %>%
      pivot_longer(
        c(sim_design_H01, theo_design_H01, sim_est_H01, theo_true_H01),
        names_to = "series", values_to = "alpha_emp"
      ) %>%
      mutate(
        type = sim_calc(ifelse(grepl("^sim_", series), "Simulated", "Calculated")),
        mode = mode_labels[ifelse(grepl("design", series), "design", "est")],
        mode = factor(mode, levels = mode_labels),
        shape = factor(shape, levels = shape_levels, labels = shape_labels),
        se = ifelse(
          type == "Simulated",
          sqrt(alpha_emp * (1 - alpha_emp) / nsim),
          NA
        )
      )
    ggplot(
      dd,
      aes(x = shape, y = alpha_emp, color = mode, group = mode)
    ) +
      geom_errorbar(
        data = function(d) d[d$type == "Simulated", ],
        aes(ymin = alpha_emp - 1.96 * se, ymax = alpha_emp + 1.96 * se),
        width = 0.15,
        position = position_dodge(width = 0.5)
      ) +
      geom_point(
        aes(shape = type),
        size = pt_size,
        position = position_dodge(width = 0.5),
        key_glyph = draw_key_point_ci
      ) +
      theme_house() +
      scale_color_manual(values = mode_cols, labels = mode_labels_expr) +
      scale_shape_manual(values = c("Simulated" = 16, "Calculated" = 4),
                         labels = c("Simulated" = "Simulated (95% CI)",
                                    "Calculated" = "Calculated")) +
      labs(
        title = expression("Type I error of " * H["01"] * " (HR = 1)"),
        x = xlab,
        y = "Type I error",
        color = "Analysis",
        shape = "Type"
      ) +
      # same dotted nominal-level line as in the other panels (legend: Type)
      geom_hline(yintercept = alpha_nom, linetype = "dotted", color = ref_line_col) +
      theme(legend.position = "none")
  }

  # 2 x 2: H01 and H02 (A) on top, H02 (B) and the magnified null below.
  df <- results_df %>% filter(scenario == scen)
  tau1 <- unique(df$tau1)
  tau2 <- unique(df$tau2)
  xlab <- scen_xlab(scen)
  panels <- cowplot::plot_grid(
    # H01 shares its x axis with H02 (B) below and its y axis with H02 (A)
    power_panel(df, "H01", hyp_title("H01", tau1), NULL) + no_x_text,
    power_panel(df, "H02_A", hyp_title("H02_A", tau2), NULL) + no_y_text,
    power_panel(df, "H02_B", hyp_title("H02_B", tau2), xlab),
    null_panel(df, "Accrual pattern"),
    ncol = 2,
    align = "hv"
  )
  # the three rejection-probability panels share one y title; the null
  # panel keeps its own
  panels <- with_axes(panels, "Rejection probability")

  # Two rows. Row 1: analysis (line colour) and type (line type). Row 2:
  # accrual shapes of the line panels and point shapes of the null panel
  # (its colour is the same analysis legend, so it is not repeated).
  # two columns of guides only fit the 11 in width with tighter key spacing
  tight <- theme(legend.key.spacing.x = unit(12, "pt"))
  p_leg <- power_panel(df, "H01", NULL, NULL)
  # one guide per row: with the nominal-level key the Type row no longer
  # fits next to another guide in the 11 in width
  legend <- legend_grid(list(
    list(one_guide(p_leg + guides(shape = "none", linetype = "none"), tight)),
    list(one_guide(p_leg + guides(shape = "none", color = "none"), tight)),
    list(one_guide(p_leg + guides(color = "none", linetype = "none"), tight)),
    list(one_guide(
      null_panel(df, NULL) + guides(color = "none") +
        labs(shape = "Bottom-right:"),
      tight
    ))
  ))

  combine_single(
    title = "Study 5: non-uniform accrual",
    scen = scen,
    panels = panels,
    legend = legend,
    suffix = sprintf(", \u03C4 = (%d, %d)", tau1, tau2),
    rel_heights = c(0.05, 0.045, 1, 0.25)
  )
}

results_misspec_path <- "res/results_gsd_accrual_misspec.rds"
if (file.exists(results_misspec_path)) {
  results_misspec <- readRDS(results_misspec_path)
  # One figure per scenario: s1 = diminishing, s2 = delayed effect.
  for (i in seq_along(scen_levels)) {
    save_fig(
      sprintf("res/plot_gsd_accrual_misspec_s%d.png", i),
      plot_gsd_accrual_misspec(results_misspec, scen_levels[i]),
      width = fig_width,
      height = 12,
      dpi = 300
    )
  }
}

################################################################################
# Block 10: interim vs final cross-tau correlation (sim_cross_tau_rho.R,
# Appendix app:rhosim). One column per scenario. In every panel the dashed
# line is the closed form and the solid grey line is the simulation.
# Top and middle rows: rho_1(T_int) under H0 and under the alternative, with 95%
# Fisher-z intervals of the empirical correlation; the dotted horizontal line
# is the final rho_2, and the long-dashed vertical line marks A + tau1, from
# which every patient is followed to tau1. Both share the y-axis of their column.
# Bottom row: interim / final ratio of var(tau1) = 1/f1, of the covariance, and of
# var(tau2) = 1/f2, under the design alternative (point shapes tell the entry).
################################################################################
plot_cross_tau_rho <- function(results_df) {
  sim_col <- type_cols[["Simulated"]]
  line_cols <- c(type_cols, Final = ref_line_col)
  line_types <- c(Simulated = "solid", Calculated = "dashed", Final = "dotted")
  # plotmath labels: Unicode subscripts (ρ₁) render too small to read
  # the solid / dashed lines mean the same in every panel, ratio panels too
  line_labels <- c(
    Simulated = "Simulated",
    Calculated = "Closed form",
    Final = expression("Final " * rho[2] * " (closed form)")
  )
  # legend key for the simulated 95% CI: a capped vertical bar, as in the plot
  draw_key_ci <- function(data, params, size) {
    gp <- grid::gpar(
      col = alpha(data$colour, data$alpha),
      lwd = data$linewidth * .pt, lineend = "butt"
    )
    grid::grobTree(
      grid::segmentsGrob(0.5, 0.15, 0.5, 0.85, gp = gp),
      grid::segmentsGrob(c(0.3, 0.3), c(0.15, 0.85), c(0.7, 0.7), c(0.15, 0.85), gp = gp)
    )
  }

  # the curves of these panels are rho_1; the dotted line is rho_2
  hyp_titles <- list(
    H0 = expression("Interim " * rho[1] * " under H"[0]),
    HA = expression("Interim " * rho[1] * " under the alternative (HR = 0.5)")
  )

  # one hypothesis per panel; ylim is shared by the H0 and alternative panels
  # of a scenario so the two can be compared by eye
  rho_panel <- function(df, h, ylim, xlab = NULL) {
    d <- df %>% filter(hyp == h)
    v_x <- accrual_rho + unique(d$tau1)
    ggplot(d, aes(x = T_int)) +
      geom_hline(
        aes(yintercept = rho2_theo, color = "Final", linetype = "Final")
      ) +
      geom_line(aes(y = rho1_theo, color = "Calculated", linetype = "Calculated")) +
      geom_line(aes(y = rho1_sim, color = "Simulated", linetype = "Simulated")) +
      # the CI maps alpha (fixed at 1) so it gets its own legend entry with a
      # bar key
      geom_errorbar(
        aes(ymin = rho1_sim_lo, ymax = rho1_sim_hi, alpha = "CI"),
        color = sim_col, width = 1.2, key_glyph = draw_key_ci
      ) +
      geom_vline(
        xintercept = v_x,
        linetype = "longdash", color = "grey75"
      ) +
      annotate(
        "text", x = v_x, y = -Inf, angle = 90,
        label = 'A + tau[1] ~ "(full follow-up at" ~ tau[1] * ")"', parse = TRUE,
        hjust = -0.05, vjust = -0.6, size = 4.2, color = ref_line_col
      ) +
      scale_color_manual(
        values = line_cols, breaks = names(line_labels), labels = line_labels
      ) +
      scale_linetype_manual(
        values = line_types, breaks = names(line_labels), labels = line_labels
      ) +
      scale_alpha_manual(
        values = c(CI = 1), labels = expression(CI = "95% CI of simulated " * rho[1])
      ) +
      coord_cartesian(ylim = ylim) +
      guides(
        color = guide_legend(order = 1),
        linetype = guide_legend(order = 1),
        alpha = guide_legend(order = 2)
      ) +
      theme_house() +
      labs(
        title = hyp_titles[[h]],
        x = xlab,
        y = NULL, # shared, see plot_cross_tau_rho
        color = type_lab, linetype = type_lab, alpha = NULL
      ) +
      theme(legend.position = "none")
  }

  infl_panel <- function(df) {
    lab <- c(infl11 = "var11", infl12 = "cov12", infl22 = "var22")
    lab_expr <- expression(
      "var at " * tau[1] * " (= 1/" * f[1] * ")",
      "cov(" * tau[1] * ", " * tau[2] * ")",
      "var at " * tau[2] * " (= 1/" * f[2] * ")"
    )
    dd <- df %>%
      filter(hyp == "HA") %>%
      select(T_int, starts_with("infl")) %>%
      pivot_longer(-T_int, names_to = "key", values_to = "value") %>%
      mutate(
        type = sim_calc(ifelse(grepl("_sim$", key), "Simulated", "Calculated")),
        entry = factor(lab[sub("_(sim|theo)$", "", key)], levels = lab)
      )
    ggplot(dd, aes(x = T_int, y = value, group = interaction(entry, type))) +
      geom_hline(yintercept = 1, linetype = "dotted", color = ref_line_col) +
      # named in the panel: the dotted key of the legend is the final rho_2
      annotate("text", x = -Inf, y = 1, label = "ratio = 1", hjust = -0.05,
               vjust = -0.5, size = ref_text_size, color = ref_line_col) +
      geom_line(aes(color = type, linetype = type)) +
      # key: the point on a line segment, so each shape names a curve
      geom_point(
        data = function(d) d[d$type == "Simulated", ],
        aes(shape = entry), color = sim_col, size = pt_size,
        key_glyph = draw_key_pointpath
      ) +
      scale_color_manual(values = line_cols) +
      scale_linetype_manual(values = line_types) +
      scale_shape_manual(values = c(16, 15, 17), labels = lab_expr) +
      guides(
        color = "none", linetype = "none",
        shape = guide_legend(
          theme = theme(legend.key.width = unit(2.5, "lines")),
          override.aes = list(size = 2.5, linetype = 1, linewidth = 0.5)
        )
      ) +
      theme_house() +
      labs(
        title = "Interim ÷ final var and cov (alternative)",
        x = NULL, # shared, see plot_cross_tau_rho
        y = NULL,
        shape = "Bottom row (shape):"
      ) +
      theme(legend.position = "none")
  }

  scen_col <- function(scen) {
    # HA2 cells (moderate alternative) feed Block 11 only
    df <- results_df %>% filter(scenario == scen, hyp %in% c("H0", "HA"))
    ylim <- range(df$rho1_sim_lo, df$rho1_sim_hi, df$rho1_theo, df$rho2_theo)
    cowplot::plot_grid(
      # one x axis per column: tick labels under the bottom panel only
      rho_panel(df, "H0", ylim) + no_x_text,
      rho_panel(df, "HA", ylim) + no_x_text,
      infl_panel(df),
      ncol = 1, align = "v"
    )
  }

  # legend rows: the line types of the rho panels (two rows of keys), then the
  # point shapes of the ratio panels
  df1 <- results_df %>% filter(scenario == scen_levels[1], hyp %in% c("H0", "HA"))
  legend <- stack_legends(
    list(
      # row 1: every line type and the CI bar (wider keys than legend_tight
      # so the dashed and dotted lines read as such)
      cowplot::get_legend(
        rho_panel(df1, "H0", NULL) +
          theme(legend.position = "bottom", legend.box = "horizontal") +
          legend_tight +
          theme(legend.key.width = unit(2.5, "lines"))
      ),
      # row 2: point shapes of the bottom-row ratio panels
      shared_legend(infl_panel(df1))
    )
  )
  taus <- function(scen) {
    d <- results_df %>% filter(scenario == scen)
    sprintf("τ = (%d, %d)", unique(d$tau1), unique(d$tau2))
  }

  combine_columns(
    title = "Interim and final cross-τ correlations under staggered accrual",
    col1 = scen_col(scen_levels[1]),
    col2 = scen_col(scen_levels[2]),
    legend = legend,
    line2 = list(taus(scen_levels[1]), taus(scen_levels[2])),
    rel_heights = c(0.035, 0.06, 1, 0.09),
    # rows 1-2 and row 3 have different y axes: one title for each
    ylab = cowplot::plot_grid(
      axis_label("Cross-τ correlation", 90),
      axis_label("Interim ÷ final ratio", 90),
      ncol = 1, rel_heights = c(2, 1)
    ),
    xlab = expression("Interim calendar time " * T[int] * " (months)")
  )
}

accrual_rho <- 72 # A in sim_cross_tau_rho.R
results_rho_path <- "res/results_cross_tau_rho.rds"
if (file.exists(results_rho_path)) {
  save_fig(
    "res/plot_cross_tau_rho.png",
    plot_cross_tau_rho(readRDS(results_rho_path)),
    width = fig_width,
    height = 14,
    dpi = 300
  )
}

################################################################################
# Block 11: power with one cross-tau correlation instead of two
# (sim_cross_tau_rho.R Part 5; one-rho columns of sim_gsd_multi_rmst_accrual.R).
# One figure per scenario, 2 x 2 panels, each row with its own legend.
# Row 1: group sequential Dunnett test calibrated with the exact matrix (two
# rho, circles) or with rho_1 := rho_2 (one rho, triangles), against the
# interim time T_int: FWER under H0 and disjunctive power under the moderate
# alternative HA2. Dashed black = analytic, solid grey = simulated on the same
# replicates. The shaded band is T_int > A, where the one-rho matrix is not a
# correlation matrix.
# Row 2: Study 3, power of H02 under strategies A and B: simulated, and
# calculated with two rho (dashed) and with one rho (dot-dash). The boundaries
# of A and B do not involve rho, so only the calculation changes.
# Every line, point shape and the shaded band has a legend key; the nominal
# alpha line is a level of the line-type scale so it gets a key too.
################################################################################
# alpha_lab: see the top of the file.

# Legend with every guide on its own row, text at the panel font size.
legend_rows_theme <- legend_tight +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.box.just = "left",
    legend.spacing.x = unit(22, "pt"),
    legend.spacing.y = unit(2, "pt"),
    legend.text = element_text(size = base_font, margin = margin(l = 3, r = 0)),
    legend.title = element_text(size = base_font, margin = margin(r = 8))
  )

# rows: optional list of aesthetic-name vectors, one per legend row, to put
# several guides side by side on one row. ggplot cannot mix rows like that in
# one guide box, so each row is its own legend, stacked with their left edges
# at the figure's left edge (fig_width: figure width in inches, to place them).
row_legend <- function(p, rows = NULL, fig_width = 11) {
  if (is.null(rows)) {
    return(legend_grid(list(list(cowplot::get_legend(p + legend_rows_theme))),
                       fig_w = fig_width))
  }
  aes_all <- unique(unlist(rows))
  legs <- lapply(rows, function(keep) {
    off <- setdiff(aes_all, keep)
    cowplot::get_legend(
      p + legend_rows_theme + theme(legend.box = "horizontal") +
        do.call(guides, setNames(rep(list("none"), length(off)), off))
    )
  })
  w <- sapply(legs, function(l) grid::convertWidth(sum(l$widths), "in", valueOnly = TRUE))
  x0 <- legend_x0
  n <- length(legs)
  out <- cowplot::ggdraw()
  for (i in seq_len(n)) {
    out <- out + cowplot::draw_grob(legs[[i]], x = x0, y = (n - i) / n,
                                    width = w[i] / fig_width, height = 1 / n)
  }
  out
}

# Bold left-aligned band heading one row of panels.
row_header <- function(txt, size = 16) {
  cowplot::ggdraw() +
    cowplot::draw_label(txt, fontface = "bold", size = size, x = 0.005, hjust = 0)
}

plot_one_rho <- function(onerho_df, gsd_df, scen) {
  cal_expr <- expression("Two " * rho * " (exact " * rho[1] * ")",
                         "One " * rho * " (" * rho[1] == rho[2] * ")")
  dun_types <- c("Simulated", "Calculated", alpha_lab)
  long <- function(df) {
    df %>%
      select(scenario, hyp, T_int,
             sim_2rho = rej_2rho_sim, sim_1rho = rej_1rho_sim,
             theo_2rho = rej_2rho_theo, theo_1rho = rej_1rho_theo) %>%
      pivot_longer(-c(scenario, hyp, T_int), names_to = "key", values_to = "value") %>%
      mutate(
        type = factor(ifelse(startsWith(key, "sim"), "Simulated", "Calculated"),
                      levels = dun_types),
        cal = factor(sub("^(sim|theo)_", "", key), levels = c("2rho", "1rho"))
      ) %>%
      filter(!is.na(value))
  }
  # ylim_half: half-width of the y-range around the panel's mean; the axes are
  # deliberately NOT zoomed to the tiny one- vs two-rho gaps, so the panels
  # show those gaps on the scale on which power is read.
  dun_panel <- function(df, h, title, ylab, ref = FALSE, ylim_half = NULL) {
    d <- long(df %>% filter(hyp == h))
    p <- ggplot(d, aes(x = T_int, y = value)) +
      geom_rect(
        data = data.frame(band = "After accrual: one-ρ matrix invalid"),
        aes(xmin = accrual_rho, xmax = Inf, ymin = -Inf, ymax = Inf, fill = band),
        inherit.aes = FALSE
      )
    if (ref) {
      p <- p + geom_hline(
        data = data.frame(type = factor(alpha_lab, levels = dun_types)),
        aes(yintercept = 0.025, linetype = type, color = type)
      )
    }
    p <- p +
      geom_line(aes(linetype = type, color = type, group = interaction(cal, type))) +
      geom_point(aes(shape = cal, color = type), size = 2.5, key_glyph = draw_key_pointpath) +
      scale_fill_manual(values = "grey92", name = NULL) +
      scale_linetype_manual(values = setNames(c(1, 2, 3), dun_types), breaks = dun_types,
                            drop = FALSE) +
      scale_color_manual(values = setNames(c(type_cols, ref_line_col), dun_types),
                         breaks = dun_types, drop = FALSE) +
      scale_shape_manual(values = c("2rho" = 16, "1rho" = 17), labels = cal_expr) +
      guides(
        linetype = guide_legend(order = 1, override.aes = list(shape = NA)),
        color = guide_legend(order = 1),
        shape = guide_legend(order = 2, override.aes = shape_key),
        fill = guide_legend(order = 3)
      ) +
      theme_house() +
      # x title shared by the row, see with_axes below
      labs(title = title, x = NULL,
           y = ylab, shape = "Boundaries (shape):", linetype = type_lab, color = type_lab) +
      theme(legend.position = "none")
    if (!is.null(ylim_half)) {
      mid <- if (ref) 0.025 else mean(range(d$value))
      p <- p + coord_cartesian(ylim = mid + c(-1, 1) * ylim_half)
    }
    p
  }

  hier_lab <- c(sim = "Simulated", two = "Calculated, two ρ",
                one = "Calculated, one ρ", ref = alpha_lab)
  hier_long <- function(df, strat) {
    df %>%
      select(hr, t1, sim = paste0("sim_H02_", strat), two = paste0("theo_H02_", strat),
             one = paste0("theo_H02_", strat, "_1rho")) %>%
      pivot_longer(c(sim, two, one), names_to = "series", values_to = "power") %>%
      mutate(series = factor(hier_lab[series], levels = hier_lab),
             t1_label = factor(t1))
  }
  hier_panel <- function(df, strat, title, xlab) {
    d <- hier_long(df, strat)
    t1_expr <- as.expression(lapply(levels(d$t1_label), function(v) bquote(t[1] == .(v))))
    ggplot(d, aes(x = as.factor(hr), y = power)) +
      geom_hline(
        data = data.frame(series = factor(alpha_lab, levels = hier_lab)),
        aes(yintercept = 0.025, linetype = series, color = series)
      ) +
      geom_line(aes(linetype = series, color = series,
                    group = interaction(t1_label, series))) +
      geom_point(aes(shape = t1_label, color = series), size = 2, key_glyph = draw_key_pointpath) +
      scale_linetype_manual(values = setNames(c(1, 2, 4, 3), hier_lab), breaks = unname(hier_lab)) +
      scale_color_manual(values = setNames(c(type_cols[["Simulated"]], "black", "black",
                                             ref_line_col), hier_lab), breaks = unname(hier_lab)) +
      scale_shape_manual(values = shape_pal, labels = t1_expr) +
      # same y range in both panels, so the row can share one y axis
      coord_cartesian(ylim = c(0, 1)) +
      guides(
        linetype = guide_legend(order = 1, override.aes = list(shape = NA),
                                keywidth = unit(2.5, "lines")),
        color = guide_legend(order = 1),
        shape = guide_legend(order = 2, override.aes = shape_key)
      ) +
      theme_house() +
      # x and y titles shared by the row, see with_axes below
      labs(title = title, x = NULL, y = NULL, linetype = type_lab, color = type_lab,
           shape = "Change point (shape):") +
      theme(legend.position = "none")
  }

  df <- onerho_df %>% filter(scenario == scen)
  hr_a <- unique(df$hr1[df$hyp == "HA2"] * df$hr2[df$hyp == "HA2"])
  dun <- list(
    dun_panel(df, "H0", expression("FWER under H"[0]), "Rejection probability",
              ref = TRUE, ylim_half = 0.005),
    dun_panel(df, "HA2", bquote("Power, HR = " * .(hr_a)), "Power", ylim_half = 0.05)
  )
  row1 <- with_axes(
    cowplot::plot_grid(plotlist = dun, nrow = 1, align = "h", axis = "tb"),
    xlab = expression("Interim calendar time " * T[int] * " (months)"),
    x_h = 0.05
  )
  # Figure title: the scenario, without the "1." / "2." of the combined figures.
  lam <- if (scen == "S1_hr1_varies") quote(HR[2]) else quote(HR[1])
  effect <- if (scen == "S1_hr1_varies") "Diminishing-effect family (" else "Delayed-effect family ("
  title <- cowplot::ggdraw() +
    cowplot::draw_label(
      bquote(bold(.(effect) * .(lam) * " = 1), " * tau == "(" *
                    .(unique(df$tau1)) * ", " * .(unique(df$tau2)) * ")")),
      size = 18, x = 0.005, hjust = 0
    )
  if (is.null(gsd_df)) {
    return(cowplot::plot_grid(
      title, row_header("Group sequential Dunnett test"), row1, row_legend(dun[[1]], rows = list(c("linetype", "color"), c("shape", "fill"))),
      ncol = 1, rel_heights = c(0.06, 0.05, 1, 0.20)
    ) + theme(plot.background = element_rect(fill = "white", color = NA)))
  }
  g <- gsd_df %>% filter(scenario == scen)
  hier <- list(
    hier_panel(g, "A", "Strategy A", scen_xlab(scen)),
    hier_panel(g, "B", "Strategy B", scen_xlab(scen)) + no_y_text
  )
  row2 <- with_axes(
    # patchwork: equal panel widths although only Strategy A has y tick labels
    patchwork::wrap_plots(hier, nrow = 1),
    ylab = "Rejection probability", xlab = scen_xlab(scen), x_h = 0.05
  )
  cowplot::plot_grid(
    title,
    row_header("Group sequential Dunnett test"),
    row1,
    row_legend(dun[[1]], rows = list(c("linetype", "color"), c("shape", "fill"))),
    row_header(bquote(bold("Study 3: rejection probability of H"["02"] * " (" * tau[2] == .(unique(g$tau2)) * ")"))),
    row2,
    row_legend(hier[[1]]),
    ncol = 1,
    rel_heights = c(0.06, 0.05, 1, 0.20, 0.09, 1, 0.20)
  ) +
    theme(plot.background = element_rect(fill = "white", color = NA))
}

results_onerho_path <- "res/results_cross_tau_rho_onerho.rds"
if (file.exists(results_onerho_path)) {
  gsd_multi_df <- readRDS("res/results_gsd_multi_rmst_accrual.rds")
  if ("theo_H02_A_1rho" %in% names(gsd_multi_df)) {
    gsd_multi_df <- gsd_multi_df %>% filter(scenario %in% scen_levels)
  } else {
    gsd_multi_df <- NULL
  }
  onerho_df <- readRDS(results_onerho_path)
  # One A4-sized figure per scenario: s1 = diminishing, s2 = delayed effect.
  for (i in seq_along(scen_levels)) {
    save_fig(
      sprintf("res/plot_one_rho_s%d.png", i),
      plot_one_rho(onerho_df, gsd_multi_df, scen_levels[i]),
      width = 11,
      height = if (is.null(gsd_multi_df)) 6.2 else 12.5,
      dpi = 300
    )
  }
}

################################################################################
# Assumed survival curves of the simulation studies (design assumptions, no
# results file needed). Control: exponential with median 12. Active: two-piece
# exponential with change point t1, as in sim_gsd_multi_rmst_accrual.R. One panel per family and change point, plus the
# partial-null family (crossing curves, HR2 solved so that delta(24) = 0).
# A few hazard ratios of each grid are drawn; HR = 1 is the control curve.
################################################################################
plot_sim_survival <- function() {
  lmd0 <- log(2) / 12
  hr_show <- c(0.2, 0.4, 0.6, 0.8)
  # two-piece exponential survival function and RMST
  surv2 <- function(t, l1, l2, t1) {
    exp(-l1 * pmin(t, t1) - l2 * pmax(0, t - t1))
  }
  rmst2 <- function(l1, l2, t1, tau) {
    (1 - exp(-l1 * t1)) / l1 +
      exp(-l1 * t1) * (1 - exp(-l2 * (tau - t1))) / l2
  }
  # partial null: HR2 > 1 after t1 = 6 such that delta(24) = 0
  hr2_null <- function(hr1) {
    target <- (1 - exp(-lmd0 * 24)) / lmd0
    uniroot(function(h) rmst2(lmd0 * hr1, lmd0 * h, 6, 24) - target,
            c(1, 20), tol = 1e-12)$root
  }
  panels <- bind_rows(
    expand_grid(family = "Diminishing effect", t1 = c(4, 12, 20),
                hr = hr_show) %>% mutate(hr1 = hr, hr2 = 1),
    expand_grid(family = "Delayed effect", t1 = c(1, 6, 11),
                hr = hr_show) %>% mutate(hr1 = 1, hr2 = hr),
    tibble(family = "Partial null", t1 = 6, hr = c(0.4, 0.6, 0.8)) %>%
      mutate(hr1 = hr, hr2 = vapply(hr, hr2_null, numeric(1)))
  ) %>%
    mutate(panel = sprintf('"%s, " * t[1] == %d', family, t1))
  # House rule: at most two panel columns. Filled column-wise, so the left
  # column holds the diminishing family and the partial null (both analysed at
  # tau = (12, 24)) and the right column the delayed family.
  panel_levels <- unique(panels$panel)[c(1:3, 7, 4:6)]

  t_grid <- seq(0, 36, by = 0.1)
  hr_levels <- c("1 (control)", format(hr_show, nsmall = 1))
  active <- panels %>%
    rowwise() %>%
    reframe(panel = panel, t1 = t1, hr = format(hr, nsmall = 1), t = t_grid,
            surv = surv2(t_grid, lmd0 * hr1, lmd0 * hr2, t1))
  control <- expand_grid(panel = panel_levels, hr = "1 (control)",
                         t = t_grid) %>%
    mutate(surv = exp(-lmd0 * t))
  plot_data <- bind_rows(control, active) %>%
    mutate(panel = factor(panel, levels = panel_levels),
           hr = factor(hr, levels = hr_levels))
  t1_lines <- panels %>%
    distinct(panel, t1) %>%
    mutate(panel = factor(panel, levels = panel_levels))

  hr_lab <- "Hazard ratio on the piece that differs (line):"
  ggplot(plot_data, aes(x = t, y = surv, linetype = hr, color = hr,
                        linewidth = hr)) +
    geom_vline(data = t1_lines, aes(xintercept = t1), linetype = "dotted",
               color = ref_line_col) +
    # the dotted line is named in the panel, at its foot (no curve there)
    geom_text(data = t1_lines, aes(x = t1, y = 0.03), label = "t[1]",
              parse = TRUE, hjust = -0.3, size = ref_text_size,
              color = ref_line_col, inherit.aes = FALSE) +
    geom_line() +
    facet_wrap(~panel, ncol = 2, dir = "v", labeller = label_parsed) +
    scale_linetype_manual(values = setNames(
      c("solid", "solid", "longdash", "dashed", "dotdash"), hr_levels)) +
    scale_color_manual(values = setNames(
      c("grey60", rep("black", 4)), hr_levels)) +
    scale_linewidth_manual(values = setNames(
      c(1.3, rep(0.7, 4)), hr_levels)) +
    scale_x_continuous(breaks = seq(0, 36, 12)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    labs(
      title = "Simulation studies: assumed survival curves",
      x = "Time since randomization (months)",
      y = "Survival probability",
      linetype = hr_lab, color = hr_lab, linewidth = hr_lab
    ) +
    theme_house() +
    theme(legend.position = "bottom") +
    legend_tight +
    legend_left +
    title_bold +
    theme(legend.key.width = unit(2.6, "lines"),
          legend.key.spacing.x = unit(10, "pt"))
}

save_fig(
  "res/plot_sim_survival.png",
  plot_sim_survival(),
  width = fig_width,
  height = 12.5,
  dpi = 300
)
