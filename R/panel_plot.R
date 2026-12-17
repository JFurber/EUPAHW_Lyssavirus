## ---------------------------------------------------------------------
## 6. Read ABM output and plot ODE + ABM overlaid (3 panels, no Lambda)
## ---------------------------------------------------------------------

library(deSolve)
library(ggplot2)
library(dplyr)

## --- Read ABM CSVs saved by Python -----------------------------------
abm_strain <- read.csv("abm_strain.csv")   # t, nu_E, nu_I, nu_R, sig2_E, sig2_I, sig2_R
abm_totals <- read.csv("abm_mean.csv")     # t, S, E, I, R, N

## --- ODE output (df already exists from section 5) ------------------
df <- as.data.frame(out)

## --- helper: wide -> long --------------------------------------------
to_long <- function(data, cols, compartments, panel, source) {
  data.frame(
    time        = rep(data[[1]], length(cols)),   # first col = time
    value       = unlist(data[cols], use.names = FALSE),
    compartment = rep(compartments, each = nrow(data)),
    panel       = panel,
    source      = source
  )
}

panel_names <- c("Totals~(Density)",
                 "Mean~strain~(bar(nu))",
                 "Strain~variance~(sigma^2)")

## --- ODE long --------------------------------------------------------
ode_long <- rbind(
  to_long(df, c("S","E_T","I_T","R_T"), c("S","E","I","R"), panel_names[1], "ODE"),
  to_long(df, c("nuE","nuI","nuR"),     c("E","I","R"),      panel_names[2], "ODE"),
  to_long(df, c("sigE2","sigI2","sigR2"),c("E","I","R"),     panel_names[3], "ODE")
)

## --- ABM long --------------------------------------------------------
abm_long <- rbind(
  to_long(abm_totals,  c("S","E","I","R"),              c("S","E","I","R"), panel_names[1], "ABM"),
  to_long(abm_strain,  c("nu_E","nu_I","nu_R"),          c("E","I","R"),     panel_names[2], "ABM"),
  to_long(abm_strain,  c("sig2_E","sig2_I","sig2_R"),    c("E","I","R"),     panel_names[3], "ABM")
)

## rename time column in abm_long (it's called "t" not "time")
names(abm_long)[1] <- "time"

## --- combine ---------------------------------------------------------
long <- rbind(ode_long, abm_long)
long$compartment <- factor(long$compartment, levels = c("S","E","I","R"))
long$panel       <- factor(long$panel,       levels = panel_names)
long$source      <- factor(long$source,      levels = c("ODE","ABM"))

## --- colours and line types ------------------------------------------
comp_cols  <- c(S = "black", E = "red", I = "darkgreen", R = "blue")
src_lty    <- c(ODE = "solid", ABM = "dashed")   # ODE solid, ABM dashed

## add interval for SEIR 
abm_lo <- read.csv("abm_lo.csv") %>% rename(time = t)
abm_hi <- read.csv("abm_hi.csv") %>% rename(time = t)

## Reshape CI data — totals only
ribbon_totals <- rbind(
  data.frame(time = abm_lo$t, compartment = "S", lo = abm_lo$S, hi = abm_hi$S),
  data.frame(time = abm_lo$t, compartment = "E", lo = abm_lo$E, hi = abm_hi$E),
  data.frame(time = abm_lo$t, compartment = "I", lo = abm_lo$I, hi = abm_hi$I),
  data.frame(time = abm_lo$t, compartment = "R", lo = abm_lo$R, hi = abm_hi$R)
)
ribbon_totals$compartment <- factor(ribbon_totals$compartment, levels = c("S","E","I","R"))

## --- plot ------------------------------------------------------------
p <- ggplot(long, aes(x = time, y = value,
                      colour = compartment,
                      linetype = source)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y",
             strip.position = "left", labeller = label_parsed) +
  scale_colour_manual(values = comp_cols, name = NULL) +
  scale_linetype_manual(values = src_lty,  name = NULL) +
  labs(x = "t (days)", y = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position  = "top",
        strip.background = element_blank(),
        strip.placement  = "outside",
        strip.text       = element_text(face = "bold", size = 12),
        panel.grid.minor = element_blank())

print(p)

## ggsave("R_seir_moments_overlay.png", p, width = 16, height = 12,
##        units = "cm", dpi = 600)


## Plot in one row:
library(patchwork)

comp_cols <- c(S = "black", E = "red", I = "darkgreen", R = "blue")
src_lty   <- c(ODE = "solid", ABM = "dashed")

th <- theme_minimal(base_size = 10) +
  theme(legend.position   = "none",
        strip.background  = element_blank(),
        panel.grid.minor  = element_blank(),
        panel.grid.major  = element_line(colour = "grey90", linewidth = 0.3),
        panel.background  = element_blank(),
        plot.background   = element_blank(),
        axis.line         = element_line(colour = "black", linewidth = 0.4))

## --- Build legend separately -----------------------------------------
p_dummy <- ggplot(
  data.frame(
    time        = 0,
    value       = 0,
    compartment = factor(c("S","E","I","R"), levels = c("S","E","I","R")),
    source      = c("ODE","ODE","ABM","ABM")
  ),
  aes(x = time, y = value, colour = compartment, linetype = source)
) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = comp_cols, name = "Compartment") +
  scale_linetype_manual(values = src_lty,  name = "Model") +
  theme_void() +
  theme(legend.position  = "top",
        legend.box       = "vertical",
        legend.key.width = unit(1.2, "cm"),
        legend.text      = element_text(size = 8),
        legend.title     = element_text(size = 8, face = "bold"),
        legend.spacing.y = unit(0.1, "cm"),
        plot.background   = element_blank())  # ← add this

legend_grob <- cowplot::get_legend(p_dummy)

## Panel 1: Totals — with ribbon
p_totals <- long %>%
  filter(panel == panel_names[1]) %>%
  ggplot(aes(x = time, colour = compartment)) +
  geom_ribbon(data = ribbon_totals,
              aes(x = time, ymin = lo, ymax = hi, fill = compartment),
              alpha = 0.15, colour = NA, inherit.aes = FALSE) +
  geom_line(aes(y = value, linetype = source), linewidth = 0.7) +
  scale_colour_manual(values = comp_cols, name = NULL, drop = FALSE) +
  scale_fill_manual(values = comp_cols, name = NULL, guide = "none") +
  scale_linetype_manual(values = src_lty, name = NULL) +
  labs(x = "t (days)", y = "Totals (Density)") +
  th

## Panel 2: Mean strain
p_mean <- long %>%
  filter(panel == panel_names[2]) %>%
  ggplot(aes(x = time, y = value,
             colour = compartment, linetype = source)) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = comp_cols, name = NULL) +
  scale_linetype_manual(values = src_lty,  name = NULL) +
  labs(x = "t (days)", y = expression(Mean~strain~bar(nu))) +
  th

## Panel 3: Strain variance
p_var <- long %>%
  filter(panel == panel_names[3]) %>%
  ggplot(aes(x = time, y = value,
             colour = compartment, linetype = source)) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = comp_cols, name = NULL) +
  scale_linetype_manual(values = src_lty,  name = NULL) +
  labs(x = "t (days)", y = expression(Strain~variance~sigma^2)) +
  th

p_body <- p_totals + p_mean + p_var +
  plot_layout(ncol = 3)

legend_height_cm <- 1.2   # fixed height for legend in cm
plot_height_cm   <- 6     # height for the plots

# p_final <- cowplot::plot_grid(
#   legend_grob,
#   p_body,
#   ncol        = 1,
#   rel_heights = c(legend_height_cm, plot_height_cm)
# )

## Remove cowplot's white background
p_final <- wrap_elements(legend_grob) / p_body +
  plot_layout(heights = c(legend_height_cm, plot_height_cm)) &
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA))

ggsave("overlay_3panel_nobackground.png", p_final, 
       width  = 18, 
       height = legend_height_cm + plot_height_cm,  # total = 7.2 cm
       units  = "cm", dpi = 600)

ggsave("overlay_3panel_nobackground.pdf", p_final, 
       width  = 18, 
       height = legend_height_cm + plot_height_cm,  # total = 7.2 cm
       units  = "cm", dpi = 600, bg = "transparent")


##### For A0 Poster:
comp_cols <- c(S = "black", E = "red", I = "darkgreen", R = "blue")
src_lty   <- c(ODE = "solid", ABM = "dashed")

th <- theme_minimal(base_size = 30) +
  theme(legend.position   = "none",
        strip.background  = element_blank(),
        panel.grid.minor  = element_blank(),
        panel.grid.major  = element_line(colour = "grey90", linewidth = 0.3),
        panel.background  = element_blank(),
        plot.background   = element_blank(),
        axis.line         = element_line(colour = "black", linewidth = 0.4))

## --- Build legend separately -----------------------------------------
p_dummy <- ggplot(
  data.frame(
    time        = 0,
    value       = 0,
    compartment = factor(c("S","E","I","R"), levels = c("S","E","I","R")),
    source      = c("ODE","ODE","ABM","ABM")
  ),
  aes(x = time, y = value, colour = compartment, linetype = source)
) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = comp_cols, name = "Compartment") +
  scale_linetype_manual(values = src_lty,  name = "Model") +
  theme_void() +
  theme(legend.position  = "top",
        legend.box       = "vertical",
        legend.key.width = unit(3, "cm"),
        legend.text      = element_text(size = 28),
        legend.title     = element_text(size = 28, face = "bold"),
        legend.spacing.y = unit(0.3, "cm"),
        plot.background   = element_blank())  # ← add this

legend_grob <- cowplot::get_legend(p_dummy)

## Panel 1: Totals — with ribbon
p_totals <- long %>%
  filter(panel == panel_names[1]) %>%
  ggplot(aes(x = time, colour = compartment)) +
  geom_ribbon(data = ribbon_totals,
              aes(x = time, ymin = lo, ymax = hi, fill = compartment),
              alpha = 0.15, colour = NA, inherit.aes = FALSE) +
  geom_line(aes(y = value, linetype = source), linewidth = 2) +
  scale_colour_manual(values = comp_cols, name = NULL, drop = FALSE) +
  scale_fill_manual(values = comp_cols, name = NULL, guide = "none") +
  scale_linetype_manual(values = src_lty, name = NULL) +
  labs(x = "t (days)", y = "Totals (Density)") +
  th

## Panel 2: Mean strain
p_mean <- long %>%
  filter(panel == panel_names[2]) %>%
  ggplot(aes(x = time, y = value,
             colour = compartment, linetype = source)) +
  geom_line(linewidth = 2) +
  scale_colour_manual(values = comp_cols, name = NULL) +
  scale_linetype_manual(values = src_lty,  name = NULL) +
  labs(x = "t (days)", y = expression(Mean~strain~bar(nu))) +
  th

## Panel 3: Strain variance
p_var <- long %>%
  filter(panel == panel_names[3]) %>%
  ggplot(aes(x = time, y = value,
             colour = compartment, linetype = source)) +
  geom_line(linewidth = 2) +
  scale_colour_manual(values = comp_cols, name = NULL) +
  scale_linetype_manual(values = src_lty,  name = NULL) +
  labs(x = "t (days)", y = expression(Strain~variance~sigma^2)) +
  th

p_body <- p_totals + p_mean + p_var +
  plot_layout(ncol = 3)
legend_height_cm <- 3   # fixed height for legend in cm
plot_height_cm   <- 24.5     # height for the plots

p_final <- wrap_elements(legend_grob) / p_body +
  plot_layout(heights = c(legend_height_cm, plot_height_cm)) &
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        panel.background = element_rect(fill = "transparent", colour = NA))

ggsave("overlay_3panel_nobackground_A0.pdf", p_final, 
       width  = 64.25, 
       height = legend_height_cm + plot_height_cm,  # total = 7.2 cm
       units  = "cm", dpi = 600, bg = "transparent")


## Layout: totals centred on top, mean + variance on bottom
## plot_spacer() creates empty cells either side of p_totals
p_final <- (plot_spacer() + p_totals + plot_spacer()) /
  (p_mean + p_var) +
  plot_layout(guides = "collect",
              widths = c(1, 1, 1)) &    # equal column widths
  theme(legend.position = "top",
        legend.key.width = unit(1.5, "cm"))  # wider key so solid/dashed is clear

print(p_final)

## ggsave("overlay_3panel.png", p_final, width = 18, height = 14,
##        units = "cm", dpi = 600)
