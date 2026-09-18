# Example figures for "Fixed Depth vs Equivalent Soil Mass"
# Data: PSCB network averages for 88 fields sampled in 1996 and 2018
# (McConkey 2019, Table 4). Figures are saved as PNGs in the working directory.

setwd("~/krotovina/posts/fixed-depth-vs-esm")
library(ggplot2)

# ---- Data --------------------------------------------------------------------
profiles <- data.frame(
  time   = rep(c("1996", "2018"), each = 4),
  top    = rep(c(0, 10, 20, 30), 2),          # cm
  bottom = rep(c(10, 20, 30, 40), 2),         # cm
  bd     = c(1.261, 1.421, 1.408, 1.382,      # bulk density, g/cm3
             1.440, 1.493, 1.492, 1.497),
  soc    = c(2.122, 1.376, 1.054, 0.955,      # soil organic carbon, %
             2.189, 1.289, 1.045, 0.961)
)
profiles$thickness <- profiles$bottom - profiles$top
profiles$mass      <- profiles$bd * profiles$thickness * 100  # Mg soil/ha
profiles$soc_stock <- profiles$soc / 100 * profiles$mass      # Mg C/ha

pal <- c("1996" = "#2c7fb8", "2018" = "#d7301f")
theme_set(theme_bw(base_size = 14) + theme(legend.position = "bottom"))

# ESM interpolation (same as in the article): monotone cubic spline by default,
# linear (Ellert and Bettany 1995) available for comparison
esm_stock <- function(mass, soc_stock, ref_mass, method = c("spline", "linear")) {
  method   <- match.arg(method)
  cum_mass <- c(0, cumsum(mass))
  cum_soc  <- c(0, cumsum(soc_stock))
  stopifnot(ref_mass <= max(cum_mass))
  if (method == "spline") {
    splinefun(cum_mass, cum_soc, method = "hyman")(ref_mass)
  } else {
    approx(cum_mass, cum_soc, xout = ref_mass)$y
  }
}

# Cumulative mass and SOC at each layer boundary
cum <- do.call(rbind, lapply(split(profiles, profiles$time), function(p) {
  data.frame(year     = p$time[1],
             depth    = c(0, p$bottom),
             cum_mass = c(0, cumsum(p$mass)),
             cum_soc  = c(0, cumsum(p$soc_stock)))
}))

ref_mass <- sum(profiles$mass[profiles$time == "1996" & profiles$bottom <= 30])  # 4,090 Mg/ha

# ---- Figure 1: bulk density by depth ------------------------------------------
# Step profile: each layer drawn as a vertical segment at its bulk density
bd_step <- do.call(rbind, lapply(seq_len(nrow(profiles)), function(i) {
  data.frame(year  = profiles$time[i],
             bd    = profiles$bd[i],
             depth = c(profiles$top[i], profiles$bottom[i]))
}))

f1 <- ggplot(bd_step, aes(bd, depth, colour = year, group = year)) +
  geom_path(linewidth = 1.2) +
  scale_y_reverse(breaks = seq(0, 40, 10)) +
  scale_colour_manual(values = pal) +
  labs(x = expression("Bulk density (g cm"^-3*")"), y = "Depth (cm)", colour = NULL)
ggsave("fig_bulk_density.png", f1, width = 6, height = 6, dpi = 200)

# ---- Figure 2: same depth, different soil mass -------------------------------
# Depth against cumulative soil mass. The 2018 soil reaches the 1996 reference
# mass at a shallower depth (the "equivalent depth").
eq_depth <- splinefun(cum$cum_mass[cum$year == "2018"], cum$depth[cum$year == "2018"],
                      method = "hyman")(ref_mass)

f2 <- ggplot(cum, aes(cum_mass, depth, colour = year)) +
  geom_hline(yintercept = 30, linetype = "dotted", colour = "grey40") +
  geom_vline(xintercept = ref_mass, linetype = "dashed", colour = "grey40") +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.5) +
  annotate("point", x = ref_mass, y = eq_depth, size = 4, shape = 21,
           fill = "white", colour = pal["2018"], stroke = 1.5) +
  annotate("text", x = ref_mass, y = eq_depth, hjust = -0.15, vjust = -0.6, size = 4,
           label = sprintf("2018 reaches the 1996 mass\nat %.1f cm", eq_depth)) +
  scale_y_reverse(breaks = seq(0, 40, 10)) +
  scale_colour_manual(values = pal) +
  labs(x = "Cumulative soil mass (Mg/ha)", y = "Depth (cm)", colour = NULL)
ggsave("fig_depth_vs_mass.png", f2, width = 8, height = 5.5, dpi = 200)

# ---- Figure 3: cumulative SOC against cumulative soil mass -------------------
f3 <- ggplot(cum, aes(cum_mass, cum_soc, colour = year)) +
  geom_vline(xintercept = ref_mass, linetype = "dashed", colour = "grey40") +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.5) +
  scale_colour_manual(values = pal) +
  labs(x = "Cumulative soil mass (Mg/ha)", y = "Cumulative SOC (Mg C/ha)", colour = NULL)
ggsave("esm_cumulative.png", f3, width = 8, height = 5.5, dpi = 200)

# ---- Figure 4: estimated SOC change by method --------------------------------
# For each reporting depth, compare fixed-depth change, ESM change (1996 mass as
# reference), and the PSCB report's own site-level ESM results (Table 5, all sites).
changes <- do.call(rbind, lapply(c(10, 20, 30), function(d) {
  lay   <- profiles[profiles$bottom <= d, ]
  fixed <- tapply(lay$soc_stock, lay$time, sum)
  ref   <- sum(lay$mass[lay$time == "1996"])
  esm   <- sapply(split(profiles, profiles$time),
                  function(p) esm_stock(p$mass, p$soc_stock, ref))
  data.frame(depth  = paste0("0-", d, " cm"),
             method = c("Fixed depth", "ESM (network averages)"),
             change = c(fixed["2018"] - fixed["1996"], esm["2018"] - esm["1996"]))
}))
changes <- rbind(changes,
                 data.frame(depth  = c("0-10 cm", "0-20 cm", "0-30 cm"),
                            method = "ESM (PSCB report, site level)",
                            change = c(1.39, 1.78, 2.41)))
changes$method <- factor(changes$method,
                         levels = c("Fixed depth", "ESM (network averages)",
                                    "ESM (PSCB report, site level)"))
print(changes)

f4 <- ggplot(changes, aes(depth, change, fill = method)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(aes(label = sprintf("%.1f", change)),
            position = position_dodge(width = 0.8), vjust = -0.4, size = 3.8) +
  scale_fill_manual(values = c("#bdbdbd", "#2c7fb8", "#08306b")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL, y = "SOC change 1996 to 2018 (Mg C/ha)", fill = NULL) +
  guides(fill = guide_legend(nrow = 2))
ggsave("fig_change_by_method.png", f4, width = 8, height = 5.5, dpi = 200)