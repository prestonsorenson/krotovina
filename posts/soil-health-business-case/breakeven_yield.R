# Break-even yield gain for a soil health practice, Black soil zone
# Inputs: Saskatchewan Ministry of Agriculture, Crop Planning Guide 2026

library(ggplot2)

# ---- Inputs from the guide (Black soil zone) ---------------------------------
crops <- data.frame(
  crop      = c("Canola", "Hard red spring wheat"),
  price     = c(13.20, 7.00),      # $/bu, estimated farm gate price
  avg_yield = c(39.92, 53.85),     # bu/ac, provincial average yield (yield sensitivity)
  crop_ins  = c(11.25, 5.00),      # $/ac, crop insurance premium
  hail_ins  = c(14.00, 14.00)      # $/ac, hail insurance premium
)
crops$label <- sprintf("%s ($%.2f/bu)", crops$crop, crops$price)
ins_range   <- range(crops$crop_ins + crops$hail_ins)   # 19.00 to 25.25

# ---- Break-even curves -------------------------------------------------------
cost <- seq(0, 50, by = 0.5)                                # added cost, $/ac/yr
curves <- do.call(rbind, lapply(seq_len(nrow(crops)), function(i) {
  data.frame(cost = cost,
             label = crops$label[i],
             bu_needed  = cost / crops$price[i],
             pct_needed = 100 * cost / crops$price[i] / crops$avg_yield[i])
}))

# Example point at $25/ac
ex <- subset(curves, cost == 25)
print(ex)   # canola ~1.9 bu (4.7%), wheat ~3.6 bu (6.6%)

cols <- setNames(c("#2166ac", "#b2182b"), crops$label)

p <- ggplot(curves, aes(cost, pct_needed, colour = label)) +
  annotate("rect", xmin = ins_range[1], xmax = ins_range[2],
           ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.7) +
  annotate("text", x = mean(ins_range), y = 0.4, vjust = 0, size = 3,
           label = "Crop + hail\ninsurance\npremiums", colour = "grey30") +
  geom_line(linewidth = 1.1) +
  geom_point(data = ex, size = 2.5) +
  geom_text(data = ex, aes(label = sprintf("%.1f bu/ac", bu_needed)),
            nudge_x = c(3.5, -3.5), nudge_y = c(-0.8, 0.6),
            size = 3.2, show.legend = FALSE) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_x_continuous(limits = c(0, 50), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 14), expand = c(0, 0)) +
  labs(x = "Added cost of practice ($/acre/year)",
       y = "Yield gain needed to break even\n(% of Saskatchewan black soil zone average yield)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"))

ggsave("breakeven_yield.png", p, width = 7, height = 4.5, dpi = 200, bg = "white")

# ---- Discount rate table (section 4) -----------------------------------------
# Annual benefit needed so PV(benefits) = PV(costs).
# Recurring cost each year 1..T; benefit fraction by year depends on timing.
breakeven <- function(T, r, cost = 25, lag = 0, ramp = 0) {
  t    <- 1:T
  disc <- (1 + r)^(-t)
  frac <- ifelse(t <= lag, 0, if (ramp > 0) pmin(1, (t - lag) / ramp) else 1)
  sum(cost * disc) / sum(frac * disc)
}

grid <- expand.grid(timing = c("Immediate", "3-yr lag", "5-yr ramp"),
                    T = c(5, 10, 20), stringsAsFactors = FALSE)
grid$r_1.5  <- mapply(function(tm, T) breakeven(T, 0.015,
                       lag = ifelse(tm == "3-yr lag", 3, 0),
                       ramp = ifelse(tm == "5-yr ramp", 5, 0)), grid$timing, grid$T)
grid$r_5.68 <- mapply(function(tm, T) breakeven(T, 0.0568,
                       lag = ifelse(tm == "3-yr lag", 3, 0),
                       ramp = ifelse(tm == "5-yr ramp", 5, 0)), grid$timing, grid$T)
print(grid, digits = 4)

# One-time $100/ac cost at year 0, constant benefit from year (lag + 1) to T
upfront <- function(T, r, C = 100, lag = 0) C / sum((1 + r)^(-((lag + 1):T)))
for (T in c(5, 10, 20)) cat(sprintf("One-time $100, %2d yr: 1.5%% = $%.2f, 5.68%% = $%.2f\n",
                                    T, upfront(T, 0.015), upfront(T, 0.0568)))
