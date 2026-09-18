# Reproduce figures and deduction table for
# "How Many Soil Samples Does It Take to Detect a Soil Carbon Change?"
setwd('/Users/preston/krotovina/posts/detecting-soil-carbon-change')
library(ggplot2)
library(scales)

# ---------------------------------------------------------------
# Paths: edit to match your machine
# ---------------------------------------------------------------
pscb_file <- "/Users/preston/Library/CloudStorage/OneDrive-Personal/Projects/SOC_Abiotic_Biotic/Data/observed_soc_ESM.csv"   # PSCB per-site ESM data
ont_base  <- "/Users/preston/Library/CloudStorage/OneDrive-Personal/Projects/Ridgetown/Cover_Crop_Daycent/LTCC_Sites/Plots"
out_dir   <- "."

# ---------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------

# Samples needed: n >= [S (t_alpha + t_beta) / MDD]^2  (VM0042 Eqs 1-2)
# Solved iteratively because the t values depend on df = n - 1
n_req <- function(S, MDD, alpha = 0.05, power = 0.90, round_up = TRUE) {
  n <- 5
  for (i in 1:300) {
    df   <- max(n - 1, 1)
    nnew <- (S * (qt(1 - alpha / 2, df) + qt(power, df)) / MDD)^2
    if (abs(nnew - n) < 1e-6 || nnew > 1e7) break
    n <- nnew
  }
  n <- min(n, 1e7)
  if (round_up) ceiling(n) else n
}

# Samples at which the VM0042 Eq 74 deduction equals a given fraction X:
# UNC = t(0.667, df) * (S / sqrt(n)) / D  ->  n = (t * S / (X * D))^2
n_for_deduction <- function(S, D, X) {
  n <- 50
  for (i in 1:200) {
    nnew <- (qt(0.667, max(n - 1, 1)) * S / (X * D))^2
    if (abs(nnew - n) < 1e-6) break
    n <- nnew
  }
  ceiling(n)
}

# ---------------------------------------------------------------
# 1. Saskatchewan (PSCB) paired S
# ---------------------------------------------------------------
pscb <- read.csv(pscb_file)

paired_change <- function(col, y0, y1) {
  # mean per Location x Year, in case of duplicate rows
  a  <- aggregate(pscb[[col]], by = list(Location = pscb$Location, Year = pscb$Year),
                  FUN = mean, na.rm = TRUE)
  w0 <- a[a$Year == y0, c("Location", "x")]
  w1 <- a[a$Year == y1, c("Location", "x")]
  m  <- merge(w0, w1, by = "Location", suffixes = c("_0", "_1"))
  m  <- m[complete.cases(m), ]
  m$x_1 - m$x_0
}

ch30 <- paired_change("soc_0_30", 1996, 2018)
S_nt <- sd(ch30)
cat(sprintf("PSCB 0-30 cm, 1996-2018: n = %d, mean change = %.2f, paired S = %.2f Mg C/ha\n",
            length(ch30), mean(ch30), S_nt))

# Check that S does not grow with interval
for (iv in list(c(1996, 2005), c(2005, 2018), c(1996, 2018))) {
  ch <- paired_change("soc_0_30", iv[1], iv[2])
  cat(sprintf("  %d-%d: n = %d, mean = %+.2f, S = %.2f\n",
              iv[1], iv[2], length(ch), mean(ch), sd(ch)))
}

# ---------------------------------------------------------------
# 2. Ontario cover crop paired S (0-15 cm, g C/m2 -> Mg C/ha)
# ---------------------------------------------------------------
plots <- c("6010","6011","6013","6016","6017","6109","6111","6114",
           "6116","6117","6209","6212","6214","6215","6218","6310",
           "6311","6313","6316","6317")
ont_ch <- c()
for (p in plots) {
  d <- read.csv(file.path(ont_base, p, "observed_soc.csv"))
  s <- setNames(d$soc_obs, d$Year)
  if (all(c("2011", "2022") %in% names(s))) ont_ch <- c(ont_ch, s[["2022"]] - s[["2011"]])
}
S_cc <- sd(ont_ch) / 100
cat(sprintf("Ontario 0-15 cm, 2011-2022: n = %d, paired S = %.2f Mg C/ha\n",
            length(ont_ch), S_cc))

# ---------------------------------------------------------------
# Rates
# ---------------------------------------------------------------
rate_nt <- 2.3 / 75     # Mg C/ha/yr, future no-till (SK)
rate_cc <- 4.5 / 100    # Mg C/ha/yr, modelled cover-crop effect (ON)
d5_nt <- rate_nt * 5
d5_cc <- rate_cc * 5

lab_cc <- sprintf("Ontario cover cropping, 0-15 cm (S = %.2f)", S_cc)
lab_nt <- sprintf("Saskatchewan no-till, 0-30 cm (S = %.2f)", S_nt)

# ---------------------------------------------------------------
# Figure 1: samples vs detectable change
# ---------------------------------------------------------------
mdd <- seq(0.08, 5, length.out = 90)
f1 <- rbind(
  data.frame(MDD = mdd, n = sapply(mdd, n_req, S = S_cc, round_up = FALSE), series = lab_cc),
  data.frame(MDD = mdd, n = sapply(mdd, n_req, S = S_nt, round_up = FALSE), series = lab_nt)
)
p1 <- ggplot(f1, aes(MDD, n, colour = series)) +
  geom_line(linewidth = 1.2) +
  geom_vline(xintercept = c(d5_nt, d5_cc), linetype = "dashed", colour = "grey35") +
  annotate("point", x = c(d5_cc, d5_nt),
           y = c(n_req(S_cc, d5_cc), n_req(S_nt, d5_nt)), size = 2.5) +
  scale_y_log10(limits = c(3, 60000), labels = comma) +
  scale_x_continuous(limits = c(0, 5)) +
  scale_colour_manual(values = setNames(c("#2c7fb8", "#4c9a2a"), c(lab_cc, lab_nt))) +
  labs(x = "Change in SOC stock to be detected (Mg C/ha)",
       y = "Samples needed (log scale)",
       title = "Detecting a 5-year SOC gain takes thousands of samples",
       colour = "90% power, alpha = 0.05, paired S") +
  theme_bw() + theme(legend.position = c(0.62, 0.88))
ggsave(file.path(out_dir, "power_vs_real_rates.png"), p1, width = 9.5, height = 6.3, dpi = 150)

# ---------------------------------------------------------------
# Figure 2: samples vs monitoring interval
# ---------------------------------------------------------------
yrs <- 5:50
f2 <- rbind(
  data.frame(year = yrs, n = sapply(rate_cc * yrs, n_req, S = S_cc, round_up = FALSE),
             series = sprintf("Cover cropping, Ontario (S = %.2f, ~%.3f Mg/ha/yr)", S_cc, rate_cc)),
  data.frame(year = yrs, n = sapply(rate_nt * yrs, n_req, S = S_nt, round_up = FALSE),
             series = sprintf("No-till, Saskatchewan (S = %.2f, ~%.3f Mg/ha/yr)", S_nt, rate_nt))
)
p2 <- ggplot(f2, aes(year, n, colour = series)) +
  geom_line(linewidth = 1.2) +
  geom_hline(yintercept = c(30, 100), linetype = "dotted", colour = "grey50") +
  scale_y_log10(limits = c(3, 60000), labels = comma) +
  scale_colour_manual(values = c("#2c7fb8", "#4c9a2a")) +
  labs(x = "Monitoring interval between samplings (years)",
       y = "Samples needed (log scale)",
       title = "Waiting longer is the only practical way to make the change detectable",
       colour = NULL) +
  theme_bw() + theme(legend.position = c(0.68, 0.9))
ggsave(file.path(out_dir, "samples_vs_interval.png"), p2, width = 9.5, height = 6.3, dpi = 150)

cat(sprintf("Cover crop reaches <= 100 samples at %d yr\n",
            yrs[which(sapply(rate_cc * yrs, n_req, S = S_cc) <= 100)[1]]))

# ---------------------------------------------------------------
# Figure 3: depth dilution (PSCB, 1996-2018)
# ---------------------------------------------------------------
depths <- c(soc_0_10 = "0-10 cm", soc_0_20 = "0-20 cm", soc_0_30 = "0-30 cm")
f3 <- do.call(rbind, lapply(names(depths), function(col) {
  ch <- paired_change(col, 1996, 2018)
  data.frame(depth = depths[[col]], mean = mean(ch), S = sd(ch),
             n = n_req(sd(ch), mean(ch)))
}))
print(f3)
p3 <- ggplot(f3, aes(depth, n, fill = depth)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%d samples\nchange = %.2f, S = %.1f", n, mean, S)),
            vjust = -0.3, size = 3.4) +
  scale_fill_manual(values = c("#74add1", "#4575b4", "#313695"), guide = "none") +
  scale_y_continuous(limits = c(0, 300)) +
  labs(x = "Depth increment composited",
       y = "Samples needed to detect the observed change",
       title = "Measuring deeper dilutes the signal (Saskatchewan No-Till, 1996-2018)") +
  theme_bw()
ggsave(file.path(out_dir, "depth_dilution.png"), p3, width = 8, height = 5.6, dpi = 150)

# ---------------------------------------------------------------
# Deduction table (VM0042 Eq 74)
# ---------------------------------------------------------------
ded <- data.frame(
  practice   = c("No-till, Saskatchewan", "Cover crop, Ontario"),
  change_5yr = c(d5_nt, d5_cc),
  S          = c(S_nt, S_cc),
  n_100pct   = c(n_for_deduction(S_nt, d5_nt, 1.0), n_for_deduction(S_cc, d5_cc, 1.0)),
  n_50pct    = c(n_for_deduction(S_nt, d5_nt, 0.5), n_for_deduction(S_cc, d5_cc, 0.5)),
  n_20pct    = c(n_for_deduction(S_nt, d5_nt, 0.2), n_for_deduction(S_cc, d5_cc, 0.2))
)
print(ded)

# 5-year power-analysis headline numbers
cat(sprintf("5-yr samples at 90%% power: cover crop = %d, no-till = %d\n",
            n_req(S_cc, d5_cc), n_req(S_nt, d5_nt)))
