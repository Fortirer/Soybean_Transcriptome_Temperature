# ============================================================
# SOYBEAN TEMPERATURE EXPERIMENT — JXB-STYLE BOXPLOTS
# Treatments: aCO2, eCO2, Temperature, eCO2 + temperature
# Input: Soybean_Temp.csv
#
# Added: biomass allocation
#   Root:shoot ratio            (CSV column "shootRoot")
#   Leaf / stem / root mass fraction (leaf-, stem-, roottotalbiomass)
# The three mass fractions share the same y axis side (left) and the
# same fixed scale (0.1-0.6) so they line up when assembled in PowerPoint.
# Each trait is saved as its own figure (Fig_<trait>.tiff/.pdf/.png).
# ============================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

# ---------------------------
# Packages
# ---------------------------
pkgs <- c("ggplot2", "dplyr", "multcompView", "patchwork", "cowplot", "grid")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) install.packages(missing_pkgs)

library(ggplot2)
library(dplyr)
library(multcompView)
library(patchwork)
library(cowplot)
library(grid)

# ---------------------------
# Input / output
# ---------------------------
file_candidates <- c(
  "Soybean_Temp.csv",
  file.path("upload", "Soybean_Temp.csv")
)
file_in <- file_candidates[file.exists(file_candidates)][1]

if (is.na(file_in)) {
  stop("Soybean_Temp.csv was not found in the working directory or upload folder.")
}

outdir <- "Soybean_Temperature_JXB_boxplots"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------
# Read and clean data
# ---------------------------
df <- read.csv(
  file_in,
  sep = ";",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM",
  na.strings = c("", " ", "NA", "NaN")
)

names(df) <- trimws(names(df))
if (!"Trataments" %in% names(df)) stop("Column 'Trataments' was not found.")

# Rename the CSV columns to clear names used throughout the script.
# NOTE: the CSV column "shootRoot" is root / shoot (e.g. 1.9 / (3.7 + 2.5) = 0.31),
# so it is labelled Root:shoot here.
column_map <- c(
  "Stems" = "Stem",
  "Roots" = "Root",
  "TotalBiomass" = "Total biomass",
  "SoilMoisture" = "Soil moisture",
  "Foliarwax" = "Leaf wax",
  "L_Starch" = "Starch",
  "L_Glucose" = "Glucose",
  "L_Frutose" = "Fructose",
  "L_Sucrose" = "Sucrose",
  "L_Raffinose" = "Raffinose",
  "shootRoot" = "Root:shoot",
  "leaftotalbiomass" = "Leaf mass fraction",
  "stemtotalbiomass" = "Stem mass fraction",
  "roottotalbiomass" = "Root mass fraction"
)

for (old_name in names(column_map)) {
  if (old_name %in% names(df)) names(df)[names(df) == old_name] <- column_map[[old_name]]
}

# ---------------------------
# Treatments: normalize labels from Soybean_Temp.csv
# ---------------------------
raw_trt <- trimws(as.character(df$Trataments))

# Convert to lower case BEFORE removing special characters.
# Otherwise labels such as "Amb" would incorrectly become "mb".
trt_key <- gsub("[^a-z0-9]", "", tolower(raw_trt))

treatment_map <- c(
  "amb" = "aCO2",
  "aco2" = "aCO2",
  "ambient" = "aCO2",
  "elev" = "eCO2",
  "eco2" = "eCO2",
  "elevated" = "eCO2",
  "temp" = "Temperature",
  "temperature" = "Temperature",
  "elevtemp" = "eCO2_temperature",
  "eco2temp" = "eCO2_temperature",
  "eco2temperature" = "eCO2_temperature",
  "elevatedtemperature" = "eCO2_temperature"
)

df$Trataments <- unname(treatment_map[trt_key])

# Ignore completely empty rows at the end of the CSV, but still report
# genuinely unrecognized non-empty treatment labels.
empty_treatment <- is.na(raw_trt) | raw_trt == ""
bad <- unique(raw_trt[is.na(df$Trataments) & !empty_treatment])
if (length(bad) > 0) {
  stop("Unrecognized treatment labels: ", paste(bad, collapse = ", "))
}

df <- df[!empty_treatment, , drop = FALSE]

trt_levels <- c("aCO2", "eCO2", "Temperature", "eCO2_temperature")
df$Trataments <- factor(df$Trataments, levels = trt_levels)

message("Input: ", normalizePath(file_in))
print(table(df$Trataments, useNA = "ifany"))

# Temperature palette: ambient/elevated CO2 in white/grey; warming in red tones.
cols <- c(
  "aCO2" = "white",
  "eCO2" = "#BFBFBF",
  "Temperature" = "#E7A6A1",
  "eCO2_temperature" = "#BF5669"
)

legend_labels <- c(
  "aCO2" = expression(aCO[2]),
  "eCO2" = expression(eCO[2]),
  "Temperature" = "Temperature",
  "eCO2_temperature" = expression(eCO[2]~"+ temperature")
)

# ---------------------------
# Variables
# ---------------------------
vars <- c(
  "Leaves", "Stem", "Root", "Total biomass", "SLA",
  "Root:shoot", "Leaf mass fraction", "Stem mass fraction", "Root mass fraction",
  "Nleaves", "Nflowers", "Leaf wax", "Soil moisture",
  "A", "gs", "Ci", "E",
  "Starch", "Glucose", "Fructose", "Sucrose", "Raffinose"
)

missing_vars <- setdiff(vars, names(df))
if (length(missing_vars) > 0) {
  warning("Variables absent and skipped: ", paste(missing_vars, collapse = ", "))
}
vars <- intersect(vars, names(df))
if (length(vars) == 0) stop("None of the requested variables was found.")

to_numeric <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub(",", ".", x, fixed = TRUE)
  suppressWarnings(as.numeric(x))
}
for (v in vars) df[[v]] <- to_numeric(df[[v]])

# Optional manual upper limits. Use NA for automatic scaling.
y_max <- c(
  "Leaves" = 14, "Stem" = 14, "Root" = 14,
  "Total biomass" = NA, "SLA" = NA,
  "Root:shoot" = 0.8,
  "Leaf mass fraction" = 0.6, "Stem mass fraction" = 0.6, "Root mass fraction" = 0.6,
  "Nleaves" = NA, "Nflowers" = NA,
  "Leaf wax" = NA, "Soil moisture" = 70,
  "A" = 30, "gs" = 0.7, "Ci" = NA, "E" = NA,
  "Starch" = NA, "Glucose" = 25, "Fructose" = 25,
  "Sucrose" = 1.2, "Raffinose" = 0.8
)

# Optional manual lower limits. Traits not listed start at 0
# (gs and Raffinose keep their small negative margin).
# The three mass fractions share 0.1-0.6 so the panels are directly comparable.
y_min <- c(
  "Root:shoot" = 0,
  "Leaf mass fraction" = 0.1, "Stem mass fraction" = 0.1, "Root mass fraction" = 0.1
)

# Place these y axes on the right in the combined panel.
# The allocation traits are NOT listed, so they all keep the y axis on the left.
right_axis_vars <- c("gs", "E", "Sucrose", "Raffinose","Root mass fraction","Stem mass fraction")

ylabs <- list(
  Leaves = expression("Leaves"~(g~DW)),
  Stem = expression("Stem"~(g~DW)),
  Root = expression("Root"~(g~DW)),
  `Total biomass` = expression("Total biomass"~(g~DW)),
  SLA = expression("SLA"~(cm^2~g^{-1})),
  `Root:shoot` = expression("Root:shoot ratio"~(g~g^{-1})),
  `Leaf mass fraction` = expression("Leaf mass fraction"~(g~g^{-1})),
  `Stem mass fraction` = expression("Stem mass fraction"~(g~g^{-1})),
  `Root mass fraction` = expression("Root mass fraction"~(g~g^{-1})),
  Nleaves = "Number of leaves",
  Nflowers = "Number of flowers",
  `Leaf wax` = expression("Leaf wax"~(mu*g~cm^{-2})),
  `Soil moisture` = "Soil moisture (%)",
  A = expression(A~(mu*mol~CO[2]~m^{-2}~s^{-1})),
  gs = expression(g[s]~(mol~H[2]*O~m^{-2}~s^{-1})),
  Ci = expression(C[i]~(mu*mol~CO[2]~mol^{-1})),
  E = expression(E~(mmol~H[2]*O~m^{-2}~s^{-1})),
  Starch = expression("Starch"~(mu*g~mg^{-1}~DW)),
  Glucose = expression("Glucose"~(mu*g~mg^{-1}~DW)),
  Fructose = expression("Fructose"~(mu*g~mg^{-1}~DW)),
  Sucrose = expression("Sucrose"~(mu*g~mg^{-1}~DW)),
  Raffinose = expression("Raffinose"~(mu*g~mg^{-1}~DW))
)

theme_jxb <- function() {
  theme_classic(base_size = 16, base_family = "sans") +
    theme(
      text = element_text(family = "sans", face = "bold", colour = "black"),
      axis.title = element_text(size = 18, face = "bold"),
      axis.text.y = element_text(size = 17, face = "bold"),
      axis.text.x = element_blank(),
      axis.line = element_blank(),
      axis.ticks = element_line(linewidth = 1, colour = "black"),
      axis.ticks.length = unit(0.22, "cm"),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.1),
      legend.position = "none",
      aspect.ratio = 1.05
    )
}

# ---------------------------
# One-way ANOVA and Tukey HSD
# Highest treatment mean always receives "a".
# ---------------------------
get_stats <- function(data, var, alpha = 0.05) {
  sub <- data[, c("Trataments", var)]
  names(sub) <- c("trt", "y")
  sub <- sub[!is.na(sub$trt) & is.finite(sub$y), , drop = FALSE]
  sub$trt <- droplevels(sub$trt)

  if (nlevels(sub$trt) < 2) {
    ans <- data.frame(Trataments = levels(sub$trt), Letters = "a")
    ans$Trataments <- factor(ans$Trataments, levels = trt_levels)
    return(list(letters_df = ans, p_value = NA_real_, tukey = NULL))
  }

  fit <- aov(y ~ trt, data = sub)
  p_value <- summary(fit)[[1]][["Pr(>F)"]][1]
  tk <- TukeyHSD(fit)
  pvals <- tk$trt[, "p adj"]
  names(pvals) <- rownames(tk$trt)
  original <- multcompView::multcompLetters(pvals, threshold = alpha)$Letters

  means <- tapply(sub$y, sub$trt, mean, na.rm = TRUE)
  symbols <- unique(unlist(strsplit(unname(original), "")))
  symbol_max <- vapply(symbols, function(s) {
    max(means[names(original)[grepl(s, original, fixed = TRUE)]], na.rm = TRUE)
  }, numeric(1))
  old_order <- names(sort(symbol_max, decreasing = TRUE))
  letter_map <- setNames(letters[seq_along(old_order)], old_order)
  converted <- vapply(original, function(x) {
    paste0(letter_map[strsplit(x, "")[[1]]], collapse = "")
  }, character(1))

  ans <- data.frame(Trataments = names(converted), Letters = unname(converted))
  ans$Trataments <- factor(ans$Trataments, levels = trt_levels)
  ans <- ans[order(ans$Trataments), , drop = FALSE]
  list(letters_df = ans, p_value = p_value, tukey = tk)
}

# ---------------------------
# Plot one trait
# ---------------------------
plot_trait <- function(var, show_legend = FALSE, save_files = TRUE) {
  plot_df <- df %>%
    select(Trataments, all_of(var)) %>%
    rename(Value = all_of(var)) %>%
    filter(!is.na(Trataments), is.finite(Value))

  if (nrow(plot_df) == 0) stop("No valid values for ", var)

  sum_df <- plot_df %>%
    group_by(Trataments) %>%
    summarise(
      n = n(), mean = mean(Value), sd = sd(Value), se = sd(Value) / sqrt(n),
      q3 = quantile(Value, 0.75), iqr = IQR(Value),
      observed_max = max(Value), observed_min = min(Value), .groups = "drop"
    ) %>%
    mutate(whisker_max = pmin(observed_max, q3 + 1.5 * iqr))

  stats_res <- get_stats(df, var)
  sum_df <- left_join(sum_df, stats_res$letters_df, by = "Trataments")

  data_range <- diff(range(plot_df$Value, na.rm = TRUE))
  if (!is.finite(data_range) || data_range == 0) data_range <- max(abs(plot_df$Value), 1)

  # Small fixed offset keeps each letter close to its own upper whisker.
  sum_df <- sum_df %>% mutate(label_y = whisker_max + 0.045 * data_range)
  auto_upper <- max(sum_df$label_y, na.rm = TRUE) + 0.09 * data_range

  requested_upper <- if (var %in% names(y_max)) unname(y_max[var]) else NA_real_
  upper_limit <- if (is.na(requested_upper)) auto_upper else requested_upper
  upper_limit <- max(upper_limit, max(sum_df$label_y) + 0.06 * data_range)

  requested_lower <- if (var %in% names(y_min)) unname(y_min[var]) else NA_real_
  lower_limit <- if (!is.na(requested_lower)) {
    requested_lower
  } else if (var %in% c("gs", "Raffinose")) {
    -0.025 * upper_limit
  } else {
    0
  }
  if (any(plot_df$Value < lower_limit)) {
    warning(var, ": some values fall below the fixed lower y limit (", lower_limit, ").")
  }

  p_value <- stats_res$p_value
  p_text <- if (is.na(p_value)) {
    "italic(p) == NA"
  } else if (p_value < 0.001) {
    "italic(p) < 0.001"
  } else {
    paste0("italic(p) == ", formatC(p_value, format = "f", digits = 3))
  }

  axis_side <- if (var %in% right_axis_vars) "right" else "left"

  p <- ggplot(plot_df, aes(Trataments, Value, fill = Trataments)) +
    geom_boxplot(width = 0.52, linewidth = 0.9, colour = "black", outlier.shape = NA) +
    geom_text(
      data = sum_df, aes(Trataments, label_y, label = Letters),
      inherit.aes = FALSE, family = "sans", fontface = "bold", size = 5.2, vjust = 0
    ) +
    scale_fill_manual(values = cols, labels = legend_labels, drop = FALSE, name = NULL) +
    scale_x_discrete(labels = NULL, drop = FALSE, expand = expansion(add = 0.55)) +
    scale_y_continuous(position = axis_side, expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = c(lower_limit, upper_limit), clip = "off") +
    annotate(
      "text", x = 4, y = lower_limit + 0.97 * (upper_limit - lower_limit),
      label = p_text, parse = TRUE, family = "sans", size = 4.6,
      hjust = 1, vjust = 1
    ) +
    labs(x = NULL, y = ylabs[[var]]) +
    theme_jxb()

  if (show_legend) {
    p <- p + theme(
      legend.position = "bottom",
      legend.text = element_text(size = 13, face = "bold")
    )
  }

  if (save_files) {
    # "Root:shoot" -> "Root_shoot" (no colon in file names, Windows-safe)
    safe <- gsub("[^A-Za-z0-9]+", "_", var)
    ggsave(file.path(outdir, paste0("Fig_", safe, ".tiff")), p,
           width = 4.8, height = 4.8, units = "in", dpi = 600, compression = "lzw")
    ggsave(file.path(outdir, paste0("Fig_", safe, ".pdf")), p,
           width = 4.8, height = 4.8, units = "in", device = "pdf")
    ggsave(file.path(outdir, paste0("Fig_", safe, ".png")), p,
           width = 4.8, height = 4.8, units = "in", dpi = 600)
  }

  stats_out <- sum_df %>% transmute(
    Variable = var, Trataments, n, mean, sd, se, Letters,
    P_value = p_value, Y_axis_min = lower_limit, Y_axis_max = upper_limit,
    Y_axis_side = axis_side
  )
  list(plot = p, stats = stats_out, tukey = stats_res$tukey)
}

# ---------------------------
# Generate figures and tables
# ---------------------------
plot_list <- list()
stats_list <- list()
tukey_list <- list()

for (v in vars) {
  message("Generating: ", v)
  res <- tryCatch(plot_trait(v), error = function(e) {
    message("ERROR in ", v, ": ", conditionMessage(e)); NULL
  })
  if (!is.null(res)) {
    plot_list[[v]] <- res$plot
    stats_list[[v]] <- res$stats
    tukey_list[[v]] <- res$tukey
  }
}

if (length(plot_list) == 0) stop("No figure was generated.")

legend_source <- plot_trait(names(plot_list)[1], show_legend = TRUE, save_files = FALSE)$plot
shared_legend <- cowplot::get_legend(legend_source)

# Legend on its own, to paste under the panels in PowerPoint
ggsave(file.path(outdir, "Legend_only.png"), cowplot::ggdraw(shared_legend),
       width = 8, height = 0.6, units = "in", dpi = 600, bg = "white")
ggsave(file.path(outdir, "Legend_only.pdf"), cowplot::ggdraw(shared_legend),
       width = 8, height = 0.6, units = "in")

main_panel <- wrap_plots(plot_list, ncol = 4)
combined <- main_panel / wrap_elements(shared_legend) + plot_layout(heights = c(1, 0.08))
n_rows <- ceiling(length(plot_list) / 4)

ggsave(file.path(outdir, "Fig_combined_temperature_panel.pdf"), combined,
       width = 19.2, height = 4.8 * n_rows + 0.8, units = "in", limitsize = FALSE)
ggsave(file.path(outdir, "Fig_combined_temperature_panel.tiff"), combined,
       width = 19.2, height = 4.8 * n_rows + 0.8, units = "in",
       dpi = 600, compression = "lzw", limitsize = FALSE)
ggsave(file.path(outdir, "Fig_combined_temperature_panel.png"), combined,
       width = 19.2, height = 4.8 * n_rows + 0.8, units = "in",
       dpi = 600, limitsize = FALSE)

all_stats <- bind_rows(stats_list)
write.csv(all_stats, file.path(outdir, "ANOVA_Tukey_letters_temperature.csv"), row.names = FALSE)

means_out <- bind_rows(lapply(vars, function(v) {
  df %>% group_by(Trataments) %>% summarise(
    n = sum(!is.na(.data[[v]])),
    mean = mean(.data[[v]], na.rm = TRUE),
    median = median(.data[[v]], na.rm = TRUE),
    sd = sd(.data[[v]], na.rm = TRUE),
    se = sd(.data[[v]], na.rm = TRUE) / sqrt(sum(!is.na(.data[[v]]))),
    .groups = "drop"
  ) %>% mutate(Variable = v)
}))
write.csv(means_out, file.path(outdir, "Treatment_summary_temperature.csv"), row.names = FALSE)

cat(
  "\nFINISHED\n",
  "Figures and statistics saved in: ", normalizePath(outdir), "\n",
  "Traits generated: ", length(plot_list), "\n",
  sep = ""
)

