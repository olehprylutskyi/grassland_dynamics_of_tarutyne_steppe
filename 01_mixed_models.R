# README ----
# Code for the analysis of vegetation cover and richness temporal trends in gry grassland plots of the Tarutynskyi Steppe, Ukraine, 2020–2025.
# Citation:
# Shapoval, V. V., Prylutskyi, O. V., Kuzemko, A. A., Kolomiychuk, V. P., Diakov, O. A. (2026). Temporal variation in total projective cover and species richness in plant communities of the Tarutynskyi Steppe under different nature management regimes: Monitoring results from 2020–2025. Biosphere Reserve "Askania Nova" Reports, 28, 116–134. [In Ukrainian]. https://doi.org/10.53904/1682-2374/2026-28/11
# Data source: cover_richness.csv (UTF-8 CSV, comma-separated, with headers in the first row)
# Dependencies: R 4.3.1, dplyr 1.1.3, tidyr 1.3.2, ggplot2 3.5.4, lmerTest 3.1-6, patchwork 1.1.2

# Environment preparation ----
# Reset R's environment
rm(list = ls())

# Load libraries
library(dplyr)
library(tidyr)
library(ggplot2)
library(lmerTest) # loads lme4; its lmer() adds Satterthwaite df and p-values

# Analysis settings
site_levels <- c("I", "II", "III", "IVa", "IVb", "V", "VI", "VII")
metric_labels_long <- c(
  cover = "Загальне проєктивне покриття, %",
  richness = "Видова насиченість, од. / 10 м²"
)
metric_labels_short <- c(
  cover = "ЗПП, %",
  richness = "ВН, од. / 10 м²"
)

# Shared text sizes and visual style for all figures (text sizes are in points).
theme_article <- theme_bw(base_size = 10) +
  theme(
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 9),
    strip.text = element_text(size = 10, face = "bold"),
    plot.title = element_text(size = 11),
    plot.subtitle = element_text(size = 9),
    plot.caption = element_text(size = 8),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 9)
  )

# Site inclusion rule for the mixed models:
# at least 3 plots surveyed in at least 5 of the 6 complete years (2020-2025),
# for both metrics
min_plots_per_year <- 3
min_years_per_site <- 5

# Read data and convert to long format
restoration_df <- read.csv(
  "./data/cover_richness.csv", check.names = FALSE, fileEncoding = "UTF-8"
  ) %>%
  # reshape the data from wide to long format
  pivot_longer(
    cols = matches("^[0-9]{4}$"), names_to = "year", values_to = "value"
    ) %>%
  # convert year to numeric, fix the site order
  mutate(
    year = as.numeric(year), site = factor(site, levels = site_levels)
    ) %>%
  # drop rows with NA values in the 'value' column (plot not surveyed in that year)
  drop_na(value) %>%
  # drop 2026 year, as incomplete sampling (only IVa and VI were surveyed)
  filter(year != 2026)

year_origin <- min(restoration_df$year, na.rm = TRUE)

# Distribution of values by site across all observed years ----
# Boxplots with detailed site labels
site_metric_boxplot_labels <- restoration_df %>%
  group_by(site, metric) %>%
  summarise(n = n(), .groups = "drop")

make_site_metric_boxplot <- function(metric_name) {
  labels <- site_metric_boxplot_labels %>%
    filter(metric == metric_name)
  site_labels <- setNames(
    paste(
      labels$site,
      paste0("n=", labels$n),
      sep = "\n"
      ),
    as.character(labels$site)
  )
  
  plot_data <- restoration_df %>%
    filter(metric == metric_name) %>%
    group_by(site) %>%
    mutate(is_outlier = value %in% boxplot.stats(value)$out) %>%
    ungroup()
  
  plot_data %>%
    ggplot(aes(x = site, y = value)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(aes(color = is_outlier), width = 0.25, alpha = 0.4, size = 1.5) +
    scale_color_manual(
      values = c(`FALSE` = "black", `TRUE` = "red"),
      guide = "none"
    ) +
    scale_x_discrete(labels = site_labels, drop = FALSE) +
    labs(
      x = NULL,
      y = metric_labels_long[[metric_name]]
    ) +
    theme_article
}

site_cover_boxplot_detailed <- make_site_metric_boxplot("cover")
site_richness_boxplot_detailed <- make_site_metric_boxplot("richness")

(site_metric_boxplot_detailed <- patchwork::wrap_plots(
  site_cover_boxplot_detailed,
  site_richness_boxplot_detailed,
  ncol = 1
))
ggsave("site_metric_boxplot_detailed.png", site_metric_boxplot_detailed,
       width = 16.6, height = 18, unit = "cm", dpi = 600)



# Mixed-effect models ----
# Per-site mixed models of a linear time trend with random intercepts for plot 
# and for year.
# The year random effect absorbs year-to-year variation shared by all plots of
# a site (weather signal). Plot IDs repeat between sites, so plot is only 
# meaningful within a site.

## Site inclusion rule ----
site_coverage <- restoration_df %>%
  count(site, metric, year, name = "n_plots") %>%
  group_by(site, metric) %>%
  summarise(n_years_ok = sum(n_plots >= min_plots_per_year), .groups = "drop")
print(site_coverage, n = Inf)

included_sites <- site_coverage %>%
  group_by(site) %>%
  summarise(ok = all(n_years_ok >= min_years_per_site), .groups = "drop") %>%
  filter(ok) %>%
  pull(site) %>%
  as.character()
message("Sites in the mixed models: ", paste(included_sites, collapse = ", "))

model_df <- restoration_df %>%
  # leave only sites that met conditions
  filter(site %in% included_sites) %>%
  # year as time since 1st survey (fixed effect) and as factor (random effect)
  mutate(year_from_origin = year - year_origin, year_f = factor(year))

# Plot-only model frame: I and VII are retained to display their observations and
# fitted lines, but are not included in the mixed-model analysis set above/below.
all_model_df <- restoration_df %>%
  mutate(year_from_origin = year - year_origin, year_f = factor(year))

## Fit per-site models ----
# One row per site x metric: slope with 95% CI (Satterthwaite df), and a variance partition.
# NB: if the year variance is estimated at zero (a boundary fit, as at II richness), the mixed
# model treats all plot-year values as independent, so df is large and the CI rests on the
# assumption of no year effect, which ~5 years cannot test. Report such cases with this caveat.
fit_site_model <- function(d) {
  d <- droplevels(d)
  # NB: the fitted object is called `fit`, not `model`: inside tibble() a later argument that
  # says `model` would pick up the list column created by `model = list(fit)`.
  fit <- lmer(value ~ year_from_origin + (1 | plot) + (1 | year_f), data = d)
  variance_components <- as.data.frame(VarCorr(fit))
  get_variance <- function(group) sum(variance_components$vcov[variance_components$grp == group])
  var_year <- get_variance("year_f")
  var_plot <- get_variance("plot")
  convergence_messages <- fit@optinfo$conv$lme4$messages
  gradient <- fit@optinfo$derivs$gradient
  max_gradient <- if (is.null(gradient) || length(gradient) == 0) NA_real_
                 else max(abs(gradient), na.rm = TRUE)
  slope_coef <- summary(fit)$coefficients["year_from_origin", ]
  year_slope <- slope_coef[["Estimate"]]
  slope_se <- slope_coef[["Std. Error"]]
  slope_df <- slope_coef[["df"]]
  critical_value <- qt(0.975, df = slope_df)
  tibble(
    model = list(fit),
    singular = isSingular(fit),
    convergence_status = if (length(convergence_messages) == 0) "OK" else "Warning",
    convergence_message = paste(convergence_messages, collapse = "; "),
    max_gradient = max_gradient,
    boundary_year = var_year < 1e-8,
    boundary_plot = var_plot < 1e-8,
    n_obs = nrow(d),
    n_years = nlevels(d$year_f),
    year_slope = year_slope,
    slope_se = slope_se,
    slope_df = slope_df,
    slope_p_value = slope_coef[["Pr(>|t|)"]], # unadjusted, exploratory
    ci_low = year_slope - critical_value * slope_se,
    ci_high = year_slope + critical_value * slope_se,
    # variance partition: linear trend vs year-to-year deviations vs plots vs residual
    var_trend = var(predict(fit, re.form = NA)),
    var_year = var_year,
    var_plot = var_plot,
    var_resid = sigma(fit)^2
  ) %>%
    # share of the between-year variation that is the linear trend
    # (a year variance estimated at exactly zero gives a trend share of 1: interpret with caution)
    mutate(trend_share = var_trend / (var_trend + var_year))
}

mixed_model_stats <- model_df %>%
  group_by(site, metric) %>%
  group_modify(~ fit_site_model(.x)) %>%
  ungroup()

mixed_model_stats %>%
  select(site, metric, n_obs, n_years, singular, year_slope, ci_low, ci_high, slope_df,
         slope_p_value, trend_share) %>%
  print(n = Inf)

mixed_model_diagnostics <- mixed_model_stats %>%
  mutate(
    boundary = case_when(
      boundary_year & boundary_plot ~ "Year; plot",
      boundary_year ~ "Year",
      boundary_plot ~ "Plot",
      TRUE ~ "—"
    )
  ) %>%
  select(
    site, metric, n_obs, n_years, singular, convergence_status,
    year_slope, ci_low, ci_high, slope_p_value, boundary, max_gradient
  ) %>%
  mutate(
    year_slope = round(year_slope, 2),
    ci_low = round(ci_low, 2),
    ci_high = round(ci_high, 2),
    slope_p_value = round(slope_p_value, 4),
    max_gradient = round(max_gradient, 4)
  )
print(mixed_model_diagnostics, n = Inf)

# Fit I and VII only for the visual trend panel; excluded from result.
plot_model_stats <- all_model_df %>%
  group_by(site, metric) %>%
  group_modify(~ fit_site_model(.x)) %>%
  ungroup() %>%
  mutate(
    evaluated = as.character(site) %in% included_sites,
    label = if_else(
      evaluated,
      paste0(
        sprintf("β = %+.1f\nДІ [%+.1f; %+.1f]", year_slope, ci_low, ci_high),
        if_else(singular, "\n*", "")
      ),
      "не оцінено"
    )
  )

## Plot site slopes ---- 
# Slope per site with 95% CI: how do trends differ among sites?
(site_slopes_forest <- mixed_model_stats %>%
   ggplot(aes(x = year_slope, y = site)) +
   geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
   geom_pointrange(
     aes(xmin = ci_low, xmax = ci_high,
     )
   ) +
   facet_wrap(
     ~ metric,
     scales = "free_x",
     labeller = labeller(metric = as_labeller(metric_labels_long))
   ) +
   scale_y_discrete(limits = rev) +
   labs(
     title = "",
     x = "Зміна за рік",
     y = "Полігон",
     subtitle = ""
   ) +
   theme_article
)
ggsave(
  "site_slopes_forest.png", site_slopes_forest,
  width = 16.6, height = 12, unit = "cm", dpi = 600
)

## Plot model predictions ----
# Plot raw observations with each model's fixed-effect trend and its slope [95% CI].
make_model_predictions <- function(stats_df) {
  bind_rows(lapply(seq_len(nrow(stats_df)), function(i) {
    model <- stats_df$model[[i]]
    year_range <- range(model.frame(model)$year_from_origin)
    prediction_data <- data.frame(
      year_from_origin = seq(year_range[[1]], year_range[[2]], length.out = 100)
    )
    fixed_terms <- delete.response(terms(model))
    fixed_design <- model.matrix(fixed_terms, data = prediction_data)
    fixed_effects <- fixef(model)
    fixed_covariance <- as.matrix(vcov(model))
    prediction_data$fit <- as.numeric(fixed_design %*% fixed_effects)
    prediction_se <- sqrt(diag(fixed_design %*% fixed_covariance %*% t(fixed_design)))
    critical_value <- qt(0.975, df = stats_df$slope_df[[i]])
    prediction_data$lower <- prediction_data$fit - critical_value * prediction_se
    prediction_data$upper <- prediction_data$fit + critical_value * prediction_se
    prediction_data %>%
      mutate(
        site = stats_df$site[[i]],
        metric = stats_df$metric[[i]],
        year = year_from_origin + year_origin
      )
  }))
}

mixed_model_predictions <- make_model_predictions(mixed_model_stats)
plot_model_predictions <- make_model_predictions(plot_model_stats) %>%
  mutate(evaluated = as.character(site) %in% included_sites)

(mixed_model_trends <-
    all_model_df %>%
    ggplot(aes(x = year, y = value)) +
    geom_ribbon(
      data = filter(plot_model_predictions, evaluated),
      aes(x = year, ymin = lower, ymax = upper),
      inherit.aes = FALSE,
      fill = "steelblue",
      alpha = 0.2
    ) +
    geom_ribbon(
      data = filter(plot_model_predictions, !evaluated),
      aes(x = year, ymin = lower, ymax = upper),
      inherit.aes = FALSE,
      fill = "red",
      alpha = 0.2
    ) +
    geom_line(
      data = filter(plot_model_predictions, evaluated),
      aes(x = year, y = fit),
      inherit.aes = FALSE,
      color = "steelblue",
      linewidth = 1
    ) +
    geom_line(
      data = filter(plot_model_predictions, !evaluated),
      aes(x = year, y = fit),
      inherit.aes = FALSE,
      color = "red",
      linewidth = 1
    ) +
    geom_point(alpha = 0.4) +
    geom_text(
      data = plot_model_stats,
      aes(x = Inf, y = Inf, label = label),
      inherit.aes = FALSE,
      hjust = 1.05,
      vjust = 1.1,
      size = 2.6
    ) +
    facet_grid(
      metric ~ site,
      scales = "free_y",
      labeller = labeller(
        metric = as_labeller(metric_labels_short)
      )
    ) +
    labs(
      title = "",
      x = "Рік",
      y = "Значення показника"
    ) +
    scale_x_continuous(breaks = c(2020, 2022, 2024)) +
    # head room so the labels do not cover the points
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
    theme_article +
    theme(axis.text.x = element_text(size = 7))
)

ggsave(
  "mixed_model_trends.png", mixed_model_trends,
  width = 22,
  height = 12,
  unit = "cm", dpi = 600
)



## Variance partition: year-to-year variation vs time itself ----
variance_partition <- mixed_model_stats %>%
  select(site, metric, var_trend, var_year, var_plot, var_resid) %>%
  pivot_longer(starts_with("var_"), names_to = "component", values_to = "variance") %>%
  group_by(site, metric) %>%
  mutate(share = variance / sum(variance)) %>%
  ungroup() %>%
  mutate(
    component = factor(
      component,
      levels = c("var_resid", "var_plot", "var_year", "var_trend"),
      labels = c("Залишкова", "Ефект ділянки", "Міжрічні відхилення", "Лінійний тренд")
    )
  )

(variance_partition_plot <- ggplot(
  variance_partition, 
  aes(x = site, y = share, fill = component)
  ) +
    geom_col() +
    facet_wrap(
      ~ metric,
      labeller = labeller(metric = as_labeller(metric_labels_short))
    ) +
    scale_fill_manual(values = c(
      "Лінійний тренд" = "#1b6ca8", "Міжрічні відхилення" = "#e69f00",
      "Ефект ділянки" = "#5aa469", "Залишкова" = "#d9d9d9"
    )) +
    labs(
      title = "",
      x = "Полігон", y = "Частка дисперсії", fill = NULL
    ) +
    theme_article
)
ggsave("variance_partition.png", variance_partition_plot, width = 16.6, height = 9, unit = "cm", dpi = 600)

## Model diagnostics ----
# Collect model residuals and fitted values for diagnostics.
# residual = conditional residual (after plot and year effects): should show no pattern.
model_residuals <- bind_rows(lapply(seq_len(nrow(mixed_model_stats)), function(i) {
  model <- mixed_model_stats$model[[i]]
  model_data <- model.frame(model)
  tibble(
    site = mixed_model_stats$site[[i]],
    metric = mixed_model_stats$metric[[i]],
    plot = model_data$plot,
    year_from_origin = model_data$year_from_origin,
    residual = residuals(model),
    standardized_residual = residuals(model) / sigma(model)
  )
}))


# Residual-over-time plot (marker shape to distinguish plots within each site).
(residuals_over_time_by_plot <- ggplot(
  model_residuals,
  aes(x = year_from_origin + year_origin, y = residual, group = plot)
) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_line(alpha = 0.5) +
    geom_point(aes(shape = factor(plot)), size = 2) +
    facet_grid(
      site ~ metric,
      scales = "free",
      labeller = labeller(
        metric = as_labeller(metric_labels_short)
      )
    ) +
    labs(x = "Рік", y = "Залишки моделі", title = "") +
    guides(shape = "none") +
    theme_article
)
ggsave("mixed_model_residuals_over_time_plots_highlighted.png", 
       residuals_over_time_by_plot,
       width = 16.6, height = 22, unit = "cm", dpi = 600)

# Q-Q plot for residuals
(residuals_qq <- ggplot(model_residuals, aes(sample = standardized_residual)) +
    stat_qq() +
    stat_qq_line() +
    facet_grid(
      site ~ metric,
      scales = "free",
      labeller = labeller(
        metric = as_labeller(metric_labels_short)
      )
    ) +
    labs(title = "", x = "Теоретичні квантилі", y = "Стандартизовані залишки") +
    theme_article
)
ggsave("mixed_model_residuals_qq.png", residuals_qq, width = 16.6, height = 22, 
       unit = "cm", dpi = 600)

## Relationship between cover and richness ----
# Both metrics trend and respond to the same years, so one raw correlation would mix levels.
# Spearman correlations (cover is recorded in 5% steps and sits near a ceiling) at two levels,
# after removing site differences; p-values treat pairs as independent: descriptive only.
cover_richness_wide <- model_df %>%
  select(site, plot, year, metric, value) %>%
  pivot_wider(names_from = metric, values_from = value) %>%
  drop_na(cover, richness)

# (a) among plots surveyed in the same site and year
among_plots <- cover_richness_wide %>%
  group_by(site, year) %>%
  mutate(cover = cover - mean(cover), richness = richness - mean(richness)) %>%
  ungroup() %>%
  mutate(level = "Між ділянками (полігон-рік)")

# (b) among years: site-year means, centred on the site mean
among_years <- cover_richness_wide %>%
  group_by(site, year) %>%
  summarise(cover = mean(cover), richness = mean(richness), .groups = "drop") %>%
  group_by(site) %>%
  mutate(cover = cover - mean(cover), richness = richness - mean(richness)) %>%
  ungroup() %>%
  mutate(level = "Між роками (середні полігону)")

cover_richness_levels <- bind_rows(among_plots, among_years)

cover_richness_cor <- cover_richness_levels %>%
  group_by(level) %>%
  group_modify(~ {
    cor_test <- suppressWarnings(
      cor.test(.x$cover, .x$richness, method = "spearman", exact = FALSE)
    )
    tibble(n = nrow(.x), rho = unname(cor_test$estimate), p_value = cor_test$p.value)
  }) %>%
  ungroup()
print(cover_richness_cor)

# (c) among sites: do sites with a larger cover trend also gain more species? (descriptive)
slopes_by_site <- mixed_model_stats %>%
  select(site, metric, year_slope) %>%
  pivot_wider(names_from = metric, values_from = year_slope)
print(slopes_by_site)

(cover_richness_plot <- ggplot(cover_richness_levels, aes(x = cover, y = richness, color = site)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray70") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray70") +
    geom_point(alpha = 0.8) +
    facet_wrap(~ level, scales = "free") +
    labs(
      title = "",
      x = "Відхилення покриття, в.п.",
      y = "Відхилення кількості видів, шт.",
      color = "Полігон"
    ) +
    theme_article
)
ggsave("cover_vs_richness.png", cover_richness_plot, width = 16.6, height = 10, unit = "cm", dpi = 600)

## Export tables and plot captions ----
write_output_csv <- function(data, path) {
  write.csv(data, path, row.names = FALSE, fileEncoding = "UTF-8")
}

write_output_csv(restoration_df, "analysis_data.csv")
write_output_csv(site_coverage, "site_coverage.csv")
write_output_csv(
  mixed_model_stats %>%
    select(
      site, metric, n_obs, n_years, singular, year_slope, slope_se, slope_df,
      slope_p_value, ci_low, ci_high, var_trend, var_year, var_plot, var_resid, trend_share
    ),
  "mixed_model_stats.csv"
)
write_output_csv(mixed_model_diagnostics, "mixed_model_diagnostics.csv")
write_output_csv(mixed_model_predictions, "mixed_model_predictions.csv")
write_output_csv(variance_partition, "variance_partition.csv")
write_output_csv(model_residuals, "mixed_model_residuals.csv")
write_output_csv(cover_richness_levels, "cover_richness_levels.csv")
write_output_csv(cover_richness_cor, "cover_richness_correlations.csv")
write_output_csv(slopes_by_site, "site_slopes.csv")

write_plot_caption <- function(file_stem, caption, interpretation) {
  writeLines(
    c(
      paste0("Підпис: ", caption),
      "",
      paste0("Коментар та інтерпретація: ", interpretation)
    ),
    paste0("caption_", file_stem, ".txt"),
    useBytes = TRUE
  )
}

write_plot_caption(
  "site_slopes_forest",
  paste(
    "Оцінені річні зміни проєктивного покриття та загальної кількості видів",
    "за полігонами за змішаними моделями; точки — β, відрізки — 95% довірчі інтервали."
  ),
  paste(
    "Інтервал, що перетинає нуль, узгоджується як із додатною, так і з від’ємною",
    "зміною. Оцінки ґрунтуються лише на 5–6 роках спостережень у кожному полігоні;",
    "частина моделей має сингулярне пристосування."
  )
)
write_plot_caption(
  "mixed_model_trends",
  paste(
    "Спостережувані значення та оцінені лінійні тренди проєктивного покриття",
    "і загальної кількості видів за полігонами. Суцільна лінія — оцінка тренду;",
    "заштрихована смуга — 95% довірчий інтервал для середнього тренду."
  ),
  paste(
    "β — оцінена зміна показника за один рік, а 95% ДІ — діапазон невизначеності",
    "цієї оцінки. Це зрозуміліше для порівняння напрямку й величини змін, ніж",
    "частка дисперсії тренду. Для частини моделей оцінки та інтервали слід",
    "трактувати обережно через сингулярні пристосування. Сингулярні моделі позначені",
    "зірочкою (*). Полігони I і VII показані лише як візуальні довідкові панелі:",
    "червоні лінії й смуги для них не є",
    "результатами оціненого мікс-моделюванням тренду й не використовуються в подальшому аналізі."
  )
)
write_plot_caption(
  "site_metric_boxplot_detailed",
  paste(
    "Розподіли проєктивного покриття (а) та кількості видів (б) за вісьмома",
    "полігонами за всіма наявними спостереженнями у 2020–2025 роках;",
    "підписи осі X містять код полігона, опис і кількість спостережень."
  ),
  paste(
    "Коробки показують медіану та міжквартильний інтервал, а вуса — розкид",
    "значень за стандартним правилом boxplot; точки за межами вусів є",
    "потенційними викидами. n наведено окремо для кожної метрики та полігона."
  )
)
write_plot_caption(
  "variance_partition",
  paste(
    "Описовий розподіл мінливості показників на лінійний тренд, міжрічні",
    "відхилення, відмінності між ділянками та залишкову мінливість."
  ),
  paste(
    "Частка лінійного тренду характеризує зміну середнього значення в часі;",
    "міжрічна компонента відображає спільні для року відхилення від цього тренду.",
    "Кожна оцінка міжрічної компоненти базується лише на 5–6 роках, тому графік",
    "призначений для опису, а не для сильних висновків."
  )
)
write_plot_caption(
  "mixed_model_residuals_over_time_plots_highlighted",
  paste(
    "Залишки змішаних моделей у часі за полігонами, показниками та ділянками."
  ),
  paste(
    "Залишки — відмінності спостережень від значень, передбачених моделлю з",
    "урахуванням випадкових ефектів ділянки й року. Систематичний часовий рисунок",
    "може вказувати на невраховану структуру моделі."
  )
)
write_plot_caption(
  "mixed_model_residuals_qq",
  paste(
    "Квантиль-квантильні графіки стандартизованих залишків змішаних моделей."
  ),
  paste(
    "Близькість точок до діагональної лінії узгоджується з нормальною формою",
    "розподілу залишків; відхилення, особливо на краях, можуть вказувати на",
    "асиметрію або нетипові спостереження."
  )
)
within_cor <- cover_richness_cor %>%
  filter(level == "Між ділянками (полігон-рік)")
between_cor <- cover_richness_cor %>%
  filter(level == "Між роками (середні полігону)")
write_plot_caption(
  "cover_vs_richness",
  paste(
    "Зв’язок між відхиленнями проєктивного покриття та кількості видів:",
    "між ділянками в межах того самого полігону й року та між річними середніми",
    "полігону після центрування."
  ),
  sprintf(
    paste(
      "Кореляції Спірмена близькі до нуля в обох зрізах (між ділянками:",
      "rho = %.2f, p = %.3f; між роками: rho = %.2f, p = %.3f).",
      "Зв’язок не виявлено; p-значення описові, оскільки пари спостережень",
      "не є повністю незалежними."
    ),
    within_cor$rho, within_cor$p_value, between_cor$rho, between_cor$p_value
  )
)

## Save results ----
# Save the mixed model summaries to a text file
summary_lines <- lapply(seq_len(nrow(mixed_model_stats)), function(i) {
  row <- mixed_model_stats[i, ]
  total_variance <- row$var_trend + row$var_year + row$var_plot + row$var_resid
  c(
    paste("Site:", row$site),
    paste("Metric:", row$metric),
    paste("Singular fit:", row$singular),
    sprintf(
      paste0(
        "Year slope: %.4f (SE %.4f; 95%% CI [%.4f, %.4f]; Satterthwaite df = %.1f; ",
        "unadjusted exploratory p = %.4g)"
      ),
      row$year_slope, row$slope_se, row$ci_low, row$ci_high, row$slope_df, row$slope_p_value
    ),
    sprintf(
      paste0(
        "Variance shares: linear trend %.2f, year-to-year %.2f, plot %.2f, residual %.2f; ",
        "trend share of between-year variation %.2f"
      ),
      row$var_trend / total_variance, row$var_year / total_variance,
      row$var_plot / total_variance, row$var_resid / total_variance, row$trend_share
    ),
    # printed only when the year variance is at the boundary (c() drops the NULL otherwise)
    if (row$var_year < 1e-8) {
      "NOTE: year variance estimated at zero; the CI assumes no year effect (not testable with ~5 years)."
    },
    capture.output(print(summary(row$model[[1]]))),
    ""
  )
})

writeLines(
  c(
    paste(
      "Per-site models: value ~ year_from_origin + (1 | plot) + (1 | year_f);",
      "slope df by Satterthwaite (lmerTest)."
    ),
    paste(
      "Effective sample size for a trend is the number of years (5-6 per site):",
      "treat p-values as exploratory, no multiplicity adjustment."
    ),
    "",
    "Per-site model diagnostics:",
    capture.output(print(as.data.frame(mixed_model_diagnostics), digits = 4)),
    "",
    "Cover-richness correlations (Spearman, descriptive):",
    capture.output(print(as.data.frame(cover_richness_cor), digits = 4)),
    "",
    unlist(summary_lines)
  ),
  "mixed_model_summaries.txt"
)

# End of script ----