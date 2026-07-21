
library(tidyverse)
library(scales)

# 1. Read the cleaned retention-time dataset ===================================
rt_data <- read_csv("Data/SystemInspection/Neg/RT.csv",show_col_types = FALSE)

# 2. Calculate RT variation relative to each metabolite's median RT ============
rt_heatmap_data <- rt_data %>%
  group_by(metabolite) %>%
  mutate(
    median_rt = median(rt, na.rm = TRUE),
    median_rt_sec = median_rt * 60,
    rt_deviation_seconds = (rt - median_rt) * 60,
    rt_deviation_label = sprintf("%d", round(rt_deviation_seconds, digits = 0))
  ) %>%
  ungroup()

# 3. Order metabolites according to their median RT ============================
metabolite_order <- rt_heatmap_data %>%
  distinct(metabolite, median_rt) %>%
  arrange(median_rt)

# 4. Create compact metabolite labels ==========================================
label_df <- metabolite_order %>%
  mutate(
    display_name = recode(
      metabolite,
      "Epigallocatechin gallate (EGCG)" = "EGCG",
      "L-phenylalanine" = "L-Phenylalanine",
      "Cis-p-coumaric acid" = "cis-p-Coumaric acid",
      "Trans-ferulic acid" = "trans-Ferulic acid",
      .default = metabolite),
    y_label = paste0(display_name, " (", sprintf("%.1f", median_rt * 60), " s)")
  )

rt_heatmap_data <- rt_heatmap_data %>%
  left_join(
    label_df %>%
      select(metabolite, y_label), by = "metabolite") %>%
  mutate(
    y_label = factor(y_label, levels = rev(label_df$y_label))
  )

# 5. Generate the heatmap ======================================================
rt_heatmap <- ggplot(rt_heatmap_data, 
                     aes(x = batch, y = y_label, fill = rt_deviation_seconds)
                     ) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = rt_deviation_label), size = 1.55) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "#F7F7F7",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-4.5, 4.5),
    oob = scales::squish,
    breaks = c(-4, -2, 0, 2, 4),
    name = expression(Delta * "RT from metabolite median (s)")
    ) +
  scale_x_continuous(breaks = c(1, 5, 10, 15, 20, 25, 30, 35, 38),expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  coord_fixed(ratio = 1, clip = "off") +
  labs(x = "QC batch", y = NULL) +
  guides(
    fill = guide_colorbar(
      title.position = "bottom",
      title.hjust = 0.5,
      barwidth = grid::unit(38, "mm"),
      barheight = grid::unit(2.5, "mm"),
      direction = "horizontal"
    )
  ) +
  theme_linedraw(base_size = 7, base_family = "Times New Roman") +
  theme(axis.text.x = element_text(size = 6, colour = "black"),
        axis.text.y = element_text(size = 5.6, colour = "black"),
        axis.title.x = element_text(size = 7, margin = margin(t = 2)),
        axis.ticks = element_line(linewidth = 0.3),
    axis.ticks.length = grid::unit(1.2, "mm"),
    legend.position = "bottom",
    legend.title = element_text(size = 6.5),
    legend.text = element_text(size = 6),
    plot.margin = margin(2, 2, 1, 2, unit = "mm")
  )

# 6. Save publication-quality versions

# Vector PDF
ggsave(
  filename = "Figure/Mix13_RT_deviation_heatmap_Neg.pdf",
  plot = rt_heatmap,
  width = 150,
  height = 72,
  units = "mm",
  device = cairo_pdf
)

# 600-dpi PNG
ggsave(
  filename ="Figure/Mix13_RT_deviation_heatmap_Neg.png",
  plot = rt_heatmap,
  width = 150,
  height = 72,
  units = "mm",
  dpi = 600,
  bg = "white"
)

#PPT object

library(officer)
library(rvg)
ppt <- read_pptx()
ppt <- add_slide(ppt, layout = "Title and Content")
ppt <- ph_with(ppt, value = dml(ggobj = rt_heatmap),
               location = ph_location_type(type = "body"))
print(ppt, target = "Figure/Mix13_RT_deviation_heatmap_Neg.pptx")
