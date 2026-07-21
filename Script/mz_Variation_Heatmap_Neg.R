library(tidyverse)
library(scales)

# 1. Read data and calculate ppm error =========================================
mz_data <- read_csv("Data/SystemInspection/Neg/mz.csv", show_col_types = FALSE) %>%
  mutate(
    ppm_error = (mz - theoretical_mz) / theoretical_mz * 1e6,
    ppm_label = sprintf("%d", round(ppm_error, digits = 0))
  )

# 2. Keep the original metabolite sequence from the input file =================
original_order <- mz_data %>%
  distinct(metabolite, theoretical_mz)

# 3. Build y-axis labels with theoretical m/z ==================================
label_df <- original_order %>%
  mutate(
    display_name = recode(
      metabolite,
      "Epigallocatechin gallate (EGCG)" = "EGCG",
      "L-phenylalanine" = "L-Phenylalanine",
      "Cis-p-coumaric acid" = "cis-p-Coumaric acid",
      "Trans-ferulic acid" = "trans-Ferulic acid",
      .default = metabolite
    ),
    y_label = paste0(display_name, " (", sprintf("%.4f", theoretical_mz), ")")
  )

mz_heatmap_data <- mz_data %>%
  left_join(label_df %>% select(metabolite, y_label), by = "metabolite") %>%
  mutate(
    y_label = factor(y_label, levels = rev(label_df$y_label))
  )

# 4. Draw the heatmap
mz_heatmap <- ggplot(mz_heatmap_data, aes(x = batch, y = y_label, fill = ppm_error)) +
  geom_tile(width = 1, height = 1, color = "white", linewidth = 0.35) +
  geom_text(aes(label = ppm_label), size = 1.5) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "#F7F7F7",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-7, 7),
    oob = scales::squish,
    breaks = c(-6, -3, 0, 3, 6),
    name = expression(italic(m/z) * " error relative to theoretical value (ppm)")
  ) +
  scale_x_continuous(breaks = c(1, 5, 10, 15, 20, 25, 30, 35, 38), expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  coord_fixed(ratio = 1, clip = "off") +
  labs(x = "QC batch", y = NULL) +
  guides(
    fill = guide_colorbar(
      title.position = "bottom",
      title.hjust = 0.5,
      barwidth = grid::unit(40, "mm"),
      barheight = grid::unit(2.5, "mm"),
      direction = "horizontal"
    )) +
  theme_linedraw(base_size = 7, base_family = "Arial") +
  theme(
    axis.text.x = element_text(size = 6, colour = "black"),
    axis.text.y = element_text(size = 5.6, colour = "black"),
    axis.title.x = element_text(size = 7, margin = margin(t = 2)),
    axis.ticks = element_line(linewidth = 0.3),
    axis.ticks.length = grid::unit(1.2, "mm"),
    legend.position = "bottom",
    legend.title = element_text(size = 6.5),
    legend.text = element_text(size = 6),
    plot.margin = margin(2, 2, 1, 2, unit = "mm")
  )

mz_heatmap

# 5. Save publication-quality versions
ggsave(
  filename = "Mix13_mz_ppm_heatmap_Neg.pdf",
  plot = mz_heatmap,
  width = 168,
  height = 76,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  filename = "Mix13_mz_ppm_heatmap_Neg.png",
  plot = mz_heatmap,
  width = 168,
  height = 76,
  units = "mm",
  dpi = 600,
  bg = "white"
)

#PPT object

library(officer)
library(rvg)
ppt <- read_pptx()
ppt <- add_slide(ppt, layout = "Title and Content")
ppt <- ph_with(ppt, value = dml(ggobj = mz_heatmap),
               location = ph_location_type(type = "body"))
print(ppt, target = "Figure/Mix13_mz_deviation_heatmap_Neg.pptx")
