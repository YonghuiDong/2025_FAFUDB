library(tidyverse)
library(WeightedTreemaps)
library(officer)
library(rvg)

#(1) Settings ==================================================================
input_file  <- "Data/DB_PlantInfor/PlantInfor.csv"
output_dir  <- "Figure"
top_n <- 25
seed_value <- 42
fig_width <- 10
fig_height<- 10   
order_label_size <- 1.7
title_size <- 1.55
base_palette <- c(
  "#6F8FAF", 
  "#98AF9B", 
  "#C3A874", 
  "#A896B8"
  )

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

#(2) Helper functions ----------------------------------------------------------
modal_nonempty <- function(x) {
  x %>%
    as.character() %>%
    str_trim() %>%
    discard(~ is.na(.x) || .x == "") %>%
    table() %>%
    sort(decreasing = TRUE) %>%
    names() %>%
    first() %>%
    replace_na("")
}

blend_with_white <- function(col, amount) {
  rgb_mat <- col2rgb(col) / 255
  mixed   <- rgb_mat * (1 - amount) + amount
  rgb(mixed[1, 1], mixed[2, 1], mixed[3, 1])
}

#(3) Data import and cleaning ==================================================
plant_raw <- read_csv(input_file, show_col_types = FALSE)

plant_clean <- plant_raw %>%
  rename_with(str_trim) %>%
  filter(Backbone == "WFO Plant List 2025-12") %>%
  transmute(
    Genus  = str_trim(as.character(Genus)),
    Family = str_trim(as.character(Family)),
    Order  = str_trim(as.character(Order)),
    Class  = str_trim(as.character(Class)),
    Count  = suppressWarnings(as.numeric(Count))) %>%
  filter(
    !is.na(Genus),  Genus  != "",
    !is.na(Family), Family != "",
    !is.na(Order),  Order  != "",
    !is.na(Count),  Count  > 0)

# merge duplicated genera ------------------------------------------------------
genus_merged <- plant_clean %>%
  group_by(Genus) %>%
  summarise(
    Count  = sum(Count, na.rm = TRUE),
    Family = modal_nonempty(Family),
    Order  = modal_nonempty(Order),
    Class  = modal_nonempty(Class),
    .groups = "drop")

# summaries --------------------------------------------------------------------
family_summary <- genus_merged %>%
  group_by(Order, Family) %>%
  summarise(
    genera    = n_distinct(Genus),
    standards = sum(Count, na.rm = TRUE),
    .groups   = "drop")

order_summary <- family_summary %>%
  group_by(Order) %>%
  summarise(
    families  = n_distinct(Family),
    genera    = sum(genera),
    standards = sum(standards),
    .groups   = "drop") %>%
  arrange(desc(genera), desc(families), desc(standards), Order)

# top orders -------------------------------------------------------------------
top_orders <- order_summary %>%
  slice_head(n = top_n) %>%
  mutate(order_rank  = row_number(),
         Order_label = paste0(Order, "\n", "F", families, " | ", "G", genera, " | ", "C", standards))

family_top <- family_summary %>%
  semi_join(top_orders, by = "Order") %>%
  left_join(top_orders %>%
              select(Order, Order_label, order_rank, order_genera = genera, n_families   = families), 
            by = "Order") %>%
  group_by(Order) %>%
  arrange(desc(genera), desc(standards), Family, .by_group = TRUE) %>%
  mutate(family_rank = row_number(), cell_area   = order_genera / n_families) %>%
  ungroup() %>%
  arrange(order_rank, family_rank)

# color assignment -------------------------------------------------------------
g_min <- min(top_orders$genera)
g_max <- max(top_orders$genera)

top_orders <- top_orders %>%
  mutate(size_norm = if (g_max == g_min) 1 else (genera - g_min) / (g_max - g_min),
         base_colour = base_palette[(order_rank - 1) %% length(base_palette) + 1],
         order_whitening = 0.40 - 0.30 * size_norm,
         order_fill = map2_chr(base_colour, order_whitening,blend_with_white))

order_levels <- top_orders$Order_label
order_palette <- top_orders %>%
  arrange(order_rank) %>%
  pull(order_fill)

family_top <- family_top %>%
  mutate(Order_label = factor(Order_label, levels = order_levels, ordered = TRUE)) %>%
  arrange(Order_label, family_rank)

stopifnot(
  identical(levels(family_top$Order_label), order_levels),
  length(order_palette) == length(order_levels)
)

#(4) Plot treemap ==============================================================
set.seed(42)
tm <- voronoiTreemap(data = family_top,
                     levels = c("Order_label", "Family"),
                     fun = sum,
                     sort = FALSE,
                     filter = 0,
                     cell_size = "cell_area",
                     shape = "circle",
                     maxIteration = 200,
                     error_tol = 0.008,
                     convergence = "slow",
                     seed = seed_value,
                     positioning = c("clustered_by_area", "regular"),
                     verbose = TRUE)

# drawing ----------------------------------------------------------------------
draw_round_treemap <- function() {
  drawTreemap(treemap = tm,
              levels = c(1, 2),
              color_type = "categorical",
              color_level = 1,
              color_palette = order_palette,
              border_level = c(1, 2),
              border_size = c(7.5, 1.1),
              border_color = c("#FFFFFF", "#D2D7DD"),
              label_level  = 1,
              label_size  = order_label_size,
              label_color  = "#4E5D69",
              label_autoscale = TRUE,
              title = "Voronoi treemap of plant-source coverage",
              title_size = title_size,title_color = "#1C232B",
              legend = FALSE,
              width = 0.9,
              height = 0.9)
  }

# export figures ---------------------------------------------------------------
ppt <- read_pptx() %>%
  add_slide(layout = "Blank", master = "Office Theme") %>%
  ph_with(value = dml(code = { draw_round_treemap() }),
          location = ph_location_fullsize())

print(ppt,target = file.path(output_dir, "voronoi_treemap_round_top25.pptx"))

