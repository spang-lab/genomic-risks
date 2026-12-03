# assembles the main figures from their panels and writes them as PLOS TIFFs. every panel is drawn
# at its final size by its own script, so run those first: this script only reads their PDFs and
# never rescales anything. the S1 Text volcanoes (results/misc/genie/genie_volcanoes.pdf) need no
# assembly and go into S1 Text as they are

# load packages
library(pdftools)

# source helper functions
source("src/helpers.R")

# set geometry shared by all figures with respect to PLOS requirements
fig_w <- 7.5          # full PLOS page width
dpi <- 600          # 300-600 allowed

# check whether arial actually exists
check_font("Arial")

##### Fig 1: flowchart (A) over two R panels (B, C)
fig1_h <- 7.5           # total height, max 8.75 in
h_A <- fig1_h * 2/3  # panel A: 7.5 x 5.0 in
h_BC <- fig1_h - h_A  # panels B and C: 3.75 x 2.5 in each

# read individual panel plots
A <- read_panel("docs/plos_risk_flowchart.pdf", width_in = fig_w, height_in = h_A, dpi = dpi)
B <- read_panel("results/misc/main/main_score_by_event_count.pdf", width_in = fig_w / 2, height_in = h_BC, dpi = dpi)
C <- read_panel("results/misc/bootstrap/bootstrap_risk_contour.pdf", width_in = fig_w / 2, height_in = h_BC, dpi = dpi)

# assemble; coordinates in inches from the top-left corner
write_plos_tiff("docs/Fig1.tif", width = fig_w, height = fig1_h, dpi = dpi, draw = function() {
  place_panel(A, x = 0, y = 0, w = fig_w, h = h_A)
  place_panel(B, x = 0, y = h_A, w = fig_w / 2, h = h_BC)
  place_panel(C, x = fig_w / 2, y = h_A, w = fig_w / 2, h = h_BC)
  panel_label("A", x = 0, y = 0)
})

##### Fig 2: two-part flowchart (A, B) over the forest plot (C)
h_top <- 4.0            # the slide: 7.5 x 4.0 in
y_B <- 2.0            # where the second flowchart part starts on the slide
forest_file <- "results/misc/genie/genie_forest.pdf"

# the forest is as tall as its rows need, rounded up to 1/8 in by its script, so its height is read
# off the PDF rather than set here. write_plos_tiff() stops if the total passes 8.75 in
h_forest <- pdf_pagesize(forest_file)$height / 72

# read individual panel plots
top <- read_panel("docs/plos_genie_flowchart.pdf", width_in = fig_w, height_in = h_top, dpi = dpi)  # placeholder path
forest <- read_panel(forest_file, width_in = fig_w, height_in = h_forest, dpi = dpi)

# assemble; coordinates in inches from the top-left corner
write_plos_tiff("docs/Fig2.tif", width = fig_w, height = h_top + h_forest, dpi = dpi, draw = function() {
  place_panel(top, x = 0, y = 0, w = fig_w, h = h_top)
  place_panel(forest, x = 0, y = h_top, w = fig_w, h = h_forest)
  panel_label("A", x = 0, y = 0)
  panel_label("B", x = 0, y = y_B)
  panel_label("C", x = 0, y = h_top)
})

cat(sprintf("Fig 2: %.2f x %.3f in\n", fig_w, h_top + h_forest))

##### Fig 3: one prognostic item's oncoprint (A) and Kaplan-Meier curves (B) over the prognostic
##### overview table (C)
example_id <- 1412   # the item src/cox_example_panels.R draws its panels for
onco_file <- sprintf("results/misc/cox/example_%d_oncoprint.pdf", example_id)
km_file <- sprintf("results/misc/cox/example_%d_km.pdf", example_id)
overview_file <- "results/misc/cox/prognostic_overview.pdf"

# the table is as tall as its rows and notes need, and the two example panels as tall as the figure's
# 8.25 in leave above it, so both heights are read off the PDFs
h_examples <- pdf_pagesize(onco_file)$height / 72
h_overview <- pdf_pagesize(overview_file)$height / 72

# read individual panel plots
onco <- read_panel(onco_file, width_in = fig_w / 2, height_in = h_examples, dpi = dpi)
km <- read_panel(km_file, width_in = fig_w / 2, height_in = h_examples, dpi = dpi)
overview <- read_panel(overview_file, width_in = fig_w, height_in = h_overview, dpi = dpi)

# assemble; coordinates in inches from the top-left corner
write_plos_tiff("docs/Fig3.tif", width = fig_w, height = h_examples + h_overview, dpi = dpi, draw = function() {
  place_panel(onco, x = 0, y = 0, w = fig_w / 2, h = h_examples)
  place_panel(km, x = fig_w / 2, y = 0, w = fig_w / 2, h = h_examples)
  place_panel(overview, x = 0, y = h_examples, w = fig_w, h = h_overview)
  panel_label("A", x = 0, y = 0)
  panel_label("B", x = fig_w / 2, y = 0)
  panel_label("C", x = 0, y = h_examples)
})

cat(sprintf("Fig 3: %.2f x %.3f in\n", fig_w, h_examples + h_overview))
