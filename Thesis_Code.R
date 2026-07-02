###############################################################################
##                                                                           ##
##   SYNGAP1 FIRST-NEIGHBOUR PPI MODULE: COMPLETE ANALYSIS PIPELINE          ##
##                                                                           ##
##   Author : Helma Caune                                                    ##
##   Date   : 16.07.2026.                                                    ##
##   R / igraph versions: see R_sessionInfo.txt written at the end           ##
##                                                                           ##
## --------------------------------------------------------------------------##
##                                                                           ##
##   WHAT THIS SCRIPT DOES (in order):                                       ##
##     1. Loads the 249-node property table from Drugst.One                  ##
##     2. Recalculates SPD (the exported SPD was corrupted) and finds        ##
##        the 10% / 25% / 50% retention cut-offs                             ##
##     3. Reads all GraphML exports from the SPD pruning sweep               ##
##     4. Computes topology metrics across all 27 distinct networks          ##
##     5. Produces the 4-panel trajectory figure                             ##
##     6. Compares the N26 core to the initial 249-node network              ##
##     7. IID-degree comparison — Wilcoxon test + boxplot figure +           ##
##        established  genes table                                           ##
##                                                                           ##
##   HOW TO RUN                                                              ##
##     Press Source (Ctrl + Shift + S).                                      ##
##     Two pop-up windows appear:                                            ##
##       1. Select the  Properties.xlsx file                                 ##
##       2. Select the folder containing your .graphml files                 ##
##     All outputs are written to "SYNGAP1_Analysis_Outputs" next to         ##
##    Properties.xlsx file.                                                  ##
##                                                                           ##
###############################################################################


## ===========================================================================
## SECTION 1 — PACKAGES
## ---------------------------------------------------------------------------
## Loads the packages used by the pipeline.
##
## igraph     — graph construction and topology metrics
## readxl     — reads the Properties.xlsx input table
## writexl    — writes result tables to .xlsx
## digest     — hashes each network's node set for de-duplication
## dplyr      — data manipulation (filter, mutate, summarise, join)
## ggplot2    — figure generation
## ===========================================================================

library(igraph)
library(readxl)
library(writexl)
library(digest)
library(rstudioapi)
library(dplyr)
library(ggplot2)

options(stringsAsFactors = FALSE, scipen = 999)


## ===========================================================================
## SECTION 2 — FILE PATHS
## ---------------------------------------------------------------------------
## Defines the input files and the output location. Results are written to a
## sub-folder of the base folder.
## ===========================================================================

## Base folder containing the inputs and the output location
base_folder <- "/Users/helmacaune/Desktop/Final Thesis/Outputfiles"

properties_file <- file.path(base_folder, "Properties.xlsx")           # property table

## Identify the GraphML sub-folder by matching its name
graphml_dir <- list.dirs(base_folder, recursive = FALSE)
graphml_dir <- graphml_dir[grepl("GRAPHML", graphml_dir, ignore.case = TRUE)]
if (length(graphml_dir) != 1) stop("Could not find exactly one GRAPHML folder inside base_folder.")
# folder containing the .graphml files
output_dir      <- file.path(base_folder, "SYNGAP1_Analysis_Outputs")  # output location

## Create the output folder if it does not exist
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

file.exists(properties_file)

## ===========================================================================
## SECTION 3 — LOAD AND CLEAN THE PROPERTIES TABLE; RECALCULATE SPD
## ---------------------------------------------------------------------------
## The Properties.xlsx export from Drugst.One contains one row per protein in
## the 249-node baseline network.
##
## The exported spd column contained values greater than 1, which the SPD
## definition does not permit; SPD was therefore recomputed from the degree
## columns as:
##   SPD = degreeInNetwork / degreeInPpi
##
## degreeInNetwork = edges of the protein within the displayed module
## degreeInPpi     = edges of the protein in the full IID background interactome
##
## Higher SPD indicates a protein whose interactions are concentrated within
## the module; lower SPD indicates a protein with most interactions outside it.
## ===========================================================================

## Read the property table from Excel
nodes_raw <- readxl::read_excel(properties_file, sheet = 1)

## Retain the required columns and coerce them to numeric.
## spd_raw holds the exported SPD for comparison only; it is not used in any
## analysis step.
nodes <- nodes_raw %>%
  dplyr::transmute(
    label           = as.character(label),
    degreeInNetwork = as.numeric(degreeInNetwork),
    degreeInPpi     = as.numeric(degreeInPpi),
    spd_raw         = as.numeric(spd)
  )

## Remove rows with missing values or non-positive background degree,
## recompute SPD, and add diagnostic flags.
nodes_clean <- nodes %>%
  dplyr::filter(!is.na(label), label != "",
                !is.na(degreeInNetwork), !is.na(degreeInPpi),
                degreeInPpi > 0) %>%
  dplyr::mutate(
    spd_calc           = degreeInNetwork / degreeInPpi,                 # recomputed SPD
    low_degree_spd1    = (spd_calc == 1 & degreeInPpi <= 2),            # SPD = 1 from very low background degree
    spd_import_problem = !is.na(spd_raw) &
      (spd_raw > 1 | abs(spd_raw - spd_calc) > 1e-9) # exported SPD inconsistent with recomputed value
  ) %>%
  dplyr::arrange(dplyr::desc(spd_calc), label)                         # highest SPD first

## Console summary and export
message("Usable nodes after cleaning: ", nrow(nodes_clean))
message("SPD range: ", round(min(nodes_clean$spd_calc), 4), " to ",
        round(max(nodes_clean$spd_calc), 4))
message("Rows with corrupted exported SPD: ", sum(nodes_clean$spd_import_problem))

writexl::write_xlsx(nodes_clean,
                    file.path(output_dir, "Nodes_Cleaned_SPD_Recalculated.xlsx"))


## ===========================================================================
## SECTION 4 — RETENTION CUT-OFFS (10%, 25%, 50%)
## ---------------------------------------------------------------------------
## Proteins are ranked by SPD from highest to lowest.
##
## At 10% retention the rank target is ceiling(0.10 * 249) = 25 proteins.
## Proteins tied at the boundary SPD value are retained, producing the
## 26-node retained set (N26).
##
## The 25% and 50% levels are sensitivity checks at more permissive thresholds.
##
## get_retention_cutoff() returns the cut-off SPD and the number of retained
## nodes for a given retention fraction; it is called for 0.10, 0.25 and 0.50.
## ===========================================================================

get_retention_cutoff <- function(df, fraction) {
  target_n   <- ceiling(fraction * nrow(df))
  ranked     <- dplyr::arrange(df, dplyr::desc(spd_calc), label)
  spd_cutoff <- ranked$spd_calc[target_n]           # SPD value at the target rank
  retained   <- dplyr::filter(df, spd_calc >= spd_cutoff)  # all nodes at or above that SPD
  data.frame(
    Retention_level     = paste0(fraction * 100, "%"),
    Target_n            = target_n,
    SPD_cutoff          = spd_cutoff,
    Boundary_ties       = sum(abs(df$spd_calc - spd_cutoff) < 1e-12),
    Observed_n_retained = nrow(retained),
    stringsAsFactors    = FALSE
  )
}

cutoff_table <- dplyr::bind_rows(
  get_retention_cutoff(nodes_clean, 0.10),
  get_retention_cutoff(nodes_clean, 0.25),
  get_retention_cutoff(nodes_clean, 0.50)
)

message("\nRetention cut-offs:")
print(cutoff_table)

## Extract the three cut-off SPD values
cutoff_10 <- cutoff_table$SPD_cutoff[cutoff_table$Retention_level == "10%"]
cutoff_25 <- cutoff_table$SPD_cutoff[cutoff_table$Retention_level == "25%"]
cutoff_50 <- cutoff_table$SPD_cutoff[cutoff_table$Retention_level == "50%"]

## Build the three retained node sets
retained_10 <- dplyr::filter(nodes_clean, spd_calc >= cutoff_10) %>%
  dplyr::arrange(dplyr::desc(spd_calc))
retained_25 <- dplyr::filter(nodes_clean, spd_calc >= cutoff_25) %>%
  dplyr::arrange(dplyr::desc(spd_calc))
retained_50 <- dplyr::filter(nodes_clean, spd_calc >= cutoff_50) %>%
  dplyr::arrange(dplyr::desc(spd_calc))

message("N26 core confirmed: ", nrow(retained_10), " nodes at SPD >= ", cutoff_10)

writexl::write_xlsx(
  list(Cutoff_summary = cutoff_table,
       Retained_10pct = retained_10,
       Retained_25pct = retained_25,
       Retained_50pct = retained_50),
  path = file.path(output_dir, "Retention_Cutoffs_And_Node_Sets.xlsx")
)



## Recomputed-SPD distribution within N26, excluding the seed protein.
n26_nonseed_spd <- retained_10$spd_calc[retained_10$label != "SYNGAP1"]
message("N26 non-seed SPD: median ", round(median(n26_nonseed_spd), 3),
        ", IQR ", round(quantile(n26_nonseed_spd, 0.25), 3), "-",
        round(quantile(n26_nonseed_spd, 0.75), 3),
        ", range ", round(min(n26_nonseed_spd), 3), "-", round(max(n26_nonseed_spd), 3))

## ===========================================================================
## SECTION 5 — PROVENANCE TABLE
## ---------------------------------------------------------------------------
## Records each step of the SPD sweep: the SPD cut-off applied, the node count
## reported by Drugst.One at that step (N_index), and the exact .graphml file
## exported. Embedding the table keeps the script a self-contained record in
## which every file traces to a specific SPD cut-off.
##
## In Drugst.One the SPD slider updates a preview; the prune is applied only
## after "Prune Network" is clicked. A file exported before that click retains
## the previous node count, so its actual N may differ from N_index. Section 8
## flags these cases.
## ===========================================================================

step_index <- read.table(header = TRUE, stringsAsFactors = FALSE, text = "
Step  SPD_cutoff  N_index  File
P0    0.112  249  drugstone_1781216964575.graphml
P1    0.117  221  drugstone_1781217099014.graphml
P2    0.122  197  drugstone_1781217150197.graphml
P3    0.127  177  drugstone_1781217181584.graphml
P4    0.132  156  drugstone_1781219681064.graphml
P5    0.137  141  drugstone_1781217245889.graphml
P6    0.142  120  drugstone_1781219713164.graphml
P7    0.147  108  drugstone_1781219749512.graphml
P8    0.152   99  drugstone_1781217338977.graphml
P9    0.157   91  drugstone_1781217358655.graphml
P10   0.162   86  drugstone_1781217379874.graphml
P11   0.167   76  drugstone_1781217407182.graphml
P12   0.172   71  drugstone_1781217428820.graphml
P13   0.177   62  drugstone_1781217443288.graphml
P14   0.182   58  drugstone_1781217459481.graphml
P15   0.187   56  drugstone_1781217479554.graphml
P16   0.192   49  drugstone_1781217692233.graphml
P17   0.197   45  drugstone_1781217707919.graphml
P18   0.202   43  drugstone_1781217725016.graphml
P19   0.207   40  drugstone_1781217738853.graphml
P20   0.212   40  drugstone_1781217760530.graphml
P21   0.217   37  drugstone_1781217773485.graphml
P22   0.222   36  drugstone_1781217788649.graphml
P23   0.227   33  drugstone_1781217806879.graphml
P24   0.232   32  drugstone_1781217818494.graphml
P25   0.237   31  drugstone_1781217833251.graphml
P26   0.242   30  drugstone_1781217846477.graphml
P27   0.247   30  drugstone_1781217866726.graphml
P28   0.252   27  drugstone_1781217958286.graphml
P29   0.257   26  drugstone_1781217992587.graphml
P30   0.262   23  drugstone_1781218026201.graphml
P31   0.267   23  drugstone_1781218045827.graphml
P32   0.272   22  drugstone_1781218061425.graphml
P33   0.277   21  drugstone_1781218206409.graphml
P34   0.282   19  drugstone_1781218232335.graphml
P35   0.287   19  drugstone_1781218251339.graphml
P36   0.292   19  drugstone_1781218270222.graphml
P37   0.297   19  drugstone_1781218284413.graphml
P38   0.302   17  drugstone_1781218302329.graphml
P39   0.307   16  drugstone_1781218316545.graphml
P40   0.312   14  drugstone_1781218336721.graphml
P41   0.317   13  drugstone_1781218400796.graphml
P42   0.322   12  drugstone_1781219776020.graphml
P43   0.327   12  drugstone_1781219808176.graphml
P44   0.332   12  drugstone_1781218418092.graphml
P45   0.337   12  drugstone_1781218468313.graphml
P46   0.342   12  drugstone_1781218484385.graphml
P47   0.347   12  drugstone_1781218500047.graphml
P48   0.352   12  drugstone_1781218514943.graphml
P49   0.357   12  drugstone_1781218548737.graphml
P50   0.362   11  drugstone_1781218562571.graphml
P51   0.367   11  drugstone_1781218577049.graphml
P52   0.372   11  drugstone_1781218611492.graphml
P53   0.377   11  drugstone_1781218627283.graphml
P54   0.382   11  drugstone_1781218639680.graphml
P55   0.387    9  drugstone_1781218661411.graphml
P56   0.392    9  drugstone_1781218754224.graphml
P57   0.397    9  drugstone_1781218785659.graphml
")


## ===========================================================================
## SECTION 6 — GRAPHML FILE CHECK
## ---------------------------------------------------------------------------
## Restricts the analysis to .graphml files documented in the provenance table.
## ===========================================================================

## All .graphml files in the folder (full paths)
graphml_files <- list.files(graphml_dir, pattern = "\\.graphml$",
                            full.names = TRUE, ignore.case = TRUE)

## Keep only the files listed in the provenance table
graphml_files <- graphml_files[basename(graphml_files) %in% step_index$File]

## Stop if no documented files matched; otherwise report the count
if (length(graphml_files) == 0) stop("No matched GraphML files found.")
message(length(graphml_files), " matched files will be analysed.")



## ===========================================================================
## SECTION 7 — HELPER FUNCTIONS
## ---------------------------------------------------------------------------
## Four functions used in Section 8: file reading, graph cleaning, node-set
## fingerprinting, and topology-metric computation.
## ===========================================================================

## read_drugstone_graphml()
## Some Drugst.One GraphML files contain duplicate <key> declarations, which
## the igraph parser does not accept. This reads the file as text, removes
## repeated key tags (keeping the first occurrence), and passes the result to
## igraph. Node and edge data are unchanged.
read_drugstone_graphml <- function(file) {
  txt       <- paste(readLines(file, warn = FALSE), collapse = "\n")
  keys      <- regmatches(txt, gregexpr("<key[^>]*/>", txt))[[1]]
  attr_name <- sub('.*attr\\.name="([^"]*)".*', "\\1", keys)
  for (k in keys[duplicated(attr_name)]) txt <- sub(k, "", txt, fixed = TRUE)
  tmp <- tempfile(fileext = ".graphml")
  writeLines(txt, tmp)
  g <- read_graph(tmp, format = "graphml")
  unlink(tmp)
  g
}

## clean_graph()
## Converts the graph to undirected and removes self-loops and duplicate edges.
clean_graph <- function(g) {
  simplify(as_undirected(g, mode = "collapse"),
           remove.multiple = TRUE, remove.loops = TRUE)
}

## node_fingerprint()
## Returns a hash of the sorted node labels, so networks with identical node
## sets can be identified and de-duplicated in Section 8.
node_fingerprint <- function(g) {
  labels <- if ("label" %in% vertex_attr_names(g)) V(g)$label else as_ids(V(g))
  digest::digest(sort(as.character(labels)))
}

## compute_topology()
## Returns a one-row data frame of the five reported metrics for one graph.
compute_topology <- function(g) {
  data.frame(
    N               = vcount(g),                                                 # nodes
    Edges           = ecount(g),                                                 # edges
    Density         = edge_density(g, loops = FALSE),                            # edges / possible edges
    Mean_clustering = transitivity(g, type = "localaverage", isolates = "zero"), # mean local clustering
    Assortativity   = assortativity_degree(g, directed = FALSE)                  # degree assortativity
  )
}

## ===========================================================================
## SECTION 8 — READ ALL GRAPHML FILES AND COMPUTE TOPOLOGY
## ---------------------------------------------------------------------------
## Reads and cleans each matched .graphml file, computes topology metrics
## (one row per file), and merges the provenance table to attach the SPD
## cut-off to each row. Files whose node count differs from N_index are
## flagged, and networks with identical node sets are de-duplicated by
## fingerprint.
## ===========================================================================

per_file <- lapply(graphml_files, function(f) {
  g <- clean_graph(read_drugstone_graphml(f))
  data.frame(File        = basename(f),
             Fingerprint = node_fingerprint(g),
             compute_topology(g))
})
per_file <- do.call(rbind, per_file)          # stack all rows into one table
per_file <- merge(per_file, step_index, by = "File", all.x = TRUE)

## Flag files whose node count differs from the value recorded by Drugst.One
## (file exported before the prune was applied, retaining the larger network).
per_file$Index_mismatch <- !is.na(per_file$N_index) & per_file$N_index != per_file$N
mismatches <- per_file[per_file$Index_mismatch,
                       c("Step", "SPD_cutoff", "N_index", "N", "File")]
if (nrow(mismatches) > 0) {
  message("\nNOTE: ", nrow(mismatches),
          " file(s) were exported before the prune was applied (N_index ≠ N).")
  writexl::write_xlsx(mismatches, file.path(output_dir, "Index_Mismatches.xlsx"))
}

## Sort by numeric step number to avoid lexicographic ordering (P10 before P2).
per_file$Step_num <- as.integer(sub("^P", "", per_file$Step))
per_file <- per_file[order(per_file$Step_num), ]

## De-duplicate: retain one row per unique node set (first occurrence).
trajectory <- per_file[!duplicated(per_file$Fingerprint), ]
trajectory <- trajectory[order(-trajectory$N), ]  # order largest to smallest
rownames(trajectory) <- NULL

message("\n", nrow(per_file),  " files read.")
message(nrow(trajectory), " distinct networks after de-duplication.")


## ===========================================================================
## SECTION 9 — BUILD THE TOPOLOGY TRAJECTORY TABLE
## ---------------------------------------------------------------------------
## Adds derived columns to the trajectory:
##
## Neighbor_neighbor_edges:
##   For a connected first-neighbour network with N nodes, a seed-only star
##   contains N-1 edges. Edges beyond this are neighbour-to-neighbour edges,
##   computed as E - (N-1). A value of zero corresponds to a seed-centred
##   star with no connectivity among non-seed proteins.
##
## Edges_removed_vs_initial:
##   Edges lost relative to the 249-node baseline network.
##
## Pct_edges_of_initial:
##   Edges remaining as a percentage of the baseline count.
## ===========================================================================

trajectory$Edges_removed_vs_prev    <- c(NA, -diff(trajectory$Edges))
trajectory$Edges_removed_vs_initial <- max(trajectory$Edges) - trajectory$Edges
trajectory$Pct_edges_of_initial     <- round(100 * trajectory$Edges /
                                               max(trajectory$Edges), 1)
trajectory$Pct_of_initial           <- round(100 * trajectory$N /
                                               max(trajectory$N), 1)
trajectory$Expected_seed_spokes     <- pmax(trajectory$N - 1, 0)
trajectory$Neighbor_neighbor_edges     <- pmax(trajectory$Edges -
                                                 trajectory$Expected_seed_spokes, 0)
initial_neighbor_neighbor <- max(trajectory$Neighbor_neighbor_edges, na.rm = TRUE)
trajectory$Pct_neighbor_neighbor_edges_of_initial <- if (initial_neighbor_neighbor > 0) {
  round(100 * trajectory$Neighbor_neighbor_edges / initial_neighbor_neighbor, 1)
} else { NA_real_ }

writexl::write_xlsx(trajectory, file.path(output_dir, "Topology_Trajectory.xlsx"))

N26_size <- nrow(retained_10)     # 26 for the 10% retention set

## Condensed table for the main text: baseline, peak clustering, N26,
## pre-collapse, and seed-centred star states.
get_first_row_by_n <- function(df, n) {
  x <- df[df$N == n, , drop = FALSE]
  if (nrow(x) > 0) x[1, , drop = FALSE] else NULL
}
add_state_label <- function(df, state) {
  if (is.null(df) || nrow(df) == 0) return(NULL)
  dplyr::mutate(df, State = state)
}
key_states <- dplyr::bind_rows(
  add_state_label(trajectory[which.max(trajectory$N), , drop = FALSE],
                  "Baseline"),
  add_state_label(trajectory[which.max(trajectory$Mean_clustering), , drop = FALSE],
                  "Peak clustering"),
  add_state_label(get_first_row_by_n(trajectory, N26_size),
                  "N26 core"),
  add_state_label(get_first_row_by_n(trajectory, 19),
                  "Pre-collapse"),
  add_state_label(get_first_row_by_n(trajectory, 17),
                  "Seed-centred star")
) %>%
  dplyr::select(State, Step, SPD_cutoff, N, Edges, Density,
                Mean_clustering, Neighbor_neighbor_edges, Assortativity)

writexl::write_xlsx(key_states, file.path(output_dir, "Key_Network_States_Table1.xlsx"))
message("\nTrajectory table saved (", nrow(trajectory), " distinct networks).")

## Print selected columns to the console for inspection
cat("\n========== TOPOLOGY TRAJECTORY ==========\n")
print(trajectory[, c("Step", "SPD_cutoff", "N", "Edges",
                     "Neighbor_neighbor_edges", "Mean_clustering", "Assortativity")],
      row.names = FALSE)


## ===========================================================================
## SECTION 10 — INITIAL NETWORK (249) vs N26 CORE COMPARISON
## ---------------------------------------------------------------------------
## Places the 249-node baseline row and the N26 row side by side across the
## five reported metrics, with the N26/baseline ratio for each.
## ===========================================================================

initial  <- trajectory[which.max(trajectory$N), ]
core     <- trajectory[trajectory$N == N26_size, ]

if (nrow(core) == 1) {
  metrics <- c("N", "Edges", "Density", "Mean_clustering", "Assortativity")
  comparison <- data.frame(
    Metric               = metrics,
    Initial_249          = unlist(initial[metrics]),
    N26_core             = unlist(core[metrics]),
    Ratio_N26_vs_initial = round(unlist(core[metrics]) / unlist(initial[metrics]), 3)
  )
  writexl::write_xlsx(comparison, file.path(output_dir, "Initial_vs_N26_Comparison.xlsx"))
  cat("\n========== INITIAL (249) vs N26 CORE ==========\n")
  print(comparison, row.names = FALSE)
} else {
  message("No ", N26_size, "-node network found in trajectory; skipping comparison.")
}

## ===========================================================================
## SECTION 11 — TOPOLOGY TRAJECTORY FIGURE (2×2 layout)
## ---------------------------------------------------------------------------
## Plots four metrics against the SPD cut-off:
##   (a) Nodes retained          — rate of pruning
##   (b) Edges retained (%)      — rate of interaction loss
##   (c) Mean local clustering   — plateau and collapse
##   (d) Neighbor-neighbor edges — internal (non-seed) connectivity
##
## Vertical reference lines:
##   dashed line  = N26 cut-off
##   dotted lines = collapse states (N19 and N17)
## ===========================================================================
plot_data <- trajectory[order(trajectory$SPD_cutoff), ]

## Helper: find the SPD cut-off value corresponding to a given node count
get_spd_for_n <- function(n) {
  x <- plot_data$SPD_cutoff[plot_data$N == n]
  if (length(x) > 0) x[1] else NA_real_
}

n26_x <- get_spd_for_n(N26_size)
n19_x <- get_spd_for_n(19)
n17_x <- get_spd_for_n(17)

pdf(file.path(output_dir, "SYNGAP1_Topology_Trajectory_Figure.pdf"),
    width = 10, height = 8)

old_par <- par(mfrow = c(2, 2),
               mar   = c(4.5, 4.8, 2.5, 1.5),
               oma   = c(0, 0, 0, 0))

## panel() draws one subplot with reference lines and a panel label.
panel <- function(y, ylab, label, show_legend = FALSE) {
  plot(plot_data$SPD_cutoff, y,
       type = "b", pch = 19,
       xlab = "SPD pruning cut-off",
       ylab = ylab)
  if (!is.na(n26_x)) abline(v = n26_x, lty = 2)
  if (!is.na(n19_x)) abline(v = n19_x, lty = 3)
  if (!is.na(n17_x)) abline(v = n17_x, lty = 3)
  mtext(label, side = 3, adj = 0, font = 2, cex = 0.95, line = 0.5)
  if (show_legend) {
    legend("topright",
           legend = c("N26 cut-off", "Collapse region (N19 / N17)"),
           lty    = c(2, 3), bty = "n", cex = 0.80)
  }
}

panel(plot_data$N,                       "Nodes retained",         "(a)", show_legend = TRUE)
panel(plot_data$Pct_edges_of_initial,    "Edges retained (%)",     "(b)")
panel(plot_data$Mean_clustering,         "Mean local clustering",  "(c)")
panel(plot_data$Neighbor_neighbor_edges, "Neighbor-neighbor edges","(d)")

par(old_par)
dev.off()

message("Trajectory figure saved.")

## ===========================================================================
## SECTION 12 — IID BACKGROUND-DEGREE COMPARISON
## ---------------------------------------------------------------------------
## Compares background PPI degree (degreeInPpi) between the retained (N26) and
## removed proteins. Because SPD = degreeInNetwork / degreeInPpi, a protein's
## SPD depends on its background degree. This section tests whether the two
## groups differ in background degree and records the supporting statistics
## and figures.
##
##   12A — assign each protein to "N26 (retained)" or "Pruned"
##   12B — Wilcoxon rank-sum test on degreeInPpi between the two groups
##   12C — boxplot of background PPI degree by group
##   12D — comparator-gene table (Table 3)
## ===========================================================================

## --- 12A: Assign retention group ----------------------------------------
## Proteins in retained_10 are labelled "N26 (retained)"; all others "Pruned".
n26_labels <- retained_10$label

nodes_grouped <- nodes_clean %>%
  dplyr::mutate(
    Retention_group = ifelse(label %in% n26_labels, "N26 (retained)", "Pruned")
  )

group_counts <- table(nodes_grouped$Retention_group)
message("\nRetention group counts:")
print(group_counts)


## --- 12B: Wilcoxon rank-sum test ----------------------------------------
## Non-parametric test (no normality assumption).
## H0: background PPI degree has the same distribution in both groups.
## exact = FALSE uses the normal approximation, appropriate at this sample size.
wilcox_result <- wilcox.test(
  degreeInPpi ~ Retention_group,
  data     = nodes_grouped,
  exact    = FALSE,
  conf.int = TRUE
)

message("\n--- Wilcoxon rank-sum test: degreeInPpi by retention group ---")
print(wilcox_result)

## Per-group medians and means.
group_summary <- nodes_grouped %>%
  dplyr::group_by(Retention_group) %>%
  dplyr::summarise(
    n                  = dplyr::n(),
    Median_degreeInPpi = median(degreeInPpi),
    Mean_degreeInPpi   = round(mean(degreeInPpi), 1),
    .groups = "drop"
  )

message("\nGroup summary (degreeInPpi):")
print(group_summary)

## Test result assembled into one row for reporting and saving.
wilcox_result_table <- data.frame(
  Test          = "Wilcoxon rank-sum test",
  Variable      = "degreeInPpi (background PPI degree, IID)",
  Group1        = "N26 (retained)",
  Group2        = "Pruned",
  N_group1      = as.integer(group_counts["N26 (retained)"]),
  N_group2      = as.integer(group_counts["Pruned"]),
  Median_N26    = group_summary$Median_degreeInPpi[
    group_summary$Retention_group == "N26 (retained)"],
  Median_Pruned = group_summary$Median_degreeInPpi[
    group_summary$Retention_group == "Pruned"],
  W_statistic   = unname(wilcox_result$statistic),
  p_value       = wilcox_result$p.value,
  stringsAsFactors = FALSE
)

write.csv(wilcox_result_table,
          file.path(output_dir, "IID_Degree_Wilcoxon_Result.csv"),
          row.names = FALSE)


## --- 12C: Background PPI degree by retention group (boxplot) -------------
## Distribution of background PPI degree for the retained (N26) and removed
## groups, shown as boxplots with all proteins overlaid as jittered points.
## The y-axis is log10-scaled because background degree spans several orders
## of magnitude.

## Relabel the removed group for display and fix the group order on the axis.
nodes_grouped <- nodes_grouped %>%
  dplyr::mutate(
    Retention_group = dplyr::recode(
      Retention_group,
      "Pruned" = "Removed before N26"
    ),
    Retention_group = factor(
      Retention_group,
      levels = c("N26 (retained)", "Removed before N26")
    )
  )

boxplot_fig <- ggplot2::ggplot(
  nodes_grouped,
  ggplot2::aes(x = Retention_group, y = degreeInPpi, fill = Retention_group)
) +
  ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.5) +
  ggplot2::geom_jitter(width = 0.15, size = 1.2, alpha = 0.5, colour = "grey30") +
  ggplot2::scale_y_log10(labels = scales::comma) +
  ggplot2::scale_fill_manual(
    values = c("N26 (retained)" = "#2166AC", "Removed before N26" = "#D73027")
  ) +
  ggplot2::labs(
    x = "Retention group",
    y = "Background PPI degree (IID, log10 scale)"
  ) +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(legend.position = "none")

ggplot2::ggsave(
  filename = file.path(output_dir, "IID_Degree_Boxplot.pdf"),
  plot     = boxplot_fig,
  width    = 5, height = 5
)
message("IID-degree boxplot saved.")


## --- Descriptive statistics ---------------------------------------------
## Per-group summary of background PPI degree.
summary_stats <- nodes_grouped %>%
  dplyr::group_by(Retention_group) %>%
  dplyr::summarise(
    n       = dplyr::n(),
    Minimum = min(degreeInPpi),
    Q1      = quantile(degreeInPpi, 0.25),
    Median  = median(degreeInPpi),
    Mean    = round(mean(degreeInPpi), 1),
    Q3      = quantile(degreeInPpi, 0.75),
    Maximum = max(degreeInPpi),
    IQR     = IQR(degreeInPpi),
    .groups = "drop"
  )

message("\nSummary statistics (degreeInPpi by retention group):")
print(summary_stats, row.names = FALSE)


## --- High-background-degree outliers (Tukey 1.5 x IQR rule) --------------
## Upper outliers within each group are degreeInPpi > Q3 + 1.5 x IQR.
## Recorded only; not removed from the test or the figure.
outlier_thresholds <- nodes_grouped %>%
  dplyr::group_by(Retention_group) %>%
  dplyr::summarise(
    n                    = dplyr::n(),
    Q1                   = quantile(degreeInPpi, 0.25, na.rm = TRUE),
    Q3                   = quantile(degreeInPpi, 0.75, na.rm = TRUE),
    IQR_value            = IQR(degreeInPpi, na.rm = TRUE),
    Upper_outlier_cutoff = Q3 + 1.5 * IQR_value,
    .groups = "drop"
  )

message("\nOutlier thresholds by retention group:")
print(outlier_thresholds)

## Assign each protein its group cut-off, then keep those above it.
outlier_table <- nodes_grouped %>%
  dplyr::left_join(outlier_thresholds, by = "Retention_group") %>%
  dplyr::mutate(
    High_degree_outlier = degreeInPpi > Upper_outlier_cutoff
  ) %>%
  dplyr::filter(High_degree_outlier) %>%
  dplyr::arrange(Retention_group, dplyr::desc(degreeInPpi)) %>%
  dplyr::select(
    label, Retention_group, degreeInNetwork, degreeInPpi,
    spd_calc, Q1, Q3, IQR_value, Upper_outlier_cutoff
  )

## Outliers within the retained (N26) group.
n26_outliers <- outlier_table %>%
  dplyr::filter(Retention_group == "N26 (retained)") %>%
  dplyr::arrange(dplyr::desc(degreeInPpi))

message("\nHigh-background-degree outliers within N26:")
print(n26_outliers)


## --- Save IID-degree comparison outputs ---------------------------------
## One workbook: test result, summary statistics, outlier tables, and the
## full grouped node list.
writexl::write_xlsx(
  list(
    Wilcoxon_result              = wilcox_result_table,
    Summary_statistics           = summary_stats,
    Group_summary                = group_summary,
    Outlier_thresholds_IQR       = outlier_thresholds,
    High_degree_outliers_IQR     = outlier_table,
    N26_high_degree_outliers     = n26_outliers,
    All_nodes_by_retention_group = nodes_grouped
  ),
  path = file.path(output_dir, "IID_Degree_Comparison.xlsx")
)
message("IID-degree comparison workbook saved.")


## --- 12D: Established SynGAP/PSD-biology genes (Table 3) -----------------
## Cross-references a fixed list of established SynGAP/PSD-biology proteins
## against the baseline network, recording for each gene whether it was
## retained, removed before N26, or absent from the baseline, with its
## degree-in-module, background PPI degree, and recomputed SPD.

established_biology_genes <- c(
  # NMDAR core
  "GRIN1",
  "GRIN2B",
  
  # MAGUK / PSD scaffold
  "DLG4",      # PSD-95
  "DLG3",      # SAP102
  "MPDZ",      # MUPP1
  "DLGAP1",    # GKAP / SAPAP
  "DLGAP4",    # SAPAP4
  "SHANK3",
  
  # CaMKII
  "CAMK2A",
  "CAMK2B",
  
  # AMPAR / TARP
  "GRIA1",
  "GRIA2",
  "CACNG2",    # Stargazin
  
  # Translational / actin-regulatory
  "FMR1",
  "CYFIP1",
  "CYFIP2",
  
  # Signalling connector
  "SRC"
)

## Present-vs-absent split is computed from the data (printed below), not
## hard-coded, so the counts always match the current gene list.

## Genes present in the baseline network, with their metrics.
established_table <- nodes_grouped %>%
  dplyr::filter(label %in% established_biology_genes) %>%
  dplyr::select(label, degreeInNetwork, degreeInPpi, spd_calc, Retention_group) %>%
  dplyr::rename(
    Gene_symbol      = label,
    Degree_in_module = degreeInNetwork,
    Degree_in_PPI    = degreeInPpi,
    SPD              = spd_calc,
    Group            = Retention_group
  ) %>%
  dplyr::arrange(Group, dplyr::desc(SPD))

## Genes present in the baseline but removed before N26.
established_removed_table <- established_table %>%
  dplyr::filter(Group == "Removed before N26") %>%
  dplyr::arrange(dplyr::desc(SPD))

## Genes absent from the baseline network entirely.
established_missing_genes <- setdiff(
  established_biology_genes,
  established_table$Gene_symbol
)

established_missing_table <- data.frame(
  Gene_symbol = established_missing_genes,
  Status = "Not present in baseline network"
)

message("\nEstablished SynGAP/PSD-biology genes: ", length(established_biology_genes),
        " total; ", nrow(established_table), " present in baseline, ",
        nrow(established_missing_table), " absent.")

message("\nEstablished genes present in baseline network:")
print(established_table, row.names = FALSE)

message("\nEstablished genes present in baseline but removed before N26:")
print(established_removed_table, row.names = FALSE)

message("\nEstablished genes absent from baseline network:")
print(established_missing_table, row.names = FALSE)

## Save the three tables as one workbook (one sheet each).
## Sheet names avoid "/" and stay within Excel's 31-character limit.
writexl::write_xlsx(
  list(
    Established_biology_all  = established_table,
    Established_removed_only = established_removed_table,
    Missing_from_baseline    = established_missing_table
  ),
  path = file.path(output_dir, "Established_SynGAP_PSD_Biology_Table3.xlsx")
)

## Also save the removed-only table on its own.
writexl::write_xlsx(
  established_removed_table,
  path = file.path(output_dir, "Established_Removed_Genes_Table3.xlsx")
)

## Established-biology genes retained at each SPD threshold (10%, 25%, 50%).
for (lvl in c("10", "25", "50")) {
  ret  <- get(paste0("retained_", lvl))
  hits <- intersect(established_biology_genes, ret$label)
  message("Established genes retained at ", lvl, "%: ",
          if (length(hits)) paste(sort(hits), collapse = ", ") else "None")
}

## ===========================================================================
## SECTION 13 — SESSION INFO (REPRODUCIBILITY)
## ---------------------------------------------------------------------------
## Records the exact R version and package versions used.
## These numbers must be reported in the Materials and Methods section.
## Open R_sessionInfo.txt after running to copy the version numbers.
## ===========================================================================

writeLines(capture.output(sessionInfo()),
           file.path(output_dir, "R_sessionInfo.txt"))

cat("\n============================================================\n")
cat("Done. All outputs written to:\n", output_dir, "\n")
cat("============================================================\n")
