### =============================================================================
### R/05_prioritizr/02_prioritizr_taxa.R  —  driver
### =============================================================================
### Tests out prioritizr package on some of the marine taxa, solving each taxon
### separately (mirrors the greedy run), using a conservation-balanced
### minimum set.
### This file does not run as part of the pipeline
### Built with Claude Sonnet 5.5
###
### Requires config + sampling_config + R/00_utils.R, and a MIP solver (highs).

library(prioritizr)
library(arrow)
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(sf)
library(highs)
library(data.table)

sc <- make_sampling_config(config$focal_year)

### ---------------------------------------------------------------------------
### 1. Planning units — the hexagon grid, restricted to candidate cells
### ---------------------------------------------------------------------------
### Candidate cells are the under-sampled hexes the greedy algorithm draws from,
### so both methods search the same universe and the comparison is fair.

hex <- st_read(hex_grid_path(config), quiet = TRUE)

### long edge list: one row per (hex, species) where the hex is a candidate for sampling
edges <- lapply(config$taxa, function(t) {
  # pres_abs = 1 if the hex is a candidate for sampling this species
  read_parquet(sc[[t]]$undersamp_cells_out) |> mutate(taxon = t)
}) |> bind_rows()

### per-species remaining deficit, in cells
deficits <- lapply(config$taxa, function(t) {
  read_csv(sc[[t]]$undersamp_spp_out, show_col_types = FALSE) |> mutate(taxon = t)
}) |> bind_rows() |>
  # cells needed is rounded up to nearest whole number
  mutate(cells_needed = ceiling(cells_needed))

spp <- deficits$species

### ---------------------------------------------------------------------------
### 2. Feature columns — one 0/1 column per species on the planning units
### ---------------------------------------------------------------------------
### prioritizr wants features as columns of the planning-unit object. A 1 means
### "sampling this hexagon contributes one cell toward this species' target".

### Planning units are kept as a plain data.table (no geometry): the solver does
### not need it and sf subsetting is slow. Geometry is joined back only for plots.
cons_ids <- st_read(cons_areas_hex_path(config), quiet = TRUE)$h3_index

pu <- as.data.table(edges)[, .(h3_index, species, pres_abs)] |>
  unique() |>
  dcast(h3_index ~ species, value.var = "pres_abs", fill = 0)
#pu <- pu[h3_index %in% hex$h3_index]
pu[, cons_area := as.integer(h3_index %in% cons_ids)]

### cost = 1 per hexagon, so minimising cost == minimising the hexagon count
pu[, cost := 1]

### ---------------------------------------------------------------------------
### 3. Relative targets
### ---------------------------------------------------------------------------
### add_relative_targets() is expressed as a proportion of each feature's TOTAL
### amount across the planning units. Here the total is the number of candidate
### cells a species occupies, so convert the absolute deficit into a proportion.
### (add_absolute_targets(cells_needed) is equivalent and more direct; relative
### targets are used here because they are capped at 1 and so cannot be made
### infeasible by a deficit larger than the candidate pool.)

avail <- colSums(pu[, ..spp])

rel_targets <- pmin(deficits$cells_needed[match(spp, deficits$species)] / avail, 1)

tibble(species = spp,
       cells_needed = deficits$cells_needed[match(spp, deficits$species)],
       candidate_cells = as.integer(avail),
       rel_target = round(rel_targets, 4))


### ---------------------------------------------------------------------------
### 4. Conservation targets and greedy comparison data
### ---------------------------------------------------------------------------
### `targets` = per-species fraction of the full range lying in conservation
### areas (cons_frac_range), computed from the range cells, the same definition
### the greedy run uses, but without reading any greedy output.
targets <- lapply(config$taxa, function(t) {
  rc <- as.data.table(read_parquet(sc[[t]]$range_cells_path))
  spp_t <- intersect(deficits$species, names(rc))
  in_cons <- rc$h3_index %in% cons_ids
  data.table(species = spp_t,
             cons_frac_range = colSums(rc[in_cons, ..spp_t]) / colSums(rc[, ..spp_t]),
             taxon = t)
}) |> rbindlist()

greedy_n <- lapply(config$taxa, function(t) {
  file.path(taxon_output_dir(t, config), "sampling_optimized", config$focal_year,
            "greedy_selected_cells.csv") |>
    read_csv(show_col_types = FALSE) |>
    mutate(taxon = t)
}) |> rbindlist()


### ---------------------------------------------------------------------------
### 5. Solve by taxon
### ---------------------------------------------------------------------------
### Prioritizr by taxon
### Mirrors the greedy run, which solves each taxon separately. For each taxon:
### a conservation-balanced minimum set requiring at least
### ceiling(taxon cons_target * size of the unconstrained minimum set) conservation
### hexes. The unconstrained set (no conservation constraints) is solved only to get 
### that size.

solve_taxon <- function(t) {
  spp_t <- deficits$species[deficits$taxon == t]

  # Keep only this taxon's species and hexes that are candidates for any of them
  pu_t <- pu[, c("h3_index", spp_t, "cost", "cons_area"), with = FALSE]
  pu_t <- pu_t[rowSums(pu_t[, ..spp_t]) > 0]
  # prioritizr takes a plain data.frame of planning units
  pu_t <- as.data.frame(pu_t)
  # problem() requires a positive-integer "id" column
  pu_t$id <- seq_len(nrow(pu_t))

  avail_t <- colSums(pu_t[, spp_t, drop = FALSE])
  rel_t <- pmin(deficits$cells_needed[match(spp_t, deficits$species)] / avail_t, 1)

  base <- function() {
    problem(pu_t, features = spp_t, cost_column = "cost") |>
      add_min_set_objective() |>
      add_relative_targets(rel_t) |>
      add_binary_decisions() |>
      # setting gap to 0.01 instead of 0 could help with speed
      add_highs_solver(gap = 0, verbose = FALSE)
  }

  # Unconstrained minimum set (no conservation constraints)
  # solved only to size the conservation constraint (finds number of hexagons)
  t_u <- system.time(n_u <- sum(solve(base())$solution_1))

  cons_target_t <- median(targets[taxon == t, cons_frac_range], na.rm = TRUE)
  # Multiply the unconstrained minimum set size by the taxon's conservation target
  # This is the minimum number of conservation hexes the solution must include
  cons_min_t <- ceiling(cons_target_t * n_u)

  t_c <- system.time(
    soln_c <- solve(
      base() |> add_linear_constraints(threshold = cons_min_t, sense = ">=",
                                       data = pu_t$cons_area)
    )
  )
  message(sprintf("%s: unconstrained %.1fs, balanced %.1fs (elapsed)",
                  t, t_u[["elapsed"]], t_c[["elapsed"]]))

  balanced <- as.data.table(soln_c)

  list(taxon = t, spp = spp_t, cons_target = cons_target_t,
       n_unconstrained = n_u, cons_min = cons_min_t, balanced = balanced,
       secs_unconstrained = t_u[["elapsed"]], secs_balanced = t_c[["elapsed"]])
}

by_taxon_soln <- lapply(setNames(config$taxa, config$taxa), solve_taxon)

### Size and conservation share vs greedy (distinct cells), per taxon
summary <- purrr::imap(by_taxon_soln, \(r, t) {
  g <- greedy_n[taxon == t]
  tibble(
    taxon = t,
    greedy_cells = dplyr::n_distinct(g$h3_index),
    greedy_cons_share = mean(g$cons_area),
    unconstrained_cells = r$n_unconstrained,
    balanced_cells = sum(r$balanced$solution_1),
    balanced_cons_share = mean(r$balanced$cons_area[r$balanced$solution_1 == 1]),
    cons_target = r$cons_target
  )
}) |>
  dplyr::bind_rows()

### Greedy vs conservation-balanced prioritizr, per taxon (same style as section 7)
plot_taxon_comparison <- function(t) {
  r <- by_taxon_soln[[t]]
  prio_ids <- r$balanced$h3_index[r$balanced$solution_1 == 1]
  greedy_ids <- greedy_n$h3_index[greedy_n$taxon == t]

  cmp_t <- tibble(h3_index = union(greedy_ids, prio_ids)) |>
    mutate(
      greedy = h3_index %in% greedy_ids,
      optimal = h3_index %in% prio_ids,
      group = case_when(greedy & optimal ~ "Both",
                        greedy ~ "Greedy only",
                        TRUE ~ "prioritizr only")
    )

  cmp_hex_t <- hex |>
    inner_join(cmp_t, by = "h3_index")
  # All candidate hexes for this taxon (grey background)
  prio_hex <- hex[hex$h3_index %in% r$balanced$h3_index, ]
  cons_hex <- hex[hex$h3_index %in% r$balanced$h3_index[r$balanced$cons_area == 1], ]

  # Drop hexes straddling the antimeridian; they render as global-width stripes
  drop_dateline <- function(x) {
    w <- vapply(sf::st_geometry(x),
                \(g) diff(sf::st_bbox(g)[c("xmin", "xmax")]), numeric(1))
    x[w < 180, ]
  }
  prio_hex <- drop_dateline(prio_hex)
  cmp_hex_t <- drop_dateline(cmp_hex_t)
  cons_hex <- drop_dateline(cons_hex)

  ggplot() +
    geom_sf(data = prio_hex, fill = "grey90", color = NA) +
    geom_sf(data = cmp_hex_t, aes(fill = factor(group)), color = NA) +
    scale_fill_viridis_d(name = "Group") +
    geom_sf(data = cons_hex, fill = NA, color = "grey30", linewidth = 0.1) +
    theme_void() +
    theme(legend.position = "bottom",
          plot.title = element_text(hjust = 0.5)) +
    labs(title = paste("Comparison:", t))
}

plot_taxon_comparison("cone_snails")

plot_taxon_comparison("lobsters")
