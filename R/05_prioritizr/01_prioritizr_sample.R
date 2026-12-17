### =============================================================================
### R/05_prioritizr/01_prioritizr_sample.R  —  driver
### =============================================================================
### Tests out prioritizr package on the sample set
### This file does not run as part of the pipeline
###
### Reformulates the greedy set-cover (R/04_indicators/04a_greedy_setcover_fn.R)
### as an exact integer program: minimise the NUMBER of hexagons selected subject
### to each species reaching its remaining sampling deficit
### (cells_needed = target_sampling_frac * range_cells - n_records).
###
### Requires config + sampling_config + R/00_utils.R, and a MIP solver (highs).

library(prioritizr)
library(arrow)
library(dplyr)
library(tidyr)
library(readr)
library(sf)
library(highs)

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
  mutate(cells_needed = ceiling(cells_needed))

spp <- deficits$species

### ---------------------------------------------------------------------------
### 2. Feature columns — one 0/1 column per species on the planning units
### ---------------------------------------------------------------------------
### prioritizr wants features as columns of the planning-unit object. A 1 means
### "sampling this hexagon contributes one cell toward this species' target".

### dplyr verbs are namespaced: MASS (loaded elsewhere in the pipeline) masks
### select(), and prioritizr/raster mask several others
pu <- edges |>
  dplyr::select(h3_index, species, pres_abs) |>
  dplyr::distinct() |>
  pivot_wider(names_from = species, values_from = pres_abs, values_fill = 0) |>
  inner_join(hex, by = "h3_index") |>
  st_as_sf()

### cost = 1 per hexagon, so minimising cost == minimising the hexagon count
pu$cost <- 1

### ---------------------------------------------------------------------------
### 3. Relative targets
### ---------------------------------------------------------------------------
### add_relative_targets() is expressed as a proportion of each feature's TOTAL
### amount across the planning units. Here the total is the number of candidate
### cells a species occupies, so convert the absolute deficit into a proportion.
### (add_absolute_targets(cells_needed) is equivalent and more direct; relative
### targets are used here because they are capped at 1 and so cannot be made
### infeasible by a deficit larger than the candidate pool.)

avail <- colSums(st_drop_geometry(pu)[, spp, drop = FALSE])

rel_targets <- pmin(deficits$cells_needed[match(spp, deficits$species)] / avail, 1)

tibble(species = spp,
       cells_needed = deficits$cells_needed[match(spp, deficits$species)],
       candidate_cells = as.integer(avail),
       rel_target = round(rel_targets, 4))

### ---------------------------------------------------------------------------
### 4. The minimum-set problem
### ---------------------------------------------------------------------------
### "Minimum set" objective = cheapest portfolio that meets every target, which
### with unit costs is exactly the minimum number of hexagons.
### gap = 0 asks the solver for a provably optimal answer, not a heuristic.

prob <- problem(pu, features = spp, cost_column = "cost") |>
  add_min_set_objective() |>
  add_relative_targets(rel_targets) |>
  add_binary_decisions() |>
  add_highs_solver(gap = 0.2, verbose = TRUE)

soln <- solve(prob)

### Test out add_boundary_penalties()
prob_bound <- prob |>
  add_boundary_penalties(penalty = -0.5, edge_factor = 0.5) |>
  add_shuffle_portfolio(number_solutions = 3)

soln_bound <- solve(prob_bound)

### ---------------------------------------------------------------------------
### 5. Results
### ---------------------------------------------------------------------------

selected <- soln |>
  dplyr::filter(solution_1 == 1) |>
  dplyr::mutate(n_species = rowSums(dplyr::pick(dplyr::all_of(spp))))

cat("hexagons selected (prioritizr, optimal):", nrow(selected), "\n")

### confirm every species target is met
eval_target_coverage_summary(prob, soln[, "solution_1"])

### time spent solving
print(attr(soln, "runtime"))

## Plot
ggplot() +
  geom_sf(data = soln, fill = "grey90", color = NA) +
  geom_sf(data = selected, aes(fill = factor(n_species)), color = NA) +
  scale_fill_viridis_d(name = "Species in selected cells") +
  #geom_sf(data = pu %>% filter(cons_area == 1), fill = NA, color = "grey30", linewidth = 0.1) +
  theme_void() +
  theme(legend.position = "bottom")

selected_bound_sol1 <- soln_bound |>
  dplyr::filter(solution_1 == 1) |>
  dplyr::mutate(n_species = rowSums(dplyr::pick(dplyr::all_of(spp))))

selected_bound_sol2 <- soln_bound |>
  dplyr::filter(solution_2 == 1) |>
  dplyr::mutate(n_species = rowSums(dplyr::pick(dplyr::all_of(spp))))

selected_bound_sol3 <- soln_bound |>
  dplyr::filter(solution_3 == 1) |>
  dplyr::mutate(n_species = rowSums(dplyr::pick(dplyr::all_of(spp))))

cat("sparse hexagons selected (prioritizr, optimal):", nrow(selected_bound), "\n")

### confirm every species target is met
eval_target_coverage_summary(prob_bound, soln_bound[, "solution_"])

### time spent solving: 100x more time than no boundary penalty
print(attr(soln_bound, "runtime"))

## Plot
ggplot() +
  geom_sf(data = soln_bound, fill = "grey90", color = NA) +
  geom_sf(data = selected_bound_sol1, aes(fill = factor(n_species)), color = NA) +
  scale_fill_viridis_d(name = "Species in selected cells") +
  #geom_sf(data = pu %>% filter(cons_area == 1), fill = NA, color = "grey30", linewidth = 0.1) +
  theme_void() +
  labs(title = "Boundary penalty: -0.5",
       subtitle = "Solution 1") +
  theme(legend.position = "bottom")

ggplot() +
  geom_sf(data = soln_bound, fill = "grey90", color = NA) +
  geom_sf(data = selected_bound_sol2, aes(fill = factor(n_species)), color = NA) +
  scale_fill_viridis_d(name = "Species in selected cells") +
  #geom_sf(data = pu %>% filter(cons_area == 1), fill = NA, color = "grey30", linewidth = 0.1) +
  theme_void() +
  labs(title = "Boundary penalty: -0.5",
       subtitle = "Solution 2") +
  theme(legend.position = "bottom")

ggplot() +
  geom_sf(data = soln_bound, fill = "grey90", color = NA) +
  geom_sf(data = selected_bound_sol3, aes(fill = factor(n_species)), color = NA) +
  scale_fill_viridis_d(name = "Species in selected cells") +
  #geom_sf(data = pu %>% filter(cons_area == 1), fill = NA, color = "grey30", linewidth = 0.1) +
  theme_void() +
  labs(title = "Boundary penalty: -0.5",
       subtitle = "Solution 3") +
  theme(legend.position = "bottom")

### ---------------------------------------------------------------------------
### 6. Conservation-balanced problem
### ---------------------------------------------------------------------------
### The greedy run nudges selection toward the median per-species conservation
### fraction of range (cons_frac_range). Reproduce that here as a hard
### constraint in a separate problem: at least cons_target of the minimum-size
### portfolio (nrow(selected)) must be conservation hexes.
### A count constraint is used rather than a ratio: the ratio form
### sum((cons - f) * x) >= 0 is rejected by prioritizr because f exceeds the
### conservation share of all candidate units.

cons_ids <- st_read(cons_areas_hex_path(config), quiet = TRUE)$h3_index
pu$cons_area <- as.integer(pu$h3_index %in% cons_ids)

### `targets` = greedy species summary (has cons_frac_range); read from the
### greedy outputs, so run the greedy set cover first
targets <- lapply(config$taxa, function(t) {
  file.path(taxon_output_dir(t, config), "sampling_optimized", config$focal_year,
            "greedy_species_summary.csv") |>
    read_csv(show_col_types = FALSE)
}) |> bind_rows()

cons_target <- median(targets$cons_frac_range)
# cons_min is the minimum number of hexagons that must be selected
cons_min <- ceiling(cons_target * nrow(selected))

### print(prob_cons) to see summary of problem
prob_cons <- problem(pu, features = spp, cost_column = "cost") |>
  add_min_set_objective() |>
  add_relative_targets(rel_targets) |>
  # adds conservation constraint
  add_linear_constraints(threshold = cons_min, sense = ">=", data = pu$cons_area) |>
  add_binary_decisions() |>
  add_highs_solver(gap = 0, verbose = TRUE)

soln_cons <- solve(prob_cons)
soln_cons_bound <- solve(prob_cons |> add_boundary_penalties(penalty = -1, edge_factor = 0.5))

selected_cons <- soln_cons |>
  dplyr::filter(solution_1 == 1) |>
  dplyr::mutate(n_species = rowSums(dplyr::pick(dplyr::all_of(spp))))

selected_cons_bound <- soln_cons_bound |>
  dplyr::filter(solution_1 == 1) |>
  dplyr::mutate(n_species = rowSums(dplyr::pick(dplyr::all_of(spp))))

cat("hexagons selected (conservation-balanced):", nrow(selected_cons), "\n")
cat("conservation share: unconstrained", round(mean(pu$cons_area[pu$h3_index %in% selected$h3_index]), 3),
    "| balanced", round(mean(selected_cons$cons_area), 3),
    "| target", round(cons_target, 3), "\n")

eval_target_coverage_summary(prob_cons, soln_cons[, "solution_1"])

## Plot
ggplot() +
  geom_sf(data = soln_cons, fill = "grey90", color = NA) +
  geom_sf(data = selected_cons, aes(fill = factor(n_species)), color = NA) +
  geom_sf(data = pu %>% filter(cons_area == 1), fill = NA, color = "grey30", linewidth = 0.1) +
  scale_fill_viridis_d(name = "Species in selected cells") +
  theme_void() +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5)) +
        labs(title = "Conservation-balanced solution")

ggplot() +
  geom_sf(data = soln_cons_bound, fill = "grey90", color = NA) +
  geom_sf(data = selected_cons_bound, aes(fill = factor(n_species)), color = NA) +
  geom_sf(data = pu %>% filter(cons_area == 1), fill = NA, color = "grey30", linewidth = 0.1) +
  scale_fill_viridis_d(name = "Species in selected cells") +
  theme_void() +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5)) +
        labs(title = "Conservation-balanced solution - boundary penalty -1")

ggplot() +
  geom_sf(data = soln, fill = "grey90", color = NA) +
  geom_sf(data = selected, aes(fill = factor(n_species)), color = NA) +
  scale_fill_viridis_d(name = "Species in selected cells") +
  geom_sf(data = pu %>% filter(cons_area == 1), fill = NA, color = "grey30", linewidth = 0.1) +
  theme_void() +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5)) +
        labs(title = "No conservation constraint")

### ---------------------------------------------------------------------------
### 7. Compare to greedy set cover
### ---------------------------------------------------------------------------
### Compare the greedy and conservation-balanced prioritizr solutions. 

library(dplyr)

### Greedy selections from the per-taxon greedy outputs
### (run run_greedy_setcover() first)
greedy_n <- lapply(config$taxa, function(t) {
  file.path(taxon_output_dir(t, config), "sampling_optimized", config$focal_year,
            "greedy_selected_cells.csv") |>
    read_csv(show_col_types = FALSE) |>
    mutate(taxon = t)
}) |> bind_rows()

cmp <- tibble(h3_index = union(greedy_n$h3_index, selected_cons$h3_index)) |>
  mutate(
    greedy = h3_index %in% greedy_n$h3_index,
    optimal = h3_index %in% selected_cons$h3_index,
    group = case_when(greedy & optimal ~ "Both",
                      greedy ~ "Greedy only",
                      TRUE ~ "prioritizr only")
  )

# Size and overlap
count(cmp, group)

# Jaccard overlap
sum(cmp$greedy & cmp$optimal) / nrow(cmp)

# Map: join to hex geometry
cmp_hex <- hex |>
  left_join(cmp, by = "h3_index") |>
  filter(!is.na(group))

# plot 
ggplot() +
  geom_sf(data = soln, fill = "grey90", color = NA) +
  geom_sf(data = cmp_hex, aes(fill = factor(group)), color = NA) +
  scale_fill_viridis_d(name = "Group") +
  geom_sf(data = pu %>% filter(cons_area == 1), fill = NA, color = "grey30", linewidth = 0.1) +
  theme_void() +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5)) +
        labs(title = "Comparison")

### ---------------------------------------------------------------------------
### 8. Test prioritizr by running by taxon
### ---------------------------------------------------------------------------
### Prioritizr by taxon
### Mirrors the greedy run, which solves each taxon separately. For each taxon:
### (a) unconstrained minimum set, then (b) conservation-balanced, requiring
### ceiling(taxon cons_target * size of (a)) conservation hexes.

solve_taxon <- function(t) {
  spp_t <- deficits$species[deficits$taxon == t]

  # Keep only this taxon's species and hexes that are candidates for any of them
  pu_t <- pu |>
    dplyr::select(h3_index, dplyr::all_of(spp_t), cost, cons_area)
  pu_t <- pu_t[rowSums(sf::st_drop_geometry(pu_t)[, spp_t, drop = FALSE]) > 0, ]

  avail_t <- colSums(sf::st_drop_geometry(pu_t)[, spp_t, drop = FALSE])
  rel_t <- pmin(deficits$cells_needed[match(spp_t, deficits$species)] / avail_t, 1)

  base <- function() {
    problem(pu_t, features = spp_t, cost_column = "cost") |>
      add_min_set_objective() |>
      add_relative_targets(rel_t) |>
      add_binary_decisions() |>
      add_highs_solver(gap = 0, verbose = FALSE)
  }

  soln_u <- solve(base())
  n_u <- sum(soln_u$solution_1)

  cons_target_t <- median(targets$cons_frac_range[targets$taxon == t])
  cons_min_t <- ceiling(cons_target_t * n_u)
  soln_c <- solve(
    base() |> add_linear_constraints(threshold = cons_min_t, sense = ">=",
                                     data = pu_t$cons_area) 
  )

  list(taxon = t, spp = spp_t, pu = pu_t, cons_target = cons_target_t,
       unconstrained = soln_u, balanced = soln_c)
}

by_taxon_soln <- lapply(setNames(config$taxa, config$taxa), solve_taxon)

### Size and conservation share vs greedy (distinct cells), per taxon
summary <- purrr::imap(by_taxon_soln, \(r, t) {
  g <- dplyr::filter(greedy_n, taxon == t)
  tibble(
    taxon = t,
    greedy_cells = dplyr::n_distinct(g$h3_index),
    greedy_cons_share = mean(g$cons_area),
    unconstrained_cells = sum(r$unconstrained$solution_1),
    unconstrained_cons_share = mean(r$unconstrained$cons_area[r$unconstrained$solution_1 == 1]),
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
    left_join(cmp_t, by = "h3_index") |>
    filter(!is.na(group))

  ggplot() +
    geom_sf(data = r$balanced, fill = "grey90", color = NA) +
    geom_sf(data = cmp_hex_t, aes(fill = factor(group)), color = NA) +
    scale_fill_viridis_d(name = "Group") +
    geom_sf(data = filter(r$pu, cons_area == 1), fill = NA, color = "grey30", linewidth = 0.1) +
    theme_void() +
    theme(legend.position = "bottom",
          plot.title = element_text(hjust = 0.5)) +
    labs(title = paste("Comparison:", t))
}

plot_taxon_comparison("reptile")

plot_taxon_comparison("mammal")

### ---------------------------------------------------------------------------
### 9. Add boundary penalty to taxon run 
### ---------------------------------------------------------------------------
### Prioritizr by taxon with boundary penalty

solve_taxon_bound <- function(t) {
  spp_t <- deficits$species[deficits$taxon == t]

  # Keep only this taxon's species and hexes that are candidates for any of them
  pu_t <- pu |>
    dplyr::select(h3_index, dplyr::all_of(spp_t), cost, cons_area)
  pu_t <- pu_t[rowSums(sf::st_drop_geometry(pu_t)[, spp_t, drop = FALSE]) > 0, ]

  avail_t <- colSums(sf::st_drop_geometry(pu_t)[, spp_t, drop = FALSE])
  rel_t <- pmin(deficits$cells_needed[match(spp_t, deficits$species)] / avail_t, 1)

  base <- function() {
    problem(pu_t, features = spp_t, cost_column = "cost") |>
      add_min_set_objective() |>
      add_relative_targets(rel_t) |>
      add_binary_decisions() |>
      add_boundary_penalties(penalty = -0.5, edge_factor = 0.5) |>
      add_highs_solver(gap = 0, verbose = FALSE)
  }

  soln_u <- solve(base())
  n_u <- sum(soln_u$solution_1)

  cons_target_t <- median(targets$cons_frac_range[targets$taxon == t])
  cons_min_t <- ceiling(cons_target_t * n_u)
  soln_b <- solve(
    base() |> add_linear_constraints(threshold = cons_min_t, sense = ">=",
                                     data = pu_t$cons_area) %>% 
      add_boundary_penalties(penalty = -0.5, edge_factor = 0.5)
  )

  list(taxon = t, spp = spp_t, pu = pu_t, cons_target = cons_target_t,
       unconstrained = soln_u, boundary = soln_b)
}

by_taxon_soln_bound <- lapply(setNames(config$taxa, config$taxa), solve_taxon_bound)

### Boundary vs greedy (distinct cells), per taxon
summary <- purrr::imap(by_taxon_soln_bound, \(r, t) {
  g <- dplyr::filter(greedy_n, taxon == t)
  tibble(
    taxon = t,
    greedy_cells = dplyr::n_distinct(g$h3_index),
    greedy_cons_share = mean(g$cons_area),
    unconstrained_cells = sum(r$unconstrained$solution_1),
    unconstrained_cons_share = mean(r$unconstrained$cons_area[r$unconstrained$solution_1 == 1]),
    boundary_cells = sum(r$boundary$solution_1),
    boundary_cons_share = mean(r$boundary$cons_area[r$boundary$solution_1 == 1]),
    cons_target = r$cons_target
  )
}) |>
  dplyr::bind_rows()

### Prioritizr by-taxon results only (no greedy comparison)
### Selected hexes from the conservation-balanced solution, colored by the
### number of the taxon's species present in each hex
plot_taxon_solution <- function(t) {
  r <- by_taxon_soln[[t]]
  s <- r$balanced
  sel <- s[s$solution_1 == 1, ]
  sel$n_species <- rowSums(sf::st_drop_geometry(sel)[, r$spp, drop = FALSE] > 0)

  ggplot() +
    geom_sf(data = s, fill = "grey90", color = NA) +
    geom_sf(data = sel, aes(fill = factor(n_species)), color = NA) +
    scale_fill_viridis_d(name = "Number of species") +
    geom_sf(data = filter(r$pu, cons_area == 1), fill = NA, color = "grey30", linewidth = 0.1) +
    theme_void() +
    theme(legend.position = "bottom",
          plot.title = element_text(hjust = 0.5)) +
    labs(title = paste("prioritizr (balanced):", t))
}

plot_taxon_solution("reptile")

plot_taxon_solution("mammal")


plot_taxon_comparison_bound <- function(t) {
  r <- by_taxon_soln_bound[[t]]
  prio_ids <- r$boundary$h3_index[r$boundary$solution_1 == 1]
  greedy_ids <- greedy_n$h3_index[greedy_n$taxon == t]

  cmp_t <- tibble(h3_index = union(greedy_ids, prio_ids)) |>
    mutate(
      greedy = h3_index %in% greedy_ids,
      optimal = h3_index %in% prio_ids,
      group = case_when(greedy & optimal ~ "Both",
                        greedy ~ "Greedy only",
                        TRUE ~ "prioritizr only: -0.5 boundary")
    )

  cmp_hex_t <- hex |>
    left_join(cmp_t, by = "h3_index") |>
    filter(!is.na(group))

  ggplot() +
    geom_sf(data = r$boundary, fill = "grey90", color = NA) +
    geom_sf(data = cmp_hex_t, aes(fill = factor(group)), color = NA) +
    scale_fill_viridis_d(name = "Group") +
    geom_sf(data = filter(r$pu, cons_area == 1), fill = NA, color = "grey30", linewidth = 0.1) +
    theme_void() +
    theme(legend.position = "bottom",
          plot.title = element_text(hjust = 0.5)) +
    labs(title = paste("Comparison:", t))
}

plot_taxon_comparison_bound("reptile")

plot_taxon_comparison_bound("mammal")