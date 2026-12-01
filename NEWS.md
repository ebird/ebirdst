# ebirdst 4.2025.0

- eBird Status Data Products update for 2025
- New functions `migration_chronology()` and `seasonal_proportion_population()` compute the weekly or seasonal proportion of a species' population within user-supplied region polygons (sf, sfc, or SpatVector), vectorised over multiple species and regions, with an optional `reference_region` argument to compute proportions relative to a reference area (e.g., a continent) rather than the global population
- New function `stewardship_connections()` computes a stewardship connections raster mapping where species from a focal origin region concentrate in the opposite stationary season. Three input modes are supported: a polygon (`origin_region`) with raster-based weight computation, a region code (`region_code`) that derives the species list and weights from `ebirdst_regional_stats()` without loading origin-side rasters for filtered-out species, and a precomputed weights table (`species_weights`). The method follows Partners in Flight (2023) and Lello-Smith et al. (2026). Setting `dry_run = TRUE` returns only the species weights data frame without downloading destination rasters or doing the raster math.
- New vignette "Shared stewardship connections for migratory birds" covering both directions, all three input modes, `tidyterra`+ggplot2 mapping, and methodology for practitioners; the `include_migration_seasons` argument is experimental and issues a warning when `TRUE`; the stewardship section has been removed from the applications vignette with a cross-reference to the new article.

# ebirdst 4.2023.1

- New function `assign_weeks_to_seasons()` identifies which season each of the 52 weeks of the year falls within for a given species; set `return_df = TRUE` to get a data frame with one row per week instead of a character vector
- Removed all functions previously listed as deprecated or defunct (they have been unavailable or erroring since at least v3.2022.1)
- `load_data_coverage()`'s arguments have been reordered so that the required `weeks` argument comes before `product`, which now has a default; calls relying on positional matching of `product` first must be updated
- Downloads are more robust and secure: an on-demand-first backend approach, better handling of interrupted/failed transfers and flaky connections, and the access key is no longer exposed in download error messages
- `grid_sample()` and `grid_sample_stratified()` now support space-only sampling (no time dimension), which the documentation described but was previously impossible to request, plus several other sampling bug fixes
- Miscellaneous bug fixes and efficiency improvements

# ebirdst 4.2023.0

- Transition to having all the `load_*()` functions download directly rather than having to call `ebirdst_download_status()`
- Converted vignettes to Quarto and moved them to website-only pkgdown articles; the package no longer ships built-in vignettes to CRAN (documentation lives at <https://ebird.github.io/ebirdst/>)
- Add `ebirdst_regional_stats()` to load regional summary statistics for all species
- Add `ebirdst_data_inventory()` and `ebirdst_delete()` to manage files downloaded by `ebirdst`
- Move to air auto-formatting and jarl linting
- Efficiency improvements for grid_sample()
- `grid_sample_stratified()` gains a `cell_quantile_cap` argument to limit how many observations a single chronically over-sampled site (e.g. a bird feeder) can contribute

# ebirdst 3.2023.1

- added a function to generate abundance-scaled circles for trends
- fixed bug preventing tibbles from being passed to grid sampling functions
- clarified documentation for sampling function
- fixed bug in `get_species()` for Yellow-bellied Sapsucker

# ebirdst 3.2023.0

- update for 2023 data release
- add capability to download and load data coverage layers
- Northern Goshawk species code was incorrect
- on some VPNs downloading from https raises an error, switch to http in these cases
- update vignettes: add links to YouTube, expand applications, add API vignette

# ebirdst 3.2022.3

- arrow is back on CRAN, move from Suggests back to Imports
- add 6 new species for Australia

# ebirdst 3.2022.2

- switch terminology from "trajectory" to "migration chronology"
- ensure `rasterize_trends()` works for older versions of `terra` (issue #7)
- move `arrow` package to Suggests until it is back on CRAN (see https://github.com/apache/arrow/issues/39806)

# ebirdst 3.2022.1

- Documented which functions are deprecated and defunct relative to version
  2.2021.3 under topics `ebirdst-defunct` and `ebirdst-deprecated` and added
  them back into the package.  This allows other packages to conditionally 
  reference them when 2.2021.3 is installed while still passing CRAN checks. 

# ebirdst 3.2022.0

- new 2022 status data and trends data released for the first time!
- major overhaul to allow more targeting downloading of data
- all stixel-level results (PPMS/PIs/PDs) removed, replaced with spatialized raster versions
- no more restart required after updating API key
- change package-level documentation as per roxygen2 suggestions

# ebirdst 2.2021.3

- fix bug causing stixels with missing bounds to raise an error in `ebirdst_habitat()`
- add a function to estimate MCC-F1 for `ebirdst_ppms()`

# ebirdst 2.2021.2

- add a more robust grid sampling function.

# ebirdst 2.2021.1

- release the final batch of 300 species for 2021 bringing the total to 2,282

# ebirdst 2.2021.0

- transition from using raster to terra for handling raster data
- move the following packages from Imports to Suggests: gbm, mgcv, precrec, PresenceAbsence
- move package to the eBird GitHub organization https://github.com/ebird/ebirdst

# ebirdst 1.2021.3

- patch to fix a bug introduced in last release causing missing config files from data downloads [issue #44]

# ebirdst 1.2021.2

- fix bug causing species with same base code to be downloaded together, e.g. leafly also downloads leafly2 [issue #43]

# ebirdst 1.2021.1

- fix bug with extent in `load_fac_map_parameters()`, GitHub issue #40
- use dynamic PAT cutoff in PPM calculations
- update species list to account for second release of eBird data this year

# ebirdst 1.2021.0

- update for the v2021 eBird Status and Trends data

# ebirdst 1.2020.1

- CRAN checks found files created and left behind in ~/Desktop, relocated test files to tempdir() and deleting after test completion with withr::defer()  

# ebirdst 1.2020.0

- major update to align with the new eBird Status and Trends API
- update to align with the 2020 eBird Status Data Products
- transition from rappdirs to tools::R_user_dir() for handling download directories
- all new vignettes

# ebirdst 0.3.5

- bug fix: API update is causing all data downloads to fail

# ebirdst 0.3.4

- rename master branch to main on GitHub requires different download path for example data

# ebirdst 0.3.3

- move example data to GitHub

# ebirdst 0.3.2

- again try to prevent tests and examples from leaving files behind to pass CRAN checks

# ebirdst 0.3.1

- prevent tests and examples from leaving files behind to pass CRAN checks

# ebirdst 0.3.1

- prevent tests and examples from leaving files behind to pass CRAN checks

# ebirdst 0.3.0

- add support for new data structures used for 2020 eBird Status and Trends
- functionality to handle partial dependence data added
- overhaul of package API to be more intuitive and streamlined
- all documentation and vignettes updated

# ebirdst 0.2.2

- add support for variable ensemble support in `compute_ppms()`

# ebirdst 0.2.1

- bug fix: corrected date types in seasonal definitions
- bug fix: fixed possibility that ebirdst_extent could produce invalid date (day 366 of 2015)
- added import of pipe operator
- `velox` was archived, removed dependency from Suggests
- `fasterize` was archived, removed dependency from Imports

# ebirdst 0.2.0

- change maintainer to Matthew Strimas-Mackey
- update to access 2019 status and trends data
- partial dependence data no longer available, all references to PDs removed
- bug fix: `load_raster()` gave incorrect names to seasonal rasters
- bug fix: didn't properly implement quantile binning
- `date_to_st_week()` gets the status and trends week for a give vector of dates

# ebirdst 0.1.0

- first CRAN release
