#' Spatiotemporal grid sampling of observation data
#'
#' Sample observation data on a spacetime grid to reduce spatiotemporal bias.
#'
#' @param x data frame; observations to sample, including at least the columns
#'   defining the location in space and time. Additional columns can be included
#'   such as features that will later be used in model training.
#' @param coords character; names of the spatial and temporal coordinates. By
#'   default the spatial coordinates should be `longitude` and `latitude`, and
#'   the temporal coordinate should be `day_of_year`. Provide only the two
#'   spatial coordinates to perform spatial-only sampling; in this case, if
#'   `res` is not specified, the temporal component of the default resolution
#'   is dropped.
#' @param is_lonlat logical; if the points are in unprojected, lon-lat
#'   coordinates. In this case, the points will be projected to an equal area
#'   Eckert IV CRS prior to grid assignment.
#' @param res numeric; resolution of the spatiotemporal grid in the x, y, and
#'   time dimensions. Unprojected locations are projected to an equal area
#'   coordinate system prior to sampling, and resolution should therefore be
#'   provided in units of meters. The temporal resolution should be in the
#'   native units of the time coordinate in the input data frame, typically it
#'   will be a number of days. Provide only the two spatial resolutions to
#'   perform spatial-only sampling. If only two spatial `coords` are given and
#'   `res` is not specified, the default spatial resolution is used without a
#'   temporal component.
#' @param jitter_grid logical; whether to jitter the location of the origin of
#'   the grid to introduce some randomness.
#' @param sample_size_per_cell integer; number of observations to sample from
#'   each grid cell.
#' @param cell_sample_prop proportion `(0-1]`; if less than 1, only this
#'   proportion of cells will be randomly selected for sampling.
#' @param keep_cell_id logical; whether to retain a unique cell identifier,
#'   stored in column named `.cell_id`.
#' @param grid_definition list defining the spatiotemporal sampling grid as
#'   returned by [assign_to_grid()] in the form of an attribute of the returned
#'   data frame.
#'
#' @details
#' [grid_sample_stratified()] performs stratified case control sampling,
#' independently sampling from strata defined by, for example, year and
#' detection/non-detection. Within each stratum, [grid_sample()] is used to
#' sample the observations on a spatiotemporal grid. In addition, if case
#' control sampling is turned on, the detections are oversampled to increase the
#' frequency of detections in the dataset.
#'
#' The sampling grid is defined, and assignment of locations to cells occurs, in
#' [assign_to_grid()]. Consult the help for that function for further details on
#' how the grid is generated and locations are assigned. Note that providing a
#' 2-element vector to `res` drops the time component of the grid and
#' spatial-only subsampling is performed; in that case any temporal coordinate
#' named in `coords` is ignored. Similarly, providing only the two spatial
#' coordinates to `coords` while leaving `res` at its default performs
#' spatial-only subsampling at the default spatial resolution.
#'
#' @return A data frame of the spatiotemporally sampled data.
#' @export
#'
#' @examples
#' set.seed(1)
#'
#' # generate some example observations
#' n_obs <- 10000
#' checklists <- data.frame(longitude = rnorm(n_obs, sd = 0.1),
#'                          latitude = rnorm(n_obs, sd = 0.1),
#'                          day_of_year = sample.int(28, n_obs, replace = TRUE),
#'                          year = NA_integer_,
#'                          obs = rpois(n_obs, lambda = 0.05),
#'                          forest_cover = runif(n_obs),
#'                          island = as.integer(runif(n_obs) > 0.95))
#' # add a year column, giving more data to recent years
#' checklists$year <- sample(seq(2016, 2020), size = n_obs, replace = TRUE,
#'                           prob = seq(0.3, 0.7, length.out = 5))
#' # create several rare islands
#' checklists$island[sample.int(nrow(checklists), 9)] <- 2:10
#'
#' # basic spatiotemporal grid sampling
#' sampled <- grid_sample(checklists)
#'
#' # plot original data and grid sampled data
#' par(mar = c(0, 0, 0, 0))
#' plot(checklists[, c("longitude", "latitude")],
#'      pch = 19, cex = 0.3, col = "#00000033",
#'      axes = FALSE)
#' points(sampled[, c("longitude", "latitude")],
#'        pch = 19, cex = 0.3, col = "red")
#'
#' # case control sampling stratified by year and island
#' # return a maximum of 1000 checklists
#' sampled_cc <- grid_sample_stratified(checklists, sample_by = "island",
#'                                      maximum_ss = 1000)
#'
#' # case control sampling increases the prevalence of detections
#' mean(checklists$obs > 0)
#' mean(sampled$obs > 0)
#' mean(sampled_cc$obs > 0)
#'
#' # stratifying by island ensures all levels are retained, even rare ones
#' table(checklists$island)
#' # normal grid sampling loses rare island levels
#' table(sampled$island)
#' # stratified grid sampling retain at least one observation from each level
#' table(sampled_cc$island)
grid_sample <- function(
  x,
  coords = c("longitude", "latitude", "day_of_year"),
  is_lonlat = TRUE,
  res = c(3000, 3000, 7),
  jitter_grid = TRUE,
  sample_size_per_cell = 1,
  cell_sample_prop = 0.75,
  keep_cell_id = FALSE,
  grid_definition = NULL
) {
  # input checks
  stopifnot(is.data.frame(x))
  stopifnot(
    is.character(coords),
    length(coords) %in% c(2, 3),
    !anyNA(coords),
    all(coords %in% names(x))
  )
  stopifnot(is_flag(is_lonlat))
  stopifnot(is.numeric(res), length(res) %in% c(2, 3), all(res > 0))
  stopifnot(is_flag(jitter_grid))
  stopifnot(is_count(sample_size_per_cell), sample_size_per_cell > 0)
  stopifnot(
    is.numeric(cell_sample_prop),
    length(cell_sample_prop) == 1,
    cell_sample_prop > 0,
    cell_sample_prop <= 1
  )
  stopifnot(is_flag(keep_cell_id))

  # spatial-only coords drop the temporal component of the default res
  if (missing(res)) {
    res <- res[seq_along(coords)]
  }
  coords <- resolve_coords(coords, res)

  # handle edge case of no observations
  if (nrow(x) == 0) {
    return(x)
  }

  # assign the observations to a grid, then randomly sample within it; kept as
  # two separate internal helpers so that grid_sample_stratified() can assign
  # the detection-oversampling grid once and only repeat the random draw on
  # each of its resampling iterations, rather than recomputing the grid
  # assignment every time
  cell_id <- grid_cell_id(
    x,
    coords = coords,
    is_lonlat = is_lonlat,
    res = res,
    jitter_grid = jitter_grid,
    grid_definition = grid_definition
  )
  return(sample_from_cells(
    x,
    cell_id = cell_id,
    sample_size_per_cell = sample_size_per_cell,
    cell_sample_prop = cell_sample_prop,
    keep_cell_id = keep_cell_id
  ))
}

#' @param unified_grid logical; whether a single, unified spatiotemporal
#'   sampling grid should be defined and used for all observations in `x` or a
#'   different grid should be used for each stratum.
#' @param by_year logical; whether the sampling should be done stratified by
#'   year (TRUE) or ignoring year (FALSE). If sampling by year is turned on, N
#'   observations will be sampled from each grid cell for each year, while if it
#'   is turned off, N observations will be sampled per grid cell across all
#'   years. If using sampling by year, the input data frame `x` must have a
#'   `year` column.
#' @param case_control logical; whether to apply case control sampling whereby
#'   presence and absence are sampled independently.
#' @param obs_column character; if `case_control = TRUE`, this is the name of
#'   the column in `x` that defines detection (`obs_column > 0`) and
#'   non-detection (`obs_column == 0`).
#' @param sample_by character; additional columns in `x` to stratify sampling
#'   by. For example, if a landscape has many small islands (defined by an
#'   `island` variable) and we wish to sample from each independently, use
#'   `sample_by = "island"`.
#' @param min_detection_probability proportion `[0-1)`; the minimum detection
#'   probability in the final dataset. If `case_control = TRUE`, and the
#'   proportion of detections in the grid sampled dataset is below this level,
#'   then additional detections will be added via grid sampling the detections
#'   from the input dataset until at least this proportion of detections appears
#'   in the final dataset. This will typically result in duplication of some
#'   observations in the final dataset. To turn this off this feature use
#'   `min_detection_probability = 0`.
#' @param maximum_ss integer; the maximum sample size in the final dataset. If
#'   the grid sampling yields more than this number of observations,
#'   `maximum_ss` observations will be selected randomly from the full set. Note
#'   that this subsampling will be performed in such a way that all levels of
#'   each strata will have at least one observation within the final dataset,
#'   and therefore it is not truly randomly sampling.
#' @param jitter_columns character; if detections are oversampled to achieve the
#'   minimum detection probability, some observations will be duplicated, and it
#'   can be desirable to slightly "jitter" the values of model training features
#'   for these duplicated observations. This argument defines the column names
#'   in `x` that will be jittered.
#' @param jitter_sd numeric; strength of the jittering in units of standard
#'   deviations, see `jitter_columns`.
#' @param cell_quantile_cap proportion `(0, 1]` or `NULL`; if provided, limits
#'   how many observations any single spatial grid cell can contribute to the
#'   grid-sampled data, reducing the influence of chronically over-sampled sites
#'   (e.g. bird feeders). For each observation class, the per-cell observation
#'   count is capped at this quantile of the distribution of per-cell counts:
#'   cells above the quantile are randomly reduced down to it, while cells at or
#'   below it are left unchanged. Because the threshold is taken from the data
#'   itself, it adapts to each dataset. Detections and non-detections are capped
#'   independently by the same rule. At least one observation of every level of
#'   every column in `sample_by` is always retained, even if this means a cell
#'   exceeds the cap, so rare strata (e.g. a remote island) are never lost;
#'   `year` (when `by_year = TRUE`) is not protected, so years can be thinned
#'   out of chronically over-sampled cells like any other observation. `NULL`
#'   (the default) or a value of `1` applies no cap.
#' @param ... additional arguments defining the spatiotemporal grid; passed to
#'   [grid_sample()].
#'
#' @rdname grid_sample
#' @export
grid_sample_stratified <- function(
  x,
  coords = c("longitude", "latitude", "day_of_year"),
  is_lonlat = TRUE,
  unified_grid = FALSE,
  keep_cell_id = FALSE,
  by_year = TRUE,
  case_control = TRUE,
  obs_column = "obs",
  sample_by = NULL,
  min_detection_probability = 0,
  maximum_ss = NULL,
  jitter_columns = NULL,
  jitter_sd = 0.1,
  cell_quantile_cap = NULL,
  ...
) {
  # input checks
  stopifnot(is.data.frame(x))
  stopifnot(
    is.character(coords),
    length(coords) %in% c(2, 3),
    !anyNA(coords),
    all(coords %in% names(x))
  )
  stopifnot(is_flag(is_lonlat), is_flag(unified_grid), is_flag(keep_cell_id))
  stopifnot(is_flag(case_control))
  if (case_control) {
    stopifnot(
      is.character(obs_column),
      length(obs_column) == 1,
      obs_column %in% names(x)
    )
    if (anyNA(x[[obs_column]])) {
      stop(
        "The obs_column '",
        obs_column,
        "' contains missing values, which ",
        "is not supported when case_control = TRUE."
      )
    }
  }
  if (is.null(sample_by)) {
    sample_by <- character()
  }
  stopifnot(is.character(sample_by), all(sample_by %in% names(x)))
  stopifnot(is_flag(by_year))
  if (by_year) {
    stopifnot("year" %in% names(x))
    sample_by <- union("year", sample_by)
  }
  if (length(sample_by) > 0) {
    na_cols <- sample_by[vapply(x[sample_by], anyNA, logical(1))]
    if (length(na_cols) > 0) {
      stop(
        "The following column(s) used for stratified sampling contain ",
        "missing values, which is not supported: \n  ",
        paste(na_cols, collapse = "\n  ")
      )
    }
  }
  if (!is.null(maximum_ss)) {
    stopifnot(is_count(maximum_ss), maximum_ss > 0)
  }
  stopifnot(
    is.numeric(min_detection_probability),
    length(min_detection_probability) == 1,
    min_detection_probability >= 0,
    min_detection_probability < 1
  )
  if (!is.null(cell_quantile_cap)) {
    stopifnot(
      is.numeric(cell_quantile_cap),
      length(cell_quantile_cap) == 1,
      cell_quantile_cap > 0,
      cell_quantile_cap <= 1
    )
  }

  # grid parameters passed via ... to grid_sample(), resolved once here so the
  # same grid is used for the unified grid, the per-cell cap, and the
  # detection-oversampling pool; defaults match those of grid_sample()
  dots <- list(...)
  grid_res <- dots[["res"]]
  if (is.null(grid_res)) {
    # spatial-only coords drop the temporal component of the default res
    grid_res <- eval(formals(grid_sample)[["res"]])[seq_along(coords)]
  }
  grid_jitter <- dots[["jitter_grid"]]
  if (is.null(grid_jitter)) {
    grid_jitter <- eval(formals(grid_sample)[["jitter_grid"]])
  }
  cap_res_xy <- grid_res[seq_len(2)]
  coords <- resolve_coords(coords, grid_res)

  if (keep_cell_id && !unified_grid) {
    warning(
      "Cell IDs can only be returned if unified_grid = TRUE since ",
      "different grids are used for each stratum otherwise. Setting ",
      "keep_cell_id = FALSE"
    )
    keep_cell_id <- FALSE
  }

  if (!is.null(jitter_columns)) {
    stopifnot(is.character(jitter_columns), all(jitter_columns %in% names(x)))
    stopifnot(is.numeric(jitter_sd), length(jitter_sd) == 1, jitter_sd >= 0)

    # ensure columns to jitter are numeric
    col_types <- vapply(x, class, character(1))
    col_types <- col_types[jitter_columns]
    not_numeric <- names(col_types)[!col_types %in% c("numeric", "integer")]
    if (length(not_numeric) > 0) {
      stop(
        "The following jitter columns must be of type numeric or integer: ",
        paste(not_numeric, collapse = ", ")
      )
    }
  }

  # handle edge case of no observations
  if (nrow(x) == 0) {
    return(x)
  }

  # no strata defined
  if (
    !by_year && !case_control && (is.null(sample_by) || length(sample_by) == 0)
  ) {
    return(grid_sample(
      x,
      coords = coords,
      is_lonlat = is_lonlat,
      keep_cell_id = keep_cell_id,
      ...
    ))
  }

  # subset to just the location and strata columns
  locs <- x[, coords, drop = FALSE]

  # project once now to avoid having to do it for every stratum
  if (is_lonlat) {
    xy <- project_equal_area(locs, coords = coords[seq_len(2)])
    # add time dimension
    if (length(coords) == 3) {
      xy[["t"]] <- locs[[coords[3]]]
    }
    locs <- xy
    coords <- c("x", "y", "t")[seq_along(coords)]
    is_lonlat <- FALSE
    rm(xy)
  }
  locs[[".row"]] <- seq_len(nrow(locs))

  # subset to just the location and strata columns
  locs <- dplyr::bind_cols(locs, x[, sample_by, drop = FALSE])

  # add presence/absence columns for case control sampling
  # also stratify by this new column
  if (case_control) {
    locs[[".detected"]] <- x[[obs_column]] > 0

    # turn off case control sampling if there is only one class
    if (all(locs[[".detected"]])) {
      message("No non-detections in dataset, setting case_control = FALSE")
      case_control <- FALSE
    } else if (!any(locs[[".detected"]])) {
      message("No detections in dataset, setting case_control = FALSE")
      case_control <- FALSE
    } else {
      sample_by <- c(sample_by, ".detected")
    }
  }

  # split all locs into strata
  locs_split <- split(locs, f = locs[, sample_by, drop = FALSE], drop = TRUE)

  # define the grid once for all observations
  grid_definition <- NULL
  if (unified_grid) {
    cells <- assign_to_grid(
      points = locs,
      coords = coords,
      is_lonlat = is_lonlat,
      res = grid_res,
      jitter_grid = grid_jitter
    )
    grid_definition <- attr(cells, "grid_definition")
    rm(cells)
  }

  # sample from each stratum
  sampled <- lapply(
    locs_split,
    FUN = grid_sample,
    coords = coords,
    is_lonlat = is_lonlat,
    keep_cell_id = keep_cell_id,
    grid_definition = grid_definition,
    ...
  )
  rm(locs_split)
  sampled <- dplyr::bind_rows(sampled)

  # limit how many observations any single spatial cell contributes, reducing
  # the influence of chronically over-sampled sites; see
  # cap_cells_by_quantile(). NULL or a value of 1 applies no cap
  if (!is.null(cell_quantile_cap) && cell_quantile_cap < 1) {
    cap_sample_by <- setdiff(sample_by, c("year", ".detected"))
    sampled <- cap_cells_by_quantile(
      sampled = sampled,
      prob = cell_quantile_cap,
      coords = coords,
      res_xy = cap_res_xy,
      case_control = case_control,
      sample_by = cap_sample_by
    )
  }

  # subsample to decrease sample size to maximum
  if (!is.null(maximum_ss) && nrow(sampled) > maximum_ss) {
    sample_prop <- maximum_ss / nrow(sampled)
    if (case_control) {
      # case control sampling on: sample preserving detection probability
      # calculate detection probability for the grid sampled data
      det_prob <- mean(sampled[[".detected"]], na.rm = TRUE)

      # bias to detections if detection probability is below the minimum
      # otherwise preserve the detection probability
      target_det_prob <- max(det_prob, min_detection_probability)
      target_prop_det <- sample_prop * target_det_prob / det_prob
      target_prop_non <- sample_prop * (1 - target_det_prob) / (1 - det_prob)

      # sample detections
      s <- split(sampled, f = sampled[[".detected"]], drop = TRUE)
      sample_by_nodet <- setdiff(sample_by, ".detected")
      if (target_prop_det < 1 && "TRUE" %in% names(s)) {
        s[["TRUE"]] <- sample_stratify(
          s[["TRUE"]],
          prop = target_prop_det,
          sample_by = sample_by_nodet
        )
      }
      # sample non-detections
      if (target_prop_non < 1 && "FALSE" %in% names(s)) {
        s[["FALSE"]] <- sample_stratify(
          s[["FALSE"]],
          prop = target_prop_non,
          sample_by = sample_by_nodet
        )
      }
      sampled <- dplyr::bind_rows(s)
      rm(s)
    } else if (nrow(sampled) > maximum_ss) {
      sampled <- sample_stratify(
        sampled,
        prop = sample_prop,
        sample_by = sample_by
      )
    }
  }

  # if case control sampling is off, return here
  if (!case_control) {
    x_sampled <- x[sampled[[".row"]], ]
    if (keep_cell_id) {
      x_sampled[[".cell_id"]] <- sampled[[".cell_id"]]
    }
    return(x_sampled)
  }

  # oversample detections if detection probability is below minimum
  det_prob <- mean(sampled[[".detected"]], na.rm = TRUE)
  if (det_prob < min_detection_probability && det_prob > 0) {
    # just the detections
    locs_det <- locs[locs[[".detected"]], ]

    # split detections by year, but ignore other strata at this stage
    if (by_year) {
      locs_split <- split(locs_det, f = locs_det[["year"]], drop = TRUE)
    } else {
      locs_split <- list(locs_det)
    }
    rm(locs_det)

    # the grid assignment for the detections doesn't change across the
    # resampling iterations below, only the random draw from each cell does,
    # so it's computed once here rather than redone on every one of up to 25
    # passes
    cell_ids <- lapply(
      locs_split,
      FUN = grid_cell_id,
      coords = coords,
      is_lonlat = is_lonlat,
      res = grid_res,
      jitter_grid = grid_jitter,
      grid_definition = grid_definition
    )

    cell_n <- dots[["sample_size_per_cell"]]
    if (is.null(cell_n)) {
      cell_n <- eval(formals(grid_sample)[["sample_size_per_cell"]])
    }
    cell_prop <- dots[["cell_sample_prop"]]
    if (is.null(cell_prop)) {
      cell_prop <- eval(formals(grid_sample)[["cell_sample_prop"]])
    }

    # target probability
    p <- min_detection_probability
    n_non <- sum(!sampled[[".detected"]], na.rm = TRUE)

    # repeatedly add additional grid sampled positives, up to 25 times
    for (i in seq_len(25)) {
      # number of detections to add to reach the target
      n_det <- sum(sampled[[".detected"]], na.rm = TRUE)
      n_det_add <- round(n_non * p / (1 - p) - n_det)
      if (n_det_add <= 0) {
        break
      }

      # resample from the fixed grid assignment computed above
      add_dets <- Map(
        function(stratum, ids) {
          return(sample_from_cells(
            stratum,
            cell_id = ids,
            sample_size_per_cell = cell_n,
            cell_sample_prop = cell_prop,
            keep_cell_id = keep_cell_id
          ))
        },
        locs_split,
        cell_ids
      )
      add_dets <- dplyr::bind_rows(add_dets)
      # only take as many as required to reach the target
      if (nrow(add_dets) > n_det_add) {
        add_dets <- dplyr::slice_sample(add_dets, n = n_det_add)
      }
      sampled <- dplyr::bind_rows(sampled, add_dets)
    }
  }

  # if covariate jittering doesn't need to be performed, return here
  has_duplicates <- anyDuplicated(sampled[[".row"]]) > 0
  if (is.null(jitter_columns) || jitter_sd == 0 || !has_duplicates) {
    x_sampled <- x[sampled[[".row"]], ]
    if (keep_cell_id) {
      x_sampled[[".cell_id"]] <- sampled[[".cell_id"]]
    }
    return(x_sampled)
  }

  # identify duplicate records
  dupes <- duplicated(sampled[[".row"]])
  x_dupes <- x[sampled[[".row"]][dupes], ]
  x_sampled <- x[sampled[[".row"]][!dupes], ]
  if (keep_cell_id) {
    x_dupes[[".cell_id"]] <- sampled[[".cell_id"]][dupes]
    x_sampled[[".cell_id"]] <- sampled[[".cell_id"]][!dupes]
  }

  # estimate standard deviation from full dataset
  col_sd <- apply(
    x[, jitter_columns, drop = FALSE],
    MARGIN = 2,
    FUN = stats::sd,
    na.rm = TRUE
  )
  # scale standard deviation
  col_sd <- col_sd * jitter_sd

  # apply jittering to each column
  for (col in jitter_columns) {
    jitter_amt <- col_sd[[col]] * stats::runif(nrow(x_dupes), min = -1, max = 1)
    x_dupes[[col]] <- x_dupes[[col]] + jitter_amt
  }

  # combine and return jittered and unjittered data
  return(dplyr::tibble(dplyr::bind_rows(x_sampled, x_dupes)))
}


#' Assign points to a spacetime grid
#'
#' Given a set of points in space and (optionally) time, define a regular grid
#' with given dimensions, and return the grid cell index for each point.
#'
#' @param points data frame; points with spatial coordinates `x` and `y`, and an
#'   optional time coordinate `t`.
#' @param coords character; names of the spatial and temporal coordinates in the
#'   input dataframe. Only provide these names if you want to overwrite the
#'   default coordinate names: `c("x", "y", "t")` or `c("longitude", "latitude",
#'   "t")` if `is_lonlat = TRUE`.
#' @param is_lonlat logical; if the points are in unprojected, lon-lat
#'   coordinates. In this case, the input data frame should have columns
#'   `"longitude"` and `"latitude"` and the points will be projected to an equal
#'   area Eckert IV CRS prior to grid assignment.
#' @param res numeric; resolution of the grid in the `x`, `y`, and `t`
#'   dimensions, respectively. If only 2 dimensions are provided, a space only
#'   grid will be generated. The units of `res` are the same as the coordinates
#'   in the input data unless `is_lonlat` is true in which case the `x` and `y`
#'   resolution should be provided in meters.
#' @param jitter_grid logical; whether to jitter the location of the origin of
#'   the grid to introduce some randomness.
#' @param grid_definition list; object defining the grid via the `origin` and
#'   `resolution` components. To assign multiple sets of points to exactly the
#'   same grid, [assign_to_grid()] returns a data frame with a `grid_definition`
#'   attribute that can be passed to subsequent calls to [assign_to_grid()].
#'   `res` and `jitter` are ignored if `grid_definition` is provided.
#'
#' @return Data frame with the indices of the space-only and spacetime grid
#'   cells. This data frame will have a `grid_definition` attribute that can be
#'   used to reconstruct the grid.
#' @export
#'
#' @examples
#' set.seed(1)
#'
#' # generate some example points
#' points_xyt <- data.frame(x = runif(100), y = runif(100), t = rnorm(100))
#' # assign to grid
#' cells <- assign_to_grid(points_xyt, res = c(0.1, 0.1, 0.5))
#'
#' # assign a second set of points to the same grid
#' assign_to_grid(points_xyt, grid_definition = attr(cells, "grid_definition"))
#'
#' # assign lon-lat points to a 10km space-only grid
#' points_ll <- data.frame(longitude = runif(100, min = -180, max = 180),
#'                         latitude = runif(100, min = -90, max = 90))
#' assign_to_grid(points_ll, res = c(10000, 10000), is_lonlat = TRUE)
#'
#' # overwrite default coordinate names, 5km by 1 week grid
#' points_names <- data.frame(lon = runif(100, min = -180, max = 180),
#'                            lat = runif(100, min = -90, max = 90),
#'                            day = sample.int(365, size = 100))
#' assign_to_grid(points_names,
#'                res = c(5000, 5000, 7),
#'                coords = c("lon", "lat", "day"),
#'                is_lonlat = TRUE)
assign_to_grid <- function(
  points,
  coords = NULL,
  is_lonlat = FALSE,
  res,
  jitter_grid = TRUE,
  grid_definition = NULL
) {
  if (!is.null(grid_definition)) {
    stopifnot(all(c("res", "origin") %in% names(grid_definition)))
    res <- grid_definition[["res"]]
  } else {
    stopifnot(is_flag(jitter_grid))
  }
  stopifnot(is.numeric(res), length(res) %in% c(2, 3), all(res > 0))
  stopifnot(is_flag(is_lonlat))

  if (!is.null(coords)) {
    stopifnot(
      is.character(coords),
      length(coords) == length(res),
      !anyNA(coords),
      all(coords %in% names(points))
    )
    if (is_lonlat) {
      default_names <- c("longitude", "latitude", "t")
    } else {
      default_names <- c("x", "y", "t")
    }
    default_names <- default_names[seq_len(length(coords))]
    names(points)[match(coords, names(points))] <- default_names
  }

  # project to equal area if unprojected
  if (is_lonlat) {
    stopifnot(all(c("longitude", "latitude") %in% names(points)))
    coords <- project_equal_area(points, c("longitude", "latitude"))
    # add temporal columns
    if ("t" %in% names(points)) {
      coords[["t"]] <- points[["t"]]
    }
    points <- coords
    rm(coords)
  }

  # 2d or 3d grid?
  if (length(res) == 2) {
    stopifnot(all(c("x", "y") %in% names(points)))
    points <- points[, c("x", "y")]
    time_dim <- FALSE
  } else {
    stopifnot(all(c("x", "y", "t") %in% names(points)))
    points <- points[, c("x", "y", "t")]
    time_dim <- TRUE
  }

  # define grid based on lower left corner of grid
  if (is.null(grid_definition)) {
    ll <- apply(points, 2, min, na.rm = TRUE)
    # jitter
    if (jitter_grid) {
      jitter_amount <- stats::runif(length(res)) * res
      ll <- ll - jitter_amount
    }
  } else {
    ll <- grid_definition[["origin"]]
  }

  # assign indexes for space dimensions
  x_cell <- 1 + (points[["x"]] - ll[1]) %/% res[1]
  y_cell <- 1 + (points[["y"]] - ll[2]) %/% res[2]
  if (is.null(grid_definition)) {
    grid_dim <- c(x = max(x_cell), y = max(y_cell))
  } else {
    grid_dim <- grid_definition[["dim"]]
  }
  stopifnot(!is.na(x_cell), !is.na(y_cell))
  cells <- dplyr::tibble(cell_xy = paste0(x_cell, "-", y_cell))

  # assign spacetime index
  if (time_dim) {
    t_cell <- 1 + (points[["t"]] - ll[3]) %/% res[3]
    if (is.null(grid_definition)) {
      grid_dim <- c(grid_dim, t = max(t_cell))
    }
    stopifnot(!is.na(t_cell))
    cells[["cell_xyt"]] <- paste0(cells[["cell_xy"]], "-", t_cell)
  }

  # check that none of the points were outside the grid
  if (!is.null(grid_definition)) {
    x_out <- any(x_cell < 1) || any(x_cell > grid_dim[["x"]])
    y_out <- any(y_cell < 1) || any(y_cell > grid_dim[["y"]])
    if (x_out || y_out) {
      stop("some points fall outside the provided spatial grid")
    }
    if (time_dim && (any(t_cell < 1) || any(t_cell > grid_dim[["t"]]))) {
      stop("some points fall outside the provided temporal grid")
    }
  }

  # attach grid definition to return object
  attr(cells, "grid_definition") <- list(res = res, dim = grid_dim, origin = ll)
  return(cells)
}


# internal ----

# reconcile the coordinate names with the grid resolution: a 2-element res
# defines a space-only grid, so any temporal coordinate is dropped and only
# the spatial coordinates are used
resolve_coords <- function(coords, res) {
  if (length(res) > length(coords)) {
    stop(
      "res has ",
      length(res),
      " elements but coords has only ",
      length(coords),
      ". Either name a temporal coordinate in coords, or provide a 2-element ",
      "res to perform spatial-only sampling."
    )
  }
  return(coords[seq_along(res)])
}

# assign each row of x to a spatiotemporal grid cell, returning the cell id
# as a character vector; factored out of grid_sample() so that a grid
# assignment can be computed once and reused for repeated random draws, e.g.
# by the detection-oversampling loop in grid_sample_stratified()
grid_cell_id <- function(
  x,
  coords,
  is_lonlat,
  res,
  jitter_grid,
  grid_definition
) {
  if (!is.null(grid_definition)) {
    cells <- assign_to_grid(points = x, grid_definition = grid_definition)
  } else {
    cells <- assign_to_grid(
      points = x,
      res = res,
      coords = coords,
      jitter_grid = jitter_grid,
      is_lonlat = is_lonlat,
      grid_definition = NULL
    )
  }

  # was this a spacetime grid or just a spatial grid
  if ("cell_xyt" %in% names(cells)) {
    cell_id <- cells[["cell_xyt"]]
  } else if ("cell_xy" %in% names(cells)) {
    cell_id <- cells[["cell_xy"]]
  } else {
    stop("Invalid cells generated by assign_to_grid()")
  }

  if (anyNA(cell_id)) {
    stop("Sampling grid did not capture all points.")
  }

  return(cell_id)
}

# randomly sample up to sample_size_per_cell rows of x from each grid cell,
# given a cell id already computed for each row (see grid_cell_id())
sample_from_cells <- function(
  x,
  cell_id,
  sample_size_per_cell,
  cell_sample_prop,
  keep_cell_id
) {
  # integer surrogate key for grouping; match() hashes rather than sorts, so
  # this avoids the character sort that tapply()/factor() would otherwise do
  cell_key <- match(cell_id, unique(cell_id))
  row_number <- seq_along(cell_id)

  # only select a subset of cells, keep at least 1
  if (cell_sample_prop < 1) {
    ids <- unique(cell_key)
    n_cells <- max(round(cell_sample_prop * length(ids)), 1)
    keep_ids <- safe_sample(ids, size = n_cells, replace = FALSE)
    keep <- cell_key %in% keep_ids
    cell_id <- cell_id[keep]
    cell_key <- cell_key[keep]
    row_number <- row_number[keep]
    rm(ids, keep_ids, keep)
  }

  # sample up to sample_size_per_cell rows from each cell: give every row a
  # random score, then within each cell keep the lowest-scoring rows. this is
  # a uniformly random sample without replacement, equivalent to calling
  # safe_sample() once per cell, but fully vectorized instead of looping over
  # cells with tapply()/do.call()
  score <- stats::runif(length(cell_key))
  ord <- order(cell_key, score)
  key_sorted <- cell_key[ord]
  rank_in_cell <- seq_along(key_sorted) - match(key_sorted, key_sorted) + 1
  keep <- rank_in_cell <= sample_size_per_cell
  # row_number holds one entry per input row, so reordering and subsetting it
  # can never introduce duplicates
  sampled <- row_number[ord][keep]

  # extract just the sampled rows of the original dataset
  x_sampled <- dplyr::tibble(x[sampled, ])
  if (keep_cell_id) {
    lookup <- match(sampled, row_number)
    x_sampled[[".cell_id"]] <- cell_id[lookup]
  }
  return(x_sampled)
}

# project to equal area
project_equal_area <- function(points, coords = c("longitude", "latitude")) {
  stopifnot(all(coords %in% names(points)))
  locs <- terra::vect(
    as.data.frame(points[, coords]),
    geom = coords,
    crs = "epsg:4326"
  )
  locs <- terra::project(locs, y = "+proj=eck4")
  locs <- as.data.frame(terra::crds(locs))
  return(stats::setNames(locs, c("x", "y")))
}

# safe version of sample() that works when length(x) == 1
safe_sample <- function(x, size, ...) {
  if (length(x) <= size || length(x) == 1) {
    return(x)
  }
  return(sample(x, size = size, ...))
}

sample_stratify <- function(x, prop, sample_by) {
  if (length(sample_by) == 0) {
    x <- list(x)
  } else {
    x <- split(x, f = x[, sample_by, drop = FALSE], drop = TRUE)
  }
  n <- vapply(x, FUN = nrow, FUN.VALUE = integer(1))
  # ensure at least one row is retained from each stratum
  size <- pmax(1, round(n * prop))
  # sample by group
  sampled <- mapply(
    FUN = dplyr::slice_sample,
    .data = x,
    n = size,
    SIMPLIFY = FALSE
  )
  return(dplyr::bind_rows(sampled))
}

# cap the number of observations contributed by each spatial grid cell at the
# given quantile of the per-cell count distribution; cells above the quantile
# are randomly reduced down to it, cells at or below are left unchanged. this
# is the engine behind grid_sample_stratified()'s cell_quantile_cap argument
#
# at least one observation of every level of every sample_by column is always
# retained, even if that means a cell exceeds the cap; this keeps rare strata
# (e.g. a remote island) from being lost to the random reduction
#
# sampled: data frame of grid-sampled observations, with planar (already
#   projected) coordinate columns named by coords, the sample_by columns and,
#   when case_control is TRUE, a logical .detected column
# prob: proportion (0, 1]; quantile of the per-cell count distribution used
#   as the per-cell cap
# coords: character; coordinate column names (only the first two, the spatial
#   ones, are used)
# res_xy: numeric length-2; spatial grid resolution, same units as the
#   projected coordinates
# case_control: logical; if TRUE, detections and non-detections are capped
#   independently by the same rule
# sample_by: character; names of columns whose levels must each be retained
cap_cells_by_quantile <- function(
  sampled,
  prob,
  coords,
  res_xy,
  case_control,
  sample_by = character()
) {
  if (nrow(sampled) == 0) {
    return(sampled)
  }

  # one consistent (un-jittered) spatial cell id per site so cell ids are
  # comparable across all strata
  cell <- assign_to_grid(
    points = sampled,
    coords = coords[seq_len(2)],
    is_lonlat = FALSE,
    res = res_xy,
    jitter_grid = FALSE
  )[["cell_xy"]]

  # group by cell, and additionally by class within cell when case control is
  # on, so the two classes are capped by the same rule but independently
  if (case_control) {
    group <- paste(cell, sampled[[".detected"]], sep = "\r")
    class_label <- sampled[[".detected"]]
  } else {
    group <- cell
    class_label <- rep(TRUE, nrow(sampled))
  }

  # per-row cap: the count at `prob` of the per-cell distribution, computed
  # separately for each class
  cap_n <- rep(Inf, nrow(sampled)) # default: no trimming
  for (cls in unique(class_label)) {
    in_class <- class_label == cls
    per_cell_counts <- tabulate(match(group[in_class], unique(group[in_class])))
    cap_value <- ceiling(
      stats::quantile(per_cell_counts, probs = prob, names = FALSE)
    )
    # np >= 10 rule: need a tail of >= 10 cells to trust the quantile
    # fixed 10 regardless of q; equals ~10/(1-q) occupied cells (~50 at q=0.8)
    if (sum(per_cell_counts > cap_value) >= 10L) {
      cap_n[in_class] <- cap_value
    }
  }

  # mark one row per level of each sample_by column as protected; a level is
  # never dropped, even if that pushes its cell above the cap. the row
  # standing in for each level is chosen at random so retention doesn't
  # systematically favor, e.g., the first row of the data frame
  protected <- logical(nrow(sampled))
  for (col in sample_by) {
    vals <- sampled[[col]]
    ord <- sample.int(nrow(sampled))
    first_of_level <- ord[!duplicated(vals[ord])]
    # an NA level has nothing meaningful to protect
    first_of_level <- first_of_level[!is.na(vals[first_of_level])]
    protected[first_of_level] <- TRUE
  }

  # give every row a random rank within its group, but sort protected rows to
  # the front so they are never bumped by the cap; keep the first cap_n of
  # each group plus any protected rows past that point. this is a uniform
  # random subsample per cell subject to the retention constraint, fully
  # vectorized rather than looping over cells
  score <- stats::runif(nrow(sampled))
  ord <- order(group, !protected, score)
  group_sorted <- group[ord]
  rank_in_group <- seq_along(group_sorted) -
    match(group_sorted, group_sorted) +
    1
  keep <- rank_in_group <= cap_n[ord] | protected[ord]
  return(sampled[sort(ord[keep]), , drop = FALSE])
}
