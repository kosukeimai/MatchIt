#' Nearest Neighbor Matching
#' @name method_nearest
#'
#' @usage NULL
#'
#' @description
#' In [matchit()], setting `method = "nearest"` performs greedy nearest
#' neighbor matching. A distance is computed between each treated unit and each
#' control unit, and, one by one, each treated unit is assigned a control unit
#' as a match. The matching is "greedy" in the sense that there is no action
#' taken to optimize an overall criterion; each match is selected without
#' considering the other matches that may occur subsequently.
#'
#' This page details the allowable arguments with `method = "nearest"`.
#' See [matchit()] for an explanation of what each argument means in a general
#' context and how it can be specified.
#'
#' Below is how `matchit()` is used for nearest neighbor matching:
#' \preformatted{
#' matchit(formula,
#'         data = NULL,
#'         method = "nearest",
#'         distance = "glm",
#'         link = "logit",
#'         distance.options = list(),
#'         estimand = "ATT",
#'         exact = NULL,
#'         mahvars = NULL,
#'         antiexact = NULL,
#'         discard = "none",
#'         reestimate = FALSE,
#'         s.weights = NULL,
#'         replace = TRUE,
#'         m.order = NULL,
#'         caliper = NULL,
#'         ratio = 1,
#'         min.controls = NULL,
#'         max.controls = NULL,
#'         verbose = FALSE,
#'         ...) }
#'
#' @section Arguments:
#' @section Arguments:
#' \tabular{ll}{
#'   `formula` \tab a two-sided [formula] object containing the treatment and covariates to be used in creating the distance measure used in the matching. \cr
#'   `data` \tab a data frame containing the variables named in `formula`. If not found in `data`, the variables will be sought in the environment. \cr
#'   `method` \tab set here to `"nearest"`. \cr
#'   `distance` \tab the distance measure to be used. See [`distance`] for allowable options. Can be supplied as a distance matrix. \cr
#'   `link` \tab when `distance` is specified as a method of estimating propensity scores, an additional argument controlling the link function used in estimating the distance measure. See [`distance`] for allowable options with each option. \cr
#'   `distance.options` \tab a named list containing additional arguments supplied to the function that estimates the distance measure as determined by the argument to `distance`. \cr
#'   `estimand` \tab a string containing the desired estimand. Allowable options include `"ATT"` and `"ATC"`. See Details. \cr
#'   `exact` \tab for which variables exact matching should take place; two units with different values of an exact matching variable will not be paired. \cr
#'   `mahvars` \tab for which variables Mahalanobis distance matching should take place when `distance` corresponds to a propensity score (e.g., for caliper matching or to discard units for common support). If specified, the distance measure will not be used in matching. \cr
#'   `antiexact` \tab for which variables anti-exact matching should take place; two units with the same value of an anti-exact matching variable will not be paired. \cr
#'   `discard` \tab a string containing a method for discarding units outside a region of common support. Only allowed when `distance` corresponds to a propensity score. \cr
#'   `reestimate` \tab if `discard` is not `"none"`, whether to re-estimate the propensity score in the remaining sample prior to matching. \cr
#'   `s.weights` \tab the variable containing sampling weights to be incorporated into propensity score models and balance statistics. \cr
#'   `replace` \tab whether matching should be done with replacement (i.e., whether control units can be used as matches multiple times). See also the `reuse.max` argument below. Default is `FALSE` for matching without replacement. \cr
#'   `m.order` \tab the order that the matching takes place. Allowable options include `"largest"`, where matching takes place in descending order of distance measures; `"smallest"`, where matching takes place in ascending order of distance measures; `"closest"`, where matching takes place in ascending order of the smallest distance between units; `"farthest"`, where matching takes place in descending order of the smallest distance between units; `"random"`, where matching takes place in a random order; and `"data"` where matching takes place based on the order of units in the data. When `m.order = "random"`, results may differ across different runs of the same code unless a seed is set and specified with [set.seed()]. The default of `NULL` corresponds to `"largest"` when a propensity score is estimated or supplied as a vector and `"data"` otherwise. See Details for more information. \cr
#'   `caliper` \tab the width(s) of the caliper(s) used for caliper matching. Two units with a difference on a caliper variable larger than the caliper will not be paired. See Details and Examples. \cr
#'   `std.caliper` \tab `logical`; when calipers are specified, whether they are in standard deviation units (`TRUE`) or raw units (`FALSE`). \cr
#'   `ratio` \tab how many control units should be matched to each treated unit for k:1 matching. For variable ratio matching, see section "Variable Ratio Matching" in Details below. When `ratio` is greater than 1, all treated units will be attempted to be matched with a control unit before any treated unit is matched with a second control unit, etc. This reduces the possibility that control units will be used up before some treated units receive any matches. \cr
#'   `min.controls`, `max.controls` \tab for variable ratio matching, the minimum and maximum number of controls units to be matched to each treated unit. See section "Variable Ratio Matching" in Details below. \cr
#'   `verbose` \tab `logical`; whether information about the matching process should be printed to the console. When `TRUE`, a progress bar implemented using *RcppProgress* will be displayed along with an estimate of the time remaining. \cr
#'   `...` \tab additional arguments that control the matching specification, described below. \cr
#' }
#'
#' Arguments that can be supplied through `...`:
#'
#'   \itemize{
#'   \item `reuse.max`: `numeric`; the maximum number of
#'   times each control can be used as a match. Setting `reuse.max = 1`
#'   corresponds to matching without replacement (i.e., `replace = FALSE`),
#'   and setting `reuse.max = Inf` corresponds to traditional matching with
#'   replacement (i.e., `replace = TRUE`) with no limit on the number of
#'   times each control unit can be matched. Other values restrict the number of
#'   times each control can be matched when matching with replacement.
#'   `replace` is ignored when `reuse.max` is specified.
#'   \item `unit.id`: one or more variables containing a unit ID for each
#'   observation, i.e., in case multiple observations correspond to the same
#'   unit. Once a control observation has been matched, no other observation with
#'   the same unit ID can be used as matches. This ensures each control unit is
#'   used only once even if it has multiple observations associated with it.
#'   Omitting this argument is the same as giving each observation a unique ID.
#'   }
#'
#'
#' @section Outputs:
#' All outputs described in [matchit()] are returned with
#' `method = "nearest"`. When `replace = TRUE`, the `subclass`
#' component is omitted. `include.obj` is ignored.
#'
#' @section Details:
#' ## Mahalanobis Distance Matching
#'
#' Mahalanobis distance matching can be done one of two ways:
#' \enumerate{
#' \item{If no propensity score needs to be estimated, `distance` should be
#' set to `"mahalanobis"`, and Mahalanobis distance matching will occur
#' using all the variables in `formula`. Arguments to `discard` and
#' `mahvars` will be ignored, and a caliper can only be placed on named
#' variables. For example, to perform simple Mahalanobis distance matching, the
#' following could be run:
#'
#' \preformatted{
#' matchit(treat ~ X1 + X2, method = "nearest",
#'         distance = "mahalanobis") }
#'
#' With this code, the Mahalanobis distance is computed using `X1` and
#' `X2`, and matching occurs on this distance. The `distance`
#' component of the `matchit()` output will be empty.
#' }
#' \item{If a propensity score needs to be estimated for any reason, e.g., for
#' common support with `discard` or for creating a caliper,
#' `distance` should be whatever method is used to estimate the propensity
#' score or a vector of distance measures. Use `mahvars` to specify the
#' variables used to create the Mahalanobis distance. For example, to perform
#' Mahalanobis within a propensity score caliper, the following could be run:
#'
#' \preformatted{
#' matchit(treat ~ X1 + X2 + X3, method = "nearest",
#'         distance = "glm", caliper = .25,
#'         mahvars = ~ X1 + X2) }
#'
#' With this code, `X1`, `X2`, and `X3` are used to estimate the
#' propensity score (using the `"glm"` method, which by default is
#' logistic regression), which is used to create a matching caliper. The actual
#' matching occurs on the Mahalanobis distance computed only using `X1`
#' and `X2`, which are supplied to `mahvars`. Units whose propensity
#' score difference is larger than the caliper will not be paired, and some
#' treated units may therefore not receive a match. The estimated propensity
#' scores will be included in the `distance` component of the
#' `matchit()` output. See Examples.
#' }
#' }
#' ## Estimand
#'
#' The `estimand` argument controls whether control units are selected to be
#' matched with treated units (`estimand = "ATT"`) or treated units are
#' selected to be matched with control units (`estimand = "ATC"`). The
#' "focal" group (e.g., the treated units for the ATT) is typically made to be
#' the smaller treatment group, and a warning will be thrown if it is not set
#' that way unless `replace = TRUE`. Setting `estimand = "ATC"` is
#' equivalent to swapping all treated and control labels for the treatment
#' variable. When `estimand = "ATC"`, the default `m.order` is
#' `"smallest"`, and the `match.matrix` component of the output will
#' have the names of the control units as the rownames and be filled with the
#' names of the matched treated units (opposite to when `estimand = "ATT"`). Note that the argument supplied to `estimand` doesn't
#' necessarily correspond to the estimand actually targeted; it is merely a
#' switch to trigger which treatment group is considered "focal".
#'
#' ## Variable Ratio Matching
#'
#' `matchit()` can perform variable ratio "extremal" matching as described by Ming and Rosenbaum (2000; \doi{10.1111/j.0006-341X.2000.00118.x}). This method tends to result in better balance than fixed ratio matching at the
#' expense of some precision. When `ratio > 1`, rather than requiring all
#' treated units to receive `ratio` matches, each treated unit is assigned
#' a value that corresponds to the number of control units they will be matched
#' to. These values are controlled by the arguments `min.controls` and
#' `max.controls`, which correspond to \eqn{\alpha} and \eqn{\beta},
#' respectively, in Ming and Rosenbaum (2000), and trigger variable ratio
#' matching to occur. Some treated units will receive `min.controls`
#' matches and others will receive `max.controls` matches (and one unit
#' may have an intermediate number of matches); how many units are assigned
#' each number of matches is determined by the algorithm described in Ming and
#' Rosenbaum (2000, p119). `ratio` controls how many total control units
#' will be matched: `n1 * ratio` control units will be matched, where
#' `n1` is the number of treated units, yielding the same total number of
#' matched controls as fixed ratio matching does.
#'
#' Variable ratio matching cannot be used with Mahalanobis distance matching or
#' when `distance` is supplied as a matrix. The calculations of the
#' numbers of control units each treated unit will be matched to occurs without
#' consideration of `caliper` or `discard`. `ratio` does not
#' have to be an integer but must be greater than 1 and less than `n0/n1`,
#' where `n0` and `n1` are the number of control and treated units,
#' respectively. Setting `ratio = n0/n1` performs a crude form of full
#' matching where all control units are matched. If `min.controls` is not
#' specified, it is set to 1 by default. `min.controls` must be less than
#' `ratio`, and `max.controls` must be greater than `ratio`. See
#' Examples below for an example of their use.
#'
#' ## Using `m.order = "closest"` or `"farthest"`
#'
#' `m.order` can be set to `"closest"` or `"farthest"`, which work regardless of how the distance measure is specified. This matches in order of the distance between units. First, all the closest match is found for all treated units and the pairwise distances computed; when `m.order = "closest"` the pair with the smallest of the distances is matched first, and when `m.order = "farthest"`, the pair with the largest of the distances is matched first. Then, the pair with the second smallest (or largest) is matched second. If the matched control is ineligible (i.e., because it has already been used in a prior match), a new match is found for the treated unit, the new pair's distance is re-computed, and the pairs are re-ordered by distance.
#'
#' Using `m.order = "closest"` ensures that the best possible matches are given priority, and in that sense should perform similarly to `m.order = "smallest"`. It can be used to ensure the best matches, especially when matching with a caliper. Using `m.order = "farthest"` ensures that the hardest units to match are given their best chance to find a close match, and in that sense should perform similarly to `m.order = "largest"`. It can be used to reduce the possibility of extreme imbalance when there are hard-to-match units competing for controls. Note that `m.order = "farthest"` **does not** implement "far matching" (i.e., finding the farthest control unit from each treated unit); it defines the order in which the closest matches are selected.
#'
#' ## Reproducibility
#'
#' Nearest neighbor matching involves a random component only when `m.order = "random"` (or when the propensity is estimated using a method with randomness; see [`distance`] for details), so a seed must be set in that case using [set.seed()] to ensure reproducibility. Otherwise, it is purely deterministic, and any ties are broken based on the order in which the data appear.
#'
#' @seealso
#' [matchit()] for a detailed explanation of the inputs and outputs of
#' a call to `matchit()`.
#'
#' [`method_optimal`] for optimal pair matching, which is similar to
#' nearest neighbor matching without replacement except that an overall distance criterion is
#' minimized (i.e., as an alternative to specifying `m.order`).
#'
#' @references
#' In a manuscript, you don't need to cite another package when using `method = "nearest"` because the matching is performed completely within *MatchIt*. For example, a sentence might read:
#'
#' *Nearest neighbor matching was performed using the MatchIt package (Ho, Imai, King, & Stuart, 2011) in R.*
#'
#' @examples
#' data("lalonde")
#'
#' # 1:1 greedy NN matching on the PS
#' m.out1 <- matchit(treat ~ age + educ + race + nodegree +
#'                     married + re74 + re75,
#'                   data = lalonde,
#'                   method = "nearest")
#' m.out1
#' summary(m.out1)
#'
#' # 3:1 NN Mahalanobis distance matching with
#' # replacement within a PS caliper
#' m.out2 <- matchit(treat ~ age + educ + race + nodegree +
#'                     married + re74 + re75,
#'                   data = lalonde,
#'                   method = "nearest",
#'                   replace = TRUE,
#'                   mahvars = ~ age + educ + re74 + re75,
#'                   ratio = 3,
#'                   caliper = .02)
#' m.out2
#' summary(m.out2, un = FALSE)
#'
#' # 1:1 NN Mahalanobis distance matching within calipers
#' # on re74 and re75 and exact matching on married and race
#' m.out3 <- matchit(treat ~ age + educ + re74 + re75,
#'                   data = lalonde,
#'                   method = "nearest",
#'                   distance = "mahalanobis",
#'                   exact = ~ married + race,
#'                   caliper = c(re74 = .2, re75 = .15))
#' m.out3
#' summary(m.out3, un = FALSE)
#'
#' # 2:1 variable ratio NN matching on the PS
#' m.out4 <- matchit(treat ~ age + educ + race + nodegree +
#'                     married + re74 + re75,
#'                   data = lalonde,
#'                   method = "nearest",
#'                   ratio = 2,
#'                   min.controls = 1,
#'                   max.controls = 12)
#' m.out4
#' summary(m.out4, un = FALSE)
#'
#' # Some units received 1 match and some received 12
#' table(table(m.out4$subclass[m.out4$treat == 0]))
#'
NULL

matchit2nearest <- function(treat, data, distance, discarded,
                            ratio = 1, s.weights = NULL, replace = FALSE, m.order = NULL,
                            caliper = NULL, mahvars = NULL, exact = NULL,
                            formula = NULL, estimand = "ATT", verbose = FALSE,
                            is.full.mahalanobis,
                            antiexact = NULL, unit.id = NULL, ...) {

  .cat_verbose("Nearest neighbor matching... \n", verbose = verbose)

  estimand <- arg::match_arg(estimand, c("ATT", "ATC"))

  if (estimand == "ATC") {
    tc <- c("control", "treated")
    focal <- 0
  }
  else {
    tc <- c("treated", "control")
    focal <- 1
  }

  treat <- setNames(as.integer(treat == focal), names(treat))

  if (is.full.mahalanobis) {
    if (is_null(attr(terms(formula, data = data), "term.labels"))) {
      arg::err('covariates must be specified in the input formula when {.code distance = {.str {attr(is.full.mahalanobis, "transform")}}}')
    }
    mahvars <- formula
  }

  n.obs <- length(treat)
  n1 <- sum(treat == 1)
  n0 <- n.obs - n1

  min.controls <- attr(ratio, "min.controls")
  max.controls <- attr(ratio, "max.controls")

  mahcovs <- distance_mat <- NULL
  if (is_not_null(mahvars)) {
    transform <- attr(is.full.mahalanobis, "transform") %or% "mahalanobis"

    mahcovs <- transform_covariates(mahvars, data = data, method = transform,
                                    s.weights = s.weights, treat = treat,
                                    discarded = discarded)
  }
  else if (is.matrix(distance)) {
    distance_mat <- distance
    distance <- NULL

    if (focal == 0) {
      distance_mat <- t(distance_mat)
    }
  }

  #Process caliper
  caliper.dist <- caliper.covs <- NULL
  caliper.covs.mat <- NULL
  ex.caliper <- NULL

  if (is_not_null(caliper)) {
    if (any(nzchar(names(caliper)))) {
      caliper.covs <- caliper[nzchar(names(caliper))]
      caliper.covs.mat <- get_covs_matrix(reformulate(names(caliper.covs)),
                                          data = data)

      if (is_not_null(mahcovs) || is_not_null(distance_mat)) {
        ex.caliper.list <- setNames(lapply(names(caliper.covs), function(i) {
          if (caliper.covs[i] < 0) {
            return(integer(0L))
          }

          splits <- get_splitsC(as.numeric(caliper.covs.mat[, i]),
                                as.numeric(caliper.covs[i]))

          if (is_null(splits)) {
            return(integer(0L))
          }

          cut(caliper.covs.mat[, i],
              breaks = splits,
              include.lowest = TRUE)
        }), names(caliper.covs))

        ex.caliper.list[lengths(ex.caliper.list) == 0L] <- NULL

        if (is_not_null(ex.caliper.list)) {
          for (i in seq_along(ex.caliper.list)) {
            levels(ex.caliper.list[[i]]) <- paste(names(ex.caliper.list)[i],
                                                  "\u2208",
                                                  levels(ex.caliper.list[[i]]))
          }

          ex.caliper <- exactify(ex.caliper.list,
                                 nam = names(treat),
                                 sep = ", ",
                                 justify = NULL)
        }
      }
    }

    if (!all(nzchar(names(caliper)))) {
      caliper.dist <- caliper[!nzchar(names(caliper))]
    }
  }

  #Process antiexact
  antiexactcovs <- NULL
  if (is_not_null(antiexact)) {
    antiexactcovs <- do.call("cbind", lapply(model.frame(antiexact, data), function(i) {
      unclass(as.factor(i))
    }))
  }

  reuse.max <- attr(replace, "reuse.max")

  if (reuse.max >= n1) {
    m.order <- "data"
  }

  #unit.id
  if (is_not_null(unit.id) && reuse.max < n1) {
    unit.id <- process.variable.input(unit.id, data)
    unit.id <- exactify(model.frame(unit.id, data = data),
                        nam = names(treat),
                        sep = ", ",
                        include_vars = TRUE)

    num_ctrl_unit.ids <- length(unique(unit.id[treat == 0]))
    num_trt_unit.ids <- length(unique(unit.id[treat == 1]))

    #If each unit is a unit.id, unit.ids are meaningless
    if (num_ctrl_unit.ids == n0 && num_trt_unit.ids == n1) {
      unit.id <- NULL
    }
  }
  else {
    unit.id <- NULL
  }

  unit_text <- if (is_null(unit.id)) "units" else "unit IDs"

  #Process exact
  ex <- NULL
  if (is_not_null(exact)) {
    ex <- exactify(model.frame(exact, data = data),
                   nam = names(treat),
                   sep = ", ",
                   include_vars = TRUE)

    cc <- Reduce("intersect", lapply(unique(treat), function(t) unclass(ex)[treat == t]))

    if (is_null(cc)) {
      arg::err("no matches were found")
    }

    cc <- sort(cc)
  }

  if (reuse.max < n1) {
    if (is_not_null(ex)) {
      #Controls (or control unit IDs) per treated unit in each stratum, counted in one
      #pass over the sample rather than one pass per stratum
      ex_code <- unclass(ex)
      n_ex <- nlevels(ex)

      n0_ex <- {
        if (is_null(unit.id)) {
          tabulate(ex_code[treat == 0], n_ex)
        }
        else {
          #One key per stratum and unit ID, as a double so it cannot overflow
          ex_code0 <- ex_code[treat == 0]
          uid_code0 <- match(unit.id, unique(unit.id))[treat == 0]
          uid_key0 <- ex_code0 + as.numeric(n_ex) * (uid_code0 - 1)

          tabulate(ex_code0[!duplicated(uid_key0)], n_ex)
        }
      }

      e_ratios <- as.numeric(reuse.max) * n0_ex / tabulate(ex_code[treat == 1], n_ex)

      #Only the strata that set off a warning are visited, in the same order as before
      w1 <- w2 <- FALSE
      for (e_ratio in e_ratios[e_ratios < 1 | (ratio > 1 & e_ratios < ratio)]) {
        if (!w1 && e_ratio < 1) {
          arg::wrn("fewer {tc[2L]} {unit_text} than {tc[1L]} units in some {.arg exact} strata; not all {tc[1L]} units will get a match")
          w1 <- TRUE
        }

        if (!w2 && ratio > 1 && e_ratio < ratio) {
          if (is_null(max.controls) || ratio == max.controls) {
            arg::wrn("not all {tc[1L]} units will get {ratio} matches")
          }
          else {
            arg::wrn("not enough {tc[2L]} {unit_text} for an average of {ratio} matches per {tc[1L]} unit in all {.arg exact} strata")
          }

          w2 <- TRUE
        }

        if (w1 && w2) {
          break
        }
      }
    }
    else {
      e_ratio <- {
        if (is_null(unit.id)) as.numeric(reuse.max) * n0 / n1
        else as.numeric(reuse.max) * num_ctrl_unit.ids / num_trt_unit.ids
      }

      if (e_ratio < 1) {
        arg::wrn("fewer {tc[2L]} {unit_text} than {tc[1L]} units; not all {tc[1L]} units will get a match")
      }
      else if (e_ratio < ratio) {
        if (is_null(max.controls) || ratio == max.controls) {
          arg::wrn("not all {tc[1]} units will get {ratio} matches")
        }
        else {
          arg::wrn("not enough {tc[2L]} {unit_text} for an average of {ratio} matches per {tc[1L]} unit")
        }
      }
    }
  }

  #Variable ratio (extremal matching), Ming & Rosenbaum (2000)
  #Each treated unit get its own value of ratio
  if (is_not_null(max.controls)) {
    if (is_null(distance)) {
      if (is.full.mahalanobis) {
        arg::err("{.arg distance} cannot be {.val {transform}} for variable ratio nearest neighbor matching")
      }
      else {
        arg::err("{.arg distance} cannot be supplied as a matrix for variable ratio nearest neighbor matching")
      }
    }

    m <- round(ratio * n1)
    # if (m > sum(treat == 0)) stop("'ratio' must be less than or equal to n0/n1")

    # Distribute matches above the minimum, leaving one intermediate slot.
    kmax <- min(n1 - 1L, floor((m - min.controls * n1) / (max.controls - min.controls)))
    kmin <- n1 - kmax - 1L
    kmed <- m - (min.controls * kmin + max.controls * kmax)

    ratio0 <- c(rep.int(min.controls, kmin), kmed, rep.int(max.controls, kmax))

    ratio <- rep.int(NA_integer_, n1)

    #Order by distance; treated are supposed to have higher values
    ratio[order(distance[treat == 1],
                decreasing = mean(distance[treat == 1]) > mean(distance[treat != 1]))] <- ratio0
    ratio <- as.integer(ratio)
  }
  else {
    ratio <- rep.int(as.integer(ratio), n1)
  }

  m.order <- {
    if (is_null(distance)) arg::match_arg(m.order, c("data", "random", "closest", "farthest"))
    else if (is_null(m.order)) switch(estimand, "ATC" = "smallest", "largest")
    else arg::match_arg(m.order, c("largest", "smallest", "data", "random", "closest", "farthest"))
  }

  #If mahcovs is only 1 variable, use vec matching for speed
  if (is.full.mahalanobis && is_null(distance) && is_null(caliper.dist) &&
      is_not_null(mahcovs) && ncol(mahcovs) == 1L) {
    distance <- mahcovs[, 1L]
    mahcovs <- NULL
  }

  if (is_not_null(ex)) {
    discarded[!ex %in% levels(ex)[cc]] <- TRUE
  }

  #`exact` is honored in a single match in which a treated unit's controls are sought
  #only in its own stratum. That search can run in one of two ways, which find the
  #same matches except in how they break ties between equally close controls and in
  #the order `m.order = "random"` draws:
  #  - as a match of the whole sample would run it, visiting the stratum's units in
  #    the order that match would reach them. Earlier versions ran such a match with
  #    a distance vector or with `unit.id`; separate matches of the strata cannot
  #    rule out a unit whose ID was used in another stratum.
  #  - as a separate match of the stratum alone would run it (`local`). Earlier
  #    versions matched each stratum separately when the distance was a Mahalanobis
  #    distance or a matrix and `unit.id` was not supplied.
  #Each specification keeps the behavior it had, so that its results do not change.
  #Either way, the search visits only the treated unit's stratum, so its cost does not
  #grow with the number of strata.
  local <- is_not_null(ex) && is_null(unit.id) &&
    (is_not_null(mahcovs) || is_not_null(distance_mat))

  if (local) {
    #The order a separate match of each stratum would take its focal units in, stratum
    #by stratum; a random order is drawn for each stratum in turn, as separate matches
    #drew them
    ex_ind <- split(seq_along(ex), ex)
    ex_ind1 <- split(seq_len(n1), ex[treat == 1])

    ord <- NULL
    if (!m.order %in% c("closest", "farthest")) {
      ord <- lapply(cc, function(e) {
        .e <- ex_ind[[e]]
        ex_ind1[[e]][nn_ord(m.order, treat[.e], distance[.e], discarded[.e], 1L)]
      }) |>
        unlist() |>
        as.integer()
    }

    #`ex.caliper` is a condition on each pair within a stratum rather than part of it
    mm <- nn_matchC_dispatch(treat, 1L, ratio, discarded, reuse.max, distance, distance_mat,
                             ex.caliper, caliper.dist, caliper.covs, caliper.covs.mat, mahcovs,
                             antiexactcovs, NULL, m.order, verbose,
                             strata = ex, local = TRUE, ord = ord)

    #A separate match of each stratum gives the match matrix only as many columns as
    #the strata that are matched need
    mm <- mm[, seq_len(max(ratio[unlist(ex_ind1[cc])])), drop = FALSE]
  }
  else {
    if (is_not_null(ex.caliper)) {
      ex <- exactify(list(ex, ex.caliper),
                     nam = names(treat),
                     sep = ", ",
                     include_vars = FALSE)
    }

    mm <- nn_matchC_dispatch(treat, 1L, ratio, discarded, reuse.max, distance, distance_mat,
                             ex, caliper.dist, caliper.covs, caliper.covs.mat, mahcovs,
                             antiexactcovs, unit.id, m.order, verbose)
  }

  .cat_verbose("Calculating matching weights... ",
               verbose = verbose)

  if (reuse.max > 1) {
    psclass <- NULL
    weights <- get_weights_from_mm(mm, treat, 1L)
  }
  else {
    psclass <- mm2subclass(mm, treat, 1L)
    weights <- get_weights_from_subclass(psclass, treat)
  }

  res <- list(match.matrix = nummm2charmm(mm, treat),
              subclass = psclass,
              weights = weights)

  .cat_verbose("Done.\n", verbose = verbose)

  class(res) <- "matchit"

  res
}

#Order in which the focal units are matched, for the values of `m.order` that set one
nn_ord <- function(m.order, treat, distance, discarded, focal) {
  switch(m.order,
         "largest" = order(distance[treat == focal], decreasing = TRUE),
         "smallest" = order(distance[treat == focal], decreasing = FALSE),
         "random" = sample(which(!discarded[treat == focal])),
         "data" = which(!discarded[treat == focal]))
}

# Dispatches Rcpp functions for NN matching. `ex` is a condition on each pair; `strata`
# limits the search for a treated unit's controls to its stratum, and `local` runs each
# stratum's search as a separate match of that stratum would (see matchit2nearest()).
# `ord` replaces the order the focal units are matched in when supplied. The vector
# matcher takes its strata from `ex` alone.
nn_matchC_dispatch <- function(treat, focal, ratio, discarded, reuse.max, distance, distance_mat, ex, caliper.dist,
                               caliper.covs, caliper.covs.mat, mahcovs, antiexactcovs, unit.id, m.order, verbose,
                               strata = ex, local = FALSE, ord = NULL) {
  if (m.order %in% c("closest", "farthest")) {
    if (is_not_null(mahcovs)) {
      nn_matchC_mahcovs_closest(treat, ratio, discarded, reuse.max, mahcovs, distance,
                                ex, caliper.dist, caliper.covs, caliper.covs.mat,
                                antiexactcovs, unit.id, m.order == "closest", verbose,
                                strata, local)
    }
    else if (is_not_null(distance_mat)) {
      nn_matchC_distmat_closest(treat, ratio, discarded, reuse.max, distance_mat,
                                ex, caliper.dist, caliper.covs, caliper.covs.mat,
                                antiexactcovs, unit.id, m.order == "closest", verbose,
                                strata, local)

    }
    else {
      nn_matchC_vec_closest(treat, ratio, discarded, reuse.max, distance,
                            ex, caliper.dist, caliper.covs, caliper.covs.mat,
                            antiexactcovs, unit.id, m.order == "closest", verbose)
    }
  }
  else {
    if (is_null(ord)) {
      ord <- nn_ord(m.order, treat, distance, discarded, focal)
    }

    if (is_not_null(mahcovs)) {
      nn_matchC_mahcovs(treat, ord, ratio, discarded, reuse.max, focal, mahcovs, distance,
                        ex, caliper.dist, caliper.covs, caliper.covs.mat,
                        antiexactcovs, unit.id, verbose, strata, local)
    }
    else if (is_not_null(distance_mat)) {
      nn_matchC_distmat(treat, ord, ratio, discarded, reuse.max, focal, distance_mat,
                        ex, caliper.dist, caliper.covs, caliper.covs.mat,
                        antiexactcovs, unit.id, verbose, strata, local)
    }
    else {
      nn_matchC_vec(treat, ord, ratio, discarded, reuse.max, focal, distance,
                    ex, caliper.dist, caliper.covs, caliper.covs.mat,
                    antiexactcovs, unit.id, verbose)
    }
  }
}
