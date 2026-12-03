#' Build a Mode A dosing event set: single bolus per route, held for the run.
#'
#' Each dose is added at its start_time via method="rep" (deSolve/MCSim
#' rate-hold semantics, confirmed in the runModel() smoke test) - the value
#' persists unchanged until the run ends. No stop/removal event is generated.
#'
#' @param doses list of lists, each with:
#'   - route: "oral" or "inhalation" (dermal rejected - confirmed dead/out
#'     of scope per section 6)
#'   - amount: numeric, >= 0
#'   - start_time: numeric, default 0
#' @return data.frame with columns var/time/value/method, matching the exact
#'   format used throughout run_calibration.R (e.g. line 549)

ROUTE_TO_VAR <- c(oral = "m_oral", inhalation = "m_inhalation")

build_exposure_events <- function(doses) {
  if (is.data.frame(doses)) {
    # plumber's default JSON parser (jsonlite::fromJSON, simplifyDataFrame = TRUE)
    # coerces a JSON array of dose objects into a data.frame - convert back to
    # list-of-rows so the lapply below sees the list-of-lists shape it expects.
    doses <- split(doses, seq_len(nrow(doses)))
  }

  rows <- lapply(doses, function(d) {
    if (!d$route %in% names(ROUTE_TO_VAR)) {
      stop(sprintf(
        "Unsupported route '%s' - only 'oral' and 'inhalation' are in scope for Mode A (dermal has no dosing precedent in this codebase).",
        d$route
      ))
    }
    if (!is.numeric(d$amount) || d$amount < 0) {
      stop(sprintf("amount must be a non-negative number, got: %s", d$amount))
    }
    start_time <- if (is.null(d$start_time)) 0 else d$start_time

    data.frame(
      var    = ROUTE_TO_VAR[[d$route]],
      time   = start_time,
      value  = d$amount,
      method = "rep",
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}
