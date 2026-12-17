#' Configure Parameter Initialization and Estimation Maps for Current Phase
#'
#' Internal function that prepares parameter structures for RTMB/TMB optimization
#' by setting initial values, bounds, and creating a "map" that controls which
#' parameters are estimated versus fixed for the current estimation phase.
#'
#' @param ParOld Numeric vector of parameter values from previous phase(s). Used
#'   to initialize parameters that were estimated in earlier phases at their
#'   converged values. If \code{NULL} (e.g. a warm start via
#'   \code{FitModel(start_phase = )}), parameters from earlier phases keep their
#'   initial values from the input files.
#' @param parameters Named list of parameter arrays/vectors matching the RTMB/TMB
#'   model structure. Must include all parameter types defined in InitialVars
#' @param InitialVars Nested list from ReadInitialValues() containing Initial,
#'   Bnd, and Phase components for each parameter type
#' @param CurrPhase Integer indicating the current estimation phase (1, 2, 3, etc.)
#'
#' @return List containing components needed for RTMB/TMB optimization:
#' \itemize{
#'   \item map - Named list of factor vectors controlling parameter estimation.
#'     NA values indicate fixed parameters; integer values group parameters
#'     (same integer = estimated as single shared parameter)
#'   \item parameters - Parameter list with values initialized appropriately
#'     for the current phase
#'   \item EstVec - Numeric vector of parameter values to be estimated in
#'     current phase (initial values for optimization)
#'   \item lowBnd - Lower bounds for parameters being estimated
#'   \item uppBnd - Upper bounds for parameters being estimated
#' }
#'
#' @details
#' This function implements phased parameter estimation for RTMB/TMB models.
#' Parameters are estimated in sequential phases, with earlier phases converging
#' before later parameters are activated. This approach:
#' \itemize{
#'   \item Improves optimization stability for complex models
#'   \item Reduces parameter correlations
#'   \item Allows core parameters to stabilize first
#'   \item Makes troubleshooting easier
#' }
#'
#' **Phase logic for each parameter**:
#' \itemize{
#'   \item Phase < 0 or 0: Always fixed at initial value
#'   \item Phase < CurrPhase: Previously estimated, fixed at converged value (from ParOld)
#'   \item Phase = CurrPhase: Currently being estimated, included in map and EstVec
#'   \item Phase > CurrPhase: Not yet estimated, fixed at initial value
#' }
#'
#' The "map" is RTMB/TMB's mechanism for controlling which parameters are estimated.
#' It's a named list parallel to the parameter structure, containing factor vectors
#' where NA indicates a fixed parameter and integers identify parameters to estimate.
#'
#' **Special handling of dummy parameter**: If no parameters are estimated in the
#' current phase, a dummy parameter is activated to prevent optimization failures.
#' This ensures the model can run even when all biological parameters are fixed.
#'
#' The function uses a nested SinglePhase() helper that processes each parameter
#' type individually, building up the complete map, estimation vector, and bounds.
#'
#' @examples
#' \dontrun{
#' # Phase 1: Estimate only core parameters
#' phase1 <- SetInitialAndPhases(ParOld = NULL, parameters, InitialVars, CurrPhase = 1)
#' obj <- RTMB::MakeADFun(data, phase1$parameters, map = phase1$map)
#' opt1 <- nlminb(phase1$EstVec, obj$fn, obj$gr,
#'                lower = phase1$lowBnd, upper = phase1$uppBnd)
#'
#' # Phase 2: Add selectivity parameters, holding phase 1 at converged values
#' phase2 <- SetInitialAndPhases(opt1$par, parameters, InitialVars, CurrPhase = 2)
#' obj <- RTMB::MakeADFun(data, phase2$parameters, map = phase2$map)
#' opt2 <- nlminb(phase2$EstVec, obj$fn, obj$gr,
#'                lower = phase2$lowBnd, upper = phase2$uppBnd)
#' }
#'
#' @keywords internal
SetInitialAndPhases <- function(ParOld, parameters, InitialVars, CurrPhase)
{
  Ipnt <- 0
  SinglePhase <- function(Est, Bnd, Phase, CurrPhase)
  {
    map <- NULL
    estVec <- NULL; lowBnd <- NULL; uppBnd <- NULL
    Npar <- length(Est)
    for (Ipar in 1:Npar)
    {
      # ParOld is NULL on a warm start (start_phase > 1): keep initial values
      if (!is.null(ParOld) && Phase[Ipar] > 0 && Phase[Ipar] <= (CurrPhase-1))
      {
        Ipnt <<- Ipnt + 1
        Est[Ipar] <- ParOld[Ipnt]
      }
      if (Phase[Ipar] > 0 & Phase[Ipar] <= CurrPhase)
      {
        map <- c(map, Ipar)
        estVec <- c(estVec, Est[Ipar])
        lowBnd <- c(lowBnd, Bnd[Ipar,1])
        uppBnd <- c(uppBnd, Bnd[Ipar,2])
      }
      else
        map <- c(map, as.factor(NA))
    }
    ReturnObj <- NULL
    ReturnObj$map <- as.factor(map)
    ReturnObj$estVec <- estVec
    ReturnObj$lowBnd <- lowBnd
    ReturnObj$uppBnd <- uppBnd
    ReturnObj$Est <- Est
    return(ReturnObj)
  }  # SinglePhase

  # ── Map-building loop ────────────────────────────────────────────────────
  map <- list()
  estvec <- NULL; lowBnd <- NULL; uppBnd <- NULL

  for (ParName in names(parameters))
  {
    if (ParName != "dummy")
    {
      if (length(InitialVars[[ParName]]$Initial) > 0)
      {
        ThePar   <- InitialVars[[ParName]]
        PhaseOut <- SinglePhase(ThePar$Initial, ThePar$Bnd, ThePar$Phase, CurrPhase)
        parameters[[ParName]] <- PhaseOut$Est
        map[[ParName]] <- PhaseOut$map        # named directly
        estvec <- c(estvec, PhaseOut$estVec)
        lowBnd <- c(lowBnd, PhaseOut$lowBnd)
        uppBnd <- c(uppBnd, PhaseOut$uppBnd)
      }
      # else: zero-length block — omit from map entirely
    }
    else  # dummy
    {
      if (max(as.vector(sapply(map, function(x) max(as.numeric(!is.na(x)))))) == 0) {
        map[["dummy"]] <- factor(1)
        estvec <- c(estvec, 0)
        lowBnd <- c(lowBnd, -1)
        uppBnd <- c(uppBnd,  1)
      } else {
        map[["dummy"]] <- factor(NA)
      }
    }
  }
  # names(map) <- names(parameters)  # removed — map is named inline above

  ReturnObj <- NULL
  ReturnObj$map        <- map
  ReturnObj$parameters <- parameters
  ReturnObj$EstVec     <- estvec
  ReturnObj$lowBnd     <- lowBnd
  ReturnObj$uppBnd     <- uppBnd
  return(ReturnObj)
}

#' Get Maximum Estimation Phase Number
#'
#' Helper function to determine the highest estimation phase across all parameter
#' types in the model specification.
#'
#' @param InitialVars Nested list from ReadInitialValues() containing parameter
#'   specifications with Phase components
#'
#' @return Integer indicating the maximum phase number found across all parameters
#'
#' @details
#' This function scans through all parameter types and finds the highest phase
#' number specified. This is useful for:
#' \itemize{
#'   \item Determining how many optimization phases are needed
#'   \item Loop control in sequential phase estimation
#'   \item Validation that all phases are sequential
#' }
#'
#' The function returns a minimum value of 1 even if all parameters have negative
#' phases (all fixed), ensuring at least one phase exists for model evaluation.
#'
#' @examples
#' \dontrun{
#' InitVals <- ReadInitialValues(...)
#' max_phase <- getPhase(InitVals)
#' # Run optimization through all phases
#' for (phase in 1:max_phase) {
#'   # ... estimation code ...
#' }
#' }
#'
#' @seealso \code{\link{SetInitialAndPhases}} for phase-based parameter configuration
#'
#' @keywords internal
getPhase <- function(InitialVars){
  mX <- 1
  num <- length(InitialVars)
  for(n in 1:num){
    tmp <- InitialVars[[n]]
    mX <- max(c(mX, tmp$Phase))
  }
  return(mX)
}

csemod <- function(x){
  mod <-  as.numeric(dlg_input(c('Choose a model:',paste(1:length(x), x, sep=(" : ") )), 1)$res)
  if (!length(mod)) {# The user clicked the 'cancel' button
    cat(paste("OK, the default model is",x[1],"\n"))
  } else {
    cat(paste("Model", x[mod], "has been chosen"), "\n")
  }
  return(x[mod])}

#' Choose and Set a Model Directory
#'
#' Presents a numbered list of directories matching a pattern in the current
#' working directory, prompts the user to select one, then sets the working
#' directory to the selected model folder.
#'
#' @param pattern Character. Pattern passed to \code{list.files()} to filter
#'   candidate directories. Default \code{"Run"}.
#'
#' @return Invisibly returns the name of the selected directory as a character
#'   string. Called for its side effect of changing the working directory via
#'   \code{setwd()}.
#'
#' @examples
#' \dontrun{
#' # Select from directories matching "Run" in the current working directory
#' choose_model()
#'
#' # Select from directories matching a different pattern
#' choose_model(pattern = "Assessment")
#' }
#'
#' @export
choose_model <- function(pattern = "Run", up = 3L) {

  base_dir <- find_model_dir(pattern = pattern, up = up)
  setwd(base_dir)

  x <- list.files(pattern = pattern)
  if (length(x) == 0)
    stop("No items matching pattern '", pattern, "' in ", getwd())

  if (length(x) > 1) {
    menu_txt <- paste0(seq_along(x), ": ", x, collapse = "\n")
    cat("Choose a model:\n", menu_txt, "\n", sep = "")   # printed to console
    ans <- svDialogs::dlg_input(
      message = paste0("Enter a model number:\n")
    )$res
    choice <- suppressWarnings(as.integer(ans))
    if (length(choice) == 0 || is.na(choice) || choice < 1 || choice > length(x)) {
      selected <- x[1]
      cat(paste0("OK, defaulting to ", selected, "\n"))
    } else {
      selected <- x[choice]
      cat(paste0("Model ", selected, " has been chosen\n"))
    }
  } else {
    selected <- x[1]
    cat(paste0("Only one item found. ", selected, " has been chosen\n"))
  }

  setwd(file.path(base_dir, selected))
  invisible(selected)
}

#' Update control-file parameters from a solved model
#'
#' Copies parameter estimates from a solved model's 'Output/model final.par'
#' into the start-value column of the .DAT files in the current working
#' directory.
#'
#' @param todo "Yes" (default) to update, "No" to do nothing, or " " to be
#'   asked via a dialog.
#' @param source Directory of the model whose 'Output/model final.par' is used
#'   as the source of parameter estimates. Defaults to the current model (".").
#' @param skip Optional character vector of parameter groups to leave
#'   unchanged. Any of:
#'   \describe{
#'     \item{"MainPars"}{Basic parameters (CONTROL.DAT)}
#'     \item{"RecruitPars"}{Recruitment parameters (RECRUITSPEC.DAT)}
#'     \item{"PuerPowPars"}{Puerulus power parameters (RECRUITSPEC.DAT)}
#'     \item{"RecDevs"}{Recruitment deviations (CONTROL.DAT)}
#'     \item{"Qpars"}{Catchability parameters (CONTROL.DAT)}
#'     \item{"efpars"}{Efficiency parameters (CONTROL.DAT)}
#'     \item{"RecSpatDevs"}{Spatial recruitment deviations (CONTROL.DAT)}
#'     \item{"MovePars"}{Movement parameters (MOVESPEC.DAT)}
#'     \item{"SelPars"}{Selectivity parameters (SELEXSPEC.DAT)}
#'     \item{"GrowthPars"}{Growth parameters (GROWTHSPEC.DAT)}
#'   }
#'   Default \code{NULL} updates all groups.
#'
#' @details Values are written row by row from the start of each block, so the
#'   source and target models must have the same parameter structure and
#'   ordering for every group not skipped.
#'
#' @return Invisibly, the path to the .par file used, or \code{NULL} if no
#'   update was made.
#'
#' @examples
#' \dontrun{
#' UpdatePars()                                         # current model
#' UpdatePars(source = "../8Area3AgeRun45_25_X14")      # all groups from X14
#' UpdatePars(source = "../8Area3AgeRun45_25_X14",
#'            skip = "GrowthPars")                      # everything but growth
#' UpdatePars(source = "../8Area3AgeRun45_25_X14",
#'            skip = c("GrowthPars", "SelPars"))
#' }
#' @export
UpdatePars <- function(todo = "Yes", source = ".", skip = NULL)
{
  if (todo == " ") {
    todo <- svDialogs::dlg_list(c("Yes", "No", "                "),
                                title = c("Update Parameters?                    "))$res
  }
  if (length(todo) == 0 || todo != "Yes") return(invisible(NULL))

  if (!dir.exists(source)) {
    stop("Model directory '", source, "' not found.", call. = FALSE)
  }

  par_file <- file.path(source, "Output", "model final.par")
  if (!file.exists(par_file)) {
    if (normalizePath(source) == normalizePath(".")) {
      stop("'", par_file, "' not found. The model must be solved first, e.g.:\n",
           "  FitModel(1000, 2000)\n", "before parameters can be updated.",
           call. = FALSE)
    } else {
      stop("'", par_file, "' not found. The model in '", source,
           "' must be solved before its parameters can be used.", call. = FALSE)
    }
  }
  message("Reading parameters from: ", normalizePath(par_file))

  find <- function(KeyWord, DataFile, Offset) {
    KeyWord <- unlist(strsplit(as.character(KeyWord), " "))
    if (length(KeyWord) == 1)
      pos1 <- which(grepl(KeyWord, DataFile[, 2])) + Offset
    if (length(KeyWord) == 2)
      pos1 <- which(2 == (grepl(KeyWord[1], DataFile[, 2]) +
                            grepl(KeyWord[2], DataFile[, 3]))) + Offset
    if (length(KeyWord) == 3)
      pos1 <- which(3 == (grepl(KeyWord[1], DataFile[, 2]) +
                            grepl(KeyWord[2], DataFile[, 3]) +
                            grepl(KeyWord[3], DataFile[, 4]))) + Offset
    return(pos1)
  }

  pout <- read.delim(par_file, sep = "\t", stringsAsFactors = FALSE)

  locs <- data.frame(
    par  = c("MainPars", "RecruitPars", "PuerPowPars", "RecDevs", "Qpars",
             "efpars", "RecSpatDevs", "MovePars", "SelPars", "GrowthPars",
             "TemporalMPars"),
    file = c("CONTROL.DAT", "RECRUITSPEC.DAT", "RECRUITSPEC.DAT", "CONTROL.DAT",
             "CONTROL.DAT", "CONTROL.DAT", "CONTROL.DAT", "MOVESPEC.DAT",
             "SELEXSPEC.DAT", "GROWTHSPEC.DAT", "CONTROL.DAT"),
    id   = c("Basic parameters", "Recuitment1 parameters", "Puerulus Power for",
             "Prespecify_rec_devs", "Q parameters", "Efficiency parameters",
             "Prespecify_spatial_rec_devs", "Movement parameters",
             "Selectivity Parameters", "Growth parameters",
             "TemporalM"),
    off  = c(1, 2, 3, 2, 1, 2, 2, 2, 2, 2, 1),
    col  = c(3, 3, 3, 1, 3, 3, 1, 3, 3, 3, 7),
    stringsAsFactors = FALSE)

  if (!is.null(skip)) {
    bad <- setdiff(skip, locs$par)
    if (length(bad)) stop("Unknown parameter group(s) in 'skip': ", paste(bad, collapse = ", "), call. = FALSE)
    locs <- locs[!locs$par %in% skip, ]
  }

  for (i in 1:nrow(locs)) {
    DataFile <- read.table(locs$file[i], comment.char = "?", fill = TRUE,
                           blank.lines.skip = FALSE, stringsAsFactors = FALSE,
                           col.names = 1:200)
    ptmp <- pout$est[grepl(locs$par[i], pout$name)]
    roff <- locs$off[i]
    coff <- locs$col[i]
    pos  <- find(c(unlist(strsplit(locs$id[i], " "))), DataFile, roff)
    if (locs$par[i] == "TemporalMPars") {
      # Optional section: header, row count, comment line(s), then the rows
      if (length(pos) != 1) next
      nTM <- suppressWarnings(as.numeric(DataFile[pos, 1]))
      if (is.na(nTM) || nTM == 0) next
      pos <- pos + 1
      while (pos <= nrow(DataFile) && startsWith(as.character(DataFile[pos, 1]), "#")) pos <- pos + 1
      ptmp <- ptmp[seq_len(min(nTM, length(ptmp)))]
    }
    if (length(ptmp) > 0) {
      DataFile[pos:(pos + length(ptmp) - 1), coff] <- ptmp
      write.table(DataFile, locs$file[i], na = " ", sep = " ",
                  row.names = FALSE, col.names = FALSE, quote = FALSE)
      print(paste("Parameters updated: ", locs$par[i]))
    } else {
      print(paste("No estimates found for:", locs$par[i]))
    }
  }
  invisible(par_file)
}

#' Load Initial Parameter Values for Model Estimation
#'
#' Reads initial parameter values, bounds, and estimation phases from all
#' model input files and prepares them for the optimisation routine. This
#' function must be called before running the model estimation. Prints a
#' parameter summary table to the console showing counts of estimated,
#' mirrored, and linked parameters per group, followed by a detailed listing
#' of any linked parameters to aid in diagnosing miss-specified links.
#'
#' @param aask Character string for testing mode. Use 'test' to display a
#'   dialog box prompting the user to check the console. Default is ''
#'   (no dialog).
#'
#' @return NULL (invisible). Creates global objects \code{InitialVars} and
#'   \code{parameters} in the parent environment. Sets global variables
#'   \code{MaxPhase}, \code{ParOld}, and \code{CurrPhase}.
#'
#' @details
#' The function:
#' \itemize{
#'   \item Reads parameter specifications from all .DAT input files
#'   \item Checks data integrity with \code{isnafunc2()}
#'   \item Initialises parameter list with proper structure for TMB
#'   \item Handles special cases (e.g., single area models)
#'   \item Records which parameters are active for output tracking
#'   \item Prints a summary table of parameter groups with columns for
#'     Total, Estimated, Phases, Mirrored (positive links = copy), and
#'     Offset (negative links = additive offset)
#'   \item Lists each mirrored parameter individually, showing source and
#'     target within the group, to help catch miss-specified link indices
#' }
#'
#' Parameter groups loaded include:
#' MainPars, RecruitPars, PuerPowPars, SelPars, RetPars, RecDevs, Qpars,
#' efpars, InitPars, RecSpatDevs, MovePars, and GrowthPars.
#'
#' @note This function modifies global variables and must be run before
#'   model estimation. Requires all input .DAT files to be present in the
#'   working directory.
#'
#' @examples
#' \dontrun{
#' # Standard workflow
#' choose_model()
#' LoadPars()
#'
#' # Test mode with dialog prompt
#' LoadPars(aask = 'test')
#' }
#'
#' @seealso
#' \code{\link{AdjustPhase}} for modifying parameter estimation phases,
#' \code{\link{choose_model}} for selecting model directory
#'
#' @export
LoadPars <- function(aask=''){
  outtmp <- isnafunc2()
  if(!is.null(outtmp[[1]]))   { warning("\nThere are some NA's in your data: ", paste(outtmp[[1]], collapse = ', '), '\n', call. = FALSE) }
  InitialVars <<- ReadInitialValues(ControlFile,SelexFile,RetainFile,RecruitFile,GrowthFile,MoveFile,GeneralSpecs,ControlSpecs,SelexSpecs,RetenSpecs,GrowthSpecs,MoveSpecs)
  if(aask=='test')dlg_message("Check Console for summary of parameter inputs")
  if(Data$Narea==1){
    InitialVars$RecSpatDevs$Initial <<- 0
    InitialVars$RecSpatDevs$Bnd <<- c(-15,15)
    InitialVars$RecSpatDevs$Phase <<- -1
  }
  Parssolved(InitialVars)

  # ── Bounds-encompass-initial check ──────────────────────────────────────────
  # For every estimated parameter (phase > 0), verify that the initial value
  # sits within [lower, upper]. Catches CTL file errors such as offset parameters
  # with absolute-value bounds (e.g. lower=30 on an offset that starts at 0).
  .check_bounds_initial <- function(grp_name, initial, lower, upper, phase) {
    if (is.null(initial) || is.null(lower) || is.null(upper) || is.null(phase))
      return(NULL)
    # Bounds may be stored as a 2-element vector (global) or per-parameter matrix
    if (length(lower) == 1) lower <- rep(lower, length(initial))
    if (length(upper) == 1) upper <- rep(upper, length(initial))
    # Only check estimated parameters
    est_idx <- which(phase > 0)
    if (length(est_idx) == 0) return(NULL)
    bad <- est_idx[initial[est_idx] < lower[est_idx] |
                     initial[est_idx] > upper[est_idx]]
    if (length(bad) == 0) return(NULL)
    data.frame(
      Group   = grp_name,
      Index   = bad,
      Initial = initial[bad],
      Lower   = lower[bad],
      Upper   = upper[bad],
      stringsAsFactors = FALSE
    )
  }

  bnd_groups <- list(
    MainPars    = InitialVars$MainPars,
    RecruitPars = InitialVars$RecruitPars,
    PuerPowPars = InitialVars$PuerPowPars,
    SelPars     = InitialVars$SelPars,
    RecDevs     = InitialVars$RecDevs,
    efpars      = InitialVars$efpars,
    MovePars    = InitialVars$MovePars,
    GrowthPars  = InitialVars$GrowthPars,
    TemporalMPars = InitialVars$TemporalMPars
  )

  bnd_issues <- do.call(rbind, lapply(names(bnd_groups), function(grp) {
    g <- bnd_groups[[grp]]
    # Bounds stored as Bnd (2-col matrix or 2-element vector) or Lower/Upper
    if (!is.null(g$Bnd)) {
      if (is.matrix(g$Bnd)) {
        lower <- g$Bnd[, 1]; upper <- g$Bnd[, 2]
      } else {
        lower <- g$Bnd[1];   upper <- g$Bnd[2]
      }
    } else if (!is.null(g$Lower) && !is.null(g$Upper)) {
      lower <- g$Lower;      upper <- g$Upper
    } else {
      return(NULL)
    }
    .check_bounds_initial(grp, g$Initial, lower, upper, g$Phase)
  }))

  if (!is.null(bnd_issues) && nrow(bnd_issues) > 0) {
    cat("\n*** WARNING: Initial values outside bounds ***\n")
    cat("  These parameters will be clamped or cause immediate bound-hitting.\n")
    cat("  Check CTL file — offset/mirrored parameters likely have wrong bounds.\n\n")
    print(bnd_issues, row.names = FALSE)
    cat("\n")
  } else {
    cat("  Bounds check: all initial values within bounds.\n")
  }
  # ────────────────────────────────────────────────────────────────────────────

  ## Parameter link summary
  par_info <- list(
    MainPars    = list(phase = InitialVars$MainPars$Phase,      link = Data$MparsLink),
    RecruitPars = list(phase = InitialVars$RecruitPars$Phase,   link = Data$RecparsLink),
    PuerPowPars = list(phase = InitialVars$PuerPowPars$Phase,   link = Data$LarparsLink),
    SelPars     = list(phase = InitialVars$SelPars$Phase,       link = Data$SelparsLink),
    #RetPars     = list(phase = InitialVars$RetPars$Phase,       link = NULL),
    RecDevs     = list(phase = InitialVars$RecDevs$Phase,       link = NULL),
    EffPars     = list(phase = InitialVars$efpars$Phase,        link = Data$EffparsLink),
    RecSpatDevs = list(phase = InitialVars$RecSpatDevs$Phase,   link = NULL),
    MovePars    = list(phase = InitialVars$MovePars$Phase,      link = Data$MoveparsLink),
    GrowthPars  = list(phase = InitialVars$GrowthPars$Phase,    link = Data$GrowparsLink),
    TemporalMPars = list(phase = InitialVars$TemporalMPars$Phase, link = Data$TempMparsLink)
  )
  par_summary <- do.call(rbind, lapply(names(par_info), function(grp) {
    ph <- par_info[[grp]]$phase
    lk <- par_info[[grp]]$link
    if(is.null(ph)) return(NULL)
    if(is.null(lk)) lk <- rep(0, length(ph))
    n_est    <- sum(ph > 0)
    ph_used  <- paste(sort(unique(ph[ph > 0])), collapse = ",")
    if(ph_used == "") ph_used <- "-"
    n_linked <- sum(lk > 0)
    n_offset <- sum(lk < 0)
    data.frame(Group = grp, Total = length(ph), Estimated = n_est,
               Phases = ph_used,
               Mirrored = ifelse(n_linked == 0, "-", n_linked),
               Offset = ifelse(n_offset == 0, "-", n_offset),
               stringsAsFactors = FALSE)
  }))
  cat("\n--- Parameter Summary ---\n")
  print(par_summary, row.names = FALSE, right = FALSE)
  for(grp in names(par_info)) {
    lk <- par_info[[grp]]$link
    if(is.null(lk)) next
    idx <- which(lk != 0)
    if(length(idx) > 0) {
      for(j in idx) {
        ltype <- ifelse(lk[j] > 0, "mirror", "mirror+offset")
        cat(sprintf("  %s_%d -> %s_%d (%s)\n", grp, j, grp, abs(lk[j]), ltype))
      }
    }
  }
  cat("------------------------\n\n")
  parameters <- list(MainPars=NULL,RecruitPars=NULL,PuerPowPars=NULL,SelPars=NULL,RetPars=NULL,RecDevs=NULL,Qpars=NULL,efpars=NULL,InitPars=NULL,RecSpatDevs=NULL,MovePars=NULL,GrowthPars=NULL,TemporalMPars=NULL,dummy=0)
  (MaxPhase <<- getPhase(InitialVars));ParOld <<- NULL;CurrPhase <<- 1
}

#' Generate Model Diagnostics Report
#'
#' Creates a comprehensive diagnostics report from a completed model run,
#' including plots, tables, and summary statistics for model assessment.
#'
#' @param is95 Logical. If TRUE (default), uses 95% confidence intervals
#'   in output plots and tables. If FALSE, may use alternative interval levels.
#'
#' @param folder_name The name for the folder to contain the outputs (inside Summary).
#' If omitted or left blank it will revert to the default behaviour of storing outputs
#' in 'summary/result/'.
#'
#'
#' @param openfile Whether to open the html file on completion. Default TRUE
#'
#' @return NULL. Creates output files in the Output/ directory as a side effect.
#'
#' @details
#' The function automatically navigates to the Output directory (or creates it)
#' and generates diagnostic materials including:
#' \itemize{
#'   \item Model fit statistics and residual plots
#'   \item Parameter estimates with confidence intervals
#'   \item Time series of estimated quantities (biomass, recruitment, etc.)
#'   \item Length frequency fit diagnostics
#'   \item CPUE index fits
#' }
#'
#' @note Must be run from a model directory containing completed model output.
#'   The function calls MakeOutPut() which generates the actual report files.
#'
#' @examples
#' \dontrun{
#' # After running model estimation
#' choose_model()
#' # ... run model ...
#'
#' # Generate diagnostics with 95% CI
#' MakeDiagReport()
#'
#' # Generate diagnostics with alternative CI
#' MakeDiagReport(is95 = FALSE)
#' }
#'
#' @seealso \code{\link{choose_model}} for selecting model directory
#'
#' @export
MakeDiagReport <- function(is95=T,folder_name = '',openfile=TRUE) {
  ## Run and output diagnostics file
  print("Making Diagnostics report")
  current_wd = getwd()
  if(max(list.files()%in%'Output')==1) {  setwd(makehtml::filenametopath(getwd(),'Output'))}
  #source('../../R files/MakeOutPut.R')
  MakeOutPut(is95,folder_name,openfile=openfile)

  #return user to wd
  setwd(current_wd)
}

#' Interactively Adjust Parameter Estimation Phases
#'
#' Provides an interactive interface to modify which parameters are estimated
#' in which phases of the optimisation. Phases control the sequential estimation
#' of parameter groups, with lower phases estimated before higher phases.
#'
#' @param dum Character string. Use \code{'dummy'} to set all parameters to
#'   phase -1 (fixed) except growth parameters. Default \code{' '} provides
#'   interactive menu.
#'
#' @return Invisibly returns \code{NULL}. Modifies global objects
#'   \code{InitialVars} and \code{MaxPhase}.
#'
#' @details
#' Estimation phases allow sequential parameter estimation:
#' \itemize{
#'   \item Phase -1: Parameter is fixed at initial value (not estimated)
#'   \item Phase 1: Estimated in first optimisation phase
#'   \item Phase 2+: Estimated after lower phases converge
#' }
#'
#' For each parameter group the function offers:
#' \itemize{
#'   \item \code{All}: Set all parameters in the group to the same phase
#'   \item \code{Individual}: Set each parameter's phase separately
#'   \item \code{Skip}: Leave current phases unchanged
#'   \item \code{End all resets}: Stop adjusting and keep current state
#' }
#'
#' Using \code{'dummy'} mode is useful for testing model structure without full
#' estimation (e.g., checking growth specifications only).
#'
#' @note This function modifies global variables. Run after \code{LoadPars()}
#'   and before model estimation to customise the estimation sequence.
#'
#' @examples
#' \dontrun{
#' # Interactive phase adjustment
#' choose_model()
#' LoadPars()
#' AdjustPhase()
#'
#' # Dummy mode — test growth only
#' AdjustPhase(dum = 'dummy')
#' }
#'
#' @seealso
#' \code{\link{LoadPars}} for loading initial parameters,
#' \code{\link{choose_model}} for selecting model directory
#'
#' @export
AdjustPhase <- function(dum = ' ') {

  ## Check pars and data loaded first
  if (!exists("Data", envir = .GlobalEnv))
    stop("Data not loaded. Run LoadData() first.", call. = FALSE)
  if (!exists("InitialVars", envir = .GlobalEnv))
    stop("Parameters not loaded. Run LoadData() then LoadPars() first.",
         call. = FALSE)

  MaxPhase <- 0
  Innames  <- c("MainPars", "RecruitPars", "PuerPowPars", "SelPars",
                "RecDevs", "RecSpatDevs", "efpars", "MovePars", "GrowthPars",
                "TemporalMPars")

  for (i in seq_along(Innames)) {

    iv <- which(names(InitialVars) == Innames[i])

    if (dum != 'dummy') {

      # ── Top-level choice for this parameter group ───────────────────────
      todo_choices <- c('All', 'Individual', 'Skip this par', 'End all resets')
      todo_idx     <- menu(todo_choices,
                           title = paste('Phase for', Innames[i]))

      # menu() returns 0 on cancel/escape
      if (todo_idx == 0 || todo_choices[todo_idx] == 'End all resets') {
        InitialVars <<- InitialVars
        MaxPhase    <<- MaxPhase
        return(invisible(NULL))
      }

      todo <- todo_choices[todo_idx]

      # ── Set all parameters to the same phase ────────────────────────────
      if (todo == 'All') {
        phase_choices <- c('-1', '1', '2', '3', '4', '5', '6')
        ph_idx <- menu(phase_choices,
                       title = paste('Phase for all', Innames[i]))
        if (ph_idx == 0) next
        InitialVars[[iv]]$Phase <- rep(as.numeric(phase_choices[ph_idx]),
                                       length(InitialVars[[iv]]$Phase))
      }

      # ── Set each parameter's phase individually ──────────────────────────
      if (todo == 'Individual') {
        phase_choices <- c('-1', '1', '2', '3', '4', '5', '6', 'End this par')
        for (ip in seq_along(InitialVars[[iv]]$Initial)) {
          ph_idx <- menu(phase_choices,
                         title = paste('Phase', Innames[i], 'par #', ip))
          if (ph_idx == 0 || phase_choices[ph_idx] == 'End this par') break
          InitialVars[[iv]]$Phase[ip] <- as.numeric(phase_choices[ph_idx])
        }
      }

      if (max(InitialVars[[iv]]$Phase) > MaxPhase)
        MaxPhase <- max(InitialVars[[i]]$Phase)

    } else {
      # ── Dummy mode: fix everything, enable growth only ──────────────────
      InitialVars[[i]]$Phase <- rep(-1, length(InitialVars[[i]]$Phase))
      tmp        <- InitialVars$Growth
      tmp$Phase  <- 1
      InitialVars$dummy <- tmp
    }
  }

  MaxPhase    <<- getPhase(InitialVars)
  ParOld      <<- NULL
  CurrPhase   <<- 1
  InitialVars <<- InitialVars
  MaxPhase    <<- MaxPhase
  Parssolved(InitialVars)
}

#' Display a styled Tk list selection dialog
#'
#' A styled replacement for \code{svDialogs::dlg_list} using a light blue
#' Tk window with a listbox and OK button.
#'
#' @param choices Character vector of options to display in the listbox.
#' @param title Character string for the window title. Default is \code{"Select"}.
#'
#' @return A single character string corresponding to the selected item.
#'
#' @import tcltk
#'
#' @export
tk_choice <- function(choices, title = "Select") {
  tt <- tktoplevel(background = "#d6eaf8")        # light blue background
  tkwm.title(tt, title)
  tkwm.geometry(tt, "350x300")
  tkwm.resizable(tt, FALSE, FALSE)
  result <- tclVar("")
  # Title label
  lbl <- tklabel(tt, text = title, font = "Arial 11 bold",
                 background = "#d6eaf8", foreground = "#1a5276")
  tkpack(lbl, pady = c(15, 5))
  # Listbox with blue tones
  lb <- tklistbox(tt, height = length(choices), width = 40,
                  selectmode = "single", font = "Arial 12",
                  background = "#eaf4fb",           # very light blue listbox
                  foreground = "#1a5276",            # dark blue text
                  selectbackground = "#2e86c1",      # mid blue selection
                  selectforeground = "white",
                  borderwidth = 0, relief = "flat",
                  highlightthickness = 1,
                  highlightbackground = "#aed6f1")
  for (item in choices) tkinsert(lb, "end", item)
  tkselection.set(lb, 0)
  tkpack(lb, padx = 20, pady = 10)
  onOK <- function() {
    idx <- as.integer(tkcurselection(lb))
    tclvalue(result) <- choices[idx + 1]
    tkdestroy(tt)
  }
  btn <- tkbutton(tt, text = "OK", width = 15, font = "Arial 11 bold",
                  background = "#2e86c1",            # blue button
                  foreground = "white",
                  activebackground = "#1a5276",       # darker on hover
                  activeforeground = "white",
                  relief = "flat", borderwidth = 0,
                  command = onOK)
  tkpack(btn, pady = 15)
  # --- keyboard bindings ---
  tkbind(tt, "<Return>", onOK)
  tkbind(lb, "<Return>", onOK)
  for (k in seq_along(choices)) {
    local({
      idx <- k - 1
      tkbind(tt, as.character(k), function() {
        tkselection.clear(lb, 0, "end")
        tkselection.set(lb, idx)
      })
    })
  }

  tkfocus(tt)
  tkwait.window(tt)
  return(tclvalue(result))
}
#' Update Length Frequency Data Weights Based on Tuning Results
#'
#' Updates the weighting of length frequency data in CONTROL.DAT using the
#' Francis (2011) multipliers that IMuLT writes to Output.RL. This adjusts the
#' relative weights of the length composition data after a model run.
#'
#' @param todo Character string indicating whether to update weights.
#'   Options are 'Yes' or 'No' (default). Use 'Yes' to apply tuning results.
#' @param rl_file Path to the Output.RL of the run whose fit is being tuned.
#'   Default 'Output/Output.RL'.
#' @param ctl_file Path to the CONTROL.DAT to update. This should be the file that
#'   run used. Default 'CONTROL.DAT'.
#' @param lo,hi Lower and upper clamp on the multiplier applied in one step.
#'   Defaults 0.2 and 2.
#' @param hold_fleets Fleets (1-based, as numbered in Output.RL) whose weights are
#'   left unchanged. Default 25:28 (the ISS fleets).
#' @param backup Logical. If TRUE (default), copy ctl_file to
#'   '<ctl_file>.bak_<timestamp>' before writing.
#'
#' @return Invisibly, a data frame with columns Fleet, Sex, Multiplier, Applied,
#'   Old and New (NULL if nothing was done). CONTROL.DAT is modified as a side
#'   effect.
#'
#' @details
#' The function reads the '#Length data tuning' table from Output.RL (columns
#' Fleet, Sex, Npnts, Francis_Multiplier; Fleet and Sex 1-based) and matches it,
#' on both fleet and sex, to the type-3 (length) rows of the 'Weights by fleet'
#' block in CONTROL.DAT (Type, Fleet, Time-step, Sex, Value; Fleet and Sex
#' 0-based). Each weight is updated as
#'
#' \deqn{w_{new} = w_{old} \times \min(hi, \max(lo, m))}
#'
#' where \eqn{m} is the Francis multiplier. Only the value field of the matched
#' lines is replaced; every other line, the comments and the line endings are
#' written back exactly as read.
#'
#' The tuning process typically involves:
#' \enumerate{
#'   \item Running the model with initial weights
#'   \item Checking the Francis multipliers in Output.RL
#'   \item Applying them using this function
#'   \item Re-running the model with updated weights
#'   \item Repeating once or twice at most, stopping once the multipliers sit
#'     within about 0.5-2
#' }
#'
#' The clamp stops a single badly fitted fleet from swinging its weight by an
#' order of magnitude in one step; repeated unclamped iterations can compound
#' weights without limit.
#'
#' The function stops with an error if any fleet/sex in CONTROL.DAT has no
#' multiplier in Output.RL (usually because Output.RL comes from a run with a
#' different CONTROL.DAT), and warns if the two counts differ.
#'
#' @note
#' \itemize{
#'   \item Must be run from within a model run directory containing CONTROL.DAT
#'     (or with \code{ctl_file} and \code{rl_file} pointing to the right files)
#'   \item Requires Output/Output.RL from a completed run, e.g.
#'     \code{FitModel(1000, 2000, report = TRUE)}
#'   \item Output.RL must contain the '#Length data tuning' table
#' }
#'
#' @references
#' Francis, R.I.C.C. (2011). Data weighting in statistical fisheries stock
#' assessment models. Canadian Journal of Fisheries and Aquatic Sciences 68:
#' 1124-1138.
#'
#' @examples
#' \dontrun{
#' # Navigate to model run directory
#' choose_model()
#'
#' # After a completed run, update weights
#' UpdateLFWeights("Yes")
#'
#' # Tighter clamp, and also hold the IBSS fleets
#' UpdateLFWeights("Yes", lo = 0.5, hi = 2, hold_fleets = c(19:24, 25:28))
#'
#' # Skip updating (default behavior)
#' UpdateLFWeights()
#' UpdateLFWeights("No")
#' }
#'
#' @seealso
#' \code{\link{UpdatePars}} for updating model parameters,
#' \code{\link{choose_model}} for selecting a model run directory
#'
#' @export
UpdateLFWeights <- function(todo = "No", rl_file = "Output/Output.RL", ctl_file = "CONTROL.DAT",
                            lo = 0.001, hi = 1, hold_fleets = NULL, backup = FALSE) {
  # The Francis multiplier IMuLT writes to Output.RL is computed from the INPUT sample sizes
  # (Nsamp), not from Nsamp x current weight. It is therefore already the absolute TA1.8
  # weight, and must REPLACE the old weight rather than multiply it. Multiplying compounded
  # the weights on every call (x2 per run when the cap was hit), so they never converged.
  # lo/hi are now bounds on the weight itself; hi = 1 never weights a fleet above its input N.
  if (todo != "Yes")
    return(invisible(NULL))
  if (!file.exists(rl_file)) {
    message("Output.RL not found. Run FitModel with report = TRUE first, e.g.:\n",
            "  FitModel(1000, 2000, report = TRUE)\n", "Skipping length-frequency weight update.")
    return(invisible(NULL))
  }
  rl <- readLines(rl_file, warn = FALSE)
  s <- grep("^#Length data tuning", rl)[1]
  if (is.na(s)) {
    message("No '#Length data tuning' table in ", rl_file, ". Skipping weight update.")
    return(invisible(NULL))
  }
  i <- s + 2
  rows <- character(0)
  while (i <= length(rl) && nzchar(trimws(rl[i])) && !startsWith(rl[i], "#")) {
    rows <- c(rows, rl[i])
    i <- i + 1
  }
  fm <- read.table(text = rows, col.names = c("Fleet", "Sex", "Npnts", "Mult"))
  if (any(!is.finite(fm$Mult)))
    stop("Non-finite Francis multiplier(s) for fleet/sex: ",
         paste(fm$Fleet[!is.finite(fm$Mult)], fm$Sex[!is.finite(fm$Mult)], collapse = ", "),
         call. = FALSE)

  raw <- readBin(ctl_file, "raw", file.info(ctl_file)$size)
  txt <- rawToChar(raw)
  eol <- if (grepl("\r\n", txt, fixed = TRUE)) "\r\n" else "\n"
  ctl <- strsplit(txt, eol, fixed = TRUE)[[1]]
  p1 <- grep("^#\\s*Weights by fleet", ctl)[1]
  p2 <- grep("^#\\s*Basic parameters", ctl)[1]
  if (is.na(p1) || is.na(p2) || p2 <= p1)
    stop("Could not find the 'Weights by fleet' block in ", ctl_file, call. = FALSE)
  idx <- (p1 + 1):(p2 - 1)
  tok <- strsplit(trimws(ctl[idx]), "\\s+")
  is3 <- vapply(tok, function(t) length(t) >= 5 && t[1] == "3", logical(1))
  idx <- idx[is3]
  tok <- tok[is3]
  if (!length(idx))
    stop("No type-3 (length) weight rows found.", call. = FALSE)
  fleet <- as.integer(vapply(tok, `[`, "", 2)) + 1
  sex <- as.integer(vapply(tok, `[`, "", 4)) + 1
  old <- as.numeric(vapply(tok, `[`, "", 5))
  m <- fm$Mult[match(paste(fleet, sex), paste(fm$Fleet, fm$Sex))]
  if (anyNA(m))
    stop("No Francis multiplier for fleet/sex: ",
         paste(fleet[is.na(m)], sex[is.na(m)], sep = "/", collapse = ", "),
         ". Check that ", rl_file, " comes from a run with this CONTROL.DAT.", call. = FALSE)
  if (nrow(fm) != length(idx))
    warning(nrow(fm), " multipliers in Output.RL but ", length(idx),
            " type-3 rows in CONTROL.DAT.", call. = FALSE)

  # Absolute replacement (held fleets keep their current weight)
  new <- ifelse(fleet %in% hold_fleets, old, pmin(hi, pmax(lo, m)))

  for (k in seq_along(idx)) {
    ln <- ctl[idx[k]]
    pat <- "^(\\s*\\S+\\s+\\S+\\s+\\S+\\s+\\S+\\s+)(\\S+)(.*)$"
    ctl[idx[k]] <- sub(pat, paste0("\\1", format(signif(new[k], 8), scientific = FALSE), "\\3"),
                       ln, perl = TRUE)
  }
  if (backup)
    file.copy(ctl_file, paste0(ctl_file, ".bak_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  out <- paste(ctl, collapse = eol)
  if (endsWith(txt, eol))
    out <- paste0(out, eol)
  writeBin(charToRaw(out), ctl_file)
  res <- data.frame(Fleet = fleet, Sex = sex, Multiplier = round(m, 3),
                    Old = signif(old, 3), New = signif(new, 3))
  print(res, row.names = FALSE)
  invisible(res)
}

# ── Helper: build the live-trace plot ─────────────────────────────────────────

#' Build Live NLL Trace Plot
#'
#' Constructs a multi-panel base-graphics figure showing optimisation progress.
#' The top panel shows the full history of the negative log-likelihood across
#' all phases and restarts. Below it, any optimisation stage that recorded two
#' or more print points gets its own sub-panel, arranged side by side in
#' chronological order. Uses \code{\link[graphics]{layout}} for the panel
#' structure.
#'
#' @param df Data frame with columns \code{eval} (cumulative function
#'   evaluations), \code{nll} (negative log-likelihood), and \code{stage}
#'   (character label for the optimisation stage).
#' @param current_nll Numeric. Current best negative log-likelihood, used in
#'   the global panel title.
#'
#' @return Called for its side effect (drawing to the active graphics device).
#'   Returns \code{invisible(NULL)}.
#'
#' @keywords internal
.plot_trace <- function(df, current_nll) {
  # Which stages have >= 2 points?
  stage_order  <- unique(df$stage)
  stage_counts <- table(df$stage)
  plot_stages  <- stage_order[stage_counts[stage_order] >= 2]
  n_sub        <- length(plot_stages)

  n_panels <- 1 + n_sub
  # Grid with equal-sized cells: fill row-wise
  ncol <- min(n_panels, 2)
  if(n_panels>4) ncol <- min(n_panels, 3)
  nrow <- ceiling(n_panels / ncol)
  par(mfrow = c(nrow, ncol), mar = c(4, 5, 2, 1))

  # Global panel
  plot(df$eval, df$nll, type = "l", lwd = 2, col = "steelblue",
       xlab = "Function evaluations", ylab = "-log L",
       main = paste0("Global  |  -logL = ", round(current_nll, 2)))
  points(tail(df$eval, 1), tail(df$nll, 1), pch = 19, col = "red", cex = 1.5)

  # Stage panels
  for (s in plot_stages) {
    sub <- df[df$stage == s, ]
    plot(sub$eval, sub$nll, type = "l", lwd = 2, col = "steelblue",
         xlab = "Function evaluations", ylab = "-log L", main = s)
    points(tail(sub$eval, 1), tail(sub$nll, 1), pch = 19, col = "red", cex = 1.5)
  }
}


# ── Main function ─────────────────────────────────────────────────────────────
#' Fit the IMuLT Stock Assessment Model
#'
#' Fits the IMuLT TMB model using a phased optimisation approach. Parameters are
#' progressively introduced across phases. In the final phase, nlminb runs until
#' it stalls (less than \code{stall_tol} NLL reduction over the last
#' \code{stall_window} evaluations) or hits \code{lphit}, then sandwich restarts
#' (alternating BFGS on logit-transformed parameters and nlminb) polish the
#' solution. Optional Newton polishing steps can further refine it.
#'
#' @param phit Integer. Maximum number of function evaluations per phase for
#'   all phases except the last. Default 500.
#' @param lphit Integer. Maximum number of function evaluations for the last
#'   phase (per nlminb call). With stall detection on, this is a safety ceiling
#'   and can be set high (e.g. 5000). Default 1000.
#' @param mxph Integer. Maximum phase number. If 0, treated as 1. Defaults to
#'   the global \code{MaxPhase}.
#' @param PrintLag Integer. Print and plot progress every \code{PrintLag}
#'   function evaluations, including during BFGS. Default 50.
#' @param report Logical. If \code{TRUE}, produce SD report and save outputs
#'   after the final phase. Default \code{FALSE}.
#' @param nRestarts Logical. If \code{TRUE}, sandwich restarts run in the final
#'   phase. Default \code{TRUE}.
#' @param newtonSteps Integer. Maximum number of damped Newton polishing steps
#'   after the sandwich. Default 5.
#' @param newton_grad_thresh Numeric. Gradient threshold below which Newton
#'   polishing is considered safe; also the sandwich convergence criterion.
#'   Default 0.1.
#' @param sandwich_entry_grad Numeric. If the initial final-phase nlminb ends by
#'   hitting \code{lphit} while still improving (not stalled), nlminb is re-run
#'   from its last point until the maximum absolute gradient is at or below this
#'   value, it stalls, or \code{max_pre_nlminb} calls are used. Also the floor
#'   for the BFGS gradient-inflation rejection. Default 10.
#' @param max_pre_nlminb Integer. Maximum number of extra nlminb calls before
#'   the sandwich. Default 5.
#' @param bfgs_maxit Integer. Maximum BFGS iterations per sandwich cycle.
#'   Default 200.
#' @param checkpoint Logical. If \code{TRUE}, overwrite \code{Output/model final.par}
#'   (the file \code{UpdatePars()} reads) after every optimiser call in every phase,
#'   with \code{Output/model final.status.txt} recording the stage, objective and
#'   max gradient; in the final phase also save \code{Output/checkpoint_par.rds}.
#'   \code{model final.par} is always rewritten at the end of each phase regardless.
#'   Default \code{TRUE}.
#' @param PrintNll Logical. If \code{TRUE}, display a live trace plot of the
#'   negative log-likelihood. Default \code{TRUE}.
#' @param plateau_k Integer. Window size (in reporting intervals) for the
#'   plateau diagnostic. Default 4.
#' @param plateau_cv Numeric. CV threshold for the plateau diagnostic in
#'   non-final phases. Set to 0 to disable. Default 0 (off), because a steady
#'   rate of slow improvement also has a low CV and the diagnostic can mislead.
#' @param start_phase Integer. First phase to run. Use \code{MaxPhase} for a
#'   warm start after \code{UpdatePars("Yes")}: earlier-phase parameters start
#'   from the values in the input files instead of being re-polished. Default 1.
#' @param stall_window Integer. Number of function evaluations over which
#'   progress is judged for stall detection. Default 200.
#' @param stall_tol Numeric. Minimum absolute NLL reduction required over
#'   \code{stall_window} evaluations; less than this and nlminb is stopped and
#'   its best point returned. Set to 0 to disable. Default 5.
#' @param stall_tol_restart Numeric. Stall tolerance (NLL reduction over
#'   \code{stall_window} evals) for the sandwich and post-Newton nlminb calls,
#'   where gains are small but the gradient still needs polishing. Default 0.5.
#' @param bfgs_skip_grad Numeric. Once max|grad| at the start of a sandwich
#'   cycle is below this, BFGS is skipped and only nlminb runs, since near the
#'   optimum BFGS mostly inflates the gradient and is rejected. Default 50.
#' @param stall_final_only Logical. If \code{TRUE}, stall detection is only used
#'   in the final phase; non-final phases run to \code{phit}. Default \code{TRUE}.
#' @param use_scale Logical. If \code{TRUE}, final-phase nlminb calls use
#'   \code{scale = sqrt(|diag(H)|)} (normalised to median 1, clamped to
#'   between 1e-3 and 1e3) so badly scaled parameters such as ln(R0) get sensible step
#'   sizes. The Hessian diagonal is read from \code{scale_file} (matched by
#'   parameter name) where available; any parameters not found there are
#'   computed by forward-differencing the AD gradient. Default \code{TRUE}.
#' @param scale_file Character. File the Hessian diagonal is read from and
#'   saved to at the end of the final phase. Default
#'   \code{"Output/hess_diag.rds"}.
#' @param fix_proj_recdevs Logical. If \code{TRUE} (default), recruitment
#'   deviations in projection years that no data can inform are fixed at 0 and
#'   not estimated. The cut-off is taken from the model dimensions: projection
#'   years start at \code{Data$BurnIn + Data$Nyear}, and the first
#'   \code{recdev_keep_proj} of them stay estimated.
#' @param recdev_keep_proj Integer or \code{NULL}. Number of projection-year
#'   deviations to keep estimated. \code{NULL} (default) uses
#'   \code{Data$Larval_Offset} (the puerulus delay), since puerulus in the last
#'   assessment years informs recruitment that many years into the projection.
#'
#' @details
#' \strong{Stall detection:} nlminb calls in the final phase (initial,
#' pre-sandwich, sandwich step B, post-Newton) are stopped once the best NLL
#' has improved by less than \code{stall_tol} over the last
#' \code{stall_window} function evaluations. The best point found is returned.
#' If the initial final-phase nlminb stalls, the pre-sandwich loop is skipped
#' and the fit goes straight to BFGS. Stall detection is never applied to BFGS
#' or to the Newton Hessian evaluations.
#'
#' \strong{Sandwich restarts:} BFGS operates in logit-transformed space, where
#' parameters near a bound have tiny chain-rule gradients and can be pushed onto
#' the bound. A BFGS result is therefore rejected if its gradient is non-finite,
#' or if it inflates the maximum gradient more than 5-fold (and above
#' \code{sandwich_entry_grad}); nlminb then continues from the pre-BFGS point.
#'
#' \strong{Gradient wrapper:} returns zeros for non-finite gradients to keep
#' optimisers alive; every accepted point is checked for a finite gradient.
#'
#' \strong{Global side effects:} writes \code{TraceDF}, \code{TotalEval},
#' \code{CurrentStage}, \code{ProfileReport}, \code{ProfileGrad} and
#' \code{InitialVars} to the global environment.
#'
#' @return Invisibly returns \code{NULL}. Side effects include writing
#'   parameter files to \code{Output/}, and if \code{report = TRUE}, saving
#'   \code{BigSave.lda} and calling \code{WriteOutput()}.
#'
#' @examples
#' \dontrun{
#' # Quick fit, no sandwich
#' FitModel(500, 1000, nRestarts = FALSE)
#'
#' # Full fit; final phase runs until stalled (ceiling 5000 evals)
#' FitModel(500, 5000, report = TRUE)
#'
#' # Warm start from a previous run: skip straight to the final phase
#' UpdatePars("Yes"); LoadPars()
#' FitModel(500, 5000, report = TRUE, start_phase = MaxPhase)
#'
#' # Stricter stall rule
#' FitModel(500, 5000, report = TRUE, stall_window = 300, stall_tol = 2)
#' }
#'
#' @export
FitModel <- function(phit = 500, lphit = 1000, mxph = MaxPhase,
                     PrintLag = 50, report = FALSE,
                     sdrep = TRUE,
                     nRestarts = TRUE, newtonSteps = 5,
                     newton_grad_thresh = 20,
                     sandwich_entry_grad = 10, max_pre_nlminb = 5,
                     bfgs_maxit = 200, checkpoint = TRUE,
                     PrintNll = TRUE,
                     plateau_k = 4, plateau_cv = 0,
                     start_phase = 1,
                     stall_window = 200, stall_tol = 1,
                     stall_tol_restart = 0.5, bfgs_skip_grad = 50,
                     stall_final_only = TRUE,
                     use_scale = TRUE,
                     scale_file = "Output/hess_diag.rds",
                     fix_proj_recdevs = TRUE,
                     recdev_keep_proj = NULL) {

  ##  globals populated by LoadData() / LoadPars() --------
  need <- c("Data", "InitialVars")
  miss <- need[!vapply(need, exists, logical(1), envir = .GlobalEnv, inherits = FALSE)]
  ## mxph defaults to the MaxPhase global; only require it if not supplied
  if (missing(mxph) && !exists("MaxPhase", envir = .GlobalEnv, inherits = FALSE))
    miss <- c(miss, "MaxPhase")
  if (length(miss)) {
    warning("FitModel: ", paste(miss, collapse = ", "),
            " not found - run LoadData() then LoadPars() first.", call. = FALSE)
    return(invisible(NULL))
  }

  MaxPhase <- ifelse(mxph == 0, 1, mxph)

  ## Start phase (warm start) ##
  start_phase <- max(1L, min(as.integer(start_phase), MaxPhase))
  if (start_phase > 1)
    cat("Warm start: skipping phases 1 to", start_phase - 1,
        "- earlier-phase parameters start from input-file values\n")
  ParOld <- NULL   # earlier phases (if skipped) take their values from the input files

  ## Force negative phase for mirrored parameters ##
  link_map <- list(MainPars    = Data$MparsLink,
                   RecruitPars = Data$RecparsLink,
                   SelPars     = Data$SelparsLink,
                   efpars      = Data$EffparsLink,
                   GrowthPars  = Data$GrowparsLink,
                   TemporalMPars = Data$TempMparsLink)
  for (pname in names(link_map)) {
    lv <- link_map[[pname]]
    if (!is.null(lv)) {
      for (i in seq_along(lv)) {
        if (!is.na(lv[i]) && lv[i] > 0 && InitialVars[[pname]]$Phase[i] > 0) {
          warning(paste(pname, "parameter", i,
                        "is mirrored but has positive phase — forcing negative"))
          InitialVars[[pname]]$Phase[i] <- -abs(InitialVars[[pname]]$Phase[i])
        }
      }
    }
  }

  ## Fix projection-year recruitment deviations that no data can inform ##
  # RecDevs[i] applies to model-year index Data$RecYr1 + i - 1 (IMuLT.cpp: ActRecDev).
  # Projection years start at Data$BurnIn + Data$Nyear. Puerulus in the last assessment
  # years informs recruitment Larval_Offset years ahead, so that many projection devs are
  # kept; the rest have nothing to fit and, left free, are used to balance the
  # sum-to-zero penalty. Setting their phase negative here (not editing the map later)
  # keeps map, EstVec and bounds aligned in SetInitialAndPhases.
  if (isTRUE(fix_proj_recdevs) && length(InitialVars$RecDevs$Initial) > 0) {
    keep_proj <- if (!is.null(recdev_keep_proj)) recdev_keep_proj else if (!is.null(Data$Larval_Offset)) Data$Larval_Offset else 0
    nrd     <- length(InitialVars$RecDevs$Initial)
    rd_iyr  <- Data$RecYr1 + seq_len(nrd) - 1               # model-year index of each dev
    first_p <- Data$BurnIn + Data$Nyear                     # first projection-year index
    rd_off  <- rd_iyr >= first_p + keep_proj
    if (any(rd_off)) {
      InitialVars$RecDevs$Initial[rd_off] <- 0
      ph <- InitialVars$RecDevs$Phase[rd_off]
      InitialVars$RecDevs$Phase[rd_off] <- ifelse(ph == 0, -1, -abs(ph))
      cat(sprintf("RecDevs: last %d of %d fixed at 0 (projection years beyond %d kept; Nproj = %d)\n",
                  sum(rd_off), nrd, keep_proj, Data$Nproj))
    }
  }

  assign("InitialVars", InitialVars, envir = .GlobalEnv)   # keep global phases consistent with the fit

  ## Release any graphics hold left by an interrupted earlier run ##
  # (an Esc/error between dev.hold() and dev.flush() leaves the device frozen
  #  for the rest of the session, so no further trace plots appear)
  if (PrintNll && dev.cur() > 1) {
    for (i in 1:100) if (dev.flush() <= 0) break
  }

  ## Track ##
  TraceDF      <<- data.frame(eval = numeric(0), nll = numeric(0),
                              stage = character(0),
                              stringsAsFactors = FALSE)
  TotalEval    <<- 0
  CurrentStage <<- ""

  .trace_append <- function(ev, nll) {
    TraceDF <<- rbind(TraceDF,
                      data.frame(eval  = ev,
                                 nll   = nll,
                                 stage = CurrentStage,
                                 stringsAsFactors = FALSE))
  }

  ## Logit transform  (bounded <-> unconstrained) ##
  .to_unbounded <- function(x, lo, hi) {
    x_c <- pmax(pmin(x, hi - 1e-8), lo + 1e-8)
    log((x_c - lo) / (hi - x_c))
  }

  .to_bounded <- function(y, lo, hi) {
    lo + (hi - lo) / (1 + exp(-y))
  }

  # Chain-rule correction: dL/dy = dL/dx * dx/dy
  .chain_grad <- function(g, y, lo, hi) {
    sig  <- 1 / (1 + exp(-y))
    dxdy <- (hi - lo) * sig * (1 - sig)
    g * dxdy
  }

  ## Phase loop ##
  for (CurrPhase in start_phase:MaxPhase) {

    MaXeVaL    <- ifelse(CurrPhase < MaxPhase, phit, lphit)
    is_final   <- CurrPhase == MaxPhase

    ## Stall detection state ##
    stall_on     <- stall_tol > 0 && (is_final || !isTRUE(stall_final_only))
    stall_active <- FALSE        # only TRUE inside .run_nlminb()
    cur_stall_tol <- stall_tol   # tolerance for the nlminb call currently running
    stall_hist   <- numeric(0)   # best NLL at each fn call of the current stage
    BestPar      <- NULL         # parameters at BestFn for the current stage
    nl_scale     <- 1            # nlminb scale; set from Hessian diagonal in final phase
    hdiag_used   <- NULL         # Hessian diagonal used this phase (for saving)

    parameters <- list(
      MainPars    = InitialVars$MainPars$Initial,
      RecruitPars = InitialVars$RecruitPars$Initial,
      PuerPowPars = InitialVars$PuerPowPars$Initial,
      SelPars     = InitialVars$SelPars$Initial,
      RetPars     = InitialVars$RetPars$Initial,
      RecDevs     = InitialVars$RecDevs$Initial,
      Qpars       = InitialVars$Qpars$Initial,
      efpars      = InitialVars$efpars$Initial,
      #InitPars   = InitialVars$InitPars$Initial,
      RecSpatDevs = InitialVars$RecSpatDevs$Initial,
      MovePars    = InitialVars$MovePars$Initial,
      GrowthPars  = InitialVars$GrowthPars$Initial,
      TemporalMPars = InitialVars$TemporalMPars$Initial,
      dummy       = 0
    )

    RunSpecs   <- SetInitialAndPhases(ParOld, parameters, InitialVars,
                                      CurrPhase = CurrPhase)
    parameters <- RunSpecs$parameters

    ## Identify active parameters
    pnames <- names(unlist(RunSpecs$map)[!is.na(unlist(RunSpecs$map))])
    nam    <- stringr::str_extract(pnames, "[\\p{Letter}]+")
    num    <- stringr::str_extract(pnames, "\\d+$")
    unnam  <- nam[!duplicated(nam)]

    cat("Making model object that will solve for",
        sum(!is.na(unlist(RunSpecs$map))),
        "parameters. Phase =", CurrPhase, "\n")
    for (iii in seq_along(unnam))
      print(paste(unnam[iii], length(num[nam == unnam[iii]]), "parameters"))

    ## Build AD model
    if (is.null(Data$LarProcSD)) Data$LarProcSD <- rep(0, Data$Narea)   # older Data objects: no process error
    model <- MakeADFun(Data, parameters, map = RunSpecs$map,
                       DLL = "IMuLT", silent = TRUE)

    model$par  <- RunSpecs$EstVec
    BestFn     <- model$fn()
    if (is.na(BestFn)) BestFn <- Inf
    initBestFn <- BestFn
    LastPrintFn <<- BestFn
    FnCallNo   <<- 0

    CurrentStage <<- paste0("Phase ", CurrPhase, " \u2013 Initial")
    .trace_append(TotalEval, BestFn)

    last_good <- BestFn   # tracks last finite fn value for penalty fallback

    ## Plateau diagnostic state (non-final phases; off by default) ##
    delta_history  <- numeric(0)
    plateau_eval   <- NA_integer_
    min_evals_diag <- PrintLag * (plateau_k + 2)

    ## Print suppression flag ##
    # Only set TRUE around Newton Hessian calculations; BFGS and nlminb print progress.
    suppress_print <- FALSE

    ## Store originals then wrap both fn and gr ##
    model$fn_Orig <- model$fn
    model$gr_Orig <- model$gr

    # Objective wrapper: finite-penalty + progress tracking + delta accumulation + stall check
    model$fn <- function(x) {
      tyy <- model$fn_Orig(x)

      # Return large finite penalty instead of NA/Inf — keeps optimisers alive
      if (is.na(tyy) || !is.finite(tyy)) return(last_good * 1.5 + 1e6)

      last_good <<- tyy
      FnCallNo  <<- FnCallNo + 1

      if (!is.na(BestFn) && BestFn > tyy) {
        BestFn  <<- tyy
        BestPar <<- x
        if ((FnCallNo %% PrintLag) == 0 && !suppress_print) {
          delta <- 100 * (1 - (tyy / LastPrintFn))
          cat(CurrentStage, " ", FnCallNo, " -LogLike: ",
              round(tyy, 3), " | Delta: ", round(abs(delta), 6), "%\n", sep = "")
          LastPrintFn <<- tyy
          .trace_append(TotalEval + FnCallNo, tyy)
          if (PrintNll) {
            dev.hold()
            tryCatch(.plot_trace(TraceDF, tyy),
                     error   = function(e) NULL,      # a plot failure must never stop the fit
                     finally = dev.flush())           # always release the hold, even on interrupt
          }

          ## Plateau diagnostic (non-final phases only, if enabled) ##
          if (!is_final && plateau_cv > 0 && FnCallNo >= min_evals_diag) {
            delta_history <<- c(delta_history, abs(delta))
            if (length(delta_history) >= plateau_k && is.na(plateau_eval)) {
              recent <- tail(delta_history, plateau_k)
              cv     <- sd(recent) / abs(mean(recent))
              if (cv < plateau_cv) plateau_eval <<- FnCallNo
            }
          }
        }
      }

      ## Stall check (nlminb calls only, via .run_nlminb) ##
      if (stall_active) {
        stall_hist[FnCallNo] <<- BestFn
        if (FnCallNo > stall_window &&
            (stall_hist[FnCallNo - stall_window] - BestFn) < cur_stall_tol) {
          stop(structure(class = c("fit_stall", "error", "condition"),
                         list(message = "nlminb stalled", call = NULL)))
        }
      }
      return(tyy)
    }

    # Gradient wrapper: zeros for non-finite gradients (keeps optimisers alive).
    # A zero gradient looks like convergence, so accepted points are checked with .max_grad().
    nonfinite_gr <- 0L
    GrCallNo     <- 0L      # gradient calls in the current nlminb call (for reporting when stalled)
    model$gr <- function(x) {
      GrCallNo <<- GrCallNo + 1L
      g <- tryCatch(model$gr_Orig(x), error = function(e) NULL)
      if (is.null(g) || any(!is.finite(g))) {
        nonfinite_gr <<- nonfinite_gr + 1L
        return(rep(0, length(x)))
      }
      return(g)
    }

    # Max |gradient| at x; Inf if non-finite or error.
    .max_grad <- function(x) {
      g <- tryCatch(model$gr_Orig(x), error = function(e) NA_real_)
      if (length(g) == 0 || any(!is.finite(g))) return(Inf)
      max(abs(g))
    }

    # List the parameters with the largest |gradient| at x, flagging those on or near a
    # bound (within 1% of the bound range). Printed when BFGS is kept with a larger gradient.
    .report_big_grads <- function(x, n = 5) {
      g <- tryCatch(as.vector(model$gr_Orig(x)), error = function(e) NULL)
      if (is.null(g) || !any(is.finite(g))) return(invisible(NULL))
      top <- order(abs(g), decreasing = TRUE)[seq_len(min(n, length(g)))]
      for (i in top) {
        nb <- ""
        if (has_bounds) {
          r <- RunSpecs$uppBnd[i] - RunSpecs$lowBnd[i]
          if (is.finite(r) && r > 0) {
            if (x[i] - RunSpecs$lowBnd[i] < 0.01 * r) nb <- "  (at/near LOWER bound)"
            if (RunSpecs$uppBnd[i] - x[i] < 0.01 * r) nb <- "  (at/near UPPER bound)"
          }
        }
        cat(sprintf("    %-18s value %-12.5g grad %-12.4g%s\n", pnames[i], x[i], g[i], nb))
      }
      invisible(NULL)
    }

    # Diagonal of the Hessian by forward-differencing the AD gradient
    # (one gradient call per parameter in idx, plus one).
    .hess_diag <- function(x, idx = seq_along(x), h = 1e-5) {
      g0 <- as.vector(model$gr_Orig(x))
      d  <- rep(NA_real_, length(x))
      for (i in idx) {
        hi <- h * max(1, abs(x[i]))
        xi <- x; xi[i] <- x[i] + hi
        if (has_bounds && xi[i] > RunSpecs$uppBnd[i]) { hi <- -hi; xi[i] <- x[i] + hi }
        gi <- tryCatch(as.vector(model$gr_Orig(xi)), error = function(e) NULL)
        if (!is.null(gi) && is.finite(gi[i])) d[i] <- (gi[i] - g0[i]) / hi
      }
      d
    }

    # nlminb scale from a Hessian diagonal: sqrt(|Hii|), median-normalised and clamped
    .make_scale <- function(hd) {
      s <- sqrt(abs(hd))
      s[!is.finite(s) | s == 0] <- NA
      if (all(is.na(s))) return(rep(1, length(hd)))
      s <- s / median(s, na.rm = TRUE)
      s[is.na(s)] <- 1
      pmin(pmax(s, 1e-3), 1e3)
    }

    # Save current final-phase parameters so an interrupted run isn't wasted
    # Keep Output/model final.par current after every optimiser call (any phase), so
    # UpdatePars() always picks up the latest parameters, even from an interrupted run.
    # Output/model final.status.txt records which stage those parameters came from.
    .checkpoint <- function(m, label) {
      if (isTRUE(checkpoint)) {
        .save_par(m$par, " final")
        .write_status(label, m$objective, .max_grad(m$par), complete = FALSE)
        if (is_final)
          saveRDS(list(par = m$par, pnames = pnames, objective = m$objective,
                       label = label, time = Sys.time()),
                  "Output/checkpoint_par.rds")
      }
    }

    # Reset the progress-print state at the start of an optimiser call
    .start_stage <- function(label, start_value) {
      CurrentStage <<- label
      FnCallNo     <<- 0
      BestFn       <<- start_value
      LastPrintFn  <<- start_value
      .trace_append(TotalEval, start_value)
    }

    # Write parameters to Output/model<suffix>.par (same format as the end-of-phase save)
    .write_status <- function(label, objective, maxgrad, complete = FALSE) {
      writeLines(c(paste("Stage:", label),
                   paste("Phase:", CurrPhase, "of", MaxPhase),
                   paste("Objective:", signif(objective, 10)),
                   paste("Max|grad|:", signif(maxgrad, 6)),
                   paste("Fit complete:", complete),
                   paste("Time:", format(Sys.time()))),
                 "Output/model final.status.txt")
    }

    .save_par <- function(par, suffix) {
      names(par) <- pnames
      pout_tmp <- unlist(parameters)
      pout_tmp[names(pout_tmp) %in% names(par)] <- par
      write.table(pout_tmp, paste0("Output/model", suffix, ".par"),
                  sep = "\t", col.names = c("name\test"), quote = FALSE)
    }

    # nlminb with stall detection. Returns an nlminb-like list plus $stalled.
    # Call .start_stage() (or reset FnCallNo/BestFn) before this.
    .run_nlminb <- function(start, ctrl, label, tol = stall_tol) {
      cur_stall_tol <<- tol
      stall_hist   <<- numeric(0)
      GrCallNo     <<- 0L
      BestPar      <<- start
      stall_active <<- stall_on
      on.exit(stall_active <<- FALSE)
      res <- tryCatch(
        nlminb(start, model$fn, model$gr,
               lower = RunSpecs$lowBnd, upper = RunSpecs$uppBnd,
               scale = nl_scale, control = ctrl),
        fit_stall = function(e) NULL
      )
      if (is.null(res)) {
        cat("  ", label, " stalled at eval ", FnCallNo, ": < ", tol,
            " NLL reduction over last ", stall_window, " evals\n", sep = "")
        res <- list(par = BestPar, objective = BestFn, convergence = 99L,
                    iterations = GrCallNo,   # nlminb uses about one gradient per iteration
                    evaluations = c("function" = FnCallNo, "gradient" = GrCallNo),
                    message = "stalled", stalled = TRUE)
      } else {
        res$stalled <- FALSE
      }
      res
    }
    # ─────────────────────────────────────────────────────────────────────

    has_bounds <- !is.null(RunSpecs$lowBnd) && !is.null(RunSpecs$uppBnd)

    # ── Parameter scaling for final-phase nlminb ──────────────────────────
    if (is_final && isTRUE(use_scale)) {
      hd <- rep(NA_real_, length(model$par))
      if (file.exists(scale_file)) {
        saved <- tryCatch(readRDS(scale_file), error = function(e) NULL)
        if (!is.null(saved) && !is.null(names(saved))) {
          hd <- as.numeric(saved[match(pnames, names(saved))])
          cat("  Scaling: Hessian diagonal for", sum(is.finite(hd)), "of", length(hd),
              "parameters read from", scale_file, "\n")
        }
      }
      need_hd <- which(!is.finite(hd))
      if (length(need_hd) > 0) {
        cat("  Scaling: computing Hessian diagonal for", length(need_hd),
            "parameters (", length(need_hd) + 1, "gradient calls)\n")
        hd[need_hd] <- .hess_diag(model$par, need_hd)[need_hd]
      }
      names(hd)  <- pnames
      hdiag_used <- hd
      nl_scale   <- .make_scale(hd)
      top <- order(nl_scale, decreasing = TRUE)[1:min(5, length(nl_scale))]
      cat("  Scaling: largest scale factors:",
          paste0(pnames[top], "=", signif(nl_scale[top], 3), collapse = ", "), "\n")
    }

    # ── Initial nlminb ────────────────────────────────────────────────────
    CurrentStage <<- paste0("Phase ", CurrPhase, " \u2013 nlminb")
    BestFn       <- model$fn(model$par)
    initBestFn   <- BestFn
    LastPrintFn  <<- BestFn
    FnCallNo     <<- 0
    .trace_append(TotalEval, BestFn)

    ctrl <- list(iter.max = MaXeVaL, eval.max = MaXeVaL,
                 rel.tol = 1e-12, x.tol = 1e-12, abs.tol = 0)
    mout <- .run_nlminb(model$par, ctrl, paste0("Phase ", CurrPhase, " nlminb"))

    if (!is.finite(.max_grad(mout$par)))
      cat("  WARNING: initial nlminb ended at a point with a non-finite gradient (",
          nonfinite_gr, " non-finite gradient calls so far)\n", sep = "")

    ## Post-hoc plateau diagnostic (non-final phases only) ##
    if (!is_final && plateau_cv > 0 && !is.na(plateau_eval)) {
      recent <- tail(delta_history, plateau_k)
      cat("  [Plateau diagnostic] Phase ", CurrPhase,
          " plateaued at eval ~", plateau_eval,
          " (CV = ", round(sd(recent) / abs(mean(recent)), 4),
          ", mean delta = ", round(mean(recent), 4), "%)",
          " — consider phit = ", plateau_eval, " for future runs\n", sep = "")
    }

    .report_fit(mout, model, pnames, initBestFn, label = "  Initial nlminb")
    TotalEval <<- TotalEval + FnCallNo
    .checkpoint(mout, "initial nlminb")

    ## Pre-sandwich nlminb: only if the initial nlminb hit lphit while still improving ##
    if (is_final && isTRUE(nRestarts)) {
      if (isTRUE(mout$stalled)) {
        cat("  Initial nlminb stalled \u2014 skipping pre-sandwich, going straight to BFGS\n")
      } else {
        entry_grad <- .max_grad(mout$par)
        for (k in seq_len(max_pre_nlminb)) {
          if (!is.finite(entry_grad) || entry_grad <= sandwich_entry_grad) break
          cat("\n  Pre-sandwich nlminb", k, "- starting max|grad| =", round(entry_grad, 3), "\n")
          prev_obj <- mout$objective
          .start_stage(paste0("Pre-sandwich nlminb ", k), prev_obj)
          mout_k <- .run_nlminb(mout$par,
                                list(iter.max = MaXeVaL, eval.max = MaXeVaL,
                                     rel.tol = 1e-12, x.tol = 1e-12, abs.tol = 0),
                                paste0("Pre-sandwich nlminb ", k))
          TotalEval <<- TotalEval + FnCallNo
          new_grad <- .max_grad(mout_k$par)
          if (!is.finite(new_grad)) {
            cat("  Pre-sandwich nlminb ended on a non-finite gradient — keeping previous point\n")
            break
          }
          mout <- mout_k
          .report_fit(mout, model, pnames, prev_obj, label = paste("  Pre-sandwich nlminb", k))
          .checkpoint(mout, paste("pre-sandwich nlminb", k))
          if (isTRUE(mout$stalled) ||
              (prev_obj - mout$objective < 1e-6 && new_grad >= entry_grad)) {
            cat("  Pre-sandwich nlminb stalled — moving to sandwich\n")
            entry_grad <- new_grad
            break
          }
          entry_grad <- new_grad
        }
      }
    }

    ## Save final-phase nlminb result before BFGS/sandwich (as for earlier phases) ##
    if (is_final) {
      .save_par(mout$par, CurrPhase)
      cat("  Saved Output/model", CurrPhase, ".par (pre-sandwich)\n", sep = "")
    }

    ## Sandwich restarts (final phase only) ##
    if (is_final && isTRUE(nRestarts)) {

      sandwich_done <- FALSE
      no_improve    <- 0L                    # consecutive cycles with no grad improvement
      max_sandwich  <- 20L                   # safety ceiling
      prev_grad     <- .max_grad(mout$par)   # gradient at sandwich entry

      for (restart in seq_len(max_sandwich)) {

        cat("\n--- Sandwich restart", restart, "---\n")

        bfgs_reltol  <- ifelse(restart == 1, 1e-12, 1e-15)
        nlminb_rtol  <- ifelse(restart == 1, 1e-12, 1e-15)
        nlminb_xtol  <- ifelse(restart == 1, 1e-12, 1e-15)

        ## Step A: BFGS in logit-transformed unconstrained space ##
        cat("  Step A: BFGS (logit-transformed, max", bfgs_maxit, "iterations)\n")

        # last.par.best can be a point with a non-finite gradient - only use it if fn and gradient are finite
        bfgs_start     <- model$env$last.par.best
        fn_check       <- model$fn(bfgs_start)
        pre_bfgs_grad  <- .max_grad(bfgs_start)
        if (!is.finite(fn_check) || !is.finite(pre_bfgs_grad)) {
          cat("  WARNING: last.par.best has non-finite objective or gradient, falling back to mout$par\n")
          bfgs_start    <- mout$par
          fn_check      <- model$fn(bfgs_start)
          pre_bfgs_grad <- .max_grad(bfgs_start)
        }
        .start_stage(paste0("Restart ", restart, " \u2013 BFGS"), fn_check)

        # Near the optimum BFGS mostly inflates the gradient and gets rejected;
        # below bfgs_skip_grad go straight to nlminb polishing instead.
        skip_bfgs <- is.finite(pre_bfgs_grad) && pre_bfgs_grad < bfgs_skip_grad
        if (skip_bfgs) {
          cat("  max|grad| =", round(pre_bfgs_grad, 4), "< bfgs_skip_grad (", bfgs_skip_grad,
              ") \u2014 skipping BFGS, nlminb polish only\n")
          fit_bfgs <- list(par = bfgs_start, value = fn_check, convergence = NA)

        } else if (has_bounds) {
          lo <- RunSpecs$lowBnd
          hi <- RunSpecs$uppBnd

          bfgs_start_u <- .to_unbounded(bfgs_start, lo, hi)

          fn_u <- function(y) model$fn(.to_bounded(y, lo, hi))
          gr_u <- function(y) {
            x <- .to_bounded(y, lo, hi)
            .chain_grad(model$gr(x), y, lo, hi)
          }

          fit_bfgs <- optim(bfgs_start_u, fn_u, gr_u,
                            method  = "BFGS",
                            control = list(maxit  = bfgs_maxit,
                                           reltol = bfgs_reltol))

          fit_bfgs$par <- .to_bounded(fit_bfgs$par, lo, hi)

        } else {
          fit_bfgs <- optim(bfgs_start, model$fn, model$gr,
                            method  = "BFGS",
                            control = list(maxit  = bfgs_maxit,
                                           reltol = bfgs_reltol))
        }

        bfgs_grad <- if (skip_bfgs) pre_bfgs_grad else .max_grad(fit_bfgs$par)
        if (!skip_bfgs)
          cat("  BFGS complete: obj =", round(fit_bfgs$value, 6),
              "| max|grad| =", round(bfgs_grad, 6),
              "| convergence:", fit_bfgs$convergence,
              "| fn evals:", FnCallNo, "\n")
        TotalEval <<- TotalEval + FnCallNo

        ## BFGS acceptance guards ##
        if (skip_bfgs) {
          # nothing to accept or reject

        } else if (!is.finite(bfgs_grad)) {
          # Non-finite gradient: nlminb can't polish from here (gr wrapper returns zeros)
          cat("  BFGS ended at a point with a non-finite gradient — reverting to pre-BFGS parameters\n")
          fit_bfgs$par   <- bfgs_start
          fit_bfgs$value <- fn_check
          bfgs_grad      <- pre_bfgs_grad

        } else if (bfgs_grad > 5 * pre_bfgs_grad && bfgs_grad > sandwich_entry_grad &&
                   !(fit_bfgs$value < fn_check - 0.01)) {
          # Gradient badly inflated AND no real NLL gain - typically parameters pushed onto
          # bounds in logit space. A lower NLL is always kept (next branch): a large gradient
          # on a bound-active parameter is not a failure, and nlminb polishes from there.
          cat("  BFGS inflated max|grad| (", round(pre_bfgs_grad, 3), "->", round(bfgs_grad, 3),
              ") — rejecting and keeping pre-BFGS parameters\n", sep = "")
          fit_bfgs$par   <- bfgs_start
          fit_bfgs$value <- fn_check
          bfgs_grad      <- pre_bfgs_grad

        } else {
          bfgs_nll_improved  <- fit_bfgs$value < fn_check
          bfgs_grad_improved <- bfgs_grad <= pre_bfgs_grad

          if (!bfgs_nll_improved && !bfgs_grad_improved) {
            cat("  BFGS degraded both NLL (", round(fn_check, 4), "->",
                round(fit_bfgs$value, 4), ") and gradient (",
                round(pre_bfgs_grad, 4), "->", round(bfgs_grad, 4),
                ") — reverting to pre-BFGS parameters\n", sep = "")
            fit_bfgs$par   <- bfgs_start
            fit_bfgs$value <- fn_check
            bfgs_grad      <- pre_bfgs_grad
          } else {
            if (bfgs_nll_improved && !bfgs_grad_improved) {
              cat("  BFGS improved NLL (", round(fn_check, 4), "->",
                  round(fit_bfgs$value, 4), ") but degraded gradient (",
                  round(pre_bfgs_grad, 4), "->", round(bfgs_grad, 4),
                  ") — keeping, nlminb will polish\n", sep = "")
              .report_big_grads(fit_bfgs$par)
            } else if (!bfgs_nll_improved && bfgs_grad_improved) {
              cat("  BFGS improved gradient (", round(pre_bfgs_grad, 4), "->",
                  round(bfgs_grad, 4), ") but degraded NLL (",
                  round(fn_check, 4), "->", round(fit_bfgs$value, 4),
                  ") — keeping\n", sep = "")
            } else {
              cat("  BFGS improved both NLL (", round(fn_check, 4), "->",
                  round(fit_bfgs$value, 4), ") and gradient (",
                  round(pre_bfgs_grad, 4), "->", round(bfgs_grad, 4),
                  ")\n", sep = "")
            }
            pre_bfgs_grad <- bfgs_grad
          }
        }

        ## Step B: nlminb from BFGS solution ##
        cat("  Step B: nlminb\n")
        .start_stage(paste0("Restart ", restart, " \u2013 nlminb"), fit_bfgs$value)
        initBestFn <- fit_bfgs$value

        ctrl <- list(iter.max = MaXeVaL, eval.max = MaXeVaL,
                     rel.tol  = nlminb_rtol,
                     x.tol    = nlminb_xtol,
                     abs.tol  = 0)
        mout <- .run_nlminb(fit_bfgs$par, ctrl, paste("nlminb restart", restart),
                            tol = stall_tol_restart)

        .report_fit(mout, model, pnames, initBestFn,
                    label = paste("  nlminb restart", restart))
        TotalEval <<- TotalEval + FnCallNo

        cur_grad <- .max_grad(mout$par)

        ## nlminb non-finite gradient guard ##
        if (!is.finite(cur_grad)) {
          cat("  WARNING: nlminb ended at a point with a non-finite gradient (",
              nonfinite_gr, " non-finite gradient calls this phase) — reverting to BFGS point and ending sandwich\n", sep = "")
          mout$par       <- fit_bfgs$par
          mout$objective <- fit_bfgs$value
          cur_grad       <- .max_grad(mout$par)
          .checkpoint(mout, paste("sandwich", restart, "(reverted)"))
          break
        }
        .checkpoint(mout, paste("sandwich", restart))

        cat("  Restart", restart, "complete: max|grad| =",
            round(cur_grad, 6), "\n")

        ## Exit ##
        # 1. Gradient low enough for Newton — clean exit
        if (cur_grad < newton_grad_thresh) {
          cat("  Gradient <", newton_grad_thresh,
              "\u2014 sandwich converged, proceeding to Newton.\n")
          sandwich_done <- TRUE
          break
        }

        # 2. Gradient stall — two consecutive cycles with no meaningful gradient reduction
        grad_improvement <- prev_grad - cur_grad
        if (!is.finite(grad_improvement) || grad_improvement < newton_grad_thresh * 0.01) {
          no_improve <- no_improve + 1L
          cat("  Gradient not improving (delta =",
              round(grad_improvement, 6), ") — strike", no_improve, "of 2\n")
          if (no_improve >= 2L) {
            cat("  Sandwich stalled on gradient — exiting after",
                restart, "cycles.\n")
            break
          }
        } else {
          no_improve <- 0L
        }
        prev_grad <- cur_grad
      }

      ## Newton polishing ##
      if (newtonSteps > 0) {

        cur_grad <- .max_grad(mout$par)

        if (!is.finite(cur_grad) || cur_grad >= newton_grad_thresh) {
          cat("\n  WARNING: gradient =", round(cur_grad, 4),
              ">= newton_grad_thresh (", newton_grad_thresh, ")",
              "— skipping Newton (Hessian likely ill-conditioned).\n")
        } else {
          cat("\n--- Newton polishing steps ---\n")
          CurrentStage <<- "Newton polish"
          newton_par   <- model$env$last.par.best
          if (!is.finite(.max_grad(newton_par))) newton_par <- mout$par

          for (ns in seq_len(newtonSteps)) {
            improved <- FALSE
            tryCatch({
              suppress_print <- TRUE                     # silence fn prints during Hessian
              H    <- optimHess(newton_par, model$fn, model$gr)
              suppress_print <- FALSE
              g    <- as.vector(model$gr_Orig(newton_par))
              step <- solve(H, g)

              base_obj   <- model$fn(newton_par)
              step_size  <- 1.0
              for (backstep in seq_len(10)) {
                candidate <- newton_par - step_size * step
                if (has_bounds) {
                  candidate <- pmax(candidate, RunSpecs$lowBnd)
                  candidate <- pmin(candidate, RunSpecs$uppBnd)
                }
                if (model$fn(candidate) < base_obj && is.finite(.max_grad(candidate))) {
                  newton_par <- candidate
                  improved   <- TRUE
                  break
                }
                step_size <- step_size / 2
              }
              if (!improved) {
                if (max(abs(g)) < newton_grad_thresh) {
                  cat("  Newton step", ns,
                      "\u2014 already at optimum, no further improvement needed.\n")
                } else {
                  cat("  Newton step", ns,
                      "\u2014 line search failed, stopping Newton.\n")
                }
              } else {
                ng <- .max_grad(newton_par)
                cat("  Newton step", ns,
                    "- obj:", round(model$fn(newton_par), 6),
                    "| max|grad|:", round(ng, 8),
                    "| step size:", round(step_size, 6), "\n")
                if (ng < newton_grad_thresh / 100) {
                  cat("  Gradient converged after Newton \u2014 stopping.\n")
                  break
                }
              }
            }, error = function(e) {
              cat("  Newton step", ns, "failed (Hessian singular?):",
                  conditionMessage(e), "\n")
              if (exists("H", inherits = TRUE) && exists("g", inherits = TRUE)) {
                .diagnose_singular_hessian(H, g, pnames, e = e)
              } else {
                cat("    (H not yet computed — failure occurred before solve())\n")
              }
            })
            suppress_print <- FALSE
            if (!improved) break
          }

          # Final nlminb from Newton-polished parameters
          cat("  Final nlminb (post-Newton)\n")
          start_obj <- model$fn(newton_par)
          .start_stage("Post-Newton nlminb", start_obj)
          initBestFn <- start_obj

          ctrl <- list(iter.max = MaXeVaL, eval.max = MaXeVaL,
                       rel.tol = 1e-12, x.tol = 1e-12, abs.tol = 0)
          mout_newton <- .run_nlminb(newton_par, ctrl, "Post-Newton nlminb",
                                     tol = stall_tol_restart)
          if (is.finite(.max_grad(mout_newton$par))) {
            mout <- mout_newton
          } else {
            cat("  WARNING: post-Newton nlminb ended on a non-finite gradient — keeping Newton point\n")
            mout$par       <- newton_par
            mout$objective <- model$fn(newton_par)
          }
          .report_fit(mout, model, pnames, initBestFn,
                      label = "  Final nlminb (post-Newton)")
          TotalEval <<- TotalEval + FnCallNo
          .checkpoint(mout, "post-Newton nlminb")
        }
      }

      ## Bound diagnostics ##
      .check_bounds(mout$par, RunSpecs$lowBnd, RunSpecs$uppBnd, pnames, model)
    }

    ## Save Hessian diagonal at the solution for scaling the next run ##
    if (is_final && isTRUE(use_scale)) {
      hd_out <- NULL
      if (exists("H", inherits = FALSE) && is.matrix(H) && nrow(H) == length(pnames)) {
        hd_out <- diag(H)                                  # from Newton polishing
      } else {
        cat("  Scaling: computing Hessian diagonal at solution for next run\n")
        hd_out <- tryCatch(.hess_diag(mout$par), error = function(e) NULL)
      }
      if (is.null(hd_out)) hd_out <- hdiag_used
      if (!is.null(hd_out)) {
        names(hd_out) <- pnames
        if (file.exists(scale_file)) {                     # keep entries for pars not in this run
          old <- tryCatch(readRDS(scale_file), error = function(e) NULL)
          if (!is.null(old) && !is.null(names(old)))
            hd_out <- c(hd_out, old[!names(old) %in% names(hd_out)])
        }
        saveRDS(hd_out, scale_file)
        cat("  Scaling: Hessian diagonal saved to", scale_file, "\n")
      }
    }

    if (nonfinite_gr > 0)
      cat("  NOTE: Phase", CurrPhase, "had", nonfinite_gr,
          "gradient evaluation(s) with non-finite values (returned as zeros to the optimiser).\n")

    ## Store and save parameters ##
    pars        <- mout$par
    names(pars) <- pnames
    ParOld      <- mout$par

    pout <- unlist(parameters)
    pout[names(pout) %in% names(pars)] <- pars
    # Per-phase record (the final phase's pre-sandwich point is already in model<MaxPhase>.par)
    if (!is_final)
      write.table(pout, paste0("Output/model", CurrPhase, ".par"),
                  sep = "\t", col.names = c("name\test"), quote = FALSE)
    # Always keep model final.par as the latest parameters, for UpdatePars()
    write.table(pout, "Output/model final.par",
                sep = "\t", col.names = c("name\test"), quote = FALSE)
    .write_status(if (is_final) "end of final phase" else paste("end of phase", CurrPhase),
                  mout$objective, .max_grad(mout$par), complete = is_final)

    if (is_final) {
      assign("ProfileReport", model$report(),               envir = .GlobalEnv)
      assign("ProfileGrad",   abs(model$gr_Orig(mout$par)), envir = .GlobalEnv)
    }

    ## Report (final phase only) ##
    if (report && is_final) {
      cat("Making report object.\n")
      print("Loading report")
      Report <- model$report()
      best   <- mout$par

      if (isTRUE(sdrep)) {
        print("Loading SD report (can take quite a long time)")
        SDrep <- sdreport(model)
      } else {
        # Diagnostic report: ADREPORT values are evaluated at the solution, but the Hessian
        # and delta method are skipped, so every standard error is 0 or NA. Same object
        # class as a full sdreport, so BigSave and WriteOutput work unchanged.
        print("Fast SD report: estimates only, NO standard errors (sdrep = FALSE)")
        SDrep <- tryCatch(
          sdreport(model, par.fixed = best,
                   ignore.parm.uncertainty = TRUE,
                   getReportCovariance = FALSE,
                   skip.delta.method = TRUE),
          error = function(e) {
            # older TMB without skip.delta.method: still skips the Hessian
            sdreport(model, par.fixed = best,
                     ignore.parm.uncertainty = TRUE,
                     getReportCovariance = FALSE)
          })
      }
      fullrep <- summary(SDrep)

      BigSave <- list(
        Report     = Report,
        SDrep      = SDrep,
        map        = RunSpecs$map,
        Data       = Data,
        fullrep    = fullrep,
        parameters = parameters,
        pin        = pout,
        best       = best,
        HasSE      = isTRUE(sdrep),          # FALSE = diagnostic run, SEs not computed
        Gradient   = abs(model$gr_Orig(best))
      )
      save(BigSave, file = "Output/BigSave.lda")

      print("making Output.RL")
      WriteOutput(Report, SDrep, fullrep, parameters, pout,
                  GeneralSpecs, ControlSpecs, TheData,
                  CurrPhase = 0, best = best,
                  grad = abs(model$gr_Orig(best)))
    }
  }
}
#' Report Optimiser Result
#'
#' Prints a summary line for an optimiser run including starting and ending
#' likelihood, convergence status, maximum gradient and the associated
#' parameter name, iteration and evaluation counts.
#'
#' @param mout Output list from \code{\link[stats]{nlminb}}.
#' @param model TMB model object created by \code{\link[TMB]{MakeADFun}}.
#' @param pnames Character vector of active parameter names.
#' @param initBestFn Numeric. Objective value at the start of this optimiser
#'   call.
#' @param label Character. Label prefix for the printed line.
#'
#' @return Called for its side effect (printing to the console). Returns
#'   \code{invisible(NULL)}.
#'
#' @keywords internal
.report_fit <- function(mout, model, pnames, initBestFn, label = "") {
  g   <- tryCatch(model$gr_Orig(mout$par),
                  error = function(e) rep(NA_real_, length(mout$par)))
  bad <- !is.finite(g)
  if (any(bad)) {
    nb <- sum(bad)
    cat(label, "- Likelihood:", round(initBestFn, 6), "to", round(mout$objective, 6),
        "| NON-FINITE gradient for", nb, "par(s):",
        paste0("[", head(pnames[bad], 20), "]", collapse = " "),
        if (nb > 20) paste0("... (+", nb - 20, " more)") else "",
        "| Iter:", mout$iterations,
        "| Eval:", mout$evaluations, "\n")
  } else {
    Grad   <- abs(g)
    top    <- head(pnames[Grad == max(Grad)], 5)
    badpar <- paste0("[", top, "]", collapse = " ")
    cat(label, "- Likelihood:", round(initBestFn, 6), "to", round(mout$objective, 6),
        "| Max grad [par]:", round(max(Grad), 6), badpar,
        "| Iter:", mout$iterations,
        "| Eval:", mout$evaluations, "\n")
  }
}


#' Check for Parameters at Bounds
#'
#' Prints a warning if any estimated parameters are sitting at or near their
#' lower or upper bounds, along with the associated gradient. Parameters at
#' bounds with large gradients indicate the bound is constraining the solution.
#'
#' @param par Numeric vector. Estimated parameter values.
#' @param lower Numeric vector or \code{NULL}. Lower bounds.
#' @param upper Numeric vector or \code{NULL}. Upper bounds.
#' @param pnames Character vector. Parameter names.
#' @param model TMB model object created by \code{\link[TMB]{MakeADFun}}.
#' @param tol Numeric. Tolerance for detecting bound proximity. Default 1e-4.
#'
#' @return Called for its side effect (printing to the console). Returns
#'   \code{invisible(NULL)}.
#'
#' @keywords internal
.check_bounds <- function(par, lower, upper, pnames, model, tol = 1e-4) {
  if (is.null(lower) || is.null(upper)) return(invisible(NULL))

  at_lower <- which(abs(par - lower) < tol)
  at_upper <- which(abs(par - upper) < tol)
  at_bound <- c(at_lower, at_upper)

  if (length(at_bound) > 0) {
    Grad <- abs(model$gr(par))
    cat("\n*** WARNING: Parameters at or near bounds ***\n")
    for (idx in at_bound) {
      side <- ifelse(idx %in% at_lower, "LOWER", "UPPER")
      cat("  ", pnames[idx], "=", round(par[idx], 6),
          " [", side, " bound:", ifelse(side == "LOWER", lower[idx], upper[idx]), "]",
          " |grad| =", round(Grad[idx], 6), "\n")
    }
    cat("  If these have large gradients, use a prior, widen the bound or fix via map.\n\n")
    writeLines(fish)
    cat("\n\n")

  } else {
    cat("\n  No parameters at bounds\n\n")
    writeLines(crab)
    cat("\n\n")
  }
}


## Crab ascii code
crab <- c(
  "    __       __",
  "   / <`     '> \\",
  "  (  / @   @ \\  )",
  "   \\(___\\_/___)/",
  " (\\ `-/     \\-' /)",
  "  \"===\\     /===\"",
  "   .==')___(`==.",
  "  ' .='     `=. '"
)

crabdead <- c(
  "    __       __",
  "   / <`     '> \\",
  "  (  / X   X \\  )",
  "   \\(___\\_/___)/",
  " (\\ `-/     \\-' /)",
  "  \"===\\     /===\"",
  "   .==')___(`==.",
  "  ' .='     `=. '"
)

fish <- c(
  ".    )\\",
  "\\`.-'`  `-xx",
  " )  _   __,~)",
  "/.'  )/",
  "     `"
)
