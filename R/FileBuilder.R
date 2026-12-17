#' Build IMuLT Model Input Files from Excel Template
#'
#' Creates all required input files (.DAT files) for running the IMuLT stock assessment
#' model. Reads model structure and parameters from a ModelStructure.xlsx workbook and
#' generates a complete set of properly formatted input files in a new run directory.
#'
#' @param end_override Optional numeric. Last year of the assessment. If supplied, it
#'   overrides the \code{endseason} value on the Dynamics sheet (e.g. for building
#'   retrospective peels). Default \code{NULL} uses the Dynamics sheet value.
#' @param Suffix Optional character string appended to the run directory name, so that
#'   alternative runs with the same areas, ages and years can sit side by side
#'   (e.g. \code{"_tags"} gives \code{8Area3AgeRun45_25_tags}). Default \code{""} (no suffix).
#'
#' @details
#' The function requires a ModelStructure.xlsx file, located via \code{find_model_file()};
#' the working directory is switched to its folder if needed.
#' This Excel workbook must contain the following sheets:
#' \itemize{
#'   \item Dynamics - Model dynamics and temporal settings
#'   \item Area - Spatial structure and management zones
#'   \item Times - Time step specifications
#'   \item Fleetcode - Fleet definitions
#'   \item Catch - Catch data by year, time step, and fleet
#'   \item CPUE - Catch-per-unit-effort indices
#'   \item LengthFreq - Length frequency data
#'   \item Puerulus - Larval settlement index
#'   \item Growth, lengthweight, maturity, etc. - Biological parameters
#' }
#'
#' If the run directory already exists, its input files are overwritten; the
#' \code{Output} subfolder and its contents are left in place.
#'
#' The function creates the following output files in the run directory:
#' \itemize{
#'   \item STARTER.DAT - File paths and run settings
#'   \item DATA.DAT - Catch, CPUE, length-frequency and puerulus data
#'   \item CONTROL.DAT - Model control parameters and biological specifications
#'   \item GROWTHSPEC.DAT - Growth transition matrices and parameters
#'   \item REPOSPEC.DAT - Maturity, multiple spawning and fecundity specifications
#'   \item MOVESPEC.DAT - Movement/migration specifications
#'   \item TAGSPEC.DAT, TAGPROP.DAT - Tag release/recapture data and reporting-type proportions
#'   \item RECRUITSPEC.DAT - Recruitment specifications and parameters
#'   \item RETAINSPEC.DAT - Retention (high-grading) specifications
#'   \item SELEXSPEC.DAT - Gear selectivity and legal size specifications
#'   \item PROJECTIONS.DAT - Future projection settings
#' }
#'
#' @return The full path of the run directory (invisibly). The directory name follows
#'   the pattern \code{[nAreas]Area[nAges]AgeRun[startYY]_[endYY][Suffix]}.
#'
#' @examples
#' \dontrun{
#' # Build all input files for the years on the Dynamics sheet
#' BuildInputFiles()
#' # -> e.g. "8Area3AgeRun45_25"
#'
#' # Same model with a suffix, for a sensitivity run
#' BuildInputFiles(Suffix = "_tags")
#' # -> "8Area3AgeRun45_25_tags"
#'
#' # Build a run ending in 2020 and keep the path
#' floc <- BuildInputFiles(end_override = 2020)
#' }
#'
#' @seealso
#' See the IMuLT User Guide for ModelStructure.xlsx template format and specifications.
#'
#' @export
BuildInputFiles <- function(Suffix='',end_override = NULL){

  # Ensure the wd is set to the same location as ModelStructure.xls
  MSdir <- gsub('/ModelStructure.xlsx','',find_model_file())
  if(getwd()!=MSdir) { message("Changing working directory back to .../ModelStructure.xls")
    setwd(MSdir)
  }

  suppressPackageStartupMessages({
    library(dplyr, quietly = T)
    library(magrittr, quietly = T)
    library(openxlsx, quietly = T)})

  ## Make function that adjusts sex definations loaded through the excel file.
  adjsex <- function(x,nsex,section='CPUE'){
    if(nsex==1) { xout <- rep(1, length(x)) }
    if(nsex==2) { xout <- ifelse(toupper(x)%in%c('B','C'),0,ifelse(toupper(x)=='F',1,ifelse(toupper(x)=='M',2,x)))  }
    invalid <- unique(setdiff(x, c('B','C','F','M')))
    if(any(!x[!is.na(x)] %in% c('B','C','F','M'))) {
      warning("Unusual sex definition in ",section,":", paste(invalid, collapse=', '), '.\n',
              call. = FALSE)   }
    if(is.numeric(x)){ xout <- x }
    return(as.numeric(xout))
  }

  wb <- load_model_structure()

  #This is the location of the data input files and their associated parameters
  dynamics <- readWorkbook(wb,sheet='Dynamics', startRow = 2)
  reftimestep <- c(1,1)
  if(length(dynamics$value[dynamics$object=='reftimestep'])>0) {
    reftimestep <- as.numeric(strsplit(dynamics$value[dynamics$object=='reftimestep'],',')[[1]])
    dynamics <- dynamics[dynamics$object!='reftimestep', ]
  }
  if(!(dynamics$value[dynamics$object=='estimateVariance']==0|dynamics$value[dynamics$object=='estimateVariance']=='')){
    Varspos <- as.numeric(strsplit(dynamics$value[dynamics$object=='estimateVariance'], ",")[[1]])
    dynamics <- dynamics[dynamics$object!='estimateVariance', ]
    dynamics$value <- as.numeric(dynamics$value)
  }
  dynamics$value <- as.numeric(dynamics$value)
  startseason <- as.numeric(dynamics$value[dynamics$object=='startseason'])
  endseason <- as.numeric(dynamics$value[dynamics$object=='endseason'])
  if (!is.null(end_override)) endseason <- end_override
  projectseason <- as.numeric(dynamics$value[dynamics$object=='projectedseason'])
  projectcatch <- as.numeric(dynamics$value[dynamics$object=='projectedcatch'])
  burnin <- as.numeric(dynamics$value[dynamics$object=='burnin'])
  ages <- as.numeric(dynamics$value[dynamics$object=='ages'])
  sexs <- 0:(as.numeric(dynamics$value[dynamics$object=='sexs'])-1)
  nsex <- length(sexs)
  areas <- readWorkbook(wb,sheet='Area', startRow = 2)
  times <- readWorkbook(wb,sheet='Times', startRow = 2)
  fleets <- readWorkbook(wb,sheet='Fleetcode', startRow = 2)
  effic <- readWorkbook(wb,sheet='EfficiencyCreep', startRow = 2)
  migrate <- readWorkbook(wb,sheet='Migrate', startRow = 2) %>% filter(!is.na(Season), !is.na(Age))   # ignore stray notes below the table
  zones <- length(unique(areas$ManageZone))
  area <- areas %>% group_by(ManageZone) %>% reframe(newarea=unique(AreaCode))
  (zoneareas <- split(area$newarea, area$ManageZone))
  lens <- seq(dynamics$value[dynamics$object=='lblwr'],dynamics$value[dynamics$object=='lbupr'],dynamics$value[dynamics$object=='lbgap'])+1

  ## Create a new folder for the model if one does not exist
  files <- list.files(pattern = 'AgeRun')
  if(Suffix!='') Suffix <- paste0("_",Suffix)
  (nfile <- paste(length(unique(area$newarea)),'Area',ages,'AgeRun',substr(startseason,3,4),"_",substr(endseason,3,4),Suffix,sep=''))
  if(!(nfile%in%files)) {
    dir.create(paste(nfile,sep='')) ;  dir.create(paste(nfile,"/Output",sep=''))
  }
  (fls <- nfile)
  floc <- paste(getwd(),fls,sep='/')  # location of data files
  print(paste("Making new directory:: ", floc))
  print("#################################################################################################")

  #### Starter Filer ####
  ## Make Starter file
  print("Building Starter File")

  tmp <- list()
  tmp <- c(tmp, "DATA.DAT                              # General specifications file \n")
  tmp <- c(tmp, "CONTROL.DAT                              # Control file\n")
  tmp <- c(tmp, "SELEXSPEC.DAT                        # Specifications for selectivity \n")
  tmp <- c(tmp, "RETAINSPEC.DAT                       # Specifications for retention \n")
  tmp <- c(tmp, "RECRUITSPEC.DAT                      # Specifications for recruitment \n")
  tmp <- c(tmp, "REPOSPEC.DAT                         # Specifications for maturity \n")
  tmp <- c(tmp, "GROWTHSPEC.DAT                       # Specifications for growth \n")
  tmp <- c(tmp, "MOVESPEC.DAT                         # Specifications in movement \n")
  tmp <- c(tmp, "TAGSPEC.DAT                          # Specifications for tags \n")
  tmp <- c(tmp, "TAGPROP.DAT                          # Proportions \n")
  tmp <- c(tmp, "PROJECTIONS.DAT                      # Projections file \n\n\n")
  tmp <- c(tmp, "1                                    # Stop after this phase \n")

  write.table(tmp, paste(floc,'/STARTER.DAT',sep=''), sep="", row.names = F, col.names = F, quote=F)


  #### Data File ####
  print("Building Data File")

  lens <- seq(dynamics$value[dynamics$object=='lblwr'],dynamics$value[dynamics$object=='lbupr'],dynamics$value[dynamics$object=='lbgap'])
  lensPlus1 <- c(lens, (lens[2]-lens[1])+tail(lens,1))

  ## Make data input of new RL model
  tmp <- list()
  tmp <- c(tmp, "# Data Set", "\n", "# First year of the assessment")

  #get latest catch and effort data
  dat <- readWorkbook(wb,sheet='Catch', startRow = 2)
  dat %<>% filter(year%in%startseason:endseason) %>% arrange(year,step,fleet) ## ensure matches the model structure
  tmp <- c(tmp,"\n", startseason, "\n# Last year of the assessment\n", endseason,"\n# Maximum projection years\n", projectseason)

  bin <- areas %>% group_by(AreaCode) %>% summarise(av=floor(mean(burn_in)))

  tmp <- c(tmp, "\n# Burn-in whole model\n", burnin,
           "\n# Burn-in for F by area\n", paste(bin$av,collapse=' '),
           "\n# Time steps per year\n", max(times$tstep),
           "\n# Number of areas of data included in the file\n", max(areas$AreaCode ),
           "\n# Number of sexes\n",length(unique(sexs)),
           "\n# Number of ages\n", ages,
           "\n# Number of fleets\n",max(fleets$fleet))

  ## Lower Length bins
  femaleLB <- maleLB <- lensPlus1
  if(max(sexs)==1) tmp <- c(tmp, "\n# Number of size-classes (females then males)\n", length(lensPlus1)-1, " ", length(lensPlus1)-1)
  if(max(sexs)==0) tmp <- c(tmp, "\n# Number of size-classes (one sex)\n", length(lensPlus1)-1)

  # Timesteps
  tstmp <- times %>% group_by(tstep) %>% mutate(prop=length(month)/nrow(times)) %>% summarise(prop=mean(prop))
  tmp <- c(tmp, "\n# The Time steps\n# \n", paste(round(tstmp$prop,5), collapse = "\t"))

  tmp <- c(tmp, "\n# Loop counter for initial conditions\n", 10,"\n# Years over which to tune (one per area)\n", paste(areas$tune_years,collapse=" "))

  # Length Bins cont.
  if(max(sexs)==0) tmp <- c(tmp, "\n# Lower Length Bins (one more than number of size-classes)\n", paste(lensPlus1, collapse = "\t"))
  if(max(sexs)==1) tmp <- c(tmp, "\n# Lower Length Bins (one more than number of size-classes)\n", paste(lensPlus1, collapse = "\t"), "\n", paste(lensPlus1, collapse = "\t"))

  ## Catch data
  tmp <- c(tmp, "\n# Catch data (kg) - Number of observations\n", nrow(dat), "\n#Year\tstep\tfleet\tcatch\n")

  for(i in 1:nrow(dat)){tmp <- c(tmp, paste(dat[i,], collapse = "\t"),"\n")}

  ##  Catch Rate Indices / CPUE - ensure that a cutfof does not leave just one obs!
  min_cpue_obs <- 3
  catch_cells  <- dat %>% filter(catch > 0) %>% distinct(year, step, fleet)
  Udat <- readWorkbook(wb, sheet = 'CPUE', startRow = 2) %>%
    mutate(Year = as.numeric(as.character(Year))) %>%
    filter(Year %in% startseason:endseason) %>%
    filter(!(Fleet %in% catch_cells$fleet) |
             paste(Year, Step, Fleet) %in% paste(catch_cells$year, catch_cells$step, catch_cells$fleet)) %>%
    group_by(CpueInd) %>% filter(n_distinct(Year) >= min_cpue_obs) %>% ungroup() %>%
    mutate(CpueInd = dplyr::dense_rank(as.numeric(as.character(CpueInd))) - 1) %>%
    arrange(CpueInd)
  tmpUdat <- Udat %>% group_by(CpueInd) %>% summarise(numwei=median(Metric))

  ## Fixed sigma by index (optional 'Fixsigma' column; blank/NA/missing = 0 = estimate)
  if ("Fixsigma" %in% names(Udat)) {
    fixsig <- Udat %>% mutate(Fixsigma = suppressWarnings(as.numeric(Fixsigma)), Fixsigma = ifelse(is.na(Fixsigma), 0, Fixsigma)) %>%
      group_by(CpueInd) %>% summarise(nval = length(unique(Fixsigma)), Fixsigma = first(Fixsigma), .groups = "drop")
    if (any(fixsig$nval > 1)) stop("CPUE sheet: 'Fixsigma' must be a single value per index; indices with multiple values: ",
                                   paste(fixsig$CpueInd[fixsig$nval > 1], collapse = ", "), call. = FALSE)
    if (any(fixsig$Fixsigma < 0)) stop("CPUE sheet: 'Fixsigma' values must be >= 0 (0 = estimate).", call. = FALSE)
    FixedSigmaCpue <- fixsig$Fixsigma
  } else {
    FixedSigmaCpue <- rep(0, length(unique(Udat$CpueInd)))
  }

  ## Shared sigma by index (optional 'SigmaGroup' column; indices with the same non-blank SigmaGroup share one sigma,
  ## e.g. the female and male series of a survey. Blank/NA/missing = the index has its own sigma.)
  if ("SigmaGroup" %in% names(Udat)) {
    sgrp <- Udat %>% mutate(SigmaGroup = trimws(as.character(SigmaGroup)), SigmaGroup = ifelse(is.na(SigmaGroup) | SigmaGroup %in% c("", "NA"), NA, SigmaGroup)) %>%
      group_by(CpueInd) %>% summarise(nval = n_distinct(SigmaGroup), SigmaGroup = first(SigmaGroup), .groups = "drop") %>% arrange(CpueInd)
    if (any(sgrp$nval > 1)) stop("CPUE sheet: 'SigmaGroup' must be a single value per index; indices with multiple values: ",
                                 paste(sgrp$CpueInd[sgrp$nval > 1], collapse = ", "), call. = FALSE)
    skey <- ifelse(is.na(sgrp$SigmaGroup), paste0("own_", sgrp$CpueInd), paste0("grp_", sgrp$SigmaGroup))
    SigmaTreat <- match(skey, unique(skey)) - 1
    ## Shared-sigma indices must agree on Fixsigma
    badfix <- tapply(FixedSigmaCpue, SigmaTreat, function(v) length(unique(v)) > 1)
    if (any(badfix)) stop("CPUE sheet: indices sharing a 'SigmaGroup' must have the same 'Fixsigma'.", call. = FALSE)
  } else {
    SigmaTreat <- seq_along(unique(Udat$CpueInd)) - 1
  }

  Udat %<>% mutate(Sex=adjsex(Sex,nsex,section='CPUE')) %>% dplyr::select(-Metric, -any_of(c("Fixsigma", "SigmaGroup")))
  SigmaCpueCeiling <- EstimateCpueSigmaCeiling(Udat)
  ## Make cpuenumbers unique for every sex, fleet, unique index
  Udat %<>% mutate(CpueInd=CpueInd-min(CpueInd))
  cpuenumbers <- as.numeric(do.call('rbind',strsplit(unique(paste(Udat$CpueInd, Udat$Fleet, Udat$Sex, Udat$Step))," "))[,1])

  ## Comm=1-16, IBSSa2=17, IBSSa4=18, IBSSa5=19, IBSSa6=20, IBSSa8=21, ISSa1=5, ISSa3=6, ISSa5=7, ISSa7=8
  tmp <- c(tmp, "\n# Index data \n#Number of cpue datasets\n", length(cpuenumbers))
  tmp <- c(tmp, "\n# Type of index (1=weight;2=numbers)\n", paste(tmpUdat$numwei, collapse=" "))
  tmp <- c(tmp, "\n# Treatment of sigma (unique value represents a unique SS for the series)\n", paste(SigmaTreat, collapse=" "))  ## shared via SigmaGroup
  tmp <- c(tmp, "\n# Fixed sigma by series (0 = estimate)\n", paste(FixedSigmaCpue, collapse=" "))
  tmp <- c(tmp, "\n# Treatment of q (a value represents a unique q for that series)\n", paste(cpuenumbers, collapse=" "))
  tmp <- c(tmp, "\n# Environmental Index (value points to index, 0 = no index)\n", paste(rep(0,100)[1:length(cpuenumbers)], collapse=" "))
  ## Efficiency creep
  tmp1 <- Udat %>% group_by(CpueInd) %>% summarise(mn=mean(Fleet))
  effcreep <- fleets$effic.creep[match(tmp1$mn,fleets$fleet)]
  tmp <- c(tmp, "\n# Efficiency creep (value points to index, 0 = no index)\n", paste(effcreep, collapse=" "))
  tmp <- c(tmp, "\n# Efficiency creep year lag (each par compounds for this many years until next par starts\n", paste(effic$temporal.cover, collapse=" "))
  tmp <- c(tmp, "\n# Minimum sigma\n", 0.05)
  tmp <- c(tmp, "\n# Maximum sigma\n", round(SigmaCpueCeiling, 3))

  #Size of cpue data
  tmp <- c(tmp,"\n# The cpue data\n", nrow(Udat))

  #CpueInd	#Fleet	#Sex	#Year	#Step	#Index	#CV
  tmp <- c(tmp, "\n#CpueInd Fleet\tSex\tYear\tStep\tIndex\tCV\n")
  for(i in 1:nrow(Udat)){ tmp <- c(tmp, paste(Udat[i,], collapse = "\t"),"\n")}

  tmp <- c(tmp,"\n# Numbers data \n# Number of catch data sets\n",0)
  tmp <- c(tmp,"\n# Treatment of catch in numbers series\n#", 0, "\n# Minimum sigma\n",0.05)

  ## Build the numbers data
  tmp <- c(tmp,'\n# The numbers data\n',0)
  tmp <- c(tmp,'\n#Group  Fleet  Year  Step  Catch  CV\n')

  ## Get the length data
  len <- readWorkbook(wb,sheet='LengthFreq', startRow = 2) %>% filter(Season%in%startseason:endseason)
  len %<>% mutate(Sex=adjsex(Sex, nsex,section='Length Freq.'))
  if(min(len$Sex) == 0) { len %<>% mutate(Sex = Sex + 1) }
  tmp <- c(tmp,"\n# Length compostion\n", nrow(len), '\n#Fleet\tSex\tSEASON\ttstep\tInd\t',paste(lensPlus1, collapse = "\t"),'\n')
  for(i in 1:nrow(len)){ tmp <- c(tmp, paste(len[i,], collapse = "\t"),"\n")}

  #Puerulus index
  tmp <- c(tmp,"\n# Larval index (puerulus)\n# Likelihood for larval (puerulus) data (0=lognormal, else normal\n",0)
  puer <- readWorkbook(wb,sheet='Puerulus',startRow = 2)
  if(length(puer$larval_delay)>0) {larval_delay <- as.numeric(puer$larval_delay[1])}else{larval_delay <- 3}
  tmp <- c(tmp,"\n# Delay from puerulus to entering the model (years)\n",larval_delay)
  puer <- readWorkbook(wb,sheet='Puerulus',startRow = 2)  %>%  mutate(area=area,mn=round(mn,1), sd=round(cv*mn,2))  %>% dplyr::select(area,season, mn, sd) %>% filter(season %in% startseason:endseason, area %in% areas$AreaCode)
  if(dim(puer)[1]==0) { tmp <- c(tmp,"\n# Number of data points (puerulus samples)\n",'0\n# Area\tYear\tIndex\tSD\n') } else {
    tmp <- c(tmp,"\n# Number of data points (puerulus samples)\n",nrow(puer),'\n# Area\tYear\tIndex\tSD\n')
    for(i in 1:nrow(puer)){ tmp <- c(tmp, paste(puer[i,], collapse = "\t"),"\n")} }

  tmp <- c(tmp,"\n# Environmental Data - ln(Efficiency creep)\n# Number of environmental series (commercial efficiency creep for each area)\n",0)

  tmp <- c(tmp, "\n# Final check\n123456")

  write.table(tmp, paste(floc,'/DATA.DAT',sep=''), sep="", row.names = F, col.names = F, quote=F)

  #### Control File ####
  print("Building Control File")

  tmp <- list()
  tmp <- c(tmp, "# Fishery\n\n# weight-at-length (W=aL^b) (kg) \n")
  biol <- readWorkbook(wb,sheet='Biologicals', startRow = 2) %>% filter(Type==4)
  female.wat <- round(biol$par_a[biol$Sex=='F']*lens^biol$par_b[biol$Sex=='F'] ,3)
  male.wat <- round(biol$par_a[biol$Sex=='M']*lens^biol$par_b[biol$Sex=='M'] ,3)
  if(length(female.wat)>0 & length(male.wat)>0){ tmp <- c(tmp, paste(male.wat,collapse = "\t"),"\n", paste(female.wat,collapse = "\t"),"\n") }
  if(length(female.wat)==0 & length(male.wat)>0){ tmp <- c(tmp, paste(male.wat,collapse = "\t"),"\n") }
  if(length(female.wat)>0 & length(male.wat)==0){ tmp <- c(tmp, paste(female.wat,collapse = "\t"),"\n") }

  if(max(times$tstep)==1){
    tmp <- c(tmp, "\n# Egg time step (This is when to determine egg production)\n",0,'\n')
    tmp <- c(tmp, "\n# Biomass time step (This is when to determine Biomass)\n",0,'\n')
    } else {
    tmp <- c(tmp, "\n# Egg time step (This is when to determine egg production)\n",reftimestep[2]-1,'\n')
    tmp <- c(tmp, "\n# Biomass time step (This is when to determine Biomass)\n",reftimestep[1]-1,'\n')
    }

  tmp <- c(tmp, "\n# Biomass target, threshold, limit (one per area)\n")

  bio <- readWorkbook(wb,sheet='Area', startRow = 2) %>% dplyr::select(starts_with('biomass'))
  for(i in 1:nrow(bio)){ tmp <- c(tmp, paste(bio[i,], collapse = "\t"),"\n")}

  tmp <- c(tmp, "\n# Fleet specification\n# Fleet Area Name\n\t")
  fleetcode2 <- fleets %>% group_by(fleet) %>% summarise(area=unique(newarea), group=description) %>% mutate(fleet=fleet-min(fleet), area=area-min(area))
  for(i in 1:nrow(fleetcode2)){ tmp <- c(tmp, paste(fleetcode2[i,c('fleet','area','group')], collapse = "\t"),"\n\t")}
  #as.data.frame(fleetcode2)
  morphQ <- if ("morphQ" %in% names(fleets)) {
    fleets %>% group_by(fleet) %>% summarise(m = first(morphQ), .groups = "drop") %>% arrange(fleet) %>% pull(m)
  } else rep(1, max(fleets$fleet))
  tmp <- c(tmp, "\n# Morph catchability applied to data predictions by fleet (1=yes, 0=no)\n", paste(morphQ, collapse = " "), "\n")
  tmp <- c(tmp, "\n# Number of Zones\n", zones, "\n# Areas in each Zone\n", paste(as.numeric(sapply(zoneareas, length)), collapse = " "),'\n')
  tmp <- c(tmp, "\n# The Zones\n")
  for(z in 1:length(zoneareas)){
    tmp <- c(tmp, paste(zoneareas[[z]]-1, collapse = " "),'\n')}

  tmp <- c(tmp, "\n# Discard mortality\n#Age\tFleet\ttstep\t",paste(startseason:endseason,collapse = "\t"),'\n')
  dat <- expand.grid(age=(1:ages)-1, fleet=sort(unique(fleets$fleet))-1, step=sort(unique(times$tstep))-1)
  dat %<>% arrange(age,fleet,step)

  # Get discard mortality rate
  gauge <- readWorkbook(wb,sheet='Retention', startRow = 2) %>%  dplyr::select(StartSeason,EndSeason,Fleet,Age,DiscardMortality) %>% mutate(StartSeason=ifelse(StartSeason=='X', startseason, StartSeason),EndSeason=ifelse(EndSeason=='X', endseason, EndSeason), Age=ifelse(Age=='X',paste(ages,collapse=','),Age), primary=1)
  gauge %<>% tidyr::separate_rows(Fleet, sep = ",", convert = TRUE) %>% tidyr::separate_rows(Age, sep = ",", convert = TRUE)
  gauge2 <- gauge %>% filter(Fleet=='X')
  if(nrow(gauge2)>0){
    gauge %<>% filter(Fleet!='X')
    gauge2 %<>% mutate(Fleet=ifelse(Fleet=='X', paste(fleets$fleet,collapse=','), Fleet), primary=2)
    gauge <- rbind(gauge, gauge2)
  }
  gauge %<>% tidyr::separate_rows(Fleet, sep = ",", convert = TRUE)
  gauge %<>% group_by(across(all_of(c("StartSeason", "EndSeason", "Fleet", "Age")))) %>%
    filter(n() == 1 | primary == 1) %>% ungroup() %>% dplyr::select(-primary)

  dat2 <- matrix(gauge$DiscardMortality[1], nrow=nrow(dat), ncol=length(startseason:endseason))
  for(r in seq_len(nrow(gauge))){
    dat2[dat$age==(as.numeric(gauge$Age[r])-1) & dat$fleet==(as.numeric(gauge$Fleet[r])-1),  (startseason:endseason)%in%(gauge$StartSeason[r]:gauge$EndSeason[r])] <- gauge$DiscardMortality[r]
  }
  dat <- cbind(dat,dat2)
  for(i in 1:nrow(dat)){ tmp <- c(tmp, paste(dat[i,], collapse = "\t"),"\n")}

  tmp <- c(tmp, "\n# Recruitment_deviations\n",startseason, "\t\t\t# First year with estimated recruitment deviations\n")
  tmp <- c(tmp, "#", endseason+projectseason-1, "\t\t\t# last year with estimated recruitment deviations\n")
  rec <- readWorkbook(wb,sheet='Recruitment', startRow = 2)
  tmp <- c(tmp, rec$Phase[1], "\t\t\t# Phase for recruitment deviations\n")

  tmp <- c(tmp, "\n# Spatial_deviations_in_recruitment\n",startseason, "\t\t\t# First year with estimates spatial recruitment deviations\n")
  tmp <- c(tmp, "#", endseason+projectseason-1, "\t\t\t# Last year with estimates spatial recruitment deviations\n")
  tmp <- c(tmp, rec$Phase[2], "\t\t\t# Phase for spatial recruitment deviations\n\n")

  tmp <- c(tmp, "# Prespecify_rec_devs :  dev # Year\n",1,"\t\t\t# 1 = rec_devs are to be pre-specified\n")
  dat <- data.frame(rec_dev=0, year=(startseason-max(areas$burn_in)):(endseason+projectseason+5))
  for(i in 1:nrow(dat)){ tmp <- c(tmp, dat[i,1],"\t#\t", dat[i,2],"\n")}

  tmp <- c(tmp, "\n# Prespecify_spatial_rec_devs : dev # Year Area\n",1,"\t\t\t# 1 = Spatial_rec_devs are to be pre-specified\n")
  dat <- data.frame(Spatial_rec_dev=0, expand.grid(year=(startseason-burnin):(endseason+projectseason+5),area=(2:length(unique(area$newarea)))))
  for(i in 1:nrow(dat)){ tmp <- c(tmp, dat[i,1],"\t#\t", dat[i,2],"\t", dat[i,3],"\n")}

  wei <- readWorkbook(wb,sheet='Weights', startRow = 2)
  wei %<>% mutate(sex=adjsex(sex, nsex,section='Weights')-1,)
  tmp <- c(tmp, "\n# Weights on the data (simple)\n")
  tmp <- c(tmp, wei$value[wei$form=='global' & wei$type=='cpue'], "\t\t# Weight on CPUE data\n")
  tmp <- c(tmp, wei$value[wei$form=='global' & wei$type=='numbers'], "\t\t# Weight on catch-numbers data\n")
  tmp <- c(tmp, wei$value[wei$form=='global' & wei$type=='length'], "\t\t# Weight on Length-frequency data\n")
  tmp <- c(tmp, wei$value[wei$form=='global' & wei$type=='larvae'], "\t\t# Weight on larval data\n")
  tmp <- c(tmp, wei$value[wei$form=='global' & wei$type%in%c('tag1','tag_growth')], "\t\t# Weight on Tag data for growth\n")
  tmp <- c(tmp, wei$value[wei$form=='global' & wei$type%in%c('tag2','tag_move')], "\t\t# Weight on Tag data for movement\n")

  wei %<>% filter(form=='individual')  ## These are pre specified in the doc.  also need to get printout if this exists
  ## Sex column: F = female, M = male, C / blank / -1 = both (all written 0-based / -1 as the model expects).
  ## Numeric 0/1 are passed through unchanged (0-based) as before.
  wsex <- function(x) {
    x <- trimws(toupper(as.character(x)))
    out <- suppressWarnings(as.numeric(x))
    out[x %in% c("F", "FEMALE")] <- 0
    out[x %in% c("M", "MALE")]   <- 1
    out[x %in% c("C", "B", "BOTH", "") | is.na(x)] <- -1
    if (any(is.na(out))) stop("Weights sheet: unrecognised sex value(s): ",
                              paste(unique(x[is.na(out)]), collapse = ", "))
    out
  }
  wei %<>% mutate(type2=case_when(type=='cpue'~1,type=='numbers'~2,type=='length'~3,type=='larvae'~4), codeout = '#', id2 = paste(id,type),
                  tstep = ifelse(is.na(suppressWarnings(as.numeric(tstep))), -1, as.numeric(tstep)),
                  sex = wsex(sex)) %>%
    dplyr::select(type2, fleet, tstep, sex, value, codeout, id2) %>% mutate(fleet=fleet-1)
  ## Add a line for every LF by sex and fleet for francis weightings later (default 1)
  lenw <- len %>% group_by(Fleet,Sex) %>% summarise(num=sum(Samp),.groups = "drop_last") %>% mutate(type2=3, fleet=Fleet-1, tstep=-1, sex=Sex-1, value=1, codeout='#')
  lenw$fleettype <- fleets$group[match(lenw$Fleet, fleets$fleet)]
  lenw %<>% mutate(id2=paste(fleettype , Fleet, 'ifreq')) %>% ungroup() %>% dplyr::select(type2,fleet,tstep,sex,value,codeout,id2)
  ## Look for Length tuning file (overrides the default 1s)
  if(max("Length_freq_tunings.csv" %in%list.files(path = paste0(floc,'/Output')))==1){
    tun <- read.csv(paste0(floc,'/Output/Length_freq_tunings.csv'))
    k <- match(paste(lenw$fleet, lenw$sex), paste(tun$fleet-1, tun$sex-1))
    lenw$value[!is.na(k)] <- tun$scale[k[!is.na(k)]]
    lenw$id2[!is.na(k)]   <- paste(lenw$id2[!is.na(k)], '(tuning file)')
  }
  ## Individual length rows in the Weights sheet override both (sex C/-1 = both sexes of that fleet)
  wlen <- wei %>% filter(type2==3)
  if (nrow(wlen) > 0) {
    used <- rep(FALSE, nrow(wlen))
    for (i in seq_len(nrow(wlen))) {
      hit <- lenw$fleet == wlen$fleet[i] & (wlen$sex[i] == -1 | lenw$sex == wlen$sex[i])
      if (any(hit)) {
        lenw$value[hit] <- wlen$value[i]
        lenw$id2[hit]   <- paste(lenw$id2[hit], '(Weights sheet)')
        used[i] <- TRUE
      }
    }
    if (any(!used))
      warning("Weights sheet: length weight(s) for fleet/sex with no length data ignored: ",
              paste0("fleet ", wlen$fleet[!used]+1, " sex ", wlen$sex[!used], collapse = "; "))
  }
  wei %<>% filter(type2!=3)
  wei <- rbind(wei,lenw)

  tmp <- c(tmp, "\n# Weights by fleet (Type: 1=cpue,2=numbers,3=length;4=larvae;) - Can tweak by Fleet and index.  See values to -1 for them to encompass all options.  e.g. time-step set to -1 covers all timesteps. our fleets\n# Type\tFleet\tTime-step\tsex\n")
  tmp <- c(tmp, nrow(wei), "\t# set to number of individual weights defined below - 0 would define no individual weights\n")
  if(nrow(wei)>0) for(i in 1:nrow(wei)){ tmp <- c(tmp,paste(paste(wei[i,],collapse = "\t")),"\n")}

  tmp <- c(tmp, "\n# Basic parameters (lower, upper, estimate, phase, link, prior(0=no, 1=normal, 2=gamma, 3=lognormal), prior.mean, prior.sd) - (link will use same par for multiple areas)\n")

  mainpar <- readWorkbook(wb, sheet = 'MainParameters', startRow = 2)
  nareas  <- length(unique(area$newarea))
  hasDD   <- any(grepl("Density", mainpar$name, ignore.case = TRUE))
  NumMPars <- 5 + nareas + ages + hasDD

  n_need <- NumMPars
  vals   <- nrow(mainpar)
  if (vals < n_need){ stop("Not enough parameters have been provided in the MainParameters tab ","(", vals, " supplied, ", n_need, " required).", call. = FALSE)}

  Mpar1 <- mainpar %>% filter(name=='MeanRecruitment') %>% dplyr::select(-name)
  tmp <- c(tmp, paste(Mpar1,collapse = "\t"), "\n")
  Mpar2 <- mainpar[2:(1+length(unique(area$newarea))),] %>% dplyr::select(-name)
  for(i in 1:nrow(Mpar2)) {tmp <- c(tmp, paste(Mpar2[i,],collapse="\t"),"\n")}
  off <- 2+length(unique(area$newarea))
  Mpar3 <- mainpar[off:(off+ages-1),] %>% dplyr::select(-name)
  for(i in 1:nrow(Mpar3)){ tmp <- c(tmp, paste(Mpar3[i,],collapse="\t"),"\n") }
  ## If an old version and density dependent M does not exist add it.
  if (hasDD) {
    Mpar3a <- mainpar %>% filter(grepl('Density', name, ignore.case = TRUE)) %>% dplyr::select(-name)
    if (nrow(Mpar3a) > 1) stop("More than one Density row in MainParameters.", call. = FALSE)
    if (as.numeric(Mpar3a$estimate) != 0 && as.numeric(Mpar3a$phase) < 0)
      message("Note: DensityM fixed at ", Mpar3a$estimate, " - density-dependent M is ON (0 = off).") } else { Mpar3a <- "-1\t3\t0\t-1\t0\t0\t0\t0.5\t#\tPower for Density Dependent M (0 = off)"  }
  tmp <- c(tmp, paste(Mpar3a, collapse = "\t"), "\n")
  Mpar4 <- mainpar %>% filter(grepl('Morph1M', name, ignore.case=T)) %>% dplyr::select(-name)
  tmp <- c(tmp, paste(Mpar4,collapse="\t"), "\n")
  Mpar5 <- mainpar %>% filter(grepl('Morph0Q', name, ignore.case=T)) %>% dplyr::select(-name)
  tmp <- c(tmp, paste(Mpar5,collapse="\t"), "\n")
  Mpar6 <- mainpar %>% filter(name == 'SigmaR')    %>% dplyr::select(-name)
  tmp <- c(tmp, paste(Mpar6,collapse="\t"), "\n")
  Mpar7 <- mainpar %>% filter(name == 'SigmaSpat') %>% dplyr::select(-name)
  tmp <- c(tmp, paste(Mpar7,collapse="\t"), "\n")

  ## Check to see is TemporalM exists
  TempM <-mainpar[mainpar$name=="TemporalM",]
  if(nrow(TempM)>0){
    tmp <- c(tmp, "\n# TemporalM\n")
    for(i in 1:nrow(TempM)){
      dum <- TempM[i,]
      dumage <- expand_string_vector(strsplit(dum$comment, ' ')[[1]][1])
      dumarea <- expand_string_vector(strsplit(dum$comment, ' ')[[1]][2])
      dumyear <- expand_string_vector(strsplit(dum$comment, ' ')[[1]][3])
      dumyeardf <- collapse_sequences(dumyear)
      g <- expand.grid(yr = seq_len(nrow(dumyeardf)), age = dumage, area = dumarea)
      dumdat <- data.frame(StartSeason = dumyeardf$start[g$yr], EndSeason = dumyeardf$end[g$yr],
                           age = g$age, area = g$area)
      dumdat2 <- matrix(TempM[i,2:ncol(TempM)], nrow=nrow(dumdat), ncol=10, byrow = T)
      if(i==1) POSIT <- 1
      if(i>1)  POSIT <- nrow(dumdatout)+1
      if (nrow(dumdat2) > 1) {
        dumdat2[2:nrow(dumdat2),4] <- abs(as.numeric(dumdat2[2:nrow(dumdat2),4]))*-1
        dumdat2[2:nrow(dumdat2),5] <- POSIT
        dumdat2[2:nrow(dumdat2),6] <- 0
      }
      dumdat <- cbind(dumdat,dumdat2)
      if(i==1) { dumdatout <- dumdat } else { dumdatout <- rbind(dumdatout,dumdat) }
    }
    #Reduce into
    tmp <- c(tmp, nrow(dumdatout), "\n# StartSeason, EndSeason, Age, Area, lower, upper, estimate, phase, link, prior(0=no, 1=normal, 2=gamma, 3=lognormal), prior.mean, prior.sd) - (link will use same par for multiple areas)\n")

    for(j in 1:nrow(dumdatout)){
      tmp <- c(tmp,paste(paste(unlist(dumdatout[j,]),collapse = " ")),"\n")
      }}

  tmp <- c(tmp, "\n# Q parameters\n")
  Qpar1 <- 1
  nqs <- length(unique(fleets$fleet[fleets$group=='comm']))*length(unique(times$tstep))
  for(i in 1:nqs){ tmp <- c(tmp, paste(c(-100,100,Qpar1,-1),collapse="\t"), "\t\t\t# Multiplier for Environmental index - Keep to 1\n")}

  tmp <- c(tmp, "\n# Efficiency parameters (lower, upper, estimate, phase, link, useprior, prior, priorsd) \n")
  ecpar1 <- effic[,c('lower','upper','est','Phase','Link','useprior','prior','priorsd')] %>%  dplyr::select(lower,upper,est,Phase,Link,useprior,prior,priorsd)
  nECvec <- max(fleets$effic.creep)

  ## Test number of parameters supplied is correct
  n_need <- nECvec
  vals   <- nrow(ecpar1)
  if (vals < n_need){ stop("Not enough parameters have been provided in the Efficiency tab ","(", vals, " supplied, ", n_need, " required).", call. = FALSE)}

  nyrs   <- endseason - startseason + 1
  nECpar <- ceiling((nyrs - 1) / effic$temporal.cover[1:nECvec])   # creep applies to transitions, not years
  ## 'est' may be one value (used for every parameter of that pointer) or a comma-separated list with one
  ## starting value per parameter (oldest first), e.g. to start from a previous run's estimates.
  ecest <- lapply(1:nECvec, function(nv) {
    v <- as.numeric(strsplit(trimws(as.character(effic$est[nv])), "[,; ]+")[[1]])
    if (length(v) == 1) v <- rep(v, nECpar[nv])
    if (length(v) != nECpar[nv] || any(is.na(v)))
      stop("EfficiencyCreep sheet: pointer ", effic$pointer[nv], " 'est' has ", length(v), " value(s); needs 1 or ", nECpar[nv], ".", call. = FALSE)
    v })
  tmp <- c(tmp, sum(nECpar),"\t# Number of Efficiency parameters \n")
  for(nv in 1:nECvec){
    for(np in 1:nECpar[nv]){
      erow <- ecpar1[nv,]; erow$est <- ecest[[nv]][np]
      tmp <- c(tmp, paste(erow,collapse="\t"), paste("\t\t\t# Efficiency creep par - Pointer", effic$pointer[nv]," One par every",effic$temporal.cover[nv],"years.\n")   )}}

  tmp <- c(tmp, "\n# variance specification parameters (1=Egg Production; 2=Egg Production x area;3=Recruitment x area; 4=Legal Biomass x area;5=Harvest Rate;6=Catch rates;7=Fishing efficiency;8=Unspecified;9=Unspecified;10=Unspecified)\n")
  tmp <- c(tmp, "# Number of variance specifications\n",10)

  Vars <- rep(0, 10)
  if(exists('Varspos')){
    Vars[Varspos] <- 1     }
  tmp <- c(tmp, "\n# variance components\n",paste(Vars,collapse = '\t'),"\n")

  tmp <- c(tmp, "\n1 # use the pin file for specifying parameters (ADMB)")
  tmp <- c(tmp, "\n1 # last function call (ADMB)\n")

  tmp <- c(tmp, "\n# Final check\n123456")

  write.table(tmp, paste(floc,'/CONTROL.DAT',sep=''), sep="", row.names = F, col.names = F, quote=F)

  #### Growth file ####
  print("Building Growth File")
  graw <- readWorkbook(wb, sheet = 'Growth', startRow = 2)
  IsGPars  <- any(!is.na(graw$est))
  seasons  <- startseason:endseason
  lbgap    <- as.numeric(dynamics$value[dynamics$object == 'lbgap'])
  parorder <- c("AveGrowth","Inflection","Slope1","Slope2","LsigGrow","Pmoultinf","Pmoultslp")

  ## Helper: one tab/space-separated line per row
  tabrows <- function(df, sep = "\t", lead = "") {
    df <- as.data.frame(df)
    paste0(lead, do.call(paste, c(unname(as.list(df)), sep = sep)), "\n")
  }

  ## 1. Growth specification rows, one per matrix x area
  gsp <- graw %>% filter(!is.na(startseason)) %>%
    dplyr::select(startseason, endseason, sex, area, tstep, grow, matrix)
  if (any(is.na(gsp$matrix) | gsp$matrix == "")) stop("Every growth specification row needs a matrix label.", call. = FALSE)

  ## Pattern order: when growth parameters are given, follow the order of the
  ## parameter rows on the sheet, so GROWTHSPEC.DAT, the .par file and the
  ## Excel sheet all list the parameters in the same order. Otherwise use the
  ## order the matrices appear in the specification rows.
  umat_spec <- unique(gsp$matrix)
  if (IsGPars) {
    umat <- unique(graw$matrixmap[!is.na(graw$est)])
    if (!setequal(umat, umat_spec))
      stop("Growth matrix labels differ between the specification rows and the parameter rows.\n",
           "  Only in specification: ", paste(setdiff(umat_spec, umat), collapse = ", "), "\n",
           "  Only in parameters:    ", paste(setdiff(umat, umat_spec), collapse = ", "), call. = FALSE)
  } else {
    umat <- umat_spec
  }
  nstm <- length(umat)
  gsp <- gsp %>% mutate(sex = adjsex(sex, nsex, section = 'Growth')) %>%
    tidyr::separate_rows(area,  sep = ",") %>%
    tidyr::separate_rows(tstep, sep = ",") %>%
    mutate(area  = suppressWarnings(as.numeric(trimws(area))),
           tstep = suppressWarnings(as.numeric(trimws(tstep))))
  bad <- is.na(gsp$area) | is.na(gsp$tstep)
  if (any(bad)) stop("Growth sheet: 'area' and 'tstep' must be numbers or comma-separated lists of numbers. ",
                     "Problem in matrix row(s): ", paste(unique(gsp$matrix[bad]), collapse = ", "), call. = FALSE)

  ## 2. One row per pattern (matrix), in umat order
  pat <- gsp %>% group_by(matrix) %>%
    summarise(nsex = n_distinct(sex), ntstep = n_distinct(tstep), ngrow = n_distinct(grow),
              sex = first(sex), tstep = paste(sort(unique(tstep)), collapse = ","), grow = first(grow),
              areas = paste(sort(unique(area - 1)), collapse = ","),
              Years = paste(unique(paste(startseason, endseason, sep = "-")), collapse = ","), .groups = "drop") %>%
    slice(match(umat, matrix))
  if (any(pat$nsex > 1 | pat$ngrow > 1))
    stop("Growth matrix label(s) used with more than one sex or compound value: ",
         paste(pat$matrix[pat$nsex > 1 | pat$ngrow > 1], collapse = ", "), call. = FALSE)

  gspec <- data.frame(Pattern = 0:(nstm-1), Type = ifelse(IsGPars, 2, 1), Sex = pat$sex - 1, Extra = 0,
                      Pointer = 0:(nstm-1), Mpower = 1, hash = '#', tsteps = pat$tstep,
                      growthareas = pat$areas, Years = pat$Years, Compound = pat$grow)

  ## 3. Pointer table: which pattern each sex/age/area/step uses in each year
  dat <- expand.grid(sex = sexs, age = (1:ages)-1, area = sort(unique(areas$AreaCode))-1, step = sort(unique(times$tstep))-1)
  pnt <- matrix(-1, nrow(dat), length(seasons), dimnames = list(NULL, seasons))
  for (r in seq_len(nrow(gsp))) {
    g <- gsp[r, ]
    pnt[dat$sex == g$sex-1 & dat$area == g$area-1 & dat$step == g$tstep-1,
        seasons %in% g$startseason:g$endseason] <- match(g$matrix, umat) - 1
  }
  dat <- cbind(dat, pnt) %>% arrange(sex, age, area, step)

  miss <- dat %>% tidyr::pivot_longer(-c(sex, age, area, step), names_to = "year", values_to = "p") %>%
    group_by(sex, age, area, year) %>% filter(all(p == -1)) %>% distinct(sex, age, area, year)
  if (nrow(miss)) warning("No growth assigned for:\n",
                          paste0("sex=", miss$sex, " age=", miss$age, " area=", miss$area, " year=", miss$year, collapse = "\n"), call. = FALSE)

  ## 4. Growth parameters: 7 per matrix, in sheet order (umat x parorder)
  if (IsGPars) {
    gpars <- graw %>% filter(!is.na(est)) %>%
      dplyr::select(lower, upper, est, Phase, Link, UsePrior, Prior, Priorsd, matrixmap, Parid)
    ## Each matrix's rows must be contiguous on the sheet so the sheet order
    ## and the file order match exactly
    runs <- rle(gpars$matrixmap)$values
    if (anyDuplicated(runs))
      stop("Growth parameter rows for each matrix must be together on the sheet. Split matrix(es): ",
           paste(unique(runs[duplicated(runs)]), collapse = ", "), call. = FALSE)
    gpars <- gpars %>% arrange(match(matrixmap, umat), match(Parid, parorder))   # only reorders Parid within a matrix
    expect <- tidyr::expand_grid(matrixmap = umat, Parid = parorder)
    if (!identical(gpars$matrixmap, expect$matrixmap) || !identical(gpars$Parid, expect$Parid))
      stop("Growth parameters need exactly one row for each of ", paste(parorder, collapse = ", "),
           " for every growth matrix. Check the 'matrixmap' and 'Parid' columns.", call. = FALSE)
    oob <- with(gpars, est < lower | est > upper)
    if (any(oob)) warning("Growth parameter start values outside their bounds:\n",
                          paste(" ", gpars$matrixmap[oob], gpars$Parid[oob], gpars$est[oob], collapse = "\n"), call. = FALSE)
  }

  ## 5. Size-transition matrices, in umat order
  makeSTM <- function(p) {                    # p = est values in parorder; mirrors SetUpGrow() in IMuLT.cpp
    nl <- length(lens); lbinM <- lens + lbgap/2
    xdev  <- lbinM - p[2]
    swap1 <- 1/(1 + exp(xdev/0.1))            # blend slope fixed at 0.1
    incr  <- exp(p[1]) * (swap1/(1 + exp(xdev/exp(p[3]))) + (1 - swap1)/(1 + exp(xdev/exp(p[4]))))
    loc <- p[6]/exp(p[7]); scale <- 1/exp(p[7])
    pmoult <- 1/(1 + exp((lbinM - loc)/scale))
    STM <- matrix(0, nl, nl)
    for (fm in 1:nl) {
      pr <- diff(pnorm(c(lens[fm:nl], Inf), lbinM[fm] + incr[fm], exp(p[5]) * incr[fm]))   # bins fm..nl, top bin open
      STM[fm:nl, fm] <- pmoult[fm] * pr/sum(pr)
      STM[fm, fm]    <- STM[fm, fm] + 1 - pmoult[fm]
    }
    STM
  }

  if (IsGPars) {
    STMs <- lapply(umat, function(m) makeSTM(gpars$est[gpars$matrixmap == m]))
  } else {
    sheet <- readWorkbook(wb, sheet = 'SizeTransMatricesNew', startRow = 2, colNames = FALSE)
    nl <- length(lens)
    STMs <- lapply(umat, function(m) {
      i <- which(grepl(paste0("^# *", m), sheet$X1))
      if (!length(i)) stop("No matrix labelled '", m, "' on the SizeTransMatricesNew sheet.", call. = FALSE)
      apply(sheet[i[1] + 1:nl, 1:nl], 2, as.numeric)
    })
  }

  ## 6. Write GROWTHSPEC.DAT
  out <- c(
    "# Growth specification\n\n# Number of growth Patterns (Mpower is legacy and needed for power function on growth)\n", nstm, "\n",
    "# ", paste(names(gspec), collapse = "\t"), "\n",
    tabrows(gspec, lead = "\t"),
    "\n# Specifications for growth\t\n# Sex\tAge\tArea\tStep\t", paste(seasons, collapse = "\t"), "\n",
    tabrows(dat),
    "\n# Number prespecified size-transition\n", nstm, "\n",
    "# Sex of matrices\n", paste(gspec$Sex, collapse = "\t"), "\n",
    "# Prespecified size-transition\n",
    unlist(lapply(seq_len(nstm), function(k) c(paste("\n# Matrix #", umat[k], "\n"), tabrows(round(STMs[[k]], 10), sep = " ")))),
    "\n# Growth parameters\n# Lower, Upper, Estimate, Phase, Link, Prior(0=no, 1=normal, 2=gamma, 3=lognormal), prior.mean, prior.sd, ID\n",
    if (IsGPars) tabrows(gpars %>% transmute(lower, upper, est, Phase, Link, UsePrior, Prior, Priorsd,
                                             ID = paste0(matrixmap, ":", Parid)), sep = " "),
    "\n# Final check\n123456\n")
  cat(out, file = file.path(floc, "GROWTHSPEC.DAT"), sep = "")

  #### Reproduction file ####
  print("Building Reproduction File")
  repo <- readWorkbook(wb,sheet='Biologicals', startRow = 2) %>% mutate(Sex=adjsex(Sex,nsex,section='Reproduction')) %>% rowwise() %>% mutate(Years=paste(Startseason, Endseason, sep='-'))
  nrepo <- repo %>% group_by(Type) %>% summarise(num=length(Sex))
  nstm <- nrow(repo)

  ## Maturity
  mature <- repo %>% filter(Type==1) %>% ungroup() %>% mutate(pos = row_number()) %>% tidyr::separate_rows(area, sep = ",", convert = TRUE) %>% arrange(Startseason, Sex, area) %>% as.data.frame()
  matspec <- data.frame(Pointer=0:(nrepo$num[nrepo$Type==1]-1),Par_a=repo$par_a[repo$Type==1],Par_b=repo$par_b[repo$Type==1],hash='#',Area=repo$area[repo$Type==1], Years=repo$Years[repo$Type==1])
  dat <- expand.grid(age=(1:ages)-1, area=sort(unique(areas$AreaCode))-1)
  dat2 <- matrix(-1, nrow=nrow(dat), ncol=length(startseason:endseason))
  seasons <- startseason:endseason
  for(r in 1:nrow(mature)){
    dat2[dat$age>=mature$Minage[r]-1 & dat$area==as.numeric(mature$area[r])-1, seasons%in%mature$Startseason[r]:mature$Endseason[r]] <- mature$pos[r]-1     }
  dat <- cbind(dat,dat2)
  dat %<>% arrange(age,area)
  ## Check for complete data - does every sex age area moult at least once every year?
  tdat <- dat %>%
    tidyr::pivot_longer(cols = -c(age, area), names_to = "year", values_to = "value") %>%
    mutate(year = as.integer(year)) %>%
    group_by(area, year) %>%
    summarise(has_valid = any(value != -1), .groups = "drop") %>%
    filter(!has_valid) %>%
    as.data.frame()

  if (nrow(tdat) > 0) {
    missing_str <- paste(
      apply(tdat[, c("area", "year")], 1, function(x)
        paste0("area=", x["area"], " year=", x["year"])
      ),
      collapse = "\n"
    )
    warning("The following area/year combinations have no maturity assigned:\n", missing_str)
  }
  matdat <- dat
  minmaturity <- mature %>% group_by(area) %>% summarise(minage=min(Minage))
  if(min(minmaturity$minage)>(ages-1)) minmaturity$minage <- ages-1

  ## Multiple Spawn
  spawn <- repo %>% filter(Type==3) %>% ungroup() %>% mutate(pos = row_number()) %>% tidyr::separate_rows(area, sep = ",", convert = TRUE) %>% arrange(Startseason, Sex, area) %>% as.data.frame()
  if(nrow(spawn)>0) {
    spawnspec <- data.frame(Pointer=0:(nrepo$num[nrepo$Type==3]-1),Par_a=repo$par_a[repo$Type==3],Par_b=repo$par_b[repo$Type==3],Par_c=repo$par_c[repo$Type==3],hash='#',Area=repo$area[repo$Type==3], Years=repo$Years[repo$Type==3])
  }
  if(nrow(spawn)==0) {
    spawn <- data.frame(Type=3, Sex=0, Minage=0, Startseason=startseason, Endseason=endseason, area=sort(unique(areas$AreaCode)), par_a=1, par_b= -0.1, par_c=1, Years=paste0(startseason,'-',endseason), pos=1)
    spawnspec <- data.frame(Pointer=0:(nrepo$num[nrepo$Type==1]-1),Par_a=1,Par_b=-1,Par_c=1,hash='#',Area=repo$area[repo$Type==1], Years=repo$Years[repo$Type==1])
  }
  dat <- expand.grid(age=(1:ages)-1, area=sort(unique(areas$AreaCode))-1)
  dat2 <- matrix(-1, nrow=nrow(dat), ncol=length(startseason:endseason))
  for(r in 1:nrow(spawn)){
    dat2[dat$age>=spawn$Minage[r]-1 & dat$area==as.numeric(spawn$area[r])-1, seasons%in%spawn$Startseason[r]:spawn$Endseason[r]] <- spawn$pos[r]-1  }
  dat <- cbind(dat,dat2)
  dat %<>% arrange(age,area)
  ## Check for complete data - does every age area double spawn at least once every year?
  tdat <- dat %>%
    tidyr::pivot_longer(cols = -c(age, area), names_to = "year", values_to = "value") %>%
    mutate(year = as.integer(year)) %>%
    group_by(area, year) %>%
    summarise(has_valid = any(value != -1), .groups = "drop") %>%
    filter(!has_valid) %>%
    as.data.frame()

  if (nrow(tdat) > 0) {
    missing_str <- paste(
      apply(tdat[, c("area", "year")], 1, function(x)
        paste0("area=", x["area"], " year=", x["year"])
      ),
      collapse = "\n"
    )
    warning("The following area/year combinations have no multiple spawning assigned:\n", missing_str)
  }
  spawndat <- dat

  ## Fecundity
  fec <- repo %>% filter(Type==2) %>% ungroup() %>% mutate(pos = row_number()) %>% tidyr::separate_rows(area, sep = ",", convert = TRUE) %>% arrange(Startseason, Sex, area) %>% as.data.frame()
  fecspec <- data.frame(Pointer=0:(nrepo$num[nrepo$Type==2]-1),Par_a=repo$par_a[repo$Type==2],Par_b=repo$par_b[repo$Type==2],hash='#',Area=repo$area[repo$Type==2], Years=repo$Years[repo$Type==2])
  dat <- expand.grid(age=(1:ages)-1, area=sort(unique(areas$AreaCode))-1)
  dat2 <- matrix(-1, nrow=nrow(dat), ncol=length(startseason:endseason))
  for(r in 1:nrow(fec)){
    dat2[dat$age>=fec$Minage[r]-1 & dat$area==as.numeric(fec$area[r])-1, seasons%in%fec$Startseason[r]:fec$Endseason[r]] <- fec$pos[r]-1  }
  dat <- cbind(dat,dat2)
  dat %<>% arrange(age,area)
  ## Check for complete data - does every age area double spawn at least once every year?
  tdat <- dat %>%
    tidyr::pivot_longer(cols = -c(age, area), names_to = "year", values_to = "value") %>%
    mutate(year = as.integer(year)) %>%
    group_by(area, year) %>%
    summarise(has_valid = any(value != -1), .groups = "drop") %>%
    filter(!has_valid) %>%
    as.data.frame()

  if (nrow(tdat) > 0) {
    missing_str <- paste(
      apply(tdat[, c("area", "year")], 1, function(x)
        paste0("area=", x["area"], " year=", x["year"])
      ),
      collapse = "\n"
    )
    warning("The following area/year combinations have no fecundity assigned:\n", missing_str)
  }
  fecdat <- dat

  tmp <- list()
  tmp <- c(tmp, "# Reproductive specification\n# Age at maturity ", 'Area ',paste(minmaturity$area, collapse = ' '),'\n')
  tmp <- c(tmp, paste(minmaturity$minage,collapse = " "),"\n")
  tmp <- c(tmp, "\n# Number of maturity patterns\n",nrow(matspec),"\n")
  tmp <- c(tmp, "# ", paste(colnames(matspec),collapse='\t'),"\n")
  for(i in 1:nrow(matspec)){ tmp <- c(tmp,'\t',paste(matspec[i,],collapse = "\t"),"\n")}

  tmp <- c(tmp, "\n# Specifications for maturity\t\n# Age\tArea\t",paste(startseason:endseason,collapse = "\t"),"\n")
  for(i in 1:nrow(matdat)){ tmp <- c(tmp,paste(matdat[i,],collapse = "\t"),"\n")}

  tmp <- c(tmp, "\n# Number of multiple spawning patterns\n",nrow(spawnspec),"\n")
  tmp <- c(tmp, "# ", paste(colnames(spawnspec),collapse='\t'),"\n")
  for(i in 1:nrow(spawnspec)){ tmp <- c(tmp,'\t',paste(spawnspec[i,],collapse = "\t"),"\n")}

  tmp <- c(tmp, "\n# Specifications for multiple spawning\t\n# Age\tArea\t",paste(startseason:endseason,collapse = "\t"),"\n")
  for(i in 1:nrow(spawndat)){ tmp <- c(tmp,paste(spawndat[i,],collapse = "\t"),"\n")}

  tmp <- c(tmp, "\n# Number of fecundity patterns\n",nrow(fecspec),"\n")
  tmp <- c(tmp, "# ", paste(colnames(fecspec),collapse='\t'),"\n")
  for(i in 1:nrow(fecspec)){ tmp <- c(tmp,'\t',paste(fecspec[i,],collapse = "\t"),"\n")}

  tmp <- c(tmp, "\n# Specifications for fecundity\t\n# Age\tArea\t",paste(startseason:endseason,collapse = "\t"),"\n")
  for(i in 1:nrow(fecdat)){ tmp <- c(tmp,paste(fecdat[i,],collapse = "\t"),"\n")}

  tmp <- c(tmp, "\n# Final check\n123456")

  write.table(tmp, paste(floc,'/REPOSPEC.DAT',sep=''), sep="", row.names = F, col.names = F, quote=F)

  #### Movement file ####
  print("Building Migration File")

  ## Season column (one rule per row):
  ##   999          every year not covered by another row for the same move
  ##                (an every-N, single-year or block row overrides it in its years)
  ##   N  (<= 100)  a new parameter every N years (each chunk its own pattern)
  ##   YYYY (>1000) that year only, overriding whatever else applies that year
  ##                (including a block)
  ##   a,b or a-b   block: every year from a to b inclusive. A move (age, source,
  ##                tstep) given ONLY as blocks (no 999 row) has NO migration in years
  ##                no block covers.
  ## Pattern/parameter order in MOVESPEC follows the SHEET ROW ORDER (an every-N row
  ## expands into its chunks in place). Precedence between rows for the same move
  ## does not depend on order: single year > block > every-N > 999. Link values are
  ## copied unchanged, so they refer to these output positions (see the table printed
  ## below).

  yrs    <- startseason:endseason
  nyears <- length(yrs)

  stxt <- trimws(as.character(migrate$Season))
  is_block <- grepl("^[0-9]{4}\\s*[,-]\\s*[0-9]{4}$", stxt)
  snum <- suppressWarnings(as.numeric(ifelse(is_block, NA, stxt)))
  stype <- ifelse(is_block, "block",
                  ifelse(!is.na(snum) & snum == 999, "all",
                         ifelse(!is.na(snum) & snum >= 1 & snum <= 100, "every",
                                ifelse(!is.na(snum) & snum > 1000, "year", NA))))
  if (anyNA(stype))
    stop("Movement sheet: unrecognised Season value(s) in row(s) ",
         paste(which(is.na(stype)), collapse = ", "), ": ",
         paste(unique(stxt[is.na(stype)]), collapse = ", "),
         ". Use 999, N (<= 100), a year, or a block 'a,b'.", call. = FALSE)
  blk <- do.call(rbind, lapply(seq_along(stxt), function(i) {
    if (!is_block[i]) return(c(NA, NA))
    as.numeric(strsplit(gsub("\\s", "", stxt[i]), "[,-]")[[1]])
  }))
  if (any(is_block & blk[, 1] > blk[, 2]))
    stop("Movement sheet: block start after end in row(s) ",
         paste(which(is_block & blk[, 1] > blk[, 2]), collapse = ", "), call. = FALSE)

  movekey <- paste(migrate$Age, migrate$Source, migrate$tstep)
  ## Blocks for the same move must not overlap
  for (k in unique(movekey[stype == "block"])) {
    r <- which(stype == "block" & movekey == k)
    r <- r[order(blk[r, 1])]
    if (length(r) > 1 && any(blk[r[-1], 1] <= blk[r[-length(r)], 2]))
      stop("Movement sheet: overlapping blocks for move (Age Source tstep) ", k,
           " in rows ", paste(r, collapse = ", "), call. = FALSE)
  }

  dat  <- expand.grid(age = (1:ages) - 1, area = sort(unique(areas$AreaCode)) - 1,
                      step = sort(unique(times$tstep)) - 1)
  dat2 <- matrix(0, nrow = nrow(dat), ncol = nyears)
  rowsel <- function(i) dat$age == (migrate$Age[i] - 1) & dat$area == (migrate$Source[i] - 1) &
    dat$step == (migrate$tstep[i] - 1)

  ## Pass 1: create patterns in SHEET ORDER (an every-N row expands into its chunks
  ## in place), so MOVESPEC parameter k is the k-th sheet row when no every-N rows
  ## are used.
  pars <- migrate[0, , drop = FALSE]; pars$Label <- character(0)
  patrow <- integer(0); patcols <- list()
  addpat <- function(i, cols, label) {
    p <- nrow(pars) + 1
    newrow <- migrate[i, , drop = FALSE]; newrow$pointer <- p; newrow$Label <- label
    pars    <<- rbind(pars, newrow)
    patrow  <<- c(patrow, i)
    patcols[[p]] <<- cols
  }
  for (i in seq_len(nrow(migrate))) {
    if (stype[i] == "all") {
      addpat(i, seq_len(nyears), "")
    } else if (stype[i] == "every") {
      n <- snum[i]
      for (y in seq_len(ceiling(nyears / n))) {
        pos <- ((y - 1) * n) + seq_len(n); pos <- pos[pos <= nyears]
        addpat(i, pos, sprintf(" (%d-%d)", yrs[min(pos)], yrs[max(pos)]))
      }
    } else if (stype[i] == "block") {
      pos <- which(yrs >= blk[i, 1] & yrs <= blk[i, 2])
      if (!length(pos)) { warning("Movement sheet row ", i, ": block ", stxt[i],
                                  " outside ", startseason, "-", endseason, "; ignored.",
                                  call. = FALSE); next }
      addpat(i, pos, sprintf(" (%d-%d)", yrs[min(pos)], yrs[max(pos)]))
    } else if (stype[i] == "year") {
      pos <- which(yrs == snum[i])
      if (!length(pos)) { warning("Movement sheet row ", i, ": year ", snum[i],
                                  " outside ", startseason, "-", endseason, "; ignored.",
                                  call. = FALSE); next }
      addpat(i, pos, sprintf(" (%d)", snum[i]))
    }
  }

  ## Pass 2: fill the year pointers in PRIORITY order, so later types override
  ## earlier ones: 999, then every-N, then blocks, then single years.
  for (ty in c("all", "every", "block", "year")) {
    for (p in which(stype[patrow] == ty)) dat2[rowsel(patrow[p]), patcols[[p]]] <- p
  }

  ## Report years with no migration for moves defined by blocks without a 999 row
  for (k in setdiff(unique(movekey[stype == "block"]), movekey[stype == "all"])) {
    i <- which(movekey == k)[1]
    gap <- yrs[colSums(dat2[rowsel(i), , drop = FALSE]) == 0]
    if (length(gap)) {
      runs <- split(gap, cumsum(c(1, diff(gap) != 1)))
      message("Movement ", migrate$Source[i], " to ", migrate$Dest[i], " (age ", migrate$Age[i],
              ", tstep ", migrate$tstep[i], "): no migration in ",
              paste(vapply(runs, function(r) if (length(r) == 1) r else
                paste0(min(r), "-", max(r)), ""), collapse = ", "))
    }
  }

  ## A pattern used in no year (e.g. a 999 row fully overridden by blocks) has a
  ## parameter nothing informs: warn so it can be removed or fixed.
  unused <- setdiff(seq_len(nrow(pars)), unique(as.vector(dat2)))
  if (length(unused))
    warning("Movement pattern(s) ", paste(unused, collapse = ", "),
            " are not used in any year (fully overridden by other rows). Their ",
            "parameters are uninformed: remove the row(s) or set the phase negative.",
            call. = FALSE)

  # print(data.frame(Pattern = pars$pointer, Move = paste(pars$Source, "to", pars$Dest),
  #                  Age = pars$Age, tstep = pars$tstep, Years = sub("^ \\((.*)\\)$", "\\1",
  #                                                                  ifelse(pars$Label == "", " (all)", pars$Label))), row.names = FALSE)

  dat <- cbind(dat, dat2)
  dat <- dat[order(dat$age, dat$area, dat$step), ]

  tmp <- list()
  tmp <- c(tmp, "# Movement section\n# Number of movement patterns\n", nrow(pars) + 1, "\n")
  tmp <- c(tmp, "# Pattern\tType\tDest\tExtra\t(Type 0: none; 1 constant [prespecified or estimated; 1 parameter]; 2 knife-eded-specific [pre-specified or estimated; 2 parameters])\n")
  tmp <- c(tmp, "\t", paste(c(0, 0, 0, 0), collapse = "\t"), "\n")
  Nmigratepars <- nrow(pars)
  if (Nmigratepars > 0) {
    for (i in 1:Nmigratepars) {
      tmp <- c(tmp, "\t", paste(c(i, 1, pars$Dest[i] - 1, 0), collapse = "\t"), "\n")}}

  tmp <- c(tmp, "# Movement specifications\n")
  tmp <- c(tmp, "#Age\tArea\tTStep\t", paste(startseason:endseason, collapse = "\t"), "\n")
  for (i in 1:nrow(dat)) { tmp <- c(tmp, paste(dat[i, ], collapse = "\t"), "\n")}

  tmp <- c(tmp, "# Movement parameters\n# Lower\tUpper\tEstimate\tPhase\tLink\tUsePrior\tPrior_mn\tPrior_sd\tSource to Dest & Age\n")
  if (Nmigratepars > 0) {
    Mpar <- pars[, c("lower", "upper", "est", "Phase", "Link", "UsePrior", "Prior", "Priorsd")]
    for (i in 1:nrow(Mpar)) {
      tmp <- c(tmp, "\t", paste(Mpar[i, ], collapse = "\t"),
               paste0("\t\t # ", pars$Source[i], " to ", pars$Dest[i], " & ", pars$Age[i],
                      pars$Label[i], "\n"))}
  }

  tmp <- c(tmp, "\n# Final check\n123456")

  write.table(tmp, paste(floc, '/MOVESPEC.DAT', sep = ''), sep = "", row.names = F, col.names = F, quote = F)

  #### TagRecapture file ####
  tag <- readWorkbook(wb,sheet='TagRecapture', startRow = 2,colNames = FALSE)
  LoadTdata <- tag[tag[,1]=='Load tag data',2]

  if(LoadTdata==0){
    tmp <- list()
    tmp <- c(tmp, "# IsTagData\n",0,"\n")
    write.table(tmp, paste(floc,'/TAGSPEC.DAT',sep=''), sep="", row.names = F, col.names = F, quote=F)
    tmp <- c(tmp,0,"\t# Number proportion observations\n", "# Year Tstep area type1 type2\n")
    write.table(tmp, paste(floc,'/TAGPROP.DAT',sep=''), sep="", row.names = F, col.names = F, quote=F)
  }

  if(LoadTdata==1){
    print("Building Tag Recapture File")

    ## Release groups = model areas, always. A group is the release area (no separate group
    ## column), so the file must have one group per model area even where nothing was released.
    ## nArea: number of model areas. Point this at the variable this script already uses for
    ## the area count (e.g. from the Fleet/Area sheet); the workbook's 'Num release areas' is
    ## now only checked, not used.
    nArea <- length(unique(areas$AreaCode))
    nRelSheet <- as.numeric(tag[tag[,1]=='Num release areas',2])
    #if (!is.na(nRelSheet) && nRelSheet != nArea)
    #  warning("TagRecapture: 'Num release areas' = ", nRelSheet, " but the model has ", nArea,
    #          " areas. Writing ", nArea, " release groups (one per model area).", call. = FALSE)

    tmp <- list()
    tmp <- c(tmp, "# IsTagData\n",tag[tag[,1]=='Load tag data',2],"\n")
    tmp <- c(tmp, "# Initial tagloss\n",tag[tag[,1]=='Initial tag loss',2],"\n")
    tmp <- c(tmp, "# Longterm tagloss\n",tag[tag[,1]=='Long-term tag loss',2],"\n")
    Nreptype <- as.numeric(tag[tag[,1]=='Num of reporting types',2])
    tmp <- c(tmp, "# Number of reporting types\n",tag[tag[,1]=='Num of reporting types',2],"\n")
    tmp <- c(tmp, "# Reporting rates of recapture types\n",paste(tag[tag[,1]=='Reporting rates (x type)',2:(Nreptype+1)], collapse=" "),"\n")
    tmp <- c(tmp, "# Use size (0=N, 1=Y)\n",paste(tag[tag[,1]=='Use recapture size (x type)',2:(Nreptype+1)],collapse=" "),"\n")
    tmp <- c(tmp, "# Number of tsteps to ignore\n",tag[tag[,1]=='Timesteps to ignore',2],"\n")
    tmp <- c(tmp, "# Release areas\n",nArea,"\n")

    pos1 <- which(tag[,1]=='Release by lbin')+1; pos2 <- which(tag[,1]=='Recaptures by lbin')
    release <- data.frame(tag[(pos1+1):(pos2-1),])
    colnames(release) <- tag[pos1,]
    release <- release[,!is.na(release[1,])] %>% filter(!is.na(Total))
    release %<>% mutate(Sex=adjsex(Sex, nsex,section='Tag_release'))

    ## First release year for EVERY model area (numeric sort, so area 10 follows 9).
    ## Areas with no releases get a placeholder: the last release year in the data. The
    ## model then starts that group's loop late (cheap) and it carries no releases.
    relyr <- release %>%
      mutate(RelArea = as.numeric(as.character(RelArea)),
             Year    = as.numeric(as.character(Year)),
             Total   = as.numeric(as.character(Total))) %>%
      filter(Total > 0) %>%
      group_by(RelArea) %>% summarise(Min = min(Year), .groups = "drop")
    if (any(!relyr$RelArea %in% seq_len(nArea)))
      stop("TagRecapture: release area(s) ", paste(setdiff(relyr$RelArea, seq_len(nArea)), collapse=", "),
          " outside 1..", nArea, call. = FALSE)
    placeholder <- max(as.numeric(as.character(release$Year)))
    firstyr <- rep(placeholder, nArea)
    firstyr[relyr$RelArea] <- relyr$Min
    noRel <- setdiff(seq_len(nArea), relyr$RelArea)
    #if (length(noRel))
    #  message("TagRecapture: no releases in area(s) ", paste(noRel, collapse=", "),
    #          " - first release year set to ", placeholder, " (placeholder)")
    tmp <- c(tmp, "# First release year\n",paste(firstyr, collapse=' '),"\n")

    tmp <- c(tmp, "# Release by lbin\n",nrow(release),"\t# number release observations\n")
    tmp <- c(tmp, "# Sex\tRelArea\tYear\tTstep\tTotal ", paste0("lbin",lens, collapse=' '),"\n")
    for(i in 1:nrow(release)){ tmp <- c(tmp,paste(release[i,],collapse = " "),"\n")}

    pos1 <- which(tag[,1]=="Recaptures by lbin")+1; pos2 <- which(tag[,1]=="Proportions of effort between types")
    recap <- data.frame(tag[(pos1+1):(pos2-1),])
    colnames(recap) <- tag[pos1,]
    recap <- recap[,!is.na(recap[1,])]
    recap %<>% mutate(Sex=adjsex(Sex, nsex,section='Tag_recapture'))

    ## Recaptures must come from an area with releases
    badRel <- setdiff(unique(as.numeric(as.character(recap$RelArea))), relyr$RelArea)
    if (length(badRel))
      stop("TagRecapture: recaptures from release area(s) ", paste(badRel, collapse=", "),
           " that have no releases", call. = FALSE)

    tmp <- c(tmp, "# Recaptures by lbin\n",nrow(recap),"\t# Number recapture observations\n")
    tmp <- c(tmp, "# Sex RelArea RecArea Type Year Tstep Total ", paste0("lbin",lens, collapse=' '),"\n")
    for(i in 1:nrow(recap)){ tmp <- c(tmp,paste(recap[i,],collapse = " "),"\n")}

    recap2 <- recap %>% dplyr::select(Sex, RecArea, RelArea, RecType, Year, Tstep, Total) %>% mutate(Total=as.numeric(Total), Tstep=as.numeric(as.character(Tstep)), Tstep=paste0('ts', Tstep) ) %>% tidyr::pivot_wider(names_from = Tstep, values_from = Total,names_sort = TRUE)
    recap2[is.na(recap2)] <- 0

    tmp <- c(tmp, "# Recaptures by timestep\n",nrow(recap2),"\t# Number recapture observations\n")
    tmp <- c(tmp, "#", paste(colnames(recap2), collapse=" "),"\n")
    for(i in 1:nrow(recap2)){ tmp <- c(tmp,paste(recap2[i,],collapse = " "),"\n")}

    tmp <- c(tmp, "\n# Final check\n123456")
    write.table(tmp, paste(floc,'/TAGSPEC.DAT',sep=''), sep="", row.names = F, col.names = F, quote=F)

    tmp <- list()
    pos1 <- which(tag[,1]=="Proportions of effort between types")+1
    prop <- data.frame(tag[(pos1+1):nrow(tag),])
    colnames(prop) <- tag[pos1,]
    prop <- prop[,!is.na(prop[1,])]
    tmp <- c(tmp,nrow(prop),"\t# Number proportion observations\n", "# Year Tstep area type1 type2\n")
    for(i in 1:nrow(prop)){ tmp <- c(tmp,paste(prop[i,],collapse = " "),"\n")}

    tmp <- c(tmp, "\n# Final check\n123456")
    write.table(tmp, paste(floc,'/TAGPROP.DAT',sep=''), sep="", row.names = F, col.names = F, quote=F)
  }

  #### Recruitment file ####
  print("Building Recruitment File")

  tmp <- list()
  tmp <- c(tmp, "# Recruitment specifications\n\n# Number of sex_area_allocation options\n",1,"\n\n")
  tmp <- c(tmp, "# Allocate_yearxarea (form 0 is estimate sex split and then area split; form 1 is estimate sex*area split)\n")
  tmp <- c(tmp, "# Type\tForm\tAlloc_sex_area\n",paste(c(0,0,0),collapse = '\t'),'\n\n')

  dum <- data.frame(type=(1:length(unique(areas$recruitarea)))-1, sex1=0, sex2=0, Extra1=-1, Extra2=-1)
  dum$sex1 <- -seq(1,(2*nrow(dum))-1,2)
  dum$sex2 <- dum$sex1-1

  tmp <- c(tmp, "# Number of length_allocation options (size compoisition of recruits by area Not sex)\n",length(unique(areas$recruitarea)),"\n\n")
  tmp <- c(tmp, "# Allocate_length\n# Type\tAllocate_sex1\tAllocate_sex2\tExtra1\tExtra2\t: 2nd column sex 1 and 3rd col for sex 2 (Offset for PreSpecRecFrac = -1*col.value-1)\n")
  for(r in 1:nrow(dum)) {
    tmp <- c(tmp, "\t", paste(dum[r,],collapse = "\t"),paste("\t# Areas ", paste(unique(areas$aname[areas$recruitarea==r]), collapse=','), "\n"))
  }
  tmp <- c(tmp, "\n# Recruit by year and time-step\n# TimeStep\t", paste(startseason:(endseason+projectseason+10),collapse = "\t"),"\n")
  dat <- matrix(-1, nrow=length(unique(times$tstep)), ncol=length(startseason:(endseason+projectseason+10)))
  dat[unique(times$tstep[times$recruit==1]),] <- 0
  dat <- cbind(data.frame(ts=sort(unique(times$tstep))-1),dat)
  for(i in 1:nrow(dat)){ tmp <- c(tmp,paste(dat[i,],collapse = "\t"),"\n")}

  rec <- areas %>% group_by(AreaCode) %>% summarise(area=mean(recruitarea)-1)
  nsizecomp <- length(unique(rec$area))*length(sexs)
  tmp <- c(tmp, "\n# Recruit by area\n",paste(rec$area,collapse = "\t"),"\n")

  rec <- readWorkbook(wb,sheet='Recruitment', startRow = 2)
  usepar <- tail(rec$Use.Parameters,1)

  tmp <- c(tmp, "\n# Recruitment fractions use prespecified (0) or calculate from parameters (1). If pre-specified need to code out parameters #\n")
  tmp <- c(tmp, paste(usepar, "\t# Use parameters 0 = No, 1 = Yes.\n"))

  tmp <- c(tmp, "\n# Number of pre-specified recruitment functions\n",nsizecomp,"\n")
  tmp <- c(tmp, "# Prespecified recruitment fractions (based on mean CL + SD of lobster at the start of the year age 3)\n")

  ## Pre-specified size-at-recruitment rows are only read when Use Parameters = 0. With Use Parameters = 1 the
  ## model calculates the fractions from the size-at-recruitment parameters below (ReadMaterial skips these rows),
  ## so nothing is needed in the workbook and none are written.
  if (as.numeric(usepar) == 0) {
    recdist <- rec %>% dplyr::select(starts_with('Prespecified'))
    if (ncol(recdist) == 0) stop("Recruitment sheet: 'Use Parameters' = 0 but there are no 'Prespecified' columns.", call. = FALSE)
    recdist <- recdist[!is.na(recdist[,1]), , drop = FALSE]
    if (nrow(recdist) < nsizecomp)
      stop("Recruitment sheet: 'Use Parameters' = 0 needs ", nsizecomp, " 'Prespecified' rows (",
           nsizecomp/length(sexs), " recruit areas x ", length(sexs), " sexes); ", nrow(recdist), " supplied.", call. = FALSE)
    ## Trim in case more info has been added but we want only have minimal size dist for recruitment, i.e. same size comp for all areas
    if (nrow(recdist) > nsizecomp) warning("More 'Prespecified' rows than recruit areas x sexes in the Area tab; extra rows dropped.")
    recdist <- recdist[1:nsizecomp, , drop = FALSE]
    for(i in 1:nrow(recdist)){ tmp <- c(tmp,paste(recdist[i,],collapse = "\t"),"\n")  }
  } else {
    tmp <- c(tmp, "# (not used: fractions calculated from the size-at-recruitment parameters)\n")
  }

  tmp <- c(tmp, "\n#  Recuitment1 parameters\n# lower, upper, estimate, phase, link, prior(0=no, 1=normal, 2=gamma, 3=lognormal), prior.mean, prior.sd::\t Number of recruitment size parameter pairs (mean+sd) must match Number of pre-specified recruitment functions above.\n")

  rec %<>% dplyr::select(Use.Parameters,lower,upper,est,Phase,Link,useprior,mnprior,sdprior,description) %>% mutate(Use.Parameters=ifelse(Use.Parameters==1,'','#'), description =paste('#', description ))
  ## Remove the Rec deviations
  rec <- rec[3:nrow(rec),]
  npars <- (length(unique(areas$AreaCode)))+nsizecomp*2
  if(nrow(rec)!=npars) warning("Number of recruitment pars for size at recruitment does not match recruitment areas defined in Area tab. \nThey have been truncated.")
  rec <- rec[1:npars,]
  for(a in 1:nrow(rec)){ tmp <- c(tmp, paste(rec[a,],collapse='\t'), "\n")  }

  # Bias ramp
  # base on puerulus data first, then LF second then model structure last
  br <- BiasRampYears(puer_years    = sort(unique(puer$season)),
                      lf_years      = sort(unique(len$Season)),
                      startseason   = startseason,
                      endseason     = endseason,
                      larval_offset = larval_delay,
                      lf_lag        = 4,
                      ramp_len      = 5)
  tmp <- c(tmp,
           paste0("\n# Bias ramp (recruitment deviation bias adjustment; source: ",
                  attr(br, "source"), "): 0 before ramp_start, linear to 1 at full_start, ",
                  "1 to full_end, linear to 0 at ramp_end\n"),
           paste(br, collapse = "\t"),
           "\t#ramp_start\tfull_start\tfull_end\tramp_end\n")

  if(suppressWarnings(!is.null(readWorkbook(wb,sheet='PuerulusPar', startRow = 3)))){
    puerpar <- readWorkbook(wb,sheet='PuerulusPar', startRow = 2)
    # Optional ProcSD column (post-settlement process SD, log-recruitment scale). Found by name so it can sit
    # anywhere in the sheet; missing column or blank cells -> 0 (no process error, old behaviour).
    # Written as column 9, before the '#' description, which is where ReadRecruitFile() looks for it.
    pcol <- grep("^procsd$|^proc_sd$|^processsd$", tolower(gsub("[ .]", "", names(puerpar))))
    ProcSD <- if (length(pcol)) suppressWarnings(as.numeric(puerpar[[pcol[1]]])) else rep(0, nrow(puerpar))
    ProcSD[is.na(ProcSD)] <- 0
    dcol <- grep("^description$", tolower(names(puerpar)))
    desc <- if (length(dcol)) puerpar[[dcol[1]]] else rep("", nrow(puerpar))
    base <- puerpar[, setdiff(seq_along(puerpar), c(pcol, dcol))[1:8], drop = FALSE]   # lower..Priorsd
    puerpar <- data.frame(base, ProcSD = ProcSD, description = paste('#', desc))
    tmp <- c(tmp, "\n# Puerulus Power for puerulus to recruit relationship\n",nrow(puerpar),"\n# lower, upper, estimate, phase, link, prior(0=no, 1=normal, 2=gamma, 3=lognormal), prior.mean, prior.sd, process SD (log-recruitment scale; 0 = none)\n")
    for(a in 1:nrow(puerpar)){ tmp <- c(tmp, paste(puerpar[a,],collapse = "\t"), "\n") }} else {
      tmp <- c(tmp, "\n# Puerulus Power for puerulus to recruit relationship\n",0,"\n# lower, upper, estimate, phase, link, prior(0=no, 1=normal, 2=gamma, 3=lognormal), prior.mean, prior.sd, process SD (log-recruitment scale; 0 = none)\n")
    }

  tmp <- c(tmp, "\n# Final check\n123456")

  write.table(tmp, paste(floc,'/RECRUITSPEC.DAT',sep=''), sep="", row.names = F, col.names = F, quote=F)


  #### Retainment file ####
  print("Building Retain/Discard File")

  hgrad <- readWorkbook(wb,sheet='HighGrading', startRow = 2) %>% rename(any_of(c(season = "year"))) %>% group_by(season, fleet, tstep) %>% summarise(prop=mean(prop), .groups = 'drop') %>% mutate(propfl=1-trunc(prop/0.01)*0.01)
  hglist <- sort(unique(c(hgrad$propfl,1)))
  hgrad99 <- hgrad %>% filter(fleet==99)
  NoHGpat <- which(hglist == 1) - 1            # pattern index for retention = 1.0 (no high-grading)

  dat <- expand.grid(sex=sexs, age=(1:ages)-1, fleet=sort(unique(fleets$fleet))-1, step=sort(unique(times$tstep))-1)
  dat2 <- matrix(-1, nrow=nrow(dat), ncol=length(startseason:endseason))
  for(r in 1:nrow(hgrad)){
    if(hgrad$fleet[r]==99) fl <- fleets$fleet-1
    if(hgrad$fleet[r]!=99) fl <- hgrad$fleet[r]-1
    dat2[dat$fleet%in%fl & dat$step==(hgrad$tstep[r]-1),(startseason:endseason)==hgrad$season[r]]  <- which(hglist==hgrad$propfl[r])-1}

  ## Fleets/years not on the HighGrading tab have no high-grading (retention = 1.0) -- expected default
  dat2[dat2 == -1] <- NoHGpat

  ## Report where high-grading IS applied, as a check on the HighGrading tab
  # hg_on <- hgrad %>% filter(propfl < 1) %>%
  #   mutate(desc = ifelse(fleet == 99, "all fleets", fleets$description[match(fleet, fleets$fleet)])) %>%
  #   group_by(fleet, desc) %>%
  #   summarise(years = paste(range(season), collapse = "-"), mean_retained = round(mean(propfl), 2), .groups = "drop")
  #if (nrow(hg_on)) message("High-grading applied:\n",
  #                         paste0("  Fleet ", hg_on$fleet, " (", hg_on$desc, "): ", hg_on$years,
  #                                ", mean retention ", hg_on$mean_retained, collapse = "\n"))

  dat <- cbind(dat,dat2)
  dat %<>% arrange(sex, age, fleet, step)
  tmp <- list()
  tmp <- c(tmp, "# Retain specification (This represents the proportion of LEGAL animals retained - (1-high-graded due to low value))\n\n# Number Retain Patterns\n",length(hglist),"\n")
  tmp <- c(tmp, "# Pattern\tType\tSex\tExtra\tPointer","\n")
  for(i in 1:length(hglist)){ tmp <- c(tmp," ",paste(c((i-1),1,-1,0,i-1),collapse = " "),"\n")}

  tmp <- c(tmp, "\n# Specifications for retention. Fleet = ", paste(fleets$group,collapse=' '),"\n# Sex Age Fleet Step ",paste(startseason:endseason,collapse = " "),"\n")

  for(i in 1:nrow(dat)){ tmp <- c(tmp,paste(dat[i,],collapse = " "),"\n")}

  tmp <- c(tmp, "\n# retention - Proportion of LEGAL animals retained - NOT high-graded. (values have been rounded to 1%)\n",length(hglist),"\n")
  for(i in 1:length(hglist)){ tmp <- c(tmp,paste(rep(hglist[i],length(lens)),collapse = " "),"\n")}

  tmp <- c(tmp, "\n# Retention parameters\n# Lower\tUpper\tEstimate\tPhase\n")

  tmp <- c(tmp, "\n# Final check\n123456")

  write.table(tmp, paste(floc,'/RETAINSPEC.DAT',sep=''), sep="", row.names = F, col.names = F, quote=F)

  #### Selection file ####
  print("Building Gear selectivity File")
  ## Retention
  egap <- readWorkbook(wb,sheet='Selectivity', startRow = 2)
  egappar <- egap %>% filter(!is.na(yearlink)) %>% mutate(uniq=paste(sex,yearlink)) %>% dplyr::select(!starts_with('fleet'))%>% mutate(Sex=ifelse(sex=='F',0,1), Sex=Sex-min(Sex))

  ## Look at number of pars
  fleetyr <- egap %>% dplyr::select(starts_with('fleet'))
  if(ncol(fleetyr)==1) {tfleetyr <- fleetyr;
  colnames(tfleetyr) <- 'fleet999';
  fleetyr <- cbind(fleetyr, tfleetyr)  }
  fleetyr <- fleetyr[egap$season%in%startseason:endseason,]
  pars <- sort(unique(as.vector(as.matrix(fleetyr))))

  egappar_sum <- egappar %>% mutate(Sex=ifelse(sex=='F',0,1), Sex=Sex-min(Sex)) %>%
    group_by(yearlink,Sex,form,uniq) %>% summarise(num=length(Sex), .groups = 'drop') %>%
    ungroup() %>%
    mutate(type=case_when(
      form=='logistic'~3,
      form=='doublelogistic'~9,
      form=='doublelogistic2'~10,
      form=='knife'~4
    )) %>%
    as.data.frame() %>% arrange(Sex) %>% ungroup() %>%
    mutate(pattern=as.numeric(rownames(.))-1, Pointer=pattern) %>%
    dplyr::select(pattern, type, Sex, num, Pointer, uniq, yearlink)

  egappar_sumog <- egappar_sum
  for(p in pars){
    if(!p%in%egappar_sum$yearlink){
      reps <- which(egappar_sumog$yearlink==floor(p))
      tmpe <- egappar_sum[reps,]
      tmpe$uniq <- paste(substr(tmpe$uniq,1,1), p)
      tmpe$pattern <- max(egappar_sum$pattern) + (1:nrow(tmpe))
      tmpe$yearlink <- p
      egappar_sum <- rbind(egappar_sum, tmpe)
    }
  }
  egappar_sum %<>% mutate(Pointer=pattern)
  tegappar  <- ExpandSelectPars(wb, startseason, endseason)
  lk <- which(tolower(names(tegappar)) == "link")
  if (length(lk) != 1)
    stop("Expected one 'link' column in tegappar (found: ", paste(names(tegappar), collapse = ", "), ")", call. = FALSE)
  names(tegappar)[lk] <- "link"
  ## ---- Remap selectivity links after expansion -----------------------------
  ## Excel 'link' = 1-based row in the Selectivity parameter table (egappar order).
  ## ExpandSelectPars copies rows for decimal yearlinks and the output is re-ordered,
  ## so translate each link to the key of the row it names, then to its final position.
  ## Copied families (e.g. 4.1) keep linking to the base row named in Excel.
  xl_key  <- paste(egappar$uniq, tolower(egappar$id))            # Excel row order
  out_key <- paste(tegappar$uniq, tolower(tegappar$id))          # final SELEXSPEC order
  if (anyDuplicated(out_key))
    stop("Duplicate selectivity parameter keys: ",
         paste(unique(out_key[duplicated(out_key)]), collapse = ", "), call. = FALSE)

  for (r in which(tegappar$link != 0)) {
    L <- abs(tegappar$link[r])
    if (L > length(xl_key))
      stop("Selectivity link ", L, " (row ", r, ", ", out_key[r],
           ") is beyond the Excel parameter table", call. = FALSE)
    pos <- match(xl_key[L], out_key)
    if (is.na(pos))
      stop("Selectivity link target '", xl_key[L], "' (row ", r, ") not found after expansion", call. = FALSE)
    if (pos == r)
      stop("Selectivity row ", r, " (", out_key[r], ") links to itself", call. = FALSE)
    if (pos > r)
      stop("Selectivity row ", r, " (", out_key[r], ") links forward to row ", pos,
           " (", out_key[pos], "); reorder so the parent comes first", call. = FALSE)
    if (tegappar$link[pos] > 0)   # parent is a mirror: chained mirrors are worth flagging; a mirror of an offset is fine
      warning("Selectivity row ", r, " (", out_key[r], ") links to row ", pos, " (", out_key[pos],
              ") which is itself linked; point it at the final parent instead", call. = FALSE)
    if (tegappar$link[r] > 0) tegappar$par[r] <- tegappar$par[pos]  # mirror: show parent's value
    tegappar$link[r] <- sign(tegappar$link[r]) * pos
  }
  par_order <- unique(tegappar$uniq)
  if (!setequal(par_order, egappar_sum$uniq))
    stop("Selectivity patterns and parameters don't match.",
         "\n  Patterns with no parameters: ", paste(setdiff(egappar_sum$uniq, par_order), collapse = ", "),
         "\n  Parameters with no pattern: ",  paste(setdiff(par_order, egappar_sum$uniq), collapse = ", "), call. = FALSE)
  egappar_sum <- egappar_sum[match(par_order, egappar_sum$uniq), ] %>%
    mutate(pattern = 0:(n() - 1), Pointer = pattern)

  ## Each pattern must have the number of parameters its type consumes in SetUpSelex
  need <- c(`3` = 2, `9` = 4, `10` = 4)[as.character(egappar_sum$type)]
  have <- as.numeric(table(factor(tegappar$uniq, levels = egappar_sum$uniq)))
  if (any(is.na(need) | need != have))
    stop("Selectivity parameter count doesn't match pattern type for: ",
         paste(egappar_sum$uniq[is.na(need) | need != have], collapse = ", "),
         " (knife-edge, type 4, is not implemented in SetUpSelex).", call. = FALSE)
  nes <- nrow(egappar_sum)
  negappar <- nrow(egappar_sum)


  Selid <- expand.grid(Sex=sort(unique(sexs)), Age=sort(unique(1:ages))-1, Fleet=sort(unique(fleets$fleet))-1, Step=sort(unique(times$tstep))-1) %>% arrange(Sex, Age, Fleet)
  Semat <- matrix(0, nrow=nrow(Selid), ncol=length(startseason:endseason))
  SFleets <- as.numeric(gsub('fleet','',colnames(fleetyr)))
  Sseasons <- egap$season[egap$season%in%startseason:endseason]

  if(!length(unique(Selid$Fleet))==length(SFleets)) warning(paste0("Number of fleets in Fleet tab (",length(unique(Selid$Fleet)),") do not match the columns of fleets in the Retention tab (",length(SFleets),")"))

  for(i in 1:nrow(Selid)){
    Yrlinks <- fleetyr[,(SFleets-1)==Selid$Fleet[i]]
    Sexegappar_sum <- egappar_sum %>% filter(Sex==Selid$Sex[i])
    Pointers <- Sexegappar_sum$Pointer[match(Yrlinks,Sexegappar_sum$yearlink)]
    if(length(Pointers)==length(startseason:endseason)) {  Semat[i,] <- Pointers } else { warning('Seasons needed for fleet assignment are not all present in the year link assignment on the selectivity tab. Ensure the entire timescale is represented'); break  }
  }

  iswhite <- readWorkbook(wb,sheet='IsMorph', startRow = 2)

  tmp <- list()
  tmp <- c(tmp, "# Selex specification\n# Number Selex Patterns\n",negappar)
  tmp <- c(tmp, "\n# Pattern Type Sex Npars Pointer # Type PRESPECIFIED 1, COEFFICIENTS 2, LOGISTIC 3, KNIFE 4, DOUBLELOG 9, DOUBLELOG2 10\n")
  for(i in 1:nrow(egappar_sum)){ tmp <- c(tmp,paste(egappar_sum[i,1:5],collapse = " "),"\n")}

  pnm <- GetSelectPatternNames(wb, startseason, endseason)
  ids <- paste(pnm$link, pnm$name, sep = "=", collapse = ", ")

  tmp <- c(tmp, paste0("# Specifications for selectivity (for example escape gaps),", ids,". \n"), "# Sex Age Fleet Step: ",paste(startseason:endseason,collapse = " "),"\n")

  code <- cbind(Selid,Semat)
  for(i in 1:nrow(code)){ tmp <- c(tmp, paste(code[i,], collapse = " "),"\n")}

  tmp <- c(tmp, "# Selectivity Parameters\n", "# Lower, Upper, Estimate, Phase, Link, Prior(0=no, 1=normal, 2=gamma, 3=lognormal), prior.mean, prior.sd, ID\n")

  for(i in 1:nrow(tegappar)){
    tmp <- c(tmp, paste(tegappar[i,], collapse = "\t"),"\n")}

  tmp <- c(tmp, "# selectivity\n", negappar,"\n")
  for(i in 1:negappar){
    tmpegappar <- tegappar[tegappar$uniq==unique(tegappar$uniq)[i],]
    if(unique(tmpegappar$form)=='logistic')
      qselect <- 1.0/(1.0+exp(-tmpegappar$par[tolower(tmpegappar$id)=='p2']*(lens-tmpegappar$par[tolower(tmpegappar$id)=='p1'])))
    if(unique(tmpegappar$form)=='doublelogistic'){
      P1 <- tmpegappar$par[tolower(tmpegappar$id)=='p1']
      P2 <- tmpegappar$par[tolower(tmpegappar$id)=='p2']
      P3 <- tmpegappar$par[tolower(tmpegappar$id)=='p3']
      P4 <- tmpegappar$par[tolower(tmpegappar$id)=='p4']

      asc  <- 1.0/(1.0+exp(-log(999)*(lens-P1)/(P2-P1)))
      desc <- 1.0/(1.0+exp( log(999)*(lens-(P2+P3+P4))/P4))
      qselect <- asc * desc
      qselect <- qselect/max(qselect)
    }
    if(unique(tmpegappar$form)=='doublelogistic2'){
      P1 <- tmpegappar$par[tolower(tmpegappar$id)=='p1']
      P2 <- tmpegappar$par[tolower(tmpegappar$id)=='p2']
      P3 <- tmpegappar$par[tolower(tmpegappar$id)=='p3']
      P4 <- tmpegappar$par[tolower(tmpegappar$id)=='p4']

      asc  <- 1.0/(1.0+exp(-log(999)*(lens-P1)/(P2-P1)))
      desc <- 1.0/(1.0+exp( log(999)*(lens-P4)/(P4-P3)))
      qselect <- asc * desc
      qselect <- qselect/max(qselect)
    }
    qselect <- round(qselect,4)
    tmp <- c(tmp, paste(qselect, collapse = "\t"),"\n")
  }

  gauge <- readWorkbook(wb,sheet='Retention', startRow = 2) %>% mutate(hash='#', type=1, Extra=0, pointer=pos-1, pos=pointer) %>% dplyr::select(pos, type, Extra, pointer, hash, id)

  tmp <- c(tmp, "\n# Number Legal patterns (What is legal and can be retained [e.g. above Min Legal length, not egg bearing] or in a survey all can be caught)\n", nrow(gauge),"\n# Pattern\tType\tExtra\tPointer\t#  Description\n")

  for(i in 1:nrow(gauge)){ tmp <- c(tmp, paste(gauge[i,], collapse = "\t"), "\n")    }
  gauge <- readWorkbook(wb,sheet='Retention', startRow = 2)
  Pos <- which(colnames(gauge)=='DiscardMortality')+1
  gauge2 <- gauge[,Pos:ncol(gauge)]
  tmp <- c(tmp, "\n# legal patterns\n", nrow(gauge2),"\n")
  for(i in 1:nrow(gauge2)){ tmp <- c(tmp, paste(round(as.numeric(gauge2[i,]),4), collapse = "\t"),"\n")}

  tmp <- c(tmp, "\n# Specifications for Fleet legal assignment\n#Sex\tAge\tFleet\tStep\t",paste(startseason:endseason,collapse = "\t"),"\n")

  gauge3 <- gauge[,1:which(colnames(gauge)=='IsConstantLegal')] %>% mutate(Sex=ifelse(Sex=='F',1, ifelse(Sex=='M',2,Sex)))
  if(length(sexs)==1) gauge3$Sex <- 1 ## Handle if only a one sex model

  ## Expand gauge3 if there are common fleets/ages or timesteps
  gauge3 <- gauge3 %>%  tidyr::separate_rows(Fleet, sep = ",", convert = TRUE) %>%  tidyr::separate_rows(Age, sep = ",", convert = TRUE) %>%  tidyr::separate_rows(TimeStep, sep = ",", convert = TRUE) %>% arrange(pos)

  # Count how many X values and then sort by this.
  gauge3$nX <- apply(as.matrix(gauge3), 1, function(x)  length(x[x=='X']))
  gauge3 %<>% arrange(desc(nX))

  leg <- expand.grid(Sex=sexs, Age=0:(ages-1),  Fleet=sort(unique(fleets$fleet))-1,Step=sort(unique(times$tstep))-1)
  id <- paste(leg[,1],leg[,2],leg[,3],leg[,4], sep="-")
  code <- matrix(-1, nrow=nrow(leg), ncol=length(startseason:endseason), dimnames = list(pat=id,year=paste('Y',startseason:endseason,sep='')))
  Yrs <- startseason:endseason
  for(r in 1:nrow(gauge3)){
    tgau <- gauge3[r,]
    if(tgau$StartSeason=='X') {SS <- startseason } else { SS <- tgau$StartSeason}
    if(tgau$EndSeason=='X') {ES <- endseason} else {ES <- tgau$EndSeason}
    if(tgau$Sex=='X') {Sx <- sexs}else{Sx <- as.numeric(tgau$Sex)-1}
    if(tgau$Fleet=='X') {Ft <- fleets$fleet-1}else{Ft <- as.numeric(tgau$Fleet)-1}
    if(tgau$TimeStep=='X') {Ts <- sort(unique(times$tstep))-1} else{Ts <- as.numeric(tgau$TimeStep)-1}
    if(tgau$Age=='X') {Ag <-  sort(unique(1:ages))-1}else{Ag <- as.numeric(tgau$Age)-1}
    code[leg$Sex%in%Sx & leg$Age%in%Ag & leg$Fleet%in%Ft & leg$Step%in%Ts, SS<=Yrs & ES>=Yrs] <- tgau$pos-1
  }

  ## Anything not covered by a Retention-tab row defaults to legal pattern 0 -- warn so it isn't silent
  unassigned <- which(code == -1, arr.ind = TRUE)
  if (nrow(unassigned) > 0) {
    miss <- data.frame(leg[unassigned[, 1], ], year = Yrs[unassigned[, 2]]) %>%
      mutate(fleet = Fleet + 1,
             desc  = fleets$description[match(fleet, fleets$fleet)],
             sex   = if (nsex == 2) c('F','M')[Sex + 1] else 'All') %>%
      group_by(fleet, desc) %>%
      summarise(sexes = paste(sort(unique(sex)), collapse = ","),
                ages  = paste(sort(unique(Age + 1)), collapse = ","),
                years = paste(range(year), collapse = "-"), .groups = "drop")
    warning("No legal assignment on the Retention tab for the following fleets; defaulting to legal pattern 0 (",
            gauge$id[match(1, gauge$pos)], "):\n",
            paste0("  Fleet ", miss$fleet, " (", miss$desc, "): sex ", miss$sexes,
                   ", ages ", miss$ages, ", years ", miss$years, collapse = "\n"),
            call. = FALSE)
    code[code == -1] <- 0
  }

  code <- cbind(leg, code)
  code %<>% arrange(Sex, Age, Fleet, Step)
  for(i in 1:nrow(code)){ tmp <- c(tmp, paste(code[i,], collapse = "\t"),"\n")}

  tmp <- c(tmp, "\n# Specifications for legal biomass\n#Sex Age Area Step ",paste(startseason:endseason,collapse = " "),"\n")
  leg <- expand.grid(Sex=sexs, Age=(1:ages)-1,  Area=sort(unique(areas$AreaCode ))-1,Step=sort(unique(times$tstep))-1)
  id <- paste(leg[,1],leg[,2],leg[,3],leg[,4], sep="-")
  code <- matrix(0, nrow=nrow(leg), ncol=length(startseason:endseason), dimnames = list(pat=id,year=paste('Y',startseason:endseason,sep='')))
  if(length(unique(gauge3$Fleet))==1) {
    if(unique(gauge3$Fleet)=='X') {
      gauge3$UseArea <- 0
      for(f in unique(fleets$newarea)){
        tgauge <- gauge3[1,]
        tgauge$Fleet <- fleets$fleet[fleets$newarea==f][1]
        tgauge$UseArea <- 1
        gauge3 <- rbind(gauge3, tgauge)
      }
    }}
  gauge4 <- gauge3 %>% filter(UseArea==1) %>% mutate(Area=fleets$newarea[match(Fleet,fleets$fleet)])
  if(nrow(gauge4)==0) warning("There are no areas selected to determine legal biomass on the retention tab")
  for(r in 1:nrow(gauge4)){
    tgau <- gauge4[r,]
    if(tgau$StartSeason=='X') {SS <- startseason}else{SS <- tgau$StartSeason}
    if(tgau$EndSeason=='X') {ES <- endseason} else {ES <- tgau$EndSeason} # ES <-1950
    if(tgau$Sex=='X') {Sx <- sexs}else{Sx <- as.numeric(tgau$Sex)-1}
    if(tgau$Area=='X') {Ar <- sort(unique(fleets$newarea))-1} else {Ar <- as.numeric(tgau$Area)-1}
    if(tgau$TimeStep=='X') {Ts <- sort(unique(times$tstep))-1} else {Ts <- as.numeric(tgau$TimeStep)-1}
    if(tgau$Age=='X') {Ag <-  sort(unique(1:ages))-1} else {Ag <- as.numeric(tgau$Age)-1}
    code[leg$Sex%in%Sx & leg$Age%in%Ag & leg$Area%in%Ar & leg$Step%in%Ts, SS<=Yrs & ES>=Yrs] <- tgau$pos-1
  }

  code <- cbind(leg, code)
  code %<>% arrange(Sex, Age, Area, Step)
  for(i in 1:nrow(code)){ tmp <- c(tmp, paste(code[i,], collapse = " "),"\n")}

  tmp <- c(tmp, "\n# Reference selectivity pattern (This is to set a constant Legal definition)\n")
  ## Set Base LegalBiomass to Legal definition of a male in 1992 which is a min CL of 76 mm
  conslb <- gauge2[gauge3$pos[gauge3$IsConstantLegal==1],][1,]

  if(nsex==2) {
    conslb <- rbind(conslb,conslb)
    Fem <- gauge3$pos[gauge3$IsConstantLegal==1 & gauge3$Sex==1][1]
    Mal <- gauge3$pos[gauge3$IsConstantLegal==1 & gauge3$Sex==2][1]
    if(is.na(Fem)) Fem <- Mal
    if(is.na(Mal)) Mal <- Fem
    if(!is.na(Fem) & !is.na(Mal)) conslb <- gauge2[c(Fem,Mal),]
  }

  for(r in 1:nrow(conslb)){ tmp <- c(tmp, paste(conslb[r,], collapse = "\t"),"\n")}

  tmp <- c(tmp, "\n\n# IsMorph specifications - assignment of unique life stage quality\n")
  dat <- expand.grid(sex=sexs,age=(1:ages)-1, area=sort(unique(areas$AreaCode ))-1, step=sort(unique(times$tstep))-1, state=1)
  if(nrow(iswhite)>0) {
    for(i in 1:nrow(iswhite)){
      dat$state[dat$age==(iswhite$Age[i]-1) & dat$area==(iswhite$Area[i]-1) & dat$step==(iswhite$Tstep[i]-1)] <- 0
    }}
  dat %<>% arrange(sex, age, area, step)
  tmp <- c(tmp, "#Sex Age Area TStep State","\n")
  for(i in 1:nrow(dat)){ tmp <- c(tmp,paste(dat[i,],collapse = " "),"\n")}

  tmp <- c(tmp, "\n# Final check\n123456")

  write.table(tmp, paste(floc,'/SELEXSPEC.DAT',sep=''), sep="", row.names = F, col.names = F, quote=F)

  #### Projection file ####
  print("Building Projection File")

  find <- function(KeyWord, DataFile, Offset){
    KeyWord <- unlist(strsplit(as.character(KeyWord),' '))
    if(length(KeyWord)==1) pos1 <- which(grepl(KeyWord,DataFile[,1]))+Offset
    if(length(KeyWord)==2) pos1 <- which(2==(grepl(KeyWord[1],DataFile[,1])+grepl(KeyWord[2],DataFile[,2])))+Offset
    if(length(KeyWord)==3) pos1 <- which(3==(grepl(KeyWord[1],DataFile[,1])+grepl(KeyWord[2],DataFile[,2])+grepl(KeyWord[3],DataFile[,3])))+Offset
    if(length(KeyWord)==4) pos1 <- which(4==(grepl(KeyWord[1],DataFile[,1])+grepl(KeyWord[2],DataFile[,2])+grepl(KeyWord[3],DataFile[,3])+grepl(KeyWord[4],DataFile[,4])))+Offset
    return(pos1)}


  tmp <- list()
  tmp <- c(tmp, "# Notes\n")
  tmp <- c(tmp, "# Recruitment, movement, growth propotions are as for the last year\n")
  tmp <- c(tmp, "\n# Number of projection years (must be less than the maximum number of projection years)\n")
  tmp <- c(tmp,projectseason,'\n')
  tmp <- c(tmp, "# Selectivity\n")
  tmp <- c(tmp, "# Specifications for gear selectivity (for example impact of escape gaps)\n")

  tdat  <- read.table(paste(floc,'/SELEXSPEC.DAT',sep=''),comment.char = "?",fill=T,blank.lines.skip=T,stringsAsFactors=F,col.names=1:200)
  pos1 <- find(c("#",'Specifications','for','selectivity'), tdat, 2)
  pos2 <- find(c("#",'Selectivity'), tdat, -1)
  tdat <- tdat[pos1:pos2,c(1:4,sum(!is.na(tdat[pos1,]) & tdat[pos1,]!=''))  ]
  for(proj in 2:projectseason){  tdat <- cbind(tdat, nm=tdat[,ncol(tdat)])  }
  colnames(tdat) <- c("Sex","Age","Fleet","Step:",(endseason+1):(endseason+projectseason))
  tmp <- c(tmp, "#",paste(colnames(tdat),collapse = "\t"),"\n")
  for(i in 1:nrow(tdat)){ tmp <- c(tmp, paste(tdat[i,], collapse = "\t"),"\n")}

  tmp <- c(tmp, "\n# Retention\n")
  tmp <- c(tmp, "# Specifications for retention. Fleet = comm comm comm comm comm comm comm comm comm_monitor comm_monitor comm_monitor comm_monitor comm_monitor comm_monitor comm_monitor comm_monitor rec rec rec rec ibss ibss ibss ibss ibss iss iss iss iss\n")
  tdat  <- read.table(paste(floc,'/RETAINSPEC.DAT',sep=''),comment.char = "?",fill=T,blank.lines.skip=T,stringsAsFactors=F,col.names=1:200)
  pos1 <- find(c("#",'Specifications','for','retention'), tdat, 2)
  pos2 <- find(c("#",'retention',"-"), tdat, -1)
  tdat <- tdat[pos1:pos2,c(1:4, sum(!is.na(tdat[pos1,]) & tdat[pos1,]!=''))  ]
  for(proj in 2:projectseason){  tdat <- cbind(tdat, nm=tdat[,ncol(tdat)])  }
  colnames(tdat) <- c("Sex","Age","Fleet","Step:",(endseason+1):(endseason+projectseason))
  tmp <- c(tmp, "#",paste(colnames(tdat),collapse = "\t"),"\n")
  for(i in 1:nrow(tdat)){ tmp <- c(tmp, paste(tdat[i,], collapse = "\t"),"\n")}

  tmp <- c(tmp, "#\n# Specifications for Fleet legal assignment\n")
  tdat  <- read.table(paste(floc,'/SELEXSPEC.DAT',sep=''),comment.char = "?",fill=T,blank.lines.skip=T,stringsAsFactors=F,col.names=1:200)
  pos1 <- find(c("#",'Specifications','for','Fleet'), tdat, 2)
  pos2 <- find(c("#",'Specifications','for','legal'), tdat, -1)
  tdat <- tdat[pos1:pos2,c(1:4, sum(!is.na(tdat[pos1,]) & tdat[pos1,]!=''))  ]
  for(proj in 2:projectseason){  tdat <- cbind(tdat, nm=tdat[,ncol(tdat)])  }
  colnames(tdat) <- c("Sex","Age","Fleet","Step:",(endseason+1):(endseason+projectseason))
  tmp <- c(tmp, "#",paste(colnames(tdat),collapse = "\t"),"\n")
  for(i in 1:nrow(tdat)){ tmp <- c(tmp, paste(tdat[i,], collapse = "\t"),"\n")}

  tmp <- c(tmp, "\n#	Discard	mortality\n")
  tdat  <- read.table(paste(floc,'/CONTROL.DAT',sep=''),comment.char = "?",fill=T,blank.lines.skip=T,stringsAsFactors=F,col.names=1:200)
  tdat[tdat==''&!is.na(tdat)] <- NA
  pos1 <- find(c("#",'Discard','mortality'), tdat, 2)
  pos2 <- find(c("#",'Recruitment_deviations'), tdat, -1)
  tdat <- tdat[pos1:pos2,c(1:3, sum(!is.na(tdat[pos1,]) & tdat[pos1,]!=''))  ]
  for(proj in 2:projectseason){  tdat <- cbind(tdat, nm=tdat[,ncol(tdat)])  }
  colnames(tdat) <- c("Age","Fleet","Step:",(endseason+1):(endseason+projectseason))
  tmp <- c(tmp, "#",paste(colnames(tdat),collapse = "\t"),"\n")
  for(i in 1:nrow(tdat)){ tmp <- c(tmp, paste(tdat[i,], collapse = "\t"),"\n")}

  tdat  <- read.table(paste(floc,'/DATA.DAT',sep=''),comment.char = "?",fill=T,blank.lines.skip=T,stringsAsFactors=F,col.names=1:200)
  pos1 <- find(c("#",'Catch','data'), tdat, 3)
  pos2 <- find(c("#",'Index','data'), tdat, -1)
  Names <- tdat[pos1-1,c(1:4)]
  tdat <- tdat[pos1:pos2,c(1:4)]
  names(tdat) <- Names
  tdat %<>% filter(`#Year`==max(`#Year`)) %>% mutate(prop=as.numeric(catch)/sum(as.numeric(catch))) %>%
    mutate(catch=round(projectcatch*1000*prop,1)) %>% dplyr::select(-prop) %>% mutate(Hrate=dynamics$value[tolower(dynamics$object)=='projectedhr'])

  tmp <- c(tmp, "\n# Specifications for projections (1=Catch;2=HarvestRate)\n",dynamics$value[tolower(dynamics$object)=='whichproject'],"\n#\n# Catch data (kg) / Harvest Rate - Number of observations\n", projectseason*nrow(tdat), "\n")
  tmp <- c(tmp,paste(colnames(tdat), collapse = "\t"), "\n")

  for(i in 1:projectseason){
    tdat$`#Year` <- endseason+i
    for(j in 1:nrow(tdat)){
      tmp <- c(tmp, paste(tdat[j,], collapse = "\t"),"\n")
    }}

  write.table(tmp, paste(floc,'/PROJECTIONS.DAT',sep=''), sep="", row.names = F, col.names = F, quote=F)
  invisible(floc)
}
