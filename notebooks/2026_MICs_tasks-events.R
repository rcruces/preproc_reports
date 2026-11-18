
# =========================================================================
# MICs dataset
# Functional memory task accuracy and bias-corrected scores
# =========================================================================
#
# OVERVIEW
#
# This script extracts behavioral performance measures from the functional
# task events.tsv files in the MICs BIDS dataset.
#
# The output contains one row per participant and session, including:
#
#   - Mean accuracy for four functional memory tasks:
#       MST2, Episodic, Semantic, and Spatial.
#   - Bias-corrected pattern separation (BPS) and pattern completion (BPC)
#       scores derived from the MST2 task.
#
# Task accuracy scores range from 0 to 1, where higher values indicate
# better performance. BPS and BPC are difference scores and can range
# from -1 to 1.
#
# -------------------------------------------------------------------------
# TASK DESCRIPTIONS
#
# MST2: Mnemonic Similarity / Discrimination Task
#
# A recognition memory task designed to assess participants' ability to
# distinguish previously encountered objects from similar objects and
# novel objects.
#
# Performance is reported as mean accuracy.
# Additionally, bias-corrected pattern separation (BPS) and pattern
# completion (BPC) scores are calculated from the MST2 responses.
#
# Reference:
# Li, Q., Tavakol, S., Royer, J., Larivière, S., Vos De Wael, R.,
# Park, B. Y., ... & Bernhardt, B. C. (2021).
# Atypical neural topographies underpin dysfunctional pattern separation
# in temporal lobe epilepsy.
# Brain, 144(8), 2486-2498. https://doi.org/10.1093/brain/awab121
#
# Stark, S. M., Yassa, M. A., Lacy, J. W., & Stark, C. E. (2013).
# A task to assess behavioral pattern separation (BPS) in humans:
# Data from healthy aging and mild cognitive impairment.
# Neuropsychologia, 51(12), 2442-2449. https://doi.org/10.1016/j.neuropsychologia.2012.12.014
#
#
# Episodic: Episodic Retrieval Task
#
# Assesses episodic memory retrieval. Participants are asked to identify
# pairs of objects that were previously presented during the encoding phase.
#
# Performance is reported as mean accuracy (0-1).
#
# Reference:
# Cabalo, D. G., DeKraker, J., Royer, J., Xie, K., Tavakol, S.,
# Rodríguez-Cruces, R., ... & Bernhardt, B. C. (2024).
# Differential reorganization of episodic and semantic memory systems
# in epilepsy-related mesiotemporal pathology. https://doi.org/10.1093/brain/awae197
# Brain, 147(11), 3918-3932.
#
#
# Semantic: Semantic Retrieval Task
#
# Assesses semantic memory retrieval. Participants are asked to identify
# the object that is most conceptually related to a given prime object.
#
# Performance is reported as mean accuracy (0-1).
#
# Reference:
# Cabalo, D. G., DeKraker, J., Royer, J., Xie, K., Tavakol, S.,
# Rodríguez-Cruces, R., ... & Bernhardt, B. C. (2024).
# Differential reorganization of episodic and semantic memory systems
# in epilepsy-related mesiotemporal pathology.
# Brain, 147(11), 3918-3932.
#
#
# Spatial: Spatial Discrimination Task
#
# Assesses memory for spatial configurations. Participants are presented
# with three objects, and the spatial configuration of these objects is
# manipulated (e.g., changes in the distances between objects or rotations).
#
# Performance is reported as mean accuracy (0-1).
#
# Reference:
# Tavakol, S., Li, Q., Royer, J., Vos de Wael, R., Larivière, S., Lowe, A.,
# ... & Bernhardt, B. (2021).
# A structure-function substrate of memory for spatial configurations
# in medial and lateral temporal cortices.
# Cerebral Cortex, 31(7), 3213-3225. https://doi.org/10.1093/cercor/bhab001
#
#
# BIAS-CORRECTED MST2 SCORES
# -------------------------------------------------------------------------
#
# Both BPS and BPC are calculated using the MST2 trial responses.
# These scores are difference measures that account for responses to
# novel (new) trials.
#
# BPS: Bias-Corrected Pattern Separation
# BPS = P(similar | similar) - P(similar | new)
#
# This score measures the difference in the probability of responding
# "similar" to similar versus new trials.
#
# Interpretation:
#   Positive BPS: "similar" responses are more frequent for similar
#                 trials than for new trials, indicating discrimination.
#
#   BPS = 0:      "similar" responses occur at the same rate for similar
#                 and new trials, indicating no discrimination based
#                 on this response.
#
#   Negative BPS: "similar" responses are more frequent for new trials
#                 than for similar trials, indicating a reversed
#                 response pattern.
#
#
# BPC: Bias-Corrected Pattern Completion
# BPC = P(old | similar) - P(old | new)
#
# This score measures the difference in the probability of responding
# "old" to similar versus new trials.
#
# Interpretation:
#   Positive BPC: "old" responses are more frequent for similar trials
#                 than for new trials.
#
#   BPC = 0:      "old" responses occur at the same rate for similar
#                 and new trials.
#
#   Negative BPC: "old" responses are more frequent for new trials
#                 than for similar trials, indicating a reversed
#                 response pattern.
#
# Note:
# BPS and BPC are difference scores, not overall task accuracy measures.
# Negative values should be retained and should not automatically be
# interpreted as impaired memory performance.
#
# -------------------------------------------------------------------------
# OUTPUT VARIABLES
#
# participant_id          : Participant identifier (without the "sub-" prefix).
# session_id              : Session identifier (without the "ses-" prefix).
# ID                      : Combined participant-session identifier.
# moca                    : Montreal Cognitive Assessment total score.
# epitrack                : EpiTrack total score.
# epitrack_age_corrected  : Age-corrected EpiTrack total score.
# episodic                : Overall episodic memory accuracy (%), calculated across all valid trials (easy and difficult).
# episodic_easy           : Episodic memory accuracy (porportion 0-1) in easy trials.
# episodic_difficult      : Episodic memory accuracy (porportion 0-1) in difficult trials.
# episodic_time           : Overall mean reaction time (seconds) across trials with available response times (easy and difficult).
# episodic_easy_time      : Mean reaction time (seconds) in easy trials.
# episodic_difficult_time : Mean reaction time (seconds) in difficult trials.
# semantic                : Overall semantic memory accuracy (porportion 0-1), calculated across all valid trials (easy and difficult).
# semantic_easy           : Semantic memory accuracy (porportion 0-1) in easy trials.
# semantic_difficult      : Semantic memory accuracy (porportion 0-1) in difficult trials.
# semantic_time           : Overall mean reaction time (s) across trials with available response times (easy and difficult).
# semantic_easy_time      : Mean reaction time (seconds) in easy trials.
# semantic_difficult_time : Mean reaction time (seconds) in difficult trials.
# spatial                 : Overall spatial memory accuracy (%), calculated across all valid trials (easy and difficult).
# spatial_easy            : Spatial memory accuracy (%) in easy trials.
# spatial_difficult       : Spatial memory accuracy (%) in difficult trials.
# spatial_time            : Overall mean reaction time (s) across trials with available response times (easy and difficult).
# spatial_easy_time       : Mean reaction time (s) in easy trials.
# spatial_difficult_time  : Mean reaction time (s) in difficult trials.
# mst2      : Mean MST2 accuracy, calculated as the proportion of trials in which the participant's response matches the expected trial type.
# mst2_time : Mean MST2 reaction time (s) across trials with available response times.
# task_BPS  : Bias-corrected pattern separation score.
# task_BPC  : Bias-corrected pattern completion score.
#
# Missing task files, unavailable scores, or measures with no valid data
# are represented as NA.
#
# =========================================================================

# ----------------------------------------------------------------------
# MICs dataset
# Functional task accuracy and group table generation
# ----------------------------------------------------------------------
# Working directory
rawdata <- "/data_/mica3/BIDS_MICs/rawdata"
setwd(rawdata)

# ----------------------------------------------------------------------
# Helper functions
# ----------------------------------------------------------------------
####  Safe mean: return numeric NA if no valid observations  #### 
safe_mean <- function(x) {
  # Handle logical values (e.g., TRUE/FALSE accuracy)
  if (is.logical(x)) {x <- as.numeric(x)}
  # Convert empty strings to NA
  if (is.character(x)) {x[x == ""] <- NA}
  # Convert factors safely
  if (is.factor(x)) {x <- as.character(x)}
  # Return NA if no valid observations
  if (length(x) == 0 || all(is.na(x))) {return(NA_real_)}
  mean(as.numeric(x), na.rm = TRUE)
}

# Read TSV file
read_events <- function(task, subid, sesid) {
  func <- file.path(rawdata, subid, sesid, "func")
  filename <- paste0(subid, "_", sesid, "_task-", task, "_events.tsv")
  filepath <- file.path(func, filename)
  if (!file.exists(filepath)) { message("[MISSING] ", subid, " ", sesid, " ", task) 
    return(NULL)}
  read.delim(filepath, sep = "\t", check.names = TRUE)
}

# ----------------------------------------------------------------------
####  Calculate mean accuracy  #### 
get_accu <- function(data, task) {
  # Overall accuracy is calculated from pooled trial-level responses, not by
  # averaging the easy and difficult accuracy percentages. Therefore, it may
  # differ from their unweighted average when the number of valid trials
  # differs between conditions.
  
  # Overall reaction time is calculated as the mean of all available trial-level
  # response times, not by averaging the easy and difficult condition means.
  # Therefore, it may differ from their unweighted average when the number of
  # trials with available response times differs between conditions.

  # Reaction-time measures include trials regardless of response accuracy.
  # Missing response times are excluded from the mean.
  
  # Empty vector
  results <- rep(NA_real_, 6)
  if (is.null(data)) {return(results)}
  if (task == "MST2") {
    if (!all(c("trial_type", "subject.response", "response_time") %in% names(data))) {return(results)}
    results[1] <- safe_mean(as.character(data$trial_type) == as.character(data[["subject.response"]]))
    results[2] <- safe_mean(data$response_time)
  } 
    else {
    if (!all(c("trial_type", "accuracy", "response_time") %in% names(data))) {return(results)}
    
    # Easy/Difficult trials
    ind.D <- which(data$trial_type == "D")
    ind.E <- which(data$trial_type == "E")
    
    # Global
    results[1] <- safe_mean(data$accuracy)
    results[2] <- safe_mean(data$response_time)
    
    # Easy trials
    results[3] <- safe_mean(data$accuracy[ind.E])
    results[4] <- safe_mean(data$response_time[ind.E])
    
    # Difficult trials
    results[5] <- safe_mean(data$accuracy[ind.D])
    results[6] <- safe_mean(data$response_time[ind.D])
    
    }
   return(results)
}

# ----------------------------------------------------------------------
####  Calculate Bias Corrected Pattern Separation and Completion  #### 
get_bcp <- function(data) {
  if (is.null(data)) { return(c(BPS = NA_real_, BPC = NA_real_))}
  if (!all(c("trial_type", "subject.response") %in% names(data))) {
    return(c(BPS = NA_real_, BPC = NA_real_))}
  
  # BPS = pattern separation scores
  p.sim <- which(data$trial_type == "similar")
  p.new <- which(data$trial_type == "new")
  
  # BPS = P(similar|similar) - P(similar|new)
  BPS <- safe_mean(
    as.character(data$subject.response[p.sim]) ==
      as.character(data$trial_type[p.sim])) -
    safe_mean(data$subject.response[p.new] == "similar")
  
  # BPC = P(old|similar) - P(old|new)
  BPC <- safe_mean(data$subject.response[p.sim] == "old") -
    safe_mean(data$subject.response[p.new] == "old")
  bcp <- c(BPS = BPS, BPC = BPC)
  return(bcp)
}

# ----------------------------------------------------------------------
# Get subjects
subs <- list.files(rawdata, pattern = "^sub-")

# ----------------------------------------------------------------------
# Define output column names
task.names <- c(
  "mst2", "mst2_time",
  "episodic", "episodic_time","episodic_easy", "episodic_easy_time", "episodic_difficult", "episodic_difficult_time",
  "semantic", "semantic_time","semantic_easy", "semantic_easy_time","semantic_difficult", "semantic_difficult_time",
  "spatial", "spatial_time","spatial_easy", "spatial_easy_time","spatial_difficult", "spatial_difficult_time"
)

# Collect results
results <- list()
k <- 0L

for (i in seq_along(subs)) {
  
  ses <- list.files(
    file.path(rawdata, subs[i]),
    pattern = "^ses-"
  )
  
  for (j in seq_along(ses)) {
    
    # Read each task once
    mst2 <- read_events("MST2", subs[i], ses[j])
    retrieval <- read_events("retrieval", subs[i], ses[j])
    semantic <- read_events("semantic", subs[i], ses[j])
    spatial <- read_events("spatial", subs[i], ses[j])
    
    # Calculate metrics
    accu <- c(
      get_accu(mst2, "MST2")[1:2],
      get_accu(retrieval, "retrieval"),
      get_accu(semantic, "semantic"),
      get_accu(spatial, "spatial")
    )
    
    # Calculate BPS/BPC using already-read MST2
    bcp <- get_bcp(mst2)
    
    # Store results
    k <- k + 1L
    
    results[[k]] <- data.frame(
      participant_id = subs[i],
      session_id = ses[j],
      as.list(setNames(unname(accu), task.names)),
      task_BPS = unname(bcp["BPS"]),
      task_BPC = unname(bcp["BPC"]),
      check.names = FALSE
    )
  }
}

# Combine once
if (length(results)) {
  task.data <- do.call(rbind, results)
  rownames(task.data) <- NULL
}

# ----------------------------------------------------------------------
# Clean IDs
task.data$participant_id <- sub("^sub-", "", task.data$participant_id)
task.data$session_id <- sub("^ses-0", "", task.data$session_id)

# Create variable ID
task.data$id <- paste0(task.data$participant_id,"-0",task.data$session_id)

# Save new database
timestamp <- format(Sys.Date(), "%Y-%m-%d")
write.table(task.data, file = paste0("/data_/mica3/BIDS_MICs/rawdata/participants_",timestamp,"_tasks-events.tsv"), sep = "\t", quote = TRUE, row.names = FALSE, na = "n/a" )

# ----------------------------------------------------------------------
# Validation
# ----------------------------------------------------------------------
str(task.data)

# Missing values
colSums(is.na(task.data))

# Duplicated IDs
sum(duplicated(task.data$ID))

# Accuracy and BPS/BPC distributions
summary(task.data[, 3:8])

# Identify subjects with weird identifications (sub or ses)
task.data[!nchar(as.character(task.data$ID)) == 7,c("participant_id", "session_id")]
