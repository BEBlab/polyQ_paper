
# ============================================================
# LIBRARIES
# ============================================================
library(dplyr)
library(stringr)

# ============================================================
# DATA DIRECTORY
# ============================================================
## --------------------------------------------------------------- bootstrap --
## Find the repository root (the folder that holds data_required/) by walking
## up from wherever R happens to be, so this script runs from the root, from
## its own folder, or from RStudio's Source button, with no absolute path.
local({
  root <- "."
  for (i in 1:5) {
    if (dir.exists(file.path(root, "data_required"))) break
    root <- file.path(root, "..")
  }
  assign("ROOT", normalizePath(root, winslash = "/"), envir = globalenv())
})

data_dir <- file.path(ROOT, "data_required")

# ============================================================
# LOAD POLYQ DATASET
# ============================================================
polyQ_path <- file.path(data_dir, "polyQ_dataset.RData")

if (!file.exists(polyQ_path)) {
  stop("Missing required file: ", polyQ_path)
}

load(polyQ_path)

# ============================================================
# FITNESS RANGE FROM THE FULL DATASET
# ============================================================
full_fitness_IQR <- IQR(
  polyQ_dataset$fitness_norm_to_each_own,
  na.rm = TRUE
)

# ============================================================
# LOAD SYNONYMOUS DATA FROM BOTH DATASETS
# ============================================================
files <- c(
  "25Q_fitness_replicates.RData",
  "45Q_fitness_replicates.RData"
)

file_paths <- file.path(data_dir, files)

missing_files <- file_paths[!file.exists(file_paths)]

if (length(missing_files) > 0) {
  stop(
    "Missing required input file(s):\n",
    paste(missing_files, collapse = "\n")
  )
}

synonymous_list <- lapply(file_paths, function(file) {
  
  env <- new.env()
  loaded_objects <- load(file, envir = env)
  
  if (!"synonymous" %in% loaded_objects) {
    stop(
      "Object 'synonymous' not found in file: ",
      file
    )
  }
  
  env$synonymous
})

synonymous <- bind_rows(synonymous_list)

# ============================================================
# BASIC READ-COUNT FILTER
# ============================================================
synonymous <- synonymous %>%
  filter(
    count_e1_s0 >= 50,
    count_e2_s0 >= 50,
    count_e3_s0 >= 50,
    
    count_e1_s1 >= 1,
    count_e2_s1 >= 1,
    count_e3_s1 >= 1,
    
    !is.na(fitness),
    !is.na(sigma)
  )

# ============================================================
# NORMALIZE SYNONYMOUS SIGMA USING FULL DATASET
# ============================================================
synonymous <- synonymous %>%
  mutate(
    fitness_IQR_full_dataset = full_fitness_IQR,
    sigma_norm_iqr = sigma / fitness_IQR_full_dataset
  )

# ============================================================
# APPLY QUALITY FILTER
# ============================================================
synonymous <- synonymous %>%
  filter(
    sigma_norm_iqr < 0.35
  )

# ============================================================
# CALCULATE POLYQ LENGTH + POLYP STATUS
# ============================================================
synonymous <- synonymous %>%
  mutate(
    # Sequence after the first 16 amino acids
    sequence_after16 = substr(
      aa_seq,
      17,
      nchar(aa_seq)
    ),
    
    # Number of consecutive Qs
    polyQ_length = str_length(
      str_extract(sequence_after16, "^Q+")
    ),
    
    # Remove polyQ tract
    sequence_after_Q = str_remove(
      sequence_after16,
      "^Q+"
    ),
    
    # Identify polyP condition
    polyP_status = case_when(
      str_detect(
        sequence_after_Q,
        "^\\*P{11}"
      ) ~ "nopolyP",
      
      str_detect(
        sequence_after_Q,
        "^P{11}"
      ) ~ "polyP",
      
      TRUE ~ NA_character_
    )
  )

# ============================================================
# KEEP ONLY IDENTIFIABLE POLYQ / POLYP GROUPS
# ============================================================
synonymous <- synonymous %>%
  filter(
    !is.na(polyQ_length),
    !is.na(polyP_status)
  )

# ============================================================
# SUMMARY
# ============================================================
print(summary(synonymous$sigma_norm_iqr))
print(dim(synonymous))
print(table(synonymous$polyP_status, useNA = "ifany"))

# ============================================================
# SAVE OUTPUTS TO DATA DIRECTORY
# ============================================================
save(
  synonymous,
  file = file.path(data_dir, "synonymous.RData")
)

write.csv(
  synonymous,
  file = file.path(data_dir, "synonymous.csv"),
  row.names = FALSE
)
