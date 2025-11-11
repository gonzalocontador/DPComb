#This script is used to generate data for the package.
#It is not included in the package (as the data-raw folder is included in .Rbuildignore)
#Created by ZWu, Feb 11, 2025.


#' Case-Control Study Data for Genetic Association Analysis
#'
#' A simulated dataset for a genetic association study demonstrating data analysis using DPComb.
#' It includes:
#' - A response variable \code{disease_status} with 1000 cases (1) and 1000 controls (0).
#' - 15 binary genetic markers (named \code{marker1} to \code{marker15}).
#'   Markers \code{marker1}–\code{marker5} belong to gene 1 and markers \code{marker6}–\code{marker15} belong to gene 2.
#' - For each marker, a total number of mutations (i.e., value 1) is randomly chosen between 5 and 20.
#' - Associated markers (\code{marker1}–\code{marker3} in gene 1 and \code{marker6}–\code{marker10} in gene 2)
#'   have mutations preferentially occurring in cases (approximately 70% in cases), while the remaining markers have mutations randomly distributed.
#'
#' @details
#' For associated markers, about 70% of mutations are allocated to cases and 30% to controls.
#' For non-associated markers, mutations are randomly assigned among all subjects.
#'
#' @format A data frame with 2000 rows and 16 variables:
#' \describe{
#'   \item{disease_status}{Disease status (1 = case, 0 = control).}
#'   \item{marker1}{Binary mutation indicator for marker 1.}
#'   \item{marker2}{Binary mutation indicator for marker 2.}
#'   \item{marker3}{Binary mutation indicator for marker 3.}
#'   \item{marker4}{Binary mutation indicator for marker 4.}
#'   \item{marker5}{Binary mutation indicator for marker 5.}
#'   \item{marker6}{Binary mutation indicator for marker 6.}
#'   \item{marker7}{Binary mutation indicator for marker 7.}
#'   \item{marker8}{Binary mutation indicator for marker 8.}
#'   \item{marker9}{Binary mutation indicator for marker 9.}
#'   \item{marker10}{Binary mutation indicator for marker 10.}
#'   \item{marker11}{Binary mutation indicator for marker 11.}
#'   \item{marker12}{Binary mutation indicator for marker 12.}
#'   \item{marker13}{Binary mutation indicator for marker 13.}
#'   \item{marker14}{Binary mutation indicator for marker 14.}
#'   \item{marker15}{Binary mutation indicator for marker 15.}
#' }
#'
#' @examples
#' data(case_control)
#' head(case_control)
#'
#' # Example analysis using DPComb:
#' # Combine association p-values by grouping markers within genes.
#'
#' @export
set.seed(123)  # reproducibility

# Total subjects: 2000 (1000 cases and 1000 controls)
n_subjects <- 2000
n_cases <- 1000
n_controls <- 1000

# Create response variable
disease_status <- c(rep(1, n_cases), rep(0, n_controls))

# Initialize data frame with response variable
case_control <- data.frame(disease_status = disease_status)

# Function to simulate a marker vector
simulate_marker <- function(is_associated) {
  total_mut <- sample(5:20, 1)
  marker <- rep(0, n_subjects)
  if (is_associated) {
    # Allocate ~70% mutations to cases and ~30% to controls
    n_mut_cases <- round(0.7 * total_mut)
    n_mut_ctrls <- total_mut - n_mut_cases
    marker[sample(1:n_cases, n_mut_cases)] <- 1
    marker[sample((n_cases+1):n_subjects, n_mut_ctrls)] <- 1
  } else {
    # Randomly assign mutations across all subjects
    marker[sample(1:n_subjects, total_mut)] <- 1
  }
  return(marker)
}

# Simulate markers for gene 1 (markers 1–5):
# Markers 1–3 are associated; markers 4–5 are not.
for (i in 1:5) {
  assoc <- if (i <= 3) TRUE else FALSE
  case_control[[paste0("marker", i)]] <- simulate_marker(assoc)
}

# Simulate markers for gene 2 (markers 6–15):
# Markers 6–10 are associated; markers 11–15 are not.
for (i in 6:15) {
  assoc <- if (i <= 10) TRUE else FALSE
  case_control[[paste0("marker", i)]] <- simulate_marker(assoc)
}

# Optionally, save the data for package use:
save(case_control, file = "data/case_control.rda")
