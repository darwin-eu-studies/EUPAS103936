# Copyright 2026 European Medicines Agency
#
# This software is developed by the DARWIN EU Coordination Centre
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
# This study code contains unmodified open-source dependencies.

#' Main method to run study phase1
#'
#' @param conn db connection
#' @param cdmDatabaseSchema cdm schema
#' @param resultsDatabaseSchema schema where results are stored
#' @param dbName database name
#' @param cohortIds cohort ids
#' @param studyCohortTableName study cohort table name
#' @param outcomesCohortTableName outcomes cohort table name
#' @param stemTable table prefix
#' @param minCellCount minimum cell count
#'
#' @return none, it will write a zip file to disk
#' @export
runStudyPhase1 <- function(conn,
                           cdmDatabaseSchema,
                           resultsDatabaseSchema,
                           dbName,
                           cohortIds,
                           studyCohortTableName,
                           outcomesCohortTableName,
                           stemTable,
                           minCellCount = 5) {
  tryCatch({
    # Set folder location for temporary results.
    # The final result will be stored in zip file in the main directory -----
    outputDir <- paste0("Results_", dbName)
    if (!dir.exists(outputDir)) {
      dir.create(outputDir)
      lapply(cohortIds, FUN = function(cohortId) {
        dir.create(getCohortFolder(cohortId, outputDir))
      })
    }

    # create logger
    log_file <- file.path(outputDir, paste0("log_", dbName, ".txt"))
    logger <- create.logger()
    logfile(logger) <- log_file
    level(logger) <- "INFO"

    # create cdm reference ----
    cdm <- CDMConnector::cdm_from_con(
      con = conn,
      cdm_schema = cdmDatabaseSchema,
      write_schema = resultsDatabaseSchema
    )

    # collect numbers for 'attrition table'
    attrition <-cdm$person %>%
      tally() %>% collect()
    attrition$source <- "Total in database"

    # Create study cohort 1 and write numbers to attrition table ------
    createCohortResult <- RunCreateCohort(cdm,
                                          cohortTableName = studyCohortTableName,
                                          stemTable = stemTable,
                                          gapEra = 30,
                                          minimum_counts = minCellCount,
                                          attrition_table = attrition,
                                          outputFolder = outputDir,
                                          logger = logger)

    cdm <- createCohortResult$cdm
    studyCohortCounts <- createCohortResult$n

    # check study cohort counts
    if (is.na(studyCohortCounts[1])) {
      error(logger, "Not enough people in study cohort 1 to execute study (less than minimum count).")
      stop("Not enough people in study cohort 1 to execute study (less than minimum count).")
    }

    # Create outcome cohorts
    cdm <- CreateOutcomeCohorts(cdm = cdm, cohortTableName = outcomesCohortTableName, logger = logger)

    # Again read database, now with cohort tables
    cdm <- CDMConnector::cdm_from_con(con = conn,
                                      cdm_schema = cdmDatabaseSchema,
                                      write_schema = resultsDatabaseSchema,
                                      cohort_tables = c(studyCohortTableName, outcomesCohortTableName))

    # Characteristics
    cdm <- PatientCharacteristics(cdm,
                                  studyCohortTableName,
                                  minimum_counts = minCellCount,
                                  cohortId = 1,
                                  outputFolder = outputDir,
                                  logger = logger)

    # Run survival and incidence
    lapply(cohortIds, FUN = function(cohortId) {
      SurvivalPart(cdm, studyCohortTableName, outcomesCohortTableName, cohortId, outputDir, minCellCount, logger)
      GetIncidences(cdm, studyCohortTableName, outcomesCohortTableName, cohortId, outputDir, minCellCount, logger)
    })

    # add metadata
    write.csv(x = cdmSnapshot(cdm), file = file.path(outputDir, "dbinfo.csv"))

    # create a zip file of results
    info(logger, "Create zip file")
    zip::zip(zipfile = paste0("Results_", db_name, "_P1C3001AsthmaBackgroundRates_", format(Sys.Date(), format="%Y%m%d"), ".zip"),
             files = list.files(outputDir, full.names = TRUE))
    unlink(outputDir)
  }, error = function(e) {
    info(logger, .systemInfo())
    error(logger, e)
  }, finally = {
    DBI::dbDisconnect(conn, shutdown = TRUE)
  })
}
