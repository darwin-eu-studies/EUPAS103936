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

#' Main method to run the study phase2
#'
#' @param conn db connection
#' @param cdmDatabaseSchema cdm schema
#' @param resultsDatabaseSchema schema where results are stored
#' @param dbName database name
#' @param cohortIds cohort ids
#' @param studyCohortTableName study cohort table name
#' @param outcomesCohortTableName outcomes cohort table name
#' @param charCohortTableName cohort with characteristics table name
#' @param stemTable table prefix
#' @param minCellCount minimum cell count
#' @param useComorbidities if comorbidities should be used as exclusion criteria
#'
#' @return none, it will write a zip file to disk
#' @export
runStudyPhase3 <- function(conn,
                           cdmDatabaseSchema,
                           resultsDatabaseSchema,
                           dbName,
                           cohortIds,
                           studyCohortTableName,
                           outcomesCohortTableName,
                           charCohortTableName,
                           stemTable,
                           minCellCount = 5) {
  tryCatch({
    # Set folder location for temporary results.
    # The final result will be stored in zip file in the main directory -----
    outputDir <- paste0("Results_Phase3_", dbName)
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

    # create cdm reference, with previously created study cohorts and cohort1 with characteristics ----
    cdm <- CDMConnector::cdm_from_con(con = conn,
                                      cdm_schema = cdmDatabaseSchema,
                                      write_schema = resultsDatabaseSchema,
                                      cohort_tables = c(studyCohortTableName, charCohortTableName))

    # collect numbers for 'attrition table'
    attrition <-cdm$person %>%
      tally() %>% collect()
    attrition$source <- "Total in database"

    # Characteristics and selection of cohorts 4, 5, 6, 7
    result <- PatientCharacteristicsPhase3(cdm,
                                           studyCohortTableName,
                                           charCohortTableName,
                                           cohortIds = cohortIds,
                                           minimum_counts = 5,
                                           attrition = attrition,
                                           dbName = dbName,
                                           outputFolder = outputDir,
                                           logger = logger)
    cdm <- result$cdm
    cohortIds <- result$cohortIds

    # Again read database - CAN THIS BE SKIPPED?
    cdm <- CDMConnector::cdm_from_con(con = conn,
                                      cdm_schema = cdmDatabaseSchema,
                                      write_schema = resultsDatabaseSchema,
                                      cohort_tables = c(studyCohortTableName, outcomesCohortTableName))

    # Run survival, incidence and measurement
    for (cohortId in cohortIds) {

      SurvivalPart(cdm, studyCohortTableName, outcomesCohortTableName, cohortId, outputDir, minCellCount, logger)
      GetIncidences(cdm, studyCohortTableName, outcomesCohortTableName, cohortId, outputDir, minCellCount, logger)

      measurementConceptSets <- getMeasurementConceptSets()
      results1 <- getMeasurementSummary(
        conn,
        cdmDatabaseSchema = cdmDatabaseSchema,
        cohortDatabaseSchema = resultsDatabaseSchema,
        cohortTable = studyCohortTableName,
        measurementConceptSets = measurementConceptSets,
        cohortIds = cohortId,
        groupByConceptId = FALSE,
        useOnlyLatestMeasurementPerPerson = TRUE,
        logger = logger)

      write.csv(results1,
                file.path(getCohortFolder(cohortId, outputDir), "measurement_summary_by_concept_set.csv"),
                na = "")

      results2 <- getMeasurementSummary(
        conn,
        cdmDatabaseSchema = cdmDatabaseSchema,
        cohortDatabaseSchema = resultsDatabaseSchema,
        cohortTable = studyCohortTableName,
        measurementConceptSets = measurementConceptSets,
        cohortIds = cohortId,
        groupByConceptId = TRUE,
        useOnlyLatestMeasurementPerPerson = TRUE,
        logger = logger)

      write.csv(results2,
                file.path(getCohortFolder(cohortId, outputDir), "measurement_summary_by_concept_id.csv"),
                na = "")
    }

    # add metadata
    write.csv(x = cdmSnapshot(cdm), file = file.path(outputDir, "dbinfo.csv"))

    # create a zip file of results
    info(logger, "Create zip file")
    zip::zip(zipfile = paste0("Results_", dbName, "_P1C3001AsthmaBackgroundRates_Phase3_", format(Sys.Date(), format="%Y%m%d"), ".zip"),
             files = list.files(outputDir, full.names = TRUE))
    unlink(outputDir)
  }, error = function(e) {
    info(logger, .systemInfo())
    error(logger, e)
  }, finally = {
    DBI::dbDisconnect(conn, shutdown = TRUE)
  })
}
