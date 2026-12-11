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


test_that("getMeasurementSummary works on Sqlite", {

  con <- DBI::dbConnect(RSQLite::SQLite(), Eunomia::getEunomiaConnectionDetails()$server())

  measurementConceptSets <- getMeasurementConceptSets()

  # fill in the value as number column with some random data
  m <- DBI::dbReadTable(con, "measurement")
  concepts <- unlist(unname(measurementConceptSets))
  m$VALUE_AS_NUMBER <- rpois(nrow(m), lambda = 5)
  m$MEASUREMENT_CONCEPT_ID <- sample(unlist(unname(measurementConceptSets)), nrow(m), replace = TRUE)
  m$UNIT_CONCEPT_ID <- sample(1:2, nrow(m), replace = TRUE)
  DBI::dbWriteTable(con, "measurement", m, overwrite = TRUE)

  # add the concepts to the concept table
  concept <- DBI::dbReadTable(con, "concept")
  concept2 <- dplyr::bind_rows(concept, data.frame(CONCEPT_ID = c(1,2, concepts), CONCEPT_NAME = "test"))
  DBI::dbWriteTable(con, "concept", concept2, overwrite = TRUE)

  # create a test cohort table
  DBI::dbExecute(con, "drop table if exists cohort")
  DBI::dbExecute(con, c("
    CREATE TABLE cohort AS
    SELECT
      1 as cohort_definition_id,
      person_id as subject_id,
      MAX(measurement_date) + 1 as cohort_start_date,
      MAX(measurement_date) + 2 as cohort_end_date
    FROM measurement
    GROUP BY subject_id

    UNION

    SELECT
      2 as cohort_definition_id,
      person_id as subject_id,
      MAX(measurement_date) + 99 as cohort_start_date,
      MAX(measurement_date) + 100 as cohort_end_date
    FROM measurement
    GROUP BY subject_id
    "))


  df <- getMeasurementSummary(con,
                              cdmDatabaseSchema = "main",
                              cohortDatabaseSchema = "main",
                              cohortTable = "cohort",
                              measurementConceptSets = measurementConceptSets,
                              cohortId = NULL,
                              groupByConceptId = FALSE,
                              daysPriorToIndex = 365)

  expect_true(nrow(df) > 1)
  expect_equal(sort(unique(df$cohort_definition_id)) , c(1, 2))
  expect_true(all(df$record_count >= df$distinct_person_count))
  expect_true(all(df$min_value <= df$p10_value) &&
              all(df$p10_value <= df$p25_value) &&
              all(df$p25_value <= df$median_value) &&
              all(df$median_value <= df$p75_value) &&
              all(df$p75_value <= df$p90_value) &&
              all(df$p90_value <= df$max_value))

  expect_false("concept_id" %in% names(df))

  df <- getMeasurementSummary(con,
                              cdmDatabaseSchema = "main",
                              cohortDatabaseSchema = "main",
                              cohortTable = "cohort",
                              measurementConceptSets = measurementConceptSets,
                              cohortId = 1,
                              groupByConceptId = TRUE,
                              daysPriorToIndex = 365,
                              useOnlyLatestMeasurementPerPerson = FALSE)
  expect_true(nrow(df) > 1)
  expect_equal(unique(df$cohort_definition_id) , 1)

  df <- getMeasurementSummary(con,
                              cdmDatabaseSchema = "main",
                              cohortDatabaseSchema = "main",
                              cohortTable = "cohort",
                              measurementConceptSets = measurementConceptSets,
                              cohortId = 1,
                              groupByConceptId = TRUE,
                              daysPriorToIndex = 365,
                              useOnlyLatestMeasurementPerPerson = TRUE)

  expect_true("concept_id" %in% names(df))
  expect_true(nrow(df) > 1)
  expect_true(all(df$record_count == df$distinct_person_count))

  DBI::dbDisconnect(con)
})
