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

#' Create a summary of the measurements.
#'
#' @param con A DBI connection (this includes DatabaseConnector)
#' @param cdmDatabaseSchema The schema in the database where the CDM tables exist
#' @param cohortDatabaseSchema schema where cohort table exists
#' @param cohortTable The name of the cohort table
#' @param measurementConceptSets concept sets for which the measurements will be requested
#' @param cohortIds (Optional) A subset of cohort IDs to use.
#' By default all cohorts will be included and output will be grouped by cohort_id.
#' @param groupByConceptId (Logical) If TRUE the summary will be calculated by individual
#' concept_ids. If FALSE the summaries will be aggregated to the concept set level but still grouped by
#' the unit concept_id since different units cannot be grouped together.
#' @param daysPriorToIndex The days prior to index date to use for the analysis. By default
#' the summary will use data 365 days prior to the cohort index date.
#' @param useOnlyLatestMeasurementPerPerson If TRUE the function will only summarize the
#' most recent measurement for each person withing the lookback period. Only one measurement
#' will be included per person. If FALSE (default) all measurements will be used.
#' @param logger logger object
#'
#' @return measurement summary in a tibble
getMeasurementSummary <- function(con,
                                  cdmDatabaseSchema,
                                  cohortDatabaseSchema,
                                  cohortTable,
                                  measurementConceptSets,
                                  cohortIds = NULL,
                                  groupByConceptId = FALSE,
                                  daysPriorToIndex = 365,
                                  useOnlyLatestMeasurementPerPerson = FALSE,
                                  logger) {

  info(logger, paste0("Get measurement summary, cohortIds: '", paste(cohortIds, collapse = ","), "', groupByConceptId: ", groupByConceptId))

  checkmate::assert_list(measurementConceptSets, types = numeric(), names = "unique")
  checkmate::assertTRUE(DBI::dbIsValid(con))
  checkmate::assertCharacter(cdmDatabaseSchema, len = 1, any.missing = FALSE)
  checkmate::assertCharacter(cohortDatabaseSchema, len = 1, any.missing = FALSE)
  checkmate::assertCharacter(cohortTable, len = 1, any.missing = FALSE)
  checkmate::assertIntegerish(cohortIds, null.ok = TRUE)
  checkmate::assertLogical(useOnlyLatestMeasurementPerPerson, len = 1, any.missing = FALSE)
  checkmate::assertLogical(groupByConceptId, len = 1, any.missing = FALSE)
  checkmate::assertIntegerish(daysPriorToIndex, lower = 0, len = 1, any.missing = FALSE)

  results <- list()
  for (i in seq_along(measurementConceptSets)) {
    conceptSetName <- names(measurementConceptSets)[i]
    conceptIds <- unname(measurementConceptSets[[i]])

    if (is.null(cohortIds)) { cohortIds <- "" }

    sql <- c("
    with measurements AS (
      SELECT * FROM (
        SELECT
            ch.cohort_definition_id,
            m.person_id,
            {@groupByConceptId} ? {m.measurement_concept_id} : {'@conceptSetName'} as concept_id,
            m.unit_concept_id,
            {@groupByConceptId} ? {c1.concept_name} : {'NA'} as concept_name,
            c2.concept_name as unit_concept_name,
            {@useOnlyLatestMeasurementPerPerson} ? {ROW_NUMBER() OVER (PARTITION BY m.person_id ORDER BY m.measurement_date DESC) as rn,}
            CAST(m.value_as_number AS FLOAT) AS value_as_number
        FROM @cdmDatabaseSchema.measurement m
        JOIN @cdmDatabaseSchema.concept c1 ON m.measurement_concept_id = c1.concept_id
        JOIN @cdmDatabaseSchema.concept c2 ON m.unit_concept_id = c2.concept_id
        JOIN @cohortDatabaseSchema.@cohortTable ch
        ON m.person_id = ch.subject_id
        AND m.measurement_date >= DATEADD(day, - @daysPriorToIndex, ch.cohort_start_date)
        AND m.measurement_date < ch.cohort_start_date
        WHERE m.value_as_number IS NOT NULL
        {@cohortIds != ''} ? {AND ch.cohort_definition_id IN (@cohortIds)}
        AND m.measurement_concept_id IN (@conceptIds)
      ) subquery1 {@useOnlyLatestMeasurementPerPerson} ? {WHERE rn = 1}
    ),
    cumulative_sum AS (
      SELECT *,
        SUM(total) OVER( PARTITION BY cohort_definition_id, concept_id, unit_concept_id ORDER BY value_as_number ROWS unbounded preceding) as accumulated
      FROM (
        SELECT
            m.cohort_definition_id,
            m.concept_id,
            m.unit_concept_id,
            m.value_as_number,
            COUNT_BIG(*) AS total
        FROM measurements m
        GROUP BY
            m.cohort_definition_id,
            m.concept_id,
            m.unit_concept_id,
            m.value_as_number
      ) subquery2
    ),
    summary_stats AS (
      SELECT
        m.cohort_definition_id,
        m.concept_id,
        m.unit_concept_id,
        m.concept_name,
        m.unit_concept_name,
        COUNT_BIG(*) AS record_count,
        COUNT(DISTINCT m.person_id) AS distinct_person_count,
        MIN(m.value_as_number) AS min_value,
        MAX(m.value_as_number) AS max_value,
        CAST(AVG(1.0 * m.value_as_number) AS FLOAT) AS mean_value,
        CAST(STDEV(m.value_as_number) AS FLOAT) AS stdev_value
      FROM measurements m
      GROUP BY
        m.cohort_definition_id,
        m.concept_id,
        m.unit_concept_id,
        m.concept_name,
        m.unit_concept_name
    )
    SELECT
      s.cohort_definition_id,
      s.concept_id,
      s.concept_name,
      s.unit_concept_id,
      s.unit_concept_name,
      s.record_count,
      s.distinct_person_count,
      s.mean_value,
      s.stdev_value,
      s.min_value,
      MIN(case when c.accumulated >= .10 * s.record_count then c.value_as_number else s.max_value end) as p10_value,
      MIN(case when c.accumulated >= .25 * s.record_count then c.value_as_number else s.max_value end) as p25_value,
      MIN(case when c.accumulated >= .50 * s.record_count then c.value_as_number else s.max_value end) as median_value,
      MIN(case when c.accumulated >= .75 * s.record_count then c.value_as_number else s.max_value end) as p75_value,
      MIN(case when c.accumulated >= .90 * s.record_count then c.value_as_number else s.max_value end) as p90_value,
      s.max_value
    FROM cumulative_sum c
    JOIN summary_stats s
    ON c.cohort_definition_id = s.cohort_definition_id
      AND c.concept_id = s.concept_id
      AND c.unit_concept_id = s.unit_concept_id
    GROUP BY
      s.cohort_definition_id,
      s.concept_id,
      s.unit_concept_id,
      s.concept_name,
      s.unit_concept_name,
      s.record_count,
      s.distinct_person_count,
      s.min_value,
      s.max_value,
      s.mean_value,
      s.stdev_value;")

    sql <- SqlRender::render(sql,
                             conceptSetName = conceptSetName,
                             groupByConceptId = groupByConceptId,
                             useOnlyLatestMeasurementPerPerson = useOnlyLatestMeasurementPerPerson,
                             daysPriorToIndex = daysPriorToIndex,
                             cdmDatabaseSchema = cdmDatabaseSchema,
                             cohortDatabaseSchema = cohortDatabaseSchema,
                             cohortTable = cohortTable,
                             cohortIds = cohortIds,
                             conceptIds = conceptIds)

    sql <- SqlRender::translate(sql, CDMConnector::dbms(con))
    if(grepl("@", sql)) stop("There are still parameters in the SQL!")
    results[[i]] <- DBI::dbGetQuery(con, sql)
  }

  results <- dplyr::bind_rows(results)

  if (isFALSE(groupByConceptId)) {
    results <- dplyr::rename(results, concept_set = concept_id)
    # drop concept_name if we are grouping by concept sets
    results <- dplyr::select(results, -"concept_name")
  }

  dplyr::tibble(results)
}
