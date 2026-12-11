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

#' Get incidence rates
#'
#' @param cdm cdm reference object
#' @param studyCohortTableName name of study cohort table
#' @param outcomesCohortTableName name of outcomes cohort table
#' @param cohortId Cohort for which analyses will be done, valid values 1,2 and 3
#' @param outputFolder output folder
#' @param minimum_counts min count
#' @param logger logger object
#'
GetIncidences <- function(cdm,
                          studyCohortTableName,
                          outcomesCohortTableName,
                          cohortId,
                          outputFolder,
                          minimum_counts = 5,
                          logger) {

  info(logger, paste0("Start GetIncidences for cohortId:", cohortId))

  # Cohorts for Incidence
  # Severe asthma in first and second year

  cdm$severe_asthma_observations <- cdm[[studyCohortTableName]] %>%
    filter(cohort_definition_id == cohortId) %>%
    left_join(cdm$observation_period,by = c("subject_id"="person_id")) %>%
    select(cohort_definition_id, subject_id, cohort_start_date, observation_period_end_date)

  numRecords <- cdm$severe_asthma_observations %>%
    dplyr::tally() %>%
    dplyr::pull(n)

  if (numRecords > 0) {
    cdm$severe_asthma_by_year <-
      union_all(
        # Year 1
        cdm$severe_asthma_observations %>%
          mutate(cohort_end_date = case_when(cohort_start_date + days(365) > as.Date(observation_period_end_date) ~ observation_period_end_date,
                                             cohort_start_date + days(365) <= as.Date(observation_period_end_date) ~ cohort_start_date + days(365)),
                 cohort_definition_id = 1),
        # Year 2
        cdm$severe_asthma_observations %>%
          filter(as.Date(observation_period_end_date) - cohort_start_date > 365) %>%
          mutate(cohort_start_date = cohort_start_date + days(365),
                 cohort_end_date = case_when(cohort_start_date + days(365) > as.Date(observation_period_end_date) ~ observation_period_end_date,
                                             cohort_start_date + days(365) <= as.Date(observation_period_end_date) ~ cohort_start_date + days(365)),
                 cohort_definition_id = 2)) %>%
      select(-observation_period_end_date)

    # add count
    severe_asthma_by_year_counts <- cdm$severe_asthma_by_year %>%
      dplyr::group_by(.data$cohort_definition_id) %>%
      dplyr::summarise(
        number_records = dplyr::n(),
        number_subjects = dplyr::n_distinct(.data$subject_id),
        .groups = "drop"
      )

    # add set
    severe_asthma_by_year_set <- cdm$severe_asthma_by_year %>%
      dplyr::select("cohort_definition_id") %>%
      dplyr::distinct() %>%
      mutate(cohort_name = case_when(cohort_definition_id == 1 ~ "Year1",
                                     cohort_definition_id == 2 ~ "Year2"))

    cdm$severe_asthma_by_year <- CDMConnector::newGeneratedCohortSet(cohortRef = cdm$severe_asthma_by_year,
                                                                     cohortSetRef = severe_asthma_by_year_set,
                                                                     cohortCountRef = severe_asthma_by_year_counts)

    # Incidence over whole period, overall and by year. For first and second year after study entry.
    cdm <- generateDenominatorCohortSet(
      cdm = cdm,
      name = "denominator_y1",
      cohortDateRange = NULL,
      ageGroup = list(c(12, 17),
                      c(18, 64),
                      c(65, 74),
                      c(75, 80),
                      c(12, 80)),
      sex = c("Male","Female","Both"),
      daysPriorHistory = 0,
      strataTable = "severe_asthma_by_year",
      strataCohortId = 1
    )

    inc_y1 <- estimateIncidence(
      cdm = cdm,
      denominatorTable = "denominator_y1",
      outcomeTable = outcomesCohortTableName,
      interval = c("years","overall"),
      completeDatabaseIntervals = FALSE,
      minCellCount = minimum_counts,
      outcomeWashout = 0,
      repeatedEvents = FALSE,
      temporary = FALSE
    )
    cdm <- generateDenominatorCohortSet(
      cdm = cdm,
      name = "denominator_y2",
      cohortDateRange = NULL,
      ageGroup = list(c(12, 17),
                      c(18, 64),
                      c(65, 74),
                      c(75, 80),
                      c(12, 80)),
      sex = c("Male","Female","Both"),
      daysPriorHistory = 0,
      strataTable = "severe_asthma_by_year",
      strataCohortId = 2
    )

    inc_y2 <- estimateIncidence(
      cdm = cdm,
      denominatorTable = "denominator_y2",
      outcomeTable = outcomesCohortTableName,
      interval = c("years","overall"),
      completeDatabaseIntervals = FALSE,
      minCellCount = minimum_counts,
      outcomeWashout = 0,
      repeatedEvents = FALSE,
      temporary = FALSE
    )

    # export incidence results
    write.csv(inc_y1, file.path(getCohortFolder(cohortId, outputFolder),
                              getIncidenceFileName(unique(inc_y1$cdm_name), 1)))
    write.csv(inc_y2, file.path(getCohortFolder(cohortId, outputFolder),
                              getIncidenceFileName(unique(inc_y2$cdm_name), 2)))

    # Incidence in pre-pandemic period. For first and second year after study entry.
    cdm <- generateDenominatorCohortSet(
      cdm = cdm,
      name = "denominator_y1_pre",
      cohortDateRange = as.Date(c("2015-01-01", "2019-12-31")),
      ageGroup = list(c(12, 17),
                      c(18, 64),
                      c(65, 74),
                      c(75, 80),
                      c(12, 80)),
      sex = c("Male","Female","Both"),
      daysPriorHistory = 0,
      strataTable = "severe_asthma_by_year",
      strataCohortId = 1,
      strataRequirementsAtEntry = FALSE
    )

    inc_y1_pre <- estimateIncidence(
      cdm = cdm,
      denominatorTable = "denominator_y1_pre",
      outcomeTable = outcomesCohortTableName,
      interval = c("overall"),
      completeDatabaseIntervals = FALSE,
      minCellCount = minimum_counts,
      outcomeWashout = 0,
      repeatedEvents = FALSE,
      temporary = FALSE
    )
    cdm <- generateDenominatorCohortSet(
      cdm = cdm,
      name = "denominator_y2_pre",
      cohortDateRange = as.Date(c("2015-01-01", "2019-12-31")),
      ageGroup = list(c(12, 17),
                      c(18, 64),
                      c(65, 74),
                      c(75, 80),
                      c(12, 80)),
      sex = c("Male","Female","Both"),
      daysPriorHistory = 0,
      strataTable = "severe_asthma_by_year",
      strataCohortId = 2,
      strataRequirementsAtEntry = FALSE
    )

    inc_y2_pre <- estimateIncidence(
      cdm = cdm,
      denominatorTable = "denominator_y2_pre",
      outcomeTable = outcomesCohortTableName,
      interval = c("overall"),
      completeDatabaseIntervals = FALSE,
      minCellCount = minimum_counts,
      outcomeWashout = 0,
      repeatedEvents = FALSE,
      temporary = FALSE
    )
    # Incidence in pandemic period. For first and second year after study entry.
    cdm <- generateDenominatorCohortSet(
      cdm = cdm,
      name = "denominator_y1_pan",
      cohortDateRange = as.Date(c("2020-01-01", "2022-12-31")),
      ageGroup = list(c(12, 17),
                      c(18, 64),
                      c(65, 74),
                      c(75, 80),
                      c(12, 80)),
      sex = c("Male","Female","Both"),
      daysPriorHistory = 0,
      strataTable = "severe_asthma_by_year",
      strataCohortId = 1,
      strataRequirementsAtEntry = FALSE
    )

    inc_y1_pan <- estimateIncidence(
      cdm = cdm,
      denominatorTable = "denominator_y1_pan",
      outcomeTable = outcomesCohortTableName,
      interval = c("overall"),
      completeDatabaseIntervals = FALSE,
      minCellCount = minimum_counts,
      outcomeWashout = 0,
      repeatedEvents = FALSE,
      temporary = FALSE
    )
    cdm <- generateDenominatorCohortSet(
      cdm = cdm,
      name = "denominator_y2_pan",
      cohortDateRange = as.Date(c("2020-01-01", "2022-12-31")),
      ageGroup = list(c(12, 17),
                      c(18, 64),
                      c(65, 74),
                      c(75, 80),
                      c(12, 80)),
      sex = c("Male","Female","Both"),
      daysPriorHistory = 0,
      strataTable = "severe_asthma_by_year",
      strataCohortId = 2,
      strataRequirementsAtEntry = FALSE
    )

    inc_y2_pan <- estimateIncidence(
      cdm = cdm,
      denominatorTable = "denominator_y2_pan",
      outcomeTable = outcomesCohortTableName,
      interval = c("overall"),
      completeDatabaseIntervals = FALSE,
      minCellCount = minimum_counts,
      outcomeWashout = 0,
      repeatedEvents = FALSE,
      temporary = FALSE
    )

    # Incidence rates specific for this study:
    # First year of follow-up
    # Total period, all ages, both sexes
    tot_y1<-  inc_y1 %>% filter(analysis_interval=="overall") %>%
      mutate(analysis_interval = "Total study period") %>%
      select(analysis_interval, denominator_sex, denominator_age_group, n_persons, person_years,outcome_cohort_name, outcome_cohort_id, n_events,
             incidence_100000_pys, incidence_100000_pys_95CI_lower,incidence_100000_pys_95CI_upper)

    # Pre-pandemic
    pre_y1 <-  inc_y1_pre %>%
      mutate(analysis_interval = "Pre-pandemic") %>%
      select(analysis_interval, denominator_sex, denominator_age_group, n_persons, person_years,outcome_cohort_name,outcome_cohort_id, n_events,
             incidence_100000_pys, incidence_100000_pys_95CI_lower,incidence_100000_pys_95CI_upper)

    # Pandemic
    pan_y1 <-  inc_y1_pan %>%
      mutate(analysis_interval = "Pandemic") %>%
      select(analysis_interval, denominator_sex, denominator_age_group, n_persons, person_years,outcome_cohort_name,outcome_cohort_id, n_events,
             incidence_100000_pys, incidence_100000_pys_95CI_lower,incidence_100000_pys_95CI_upper)

    all_y1 <- bind_rows(tot_y1,pre_y1,pan_y1) %>%
      arrange(outcome_cohort_id, desc(analysis_interval), denominator_sex, denominator_age_group) %>%
      select(-outcome_cohort_id) %>%
      mutate(fu_interval = "First year")

    # Second year of follow-up
    # Total period, all ages, both sexes
    tot_y2<-  inc_y2 %>% filter(analysis_interval=="overall") %>%
      mutate(analysis_interval = "Total study period") %>%
      select(analysis_interval, denominator_sex, denominator_age_group, n_persons, person_years,outcome_cohort_name, outcome_cohort_id, n_events,
             incidence_100000_pys, incidence_100000_pys_95CI_lower,incidence_100000_pys_95CI_upper)

    # Pre-pandemic
    pre_y2 <-  inc_y2_pre %>%
      mutate(analysis_interval = "Pre-pandemic") %>%
      select(analysis_interval, denominator_sex, denominator_age_group, n_persons, person_years,outcome_cohort_name,outcome_cohort_id, n_events,
             incidence_100000_pys, incidence_100000_pys_95CI_lower,incidence_100000_pys_95CI_upper)

    # Pandemic
    pan_y2 <-  inc_y2_pan %>%
      mutate(analysis_interval = "Pandemic") %>%
      select(analysis_interval, denominator_sex, denominator_age_group, n_persons, person_years,outcome_cohort_name,outcome_cohort_id, n_events,
             incidence_100000_pys, incidence_100000_pys_95CI_lower,incidence_100000_pys_95CI_upper)

    all_y2 <- bind_rows(tot_y2,pre_y2,pan_y2) %>%
      arrange(outcome_cohort_id, desc(analysis_interval), denominator_sex, denominator_age_group,) %>%
      select(-outcome_cohort_id) %>%
      mutate(fu_interval = "Second year")

    incidence_overall <- bind_rows(all_y1,all_y2)
    write.csv(incidence_overall, paste0(getCohortFolder(cohortId, outputFolder), "/incidence_overall.csv"), na = "")
  }
}
