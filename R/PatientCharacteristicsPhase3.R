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

#' Add characteristics to the study cohort.
#'
#' @param cdm cdm reference object
#' @param studyCohortTableName study cohort table name
#' @param charCohortTableName cohort with characteristics table name
#' @param cohortIds cohort ids
#' @param minimum_counts min count # It seems this parameter is not used. We don't do any reporting. Should the cohort not be generated when < 5 persons?
#' @param attrition attrition table
#' @param dbName database name
#' @param outputFolder output folder
#' @param logger logger object
#'
#' @return a list with the updated cdm object and the cohortIds
#'
PatientCharacteristicsPhase3 <- function(cdm,
                                         studyCohortTableName,
                                         charCohortTableName,
                                         cohortIds,
                                         minimum_counts = 5,
                                         attrition,
                                         dbName,
                                         outputFolder,
                                         logger) {

  info(logger, "Generate characteristics phase3")

  # 11 selected comorbidities 365 days
  path <- system.file("characteristicsJSON4", package = "P1C3001AsthmaBackgroundRates")
  cdm <- CDMConnector::generateCohortSet(
    cdm,
    readCohortSet(path = path),
    name = "characteristics_4",
    computeAttrition = FALSE,
    overwrite = TRUE
  )

  cdm[[charCohortTableName]] <- cdm[[charCohortTableName]]%>%
    PatientProfiles::addCohortIntersectFlag(
      cdm=cdm,
      targetCohortTable = "characteristics_4",
      window = list(c(-365,0)),
      nameStyle = "{cohort_name}"
    )

  info(logger, "Create two extra inclusion variables")

  cdm[[charCohortTableName]] <- cdm[[charCohortTableName]] %>%
    dplyr::mutate(
      inclusion2 = ifelse(
        cardiovascular2 == 0 &
        gastrointestinal2 == 0 &
        hepatic2 == 0 &
        renal2 == 0 &
        neurological2 == 0 &
        musculoskeletal2 == 0 &
        infectious2 == 0 &
        endocrine2 == 0 &
        metabolic2 == 0 &
        hematological2 == 0 &
        psychiatric2 == 0 &
        tbc == 0 &
        acute_liver_disease == 0 &
        alcohol_drug_abuse == 0 &
        urti == 0 &
        lrti == 0 &
        methotrexate == 0 &
        cyclosporine == 0 &
        copd_in_history == 0 &
        bronchiectasis_in_history == 0 &
        pulmonary_fibrosis_in_history == 0 &
        lung_cancer_in_history == 0 &
        cancer_in_history == 0 &
        anaphylaxis_in_history == 0 &
        hiv_in_history == 0 &
        hepatitis_b_in_history == 0 &
        hepatitis_c_in_history == 0 &
        tobacco_dependency_syndrome_in_history == 0 &
        smoking == 0, 1,0),
      inclusion3 = ifelse(
        tbc == 0 &
        acute_liver_disease == 0 &
        alcohol_drug_abuse == 0 &
        urti == 0 &
        lrti == 0 &
        methotrexate == 0 &
        cyclosporine == 0 &
        copd_in_history == 0 &
        bronchiectasis_in_history == 0 &
        pulmonary_fibrosis_in_history == 0 &
        lung_cancer_in_history == 0 &
        cancer_in_history == 0 &
        anaphylaxis_in_history == 0 &
        hiv_in_history == 0 &
        hepatitis_b_in_history == 0 &
        hepatitis_c_in_history == 0 &
        tobacco_dependency_syndrome_in_history == 0 &
        smoking == 0, 1, 0)
    )


  cdm[[charCohortTableName]] <- cdm[[charCohortTableName]] %>% CDMConnector::computeQuery()
  cdm$cohort2_with_char <- cdm[[charCohortTableName]] %>% dplyr::filter(inclusion == 1) %>% mutate(cohort_definition_id = 2) %>% CDMConnector::computeQuery()
  cdm$cohort3_with_char <- cdm[[charCohortTableName]] %>% dplyr::filter(inclusion == 0) %>% mutate(cohort_definition_id = 3) %>% CDMConnector::computeQuery()

  cdm$cohort4_with_char <- cdm[[charCohortTableName]] %>% dplyr::filter(inclusion2 == 1) %>% mutate(cohort_definition_id = 4) %>% CDMConnector::computeQuery()
  cdm$cohort5_with_char <- cdm[[charCohortTableName]] %>% dplyr::filter(inclusion2 == 0) %>% mutate(cohort_definition_id = 5) %>% CDMConnector::computeQuery()

  cdm$cohort6_with_char <- cdm[[charCohortTableName]] %>% dplyr::filter(inclusion3 == 1) %>% mutate(cohort_definition_id = 6) %>% CDMConnector::computeQuery()
  cdm$cohort7_with_char <- cdm[[charCohortTableName]] %>% dplyr::filter(inclusion3 == 0) %>% mutate(cohort_definition_id = 7) %>% CDMConnector::computeQuery()

  numCohort1 <- as.integer(cdm[[charCohortTableName]] %>% dplyr::tally() %>% dplyr::pull(n))
  numCohort2 <- as.integer(cdm$cohort2_with_char %>% dplyr::tally() %>% dplyr::pull(n))
  numCohort3 <- as.integer(cdm$cohort3_with_char %>% dplyr::tally() %>% dplyr::pull(n))
  numCohort4 <- as.integer(cdm$cohort4_with_char %>% dplyr::tally() %>% dplyr::pull(n))
  numCohort5 <- as.integer(cdm$cohort5_with_char %>% dplyr::tally() %>% dplyr::pull(n))
  numCohort6 <- as.integer(cdm$cohort6_with_char %>% dplyr::tally() %>% dplyr::pull(n))
  numCohort7 <- as.integer(cdm$cohort7_with_char %>% dplyr::tally() %>% dplyr::pull(n))

  # Write attrition
  study_cohort <- data.frame(n = unlist(lapply(c(numCohort1, numCohort2, numCohort3, numCohort4, numCohort5, numCohort6, numCohort7),
                                               FUN = function(x) if_else(x < minimum_counts & x > 0, NA, x))),
                             source = paste("Persons in cohort", c(1:7)))
  attrition <- rbind(attrition, study_cohort)
  write.csv(attrition, paste0(outputFolder, "/attrition_phase3.csv"))

  cdm$all_cohorts_with_char <- cdm[[charCohortTableName]] %>%
    dplyr::union_all(cdm$cohort4_with_char) %>%
    dplyr::union_all(cdm$cohort5_with_char) %>%
    dplyr::union_all(cdm$cohort6_with_char) %>%
    dplyr::union_all(cdm$cohort7_with_char)

  if (numCohort4 < minimum_counts) {
    cohortIds <- setdiff(cohortIds, 4)
  }
  if (numCohort5 < minimum_counts) {
    cohortIds <- setdiff(cohortIds, 5)
  }
  if (numCohort6 < minimum_counts) {
    cohortIds <- setdiff(cohortIds, 6)
  }
  if (numCohort7 < minimum_counts) {
    cohortIds <- setdiff(cohortIds, 7)
  }

  # create summary per cohort
  lapply(cohortIds, FUN = function(cohortId) {
    info(logger, paste("Summarize cohort:", cohortId))
    cdm$cohort_with_char <- cdm$all_cohorts_with_char %>%
      dplyr::filter(cohort_definition_id == cohortId)

    cdm$table1 <- dplyr::union_all(cdm$cohort_with_char %>% group_by(sex) %>% summarize(Freq =n()) %>% rename(cat = sex),
                                   cdm$cohort_with_char %>% arrange(agegroup) %>% group_by(agegroup) %>% summarize(Freq =n()) %>% rename(cat = agegroup))
    cdm$table1 <- dplyr::union_all(cdm$table1,
                                   cdm$cohort_with_char %>% arrange(exa_cat) %>% group_by(exa_cat) %>% summarize(Freq =n()) %>% rename(cat = exa_cat))
    cdm$table1 <- dplyr::union_all(cdm$table1,
                                   cdm$cohort_with_char %>% summarise(across(c(lrti:inclusion3),sum)) %>%
                                     pivot_longer(cols = everything(), names_to = "cat", values_to = "Freq"))

    # Apply minimum_counts
    cdm$table1 <- cdm$table1 %>% dplyr::mutate(Freq = ifelse(Freq < minimum_counts & Freq > 0, NA, Freq))

    # Write result
    write.csv(cdm$table1, paste0(getCohortFolder(cohortId, outputFolder), "/Table1_", dbName, ".csv"))
  })

  # add cohorts to study cohort table
  cdm[[studyCohortTableName]] %>%
    dplyr::filter(cohort_definition_id < 4) %>%
    CDMConnector::computeQuery() %>%
    dplyr::union_all(cdm$cohort4_with_char %>%
                       select(cohort_definition_id, subject_id, cohort_start_date, cohort_end_date) %>%
                       dplyr::union_all(cdm$cohort5_with_char %>%
                                          select(cohort_definition_id, subject_id, cohort_start_date, cohort_end_date))) %>%
    dplyr::union_all(cdm$cohort6_with_char %>%
                       select(cohort_definition_id, subject_id, cohort_start_date, cohort_end_date)) %>%
    dplyr::union_all(cdm$cohort7_with_char %>%
                     select(cohort_definition_id, subject_id, cohort_start_date, cohort_end_date)) %>%
    CDMConnector::computeQuery(name = studyCohortTableName,
                               temporary = FALSE,
                               schema = attr(cdm, "write_schema"),
                               overwrite = TRUE)
  # Write table
  cdm[[charCohortTableName]] %>%
    CDMConnector::computeQuery(name = charCohortTableName,
                               temporary = FALSE,
                               schema = attr(cdm, "write_schema"),
                               overwrite = TRUE)

  return(list(cdm = cdm, cohortIds = cohortIds))
}
