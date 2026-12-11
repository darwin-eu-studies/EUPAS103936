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
#' @param cohortIds cohort ids
#' @param minimum_counts min count # It seems this parameter is not used. We don't do any reporting. Should the cohort not be generated when < 5 persons?
#' @param attrition attrition table
#' @param dbName database name
#' @param outputFolder output folder
#' @param logger logger object
#'
#' @return a list with the updated cdm object and the cohortIds
#'
PatientCharacteristicsPhase2 <- function(cdm,
                                         studyCohortTableName,
                                         cohortIds,
                                         minimum_counts = 5,
                                         attrition,
                                         dbName,
                                         outputFolder,
                                         logger) {

  info(logger, "Generate characteristics phase2")
  info(logger, "Age and sex")

  cdm$cohort1_with_char <- cdm[[studyCohortTableName]] %>%
    dplyr::filter(cohort_definition_id == 1) %>%
    PatientProfiles::addAge(cdm,
                            ageGroup = list("ageGroup" =
                                              list("12-17" = c(11,17),
                                                   "18-64" = c(18,64),
                                                   "65-74" = c(65,74),
                                                   "75-80" = c(75,80)
                                              )
                            ),
                            ageImposeMonth = TRUE,
                            ageImposeDay = TRUE
    ) %>%
    PatientProfiles::addSex(cdm)

  info(logger, "Characteristics using json files")

  # Number of exacerbations
  path <- system.file("characteristicsJSONexa", package = "P1C3001AsthmaBackgroundRates")
  cdm <- CDMConnector::generateCohortSet(
    cdm,
    readCohortSet(path = path),
    name = "characteristics_exa",
    computeAttrition = FALSE,
    overwrite = TRUE
  )
  cdm$cohort1_with_char <- cdm$cohort1_with_char %>%
    PatientProfiles::addCohortIntersectCount(
      cdm=cdm,
      indexDate = "cohort_start_date",
      targetCohortTable = "characteristics_exa",
      window = list(c(-365,0)),
      nameStyle = "{cohort_name}"
    )
  cdm$cohort1_with_char <- cdm$cohort1_with_char %>%
    dplyr::mutate(exa_total = exa_code_sys_cort + exa_visit) %>%
    dplyr::mutate(exa_cat = case_when(exa_total==0 ~ "No exa",
                                      exa_total==1 ~ "1 exa",
                                      exa_total==2 ~ "2 exa",
                                      exa_total==3 ~ "3 exa",
                                      exa_total==4 ~ "4 exa",
                                      exa_total==5 ~ "5 exa",
                                      exa_total>5 ~ "more than 5 exa"))

  # RTI with medication 14 days
  path <- system.file("characteristicsJSON1", package = "P1C3001AsthmaBackgroundRates")
  cdm <- CDMConnector::generateCohortSet(
    cdm,
    readCohortSet(path = path),
    name = "characteristics_1",
    computeAttrition = FALSE,
    overwrite = TRUE
  )
  cdm$cohort1_with_char <- cdm$cohort1_with_char %>%
    PatientProfiles::addCohortIntersectFlag(
      cdm=cdm,
      targetCohortTable = "characteristics_1",
      window = list(c(-14,0)),
      nameStyle = "{cohort_name}"
    )

  # Medication use 84 days
  path <- system.file("characteristicsJSON2", package = "P1C3001AsthmaBackgroundRates")
  cdm <- CDMConnector::generateCohortSet(
    cdm,
    readCohortSet(path = path),
    name = "characteristics_2",
    computeAttrition = FALSE,
    overwrite = TRUE
  )
  cdm$cohort1_with_char <- cdm$cohort1_with_char %>%
    PatientProfiles::addCohortIntersectFlag(
      cdm=cdm,
      targetCohortTable = "characteristics_2",
      window = list(c(-84,0)),
      nameStyle = "{cohort_name}"
    )

  # Comorbidities 365 days
  path <- system.file("characteristicsJSON3", package = "P1C3001AsthmaBackgroundRates")
  cdm <- CDMConnector::generateCohortSet(
    cdm,
    readCohortSet(path = path),
    name = "characteristics_3",
    computeAttrition = FALSE,
    overwrite = TRUE
  )

  cdm$cohort1_with_char <- cdm$cohort1_with_char %>%
    PatientProfiles::addCohortIntersectFlag(
      cdm=cdm,
      targetCohortTable = "characteristics_3",
      window = list(c(-365,0)),
      nameStyle = "{cohort_name}"
    )
  # Smoking
  path <- system.file("characteristicsJSONsmoking", package = "P1C3001AsthmaBackgroundRates")
  cdm <- CDMConnector::generateCohortSet(
    cdm,
    readCohortSet(path = path),
    name = "characteristics_smoking",
    computeAttrition = FALSE,
    overwrite = TRUE
  )
  cdm$cohort1_with_char <- cdm$cohort1_with_char %>%
    PatientProfiles::addCohortIntersectFlag(
      cdm=cdm,
      targetCohortTable = "characteristics_smoking",
      window = list(c(-Inf,0)),
      nameStyle = "{cohort_name}"
    )
  info(logger, "Characteristics using R code")

  cdm <- addCharacteristicsFromCsv(cdm, "cohort1_with_char", logger)

  info(logger, "Create the inclusion variable")

  cdm$cohort1_with_char <- cdm$cohort1_with_char %>%
    dplyr::mutate(inclusion = ifelse(
      cardiovascular == 0 &
        gastrointestinal == 0 &
        hepatic == 0 &
        renal == 0 &
        neurological == 0 &
        musculoskeletal == 0 &
        infectious == 0 &
        endocrine == 0 &
        metabolic == 0 &
        hematological == 0 &
        psychiatric == 0 &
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
        smoking == 0, 1,0)
    )


  cdm$cohort1_with_char <- cdm$cohort1_with_char %>% CDMConnector::computeQuery()
  cdm$cohort2_with_char <- cdm$cohort1_with_char %>% dplyr::filter(inclusion == 1) %>% mutate(cohort_definition_id = 2) %>% CDMConnector::computeQuery()
  cdm$cohort3_with_char <- cdm$cohort1_with_char %>% dplyr::filter(inclusion == 0) %>% mutate(cohort_definition_id = 3) %>% CDMConnector::computeQuery()

  numCohort1 <- as.integer(cdm$cohort1_with_char %>% dplyr::tally() %>% dplyr::pull(n))
  numCohort2 <- as.integer(cdm$cohort2_with_char %>% dplyr::tally() %>% dplyr::pull(n))
  numCohort3 <- as.integer(cdm$cohort3_with_char %>% dplyr::tally() %>% dplyr::pull(n))

  # Write attrition
  study_cohort <- data.frame(n = unlist(lapply(c(numCohort1, numCohort2, numCohort3), FUN = function(x) if_else(x < minimum_counts & x > 0, NA, x))),
                             source = paste("Persons in cohort", cohortIds))
  attrition <- rbind(attrition, study_cohort)
  write.csv(attrition, paste0(outputFolder, "/attrition_phase2.csv"))

  cdm$all_cohorts_with_char <- cdm$cohort1_with_char %>%
    dplyr::union_all(cdm$cohort2_with_char) %>%
    dplyr::union_all(cdm$cohort3_with_char)

  if (numCohort2 < minimum_counts) {
    cohortIds <- setdiff(cohortIds, 2)
  }
  if (numCohort3 < minimum_counts) {
    cohortIds <- setdiff(cohortIds, 3)
  }

  # create summary per cohort
  lapply(cohortIds, FUN = function(cohortId) {
    info(logger, paste("Summarize cohort:", cohortId))
    cdm$cohort_with_char <- cdm$all_cohorts_with_char %>%
      dplyr::filter(cohort_definition_id == cohortId)

    cdm$table1 <- dplyr::union_all(cdm$cohort_with_char %>% group_by(sex) %>% summarize(Freq =n()) %>% rename(cat = sex),
                                   cdm$cohort_with_char %>% arrange(ageGroup) %>% group_by(ageGroup) %>% summarize(Freq =n()) %>% rename(cat = ageGroup))
    cdm$table1 <- dplyr::union_all(cdm$table1,
                                   cdm$cohort_with_char %>% arrange(exa_cat) %>% group_by(exa_cat) %>% summarize(Freq =n()) %>% rename(cat = exa_cat))
    cdm$table1 <- dplyr::union_all(cdm$table1,
                                   cdm$cohort_with_char %>% summarise(across(c(lrti:inclusion),sum)) %>%
                                     pivot_longer(cols = everything(), names_to = "cat", values_to = "Freq"))

    # Apply minimum_counts
    cdm$table1 <- cdm$table1 %>% dplyr::mutate(Freq = ifelse(Freq < minimum_counts & Freq > 0, NA, Freq))

    # Dus hier heb ik cohortId uit de filename gehaald.
    write.csv(cdm$table1, paste0(getCohortFolder(cohortId, outputFolder), "/Table1_", dbName, ".csv"))
  })

  # add cohort2, cohort3 to study cohort table
  cdm[[studyCohortTableName]] %>%
    dplyr::filter(cohort_definition_id == 1) %>%
    CDMConnector::computeQuery() %>%
    dplyr::union_all(cdm$cohort2_with_char %>%
                       select(cohort_definition_id, subject_id, cohort_start_date, cohort_end_date) %>%
                       dplyr::union_all(cdm$cohort3_with_char %>%
                                          select(cohort_definition_id, subject_id, cohort_start_date, cohort_end_date))) %>%
    CDMConnector::computeQuery(name = studyCohortTableName,
                               temporary = FALSE,
                               schema = attr(cdm, "write_schema"),
                               overwrite = TRUE)
  # Write table
  cdm$cohort1_with_char %>%
    CDMConnector::computeQuery(name = "cohort1_with_char",
                               temporary = FALSE,
                               schema = attr(cdm, "write_schema"),
                               overwrite = TRUE)

  return(list(cdm = cdm, cohortIds = cohortIds))
}
