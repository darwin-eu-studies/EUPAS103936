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
#' @param minimum_counts min count # It seems this parameter is not used. We don't do any reporting. Should the cohort not be generated when < 5 persons?
#' @param cohortId Cohort for which analyses will be done, valid values 1,2 and 3
#' @param outputFolder output folder
#' @param logger logger object
#'
#' @return updated cdm object?
#'
PatientCharacteristics <- function(cdm,
                                   studyCohortTableName,
                                   minimum_counts = 5,
                                   cohortId = 1,
                                   outputFolder,
                                   logger) {

  info(logger, paste0("Generate characteristics cohortId:", cohortId))
  info(logger, "Age and sex")

  cdm$cohort1_with_char <- cdm[[studyCohortTableName]] %>%
    dplyr::filter(cohort_definition_id == cohortId) %>%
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

  info(logger, "Summarize cohort 1")
  cdm$table1 <- dplyr::union_all(cdm$cohort1_with_char %>% group_by(sex) %>% summarize(Freq =n()) %>% rename(cat = sex),
                                 cdm$cohort1_with_char %>% arrange(ageGroup) %>% group_by(ageGroup) %>% summarize(Freq =n()) %>% rename(cat = ageGroup))
  cdm$table1 <- dplyr::union_all(cdm$table1,
                               cdm$cohort1_with_char %>% arrange(exa_cat) %>% group_by(exa_cat) %>% summarize(Freq =n()) %>% rename(cat = exa_cat))
  cdm$table1 <- dplyr::union_all(cdm$table1,
                                 cdm$cohort1_with_char %>% summarise(across(c(lrti:inclusion),sum)) %>%
                                   pivot_longer(cols = everything(), names_to = "cat", values_to = "Freq"))

  # Apply minimum_counts
  cdm$table1 <- cdm$table1 %>% dplyr::mutate(Freq = ifelse(Freq < minimum_counts & Freq > 0, NA, Freq))

  write.csv(cdm$table1, paste0(getCohortFolder(cohortId, outputFolder), "/Table1_", db_name, ".csv"))

  # Write table
  cdm$cohort1_with_char %>%
    CDMConnector::computeQuery(name = "cohort1_with_char",
                               temporary = FALSE,
                               schema = attr(cdm, "write_schema"),
                               overwrite = TRUE)

  return(cdm)
}

#' Add characteristics to the cohort table.
#'
#' @param cdm cdm reference object
#' @param characteristicsTableName characteristics table name
#' @param logger logger object
#'
#' @return updated cdm object
#'
addCharacteristicsFromCsv <- function(cdm, characteristicsTableName, logger) {
  # get all characteristics files
  characteristFiles <- list.files(system.file("characteristicsCSV", package = "P1C3001AsthmaBackgroundRates"),
                                  full.names = TRUE)

  for (filename in characteristFiles) {
    allConceptIds <- read.csv(filename) %>% dplyr::pull(concept_id)
    allConceptIdsToInclude <- cdm$concept_ancestor %>%
      dplyr::filter(ancestor_concept_id %in% allConceptIds) %>%
      dplyr::pull(descendant_concept_id)
    if ("exclusion_id" %in% colnames(read.csv(filename))) {
      exclConceptIds <- read.csv(filename) %>% dplyr::pull(exclusion_id)
      allConceptIdsToExclude <- cdm$concept_ancestor %>%
        dplyr::filter(ancestor_concept_id %in% exclConceptIds) %>%
        dplyr::pull(descendant_concept_id)
      allConceptIdsToInclude <- setdiff(allConceptIdsToInclude,allConceptIdsToExclude)

    }

    characteristic <- gsub(".csv", "", basename(filename))
    newColName <- paste0(characteristic, "_in_history")
    currentColumns <- colnames(cdm[[characteristicsTableName]])
    cdm[[characteristicsTableName]] <- cdm[[characteristicsTableName]] %>%
      dplyr::left_join(cdm$condition_occurrence %>%
                       dplyr::filter(condition_concept_id %in% allConceptIdsToInclude) %>%
                       dplyr::group_by(person_id) %>%
                       dbplyr::window_order(condition_start_date) %>%
                       dplyr::filter(row_number() == 1),
                by = c("subject_id" = "person_id")) %>%
      dplyr::mutate(!!newColName := case_when(condition_start_date <=cohort_start_date ~ 1,
                                              condition_start_date >cohort_start_date ~ 0,
                                              is.na(condition_start_date) ~ 0 )) %>%
      dplyr::select(currentColumns, matches("in_history"))
  }
  return(cdm)
}
