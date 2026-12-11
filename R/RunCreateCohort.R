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

#' Create cohorts from "InstantiateCohorts" folder.
#'
#' @param cdm cdm reference object
#' @param cohortTableName cohort table name
#' @param stemTable stem_table for cohort table
#' @param minimum_counts min count # It seems this parameter is not used. We don't do any reporting. Should the cohort not be generated when < 5 persons?
#' @param gapEra Maximum gap (days) to concatenate subsequent ICS exposures
#' @param attrition_table Attrition table to fill
#' @param outputFolder output folder
#' @param logger logger object
#'
#' @return list with updated cdm object and study cohort counts
#'
RunCreateCohort <- function(cdm,
                            cohortTableName,
                            stemTable,
                            gapEra = 30,
                            minimum_counts = 5,
                            attrition_table,
                            outputFolder,
                            logger) {

  start_time <- Sys.time()
  # STEP 1 Generate cohort using criteria calendar time, age, asthma, controller and exacerbations.

  info(logger, "Generate tables with eligible visits")

  # Load json files based on db_name, custom for IMASIS and Estonia Biobank
  if (db_name == "IMASIS" | db_name == "EBB") {
    path <- system.file("StudyCohortsB", package = "P1C3001AsthmaBackgroundRates")
  } else {
    path <- system.file("StudyCohortsA", package = "P1C3001AsthmaBackgroundRates")
  }

  asthma_visits_table <- paste0(stemTable,
                                "asthma_visits")

  cdm <- CDMConnector::generateCohortSet(
    cdm,
    readCohortSet(path = path),
    name = asthma_visits_table,
    computeAttrition = FALSE,
    overwrite = TRUE
  )
  # This generates in write_schema in cdm: asthma_visits, asthma_visits_count, asthma_visits_set.
  # Cohort_definition_id 1: without applying exclusion criteria
  info(logger, "Tables have been generated")

  # asthma_visits table
  asthma_visits <- cdm[[asthma_visits_table]]

  # if SIDIAP filter cdm$drug_exposure
  if (db_name == "SIDIAP") {
    info(logger, "FILTER DRUG EXPOSURE TABLE")
    cdm$drug_exposure <- cdm$drug_exposure %>%
      filter(drug_type_concept_id == 32839) %>%
      CDMConnector::computeQuery()
  }
  # if IMASIS filter cdm$drug_exposure
  if (db_name == "IMASIS") {
    info(logger, "FILTER DRUG EXPOSURE TABLE")
    cdm$drug_exposure <- cdm$drug_exposure %>%
      filter(drug_type_concept_id == 32838) %>%
      CDMConnector::computeQuery()
  }

  # STEP 1a Only for IMASIS and EBB
  if (db_name == "IMASIS" | db_name == "EBB") {
    info(logger, "Collecting Controller drug exposures")
    controllerIngredients <- c(45775116, 43532539, 40240664, 19097824, 19043191, 1196677, 1137529, 45775571, 44785907,
                               42873639, 1106776,  43009091, 43009065, 1154161, 1111706, 19008867, 1114620, 1237049 )
    controllerIngredientsResultList <- lapply(controllerIngredients, FUN = function(ingredient_id) { getDrugRecords(cdm, ingredient_id)$drugRecords })
    drugRecordsController <- Reduce(dplyr::union_all, Filter(Negate(is.null), controllerIngredientsResultList ))

    # Exclude certain drug concepts
    exclusionIds <- read.csv(system.file("excludes", "controller_concept_ids.csv",
                                         package = "P1C3001AsthmaBackgroundRates")) %>%
      dplyr::pull(concept_id)

    allConceptIdsToExclude <- cdm$concept_ancestor %>%
      filter(ancestor_concept_id %in% exclusionIds) %>%
      pull(descendant_concept_id)
    if (!identical(allConceptIdsToExclude, numeric(0))) {
      drugRecordsController <- drugRecordsController %>%
        filter(!drug_concept_id %in% allConceptIdsToExclude)
    }

    # Optimize duration
    drugRecordsController <- optimizeDuration(drugRecordsController)

    # Process Controller drug exposure records
    if (!is.null(drugRecordsController)) {
      drugRecordsController <- drugRecordsController %>%
        filter(drug_exposure_start_date > "2010-01-01") %>%
        select(person_id, drug_exposure_start_date, drug_exposure_end_date, days_exposed) %>%
        arrange(person_id,drug_exposure_start_date)
    }
    info(logger, "Create drug eras for all controllers combined")
    eraController <- createDrugEra(drugRecordsController, gapEra)
    numEraController <- eraController %>% dplyr::tally() %>% dplyr::pull(n)
    info(logger, paste("Total number of drug eras Controller:", numEraController))

    # Combine the asthma_visits with Controller exposures
    asthma_visits <- asthma_visits %>%
      # Merge with Controller eras
      inner_join(eraController %>%
                   rename(cohort_start_date_control = cohort_start_date) %>%
                   rename(cohort_end_date_control = cohort_end_date),
                 by = c("subject_id" = "person_id")) %>%
      # Filter on ongoing and started 84 days before
      dplyr::mutate(cohort_start_date_tmp = !!CDMConnector::dateadd("cohort_start_date", -84, interval = "day")) %>%
      filter(cohort_start_date_control < cohort_start_date_tmp & cohort_end_date_control > cohort_start_date) %>%
      select(-cohort_start_date_control, -cohort_end_date_control, -cohort_start_date_tmp, -era_id, -duration) %>%
      CDMConnector::computeQuery()
  }
  # Print cohort properties
  n1 <- as.integer(asthma_visits %>% dplyr::tally() %>% dplyr::pull(n))
  nPersons1 <- as.integer(asthma_visits %>% select(subject_id) %>% distinct() %>% dplyr::tally() %>% dplyr::pull(n))
  info(logger, paste("N visits in asthma_visits, no exclusion criteria applied:", n1))
  info(logger, paste("N persons in asthma_visits, no exclusion criteria applied:", nPersons1))

  if (nPersons1 < minimum_counts) {
    stop("Not enough people in first selection for cohort 1 to execute study (less than minimum count).")
  }

  # For attrition table
  asthma <- as.data.frame(c(nPersons1))
  asthma$source <- c("Persons with asthma, exacerbations and controller")
  colnames(asthma) <- c("n","source")

  # STEP 2 Create exposures daily dose calculated

  # add lookup table, needed for quantities
  lookupTableData <- read.csv(system.file("quantity", "ICS_quantity_lookup_list.csv", package = "P1C3001AsthmaBackgroundRates"))
  qualifiedSchemaTable <- CDMConnector::inSchema(attr(cdm, "write_schema"), "lookup_table", dbms = dbms(attr(cdm, "dbcon")))
  DBI::dbWriteTable(attr(cdm, "dbcon"), qualifiedSchemaTable, lookupTableData, overwrite = TRUE)
  lookupTable <- dplyr::tbl(attr(cdm, "dbcon"), qualifiedSchemaTable)

  info(logger, "Collecting ICS drug exposures")
  icsIngredients <- c(902938, 903963, 905233, 939259, 1115572, 1149380, 1196514)
  ingredientsResultList <- lapply(icsIngredients, FUN = function(ingredient_id) { calcDose(cdm, ingredient_id, lookupTable)})
  drugRecordsDose <- Reduce(dplyr::union_all, Filter(Negate(is.null), ingredientsResultList )) %>%
    CDMConnector::computeQuery()

  # Optimize duration for ICS exposure records
  if (db_name == "IMASIS" | db_name == "EBB") {
    drugRecordsDose <- optimizeDuration(drugRecordsDose)
  }

  # Process ICS drug exposure records
  if (!is.null(drugRecordsDose)) {
    drugRecordsDose <- drugRecordsDose %>%
      filter(drug_exposure_start_date > "2010-01-01") %>%
      mutate(cat = case_when(tolower(drug) %like% '%nasal%' ~ "remove",
                             tolower(drug) %like% '%topical%' ~ "remove",
                             tolower(drug) %like% '%ointment%' ~ "remove",
                             tolower(drug) %like% '%oral%' ~ "remove",
                             tolower(drug) %like% '%tablet%' ~ "remove",
                             tolower(drug) %like% '%cream%' ~ "remove",
                             tolower(drug) %like% '%rectal%' ~ "remove",
                             tolower(drug) %like% '%injectable%' ~ "remove",
                             tolower(drug) %like% '%injection%' ~ "remove",
                             tolower(drug) %like% '%enema%' ~ "remove",
                             tolower(drug) %like% '%triamcinolone%' & tolower(drug) %like% '%paste%' ~ "remove",
                             tolower(drug) %like% '%kenalog%' ~ "remove",
                             tolower(drug) %like% '%ophthal%' ~ "remove" )) %>%
      filter(is.na(cat)) %>%
      mutate(dose_form = case_when(
        #beclomethasone
        ingredient_concept_id == 1115572 & tolower(drug) %like% '%qvar%' ~ "solution_ef1",
        ingredient_concept_id == 1115572 & tolower(drug) %like% '%foster%' ~ "solution_ef2",
        ingredient_concept_id == 1115572 & tolower(drug) %like% '%trimbow%' ~ "solution_ef3",
        #mometasone
        ingredient_concept_id == 905233 & tolower(drug) %like% '%enerzair%' ~ "powder3",
        tolower(drug) %like% '%powder%' ~ "powder",
        tolower(drug) %like% '%solution%' ~ "solution" )) %>%
      #fluticasone furoate
      mutate(ingredient_concept_id = case_when(tolower(drug) %like% '%vilanterol%' ~ 999,
                                               !(tolower(drug) %like% '%vilanterol%') ~ ingredient_concept_id)) %>%
      mutate(
        cut_medium = case_when(
        #beclomethasone
        ingredient_concept_id == 1115572 & dose_form == "solution" ~ 500,
        ingredient_concept_id == 1115572 & dose_form == "solution_ef1" ~ 200,
        ingredient_concept_id == 1115572 & dose_form == "powder" ~ 200,
        ingredient_concept_id == 1115572 & dose_form == "solution_ef2" ~ 200,
        ingredient_concept_id == 1115572 & dose_form == "solution_ef3" ~ 174,
        #budesonide
        ingredient_concept_id == 939259 ~ 320,
        #ciclesonide
        ingredient_concept_id == 902938 ~ 160,
        #fluticasone
        ingredient_concept_id == 1149380 ~ 250,
        #fluticasone furoate
        ingredient_concept_id == 999 ~ 92,
        #mometasone
        ingredient_concept_id == 905233 & dose_form == "solution" ~ 200,
        ingredient_concept_id == 905233 & dose_form == "powder" ~ 200,
        ingredient_concept_id == 905233 & dose_form == "powder3" ~ 201,
        #triamcinolone
        ingredient_concept_id == 903963 ~ 1000),
        cut_high = case_when(ingredient_concept_id == 1115572 & dose_form == "solution" ~ 1000,
                                  ingredient_concept_id == 1115572 & dose_form == "solution_ef1" ~ 400,
                                  ingredient_concept_id == 1115572 & dose_form == "powder" ~ 400,
                                  ingredient_concept_id == 1115572 & dose_form == "solution_ef2" ~ 400,
                                  ingredient_concept_id == 1115572 & dose_form == "solution_ef3" ~ 348,
                                  ingredient_concept_id == 939259 ~ 640,
                                  ingredient_concept_id == 902938 ~ 320,
                                  ingredient_concept_id == 1149380 ~ 500,
                                  ingredient_concept_id == 999 ~ 183,
                                  ingredient_concept_id == 905233 & dose_form == "solution" ~ 399,
                                  ingredient_concept_id == 905233 & dose_form == "powder" ~ 399,
                                  ingredient_concept_id == 905233 & dose_form == "powder3" ~ 399,
                                  ingredient_concept_id == 903963 ~ 2000))    %>%
      # Determine the category (toolow - low - medium - high - toohigh)
      mutate(dose = round(1000 * daily_dose)) %>%
      mutate(dose_cat = case_when (dose < cut_medium/10 ~ "toolow",
                                   dose >= cut_medium/10 & dose < cut_medium ~ "low",
                                   dose >= cut_medium & dose <= cut_high ~ "medium",
                                   dose > cut_high & dose <= 4*cut_high ~ "high",
                                   dose > 4*cut_high ~ "toohigh")) %>%
      CDMConnector::computeQuery()

    # Write summary before returning results
    writeDoseSummary(drugRecordsDose, outputFolder)

    # Select relevant columns
    drugRecordsDose <- drugRecordsDose %>%
      select(person_id, dose_cat, drug_exposure_start_date, drug_exposure_end_date, days_exposed)
  }

  # STEP 3 Create drug eras with high dose and with medium/high dose
  info(logger, "Create drug eras with high dose and with medium/high dose")

  # Select high dose exposures
  ICSHigh <- drugRecordsDose %>%
    filter(dose_cat == "high") %>%
    dbplyr::window_order(person_id, drug_exposure_start_date)

  # Merge high dose exposures
  eraHigh <- createDrugEra(ICSHigh, gapEra)
  eraHighCount <- as.integer(eraHigh %>% dplyr::tally() %>% dplyr::pull(n))
  info(logger, paste("Total number of drug eras with high dose ICS:", eraHighCount))

  # Select medium and high dose exposures
  ICSMedhigh <- drugRecordsDose %>%
    filter(dose_cat == "medium" | dose_cat == "high" ) %>%
    mutate(dose_cat = "medhigh") %>%
    dbplyr::window_order(person_id, drug_exposure_start_date)

  # Merge medium/high exposures
  eraMedhigh <- createDrugEra(ICSMedhigh, gapEra)
  eraMedhighCount <- eraMedhigh %>% dplyr::tally() %>% dplyr::pull(n)
  info(logger, paste("Total number of drug eras with medium orhigh dose ICS:", eraMedhighCount))

  # STEP 4 Combine the asthma_visits with ICS exposures, select first sufficient visit
  severeAsthma <- asthma_visits %>%
    # Merge with high dose eras
    inner_join(eraHigh, by = c("subject_id" = "person_id")) %>%
    CDMConnector::computeQuery() %>%
    # Filter on ongoing and started 84 days before
    filter(cohort_start_date.y < (cohort_start_date.x - days(84)) & cohort_end_date.y > cohort_start_date.x) %>%
    rename(visit_date = cohort_start_date.x, start_high = cohort_start_date.y) %>%
    select(-cohort_end_date.x, -cohort_end_date.y, -era_id) %>%
    # Merge with medium/high dose eras
    inner_join(eraMedhigh, by = c("subject_id" = "person_id")) %>%
    CDMConnector::computeQuery() %>%
    # Filter on ongoing and started 365 days before
    filter(cohort_start_date < (visit_date - days(365)) & cohort_end_date > visit_date)%>%
    # Select first visit per person
    group_by(subject_id) %>%
    dbplyr::window_order(visit_date) %>%
    filter(row_number() == 1) %>%
    rename(start_medhigh = cohort_start_date, totdur_high = duration.x, totdur_medhigh = duration.y) %>%
    select(-era_id, -cohort_end_date) %>%
    CDMConnector::computeQuery()

  numSevereAsthma <- as.integer(severeAsthma %>% dplyr::tally() %>% dplyr::pull(n) %>% sum())
  info(logger, paste("Number in study cohort 1:", numSevereAsthma))

  if (numSevereAsthma < minimum_counts) {
    numSevereAsthma <- NA
  }

  # STEP 5 Put table with this cohort in the cdm
  severeAsthmaCohort <- severeAsthma %>%
    mutate(cohort_start_date = as.Date(visit_date),
           cohort_end_date = cohort_start_date) %>%
    select(cohort_definition_id, subject_id, cohort_start_date, cohort_end_date) %>%
    dplyr::collect()
  # Prelimenary end date !!!!! Both dates have format 'unknown'

  DBI::dbWriteTable(attr(cdm, "dbcon"), CDMConnector::inSchema(attr(cdm, "write_schema"), cohortTableName, dbms = dbms(attr(cdm, "dbcon"))),
                    severeAsthmaCohort, overwrite = TRUE)

  # write to attrition table
  study_cohort <- as.data.frame(c(numSevereAsthma))
  study_cohort$source <- c("Persons in cohort 1")
  colnames(study_cohort) <- c("n", "source")
  attrition <- rbind(attrition_table, asthma, study_cohort)

  write.csv(attrition, paste0(outputFolder, "/attrition.csv"))
  return(list(cdm = cdm, n = study_cohort$n))
}

#' Get drug records for given ingredient
#'
#' @param cdm cdm reference object
#' @param ingredient_id ingredient id
#' @param sample sample size (default NULL)
getDrugRecords <- function(cdm, ingredient_id, sample = NULL) {
  info(logger, paste("processing ingredient:", ingredient_id))

  info(logger, "Getting ingredient descendants")
  cdm[["ingredient_concepts"]] <- DrugExposureDiagnostics:::ingredientDescendantsInDb(
    cdm = cdm,
    ingredient = ingredient_id,
    verbose = FALSE
  )

  info(logger, "Getting drug records")
  cdm[["ingredient_drug_records"]] <- DrugExposureDiagnostics:::getDrugRecords(
    cdm = cdm,
    ingredient = ingredient_id,
    includedConceptsTable = "ingredient_concepts")

  # sampling
  if (!is.null(sample)) {
    cdm[["ingredient_drug_records"]] <- cdm[["ingredient_drug_records"]] %>%
      dplyr::slice_sample(n = sample)
  }

  drugRecords <- cdm$ingredient_drug_records %>%
    dplyr::mutate(days_exposed = CDMConnector::datediff(
      start = "drug_exposure_start_date",
      end = "drug_exposure_end_date") + 1) %>%
    dbplyr::window_order(.data$drug_exposure_id)

  n <- drugRecords %>% dplyr::tally() %>% dplyr::pull(n)
  info(logger, paste("DrugRecord nrows:", n))
  return(list("drugRecords" = drugRecords, "n" = n))
}

#' Calculate drug dose for given ingredient
#'
#' @param cdm cdm reference object
#' @param ingredient_id drug ingredient id
#' @param lookupTable the lookup table needed to calculate the right quantity
#' @param sample the size of the sample (default NULL)
#'
calcDose <- function(cdm, ingredient_id, lookupTable, sample = NULL) {
  drugRecordsResult <- getDrugRecords(cdm, ingredient_id, sample)
  drugRecords <- drugRecordsResult$drugRecords
  n <- drugRecordsResult$n

  result <- NULL
  if (n > 0) {
    if (!is.null(lookupTable)) {
      info(logger, "Adjusting quantities")
      drugRecords <- drugRecords %>%
        dplyr::left_join(lookupTable,
                         by = join_by(drug_concept_id)) %>%
        dplyr::mutate(default_quantity = if_else(is.na(default_quantity), 1, default_quantity)) %>%
        dplyr::mutate(quantity = ifelse(quantity < 10, quantity * default_quantity, quantity)) %>%
        dplyr::select(-default_quantity)
    }

    info(logger, "Calculating drug dose")
    drugDose <- drugRecords %>%
      dplyr::select("person_id", "days_exposed", "quantity", "drug_concept_id", "drug_exposure_id",
                    "drug_exposure_start_date", "drug_exposure_end_date", "drug","drug_type_concept_id"
      ) %>%
      dplyr::distinct() %>%
      dplyr::inner_join(
        cdm$drug_strength %>%
          dplyr::filter(.data$ingredient_concept_id == ingredient_id),
        by = c("drug_concept_id")
      ) %>%
      dplyr::filter(.data$ingredient_concept_id == ingredient_id) %>%
      dplyr::mutate(drug_dose_type := dplyr::case_when(
        # 1. Tablets and other fixed amount formulations
        is.na(denominator_unit_concept_id) ~ "tablets",
        # 2. Puffs of an inhaler
        denominator_unit_concept_id == 45744809 ~ "puffs",
        # 3. Quantified Drugs which are formulated as a concentration
        denominator_unit_concept_id %in% c(8576, 8587) && denominator_value != 1 && !is.na(denominator_value) ~ "quantified",
        # 4. Drugs with the total amount provided in quantity, e.g. chemotherapeutics
        denominator_unit_concept_id %in% c(8576, 8587) && (denominator_value == 1 | is.na(denominator_value)) ~ "quantity",
        # 5. Compounded drugs
        denominator_unit_concept_id == 8576 & amount_value == 1 ~ "compounded",
        # 6. Drugs with the active ingredient released over time, e.g. patches
        denominator_unit_concept_id == 8505 ~ "timeBased"
      )) %>%
      dplyr::mutate(
        daily_dose := dplyr::case_when(
          is.na(.data$drug_dose_type) ~                as.numeric(NA),
          .data$days_exposed == 0 ~                    as.numeric(NA),
          .data$drug_dose_type == "tablets" ~          .data$quantity * .data$amount_value / .data$days_exposed,
          .data$drug_dose_type == "quantified" ~       .data$quantity * .data$numerator_value / .data$days_exposed,
          .data$drug_dose_type == "puffs" ~            .data$quantity * .data$numerator_value / .data$days_exposed,
          .data$drug_dose_type == "compounded" ~       .data$quantity * .data$numerator_value / .data$days_exposed,
          .data$drug_dose_type == "quantity" ~         .data$quantity * .data$numerator_value / .data$days_exposed,
          .data$drug_dose_type == "timeBased" ~        24 * .data$numerator_value,
          TRUE ~                                       as.numeric(NA)
        )
      )

    result <- drugDose %>%
      CDMConnector::computeQuery()

    n <- result %>% dplyr::tally() %>% dplyr::pull(n)
    info(logger, paste("Result nrows:", n))
  }

  return(result)
}

#' Create drug era
#'
#' @param data drug records db table
#' @param gapEra Maximum gap (days) to concatenate subsequent ICS exposures
#'
createDrugEra <- function(data, gapEra = 30) {
  data %>%
    dplyr::select(
      "person_id",
      "date_event" = "drug_exposure_start_date"
    ) %>%
    dplyr::mutate(date_id = -1) %>%
    dplyr::union_all(
      data %>%
        dplyr::mutate(date_event = !!CDMConnector::dateadd("drug_exposure_start_date", "days_exposed", interval = "day")) %>%
        dplyr::mutate(date_event = !!CDMConnector::dateadd("date_event", gapEra - 1, interval = "day")) %>%
        dplyr::mutate(date_id = 1) %>%
        dplyr::select(
          "person_id", "date_event", "date_id"
        )
    ) %>%
    dplyr::group_by(.data$person_id) %>%
    dbplyr::window_order(.data$date_event, .data$date_id) %>%
    dplyr::mutate(cum_id = cumsum(.data$date_id)) %>%
    dplyr::filter(
      .data$cum_id == 0 | (.data$cum_id == -1 & .data$date_id == -1)
    ) %>%
    dplyr::mutate(
      name = dplyr::if_else(
        .data$date_id == -1,
        "cohort_start_date",
        "cohort_end_date"
      ),
      era_id = dplyr::if_else(
        .data$date_id == -1,
        1,
        0
      )
    ) %>%
    dplyr::mutate(era_id = cumsum(as.numeric(.data$era_id))) %>%
    dplyr::ungroup() %>%
    dplyr::select("person_id", "era_id", "name", "date_event") %>%
    tidyr::pivot_wider(names_from = "name", values_from = "date_event") %>%
    dplyr::mutate(cohort_end_date = cohort_end_date - days(gapEra)) %>%
    dplyr::mutate(duration = cohort_end_date - cohort_start_date) %>%
    dbplyr::window_order(person_id)
}

#' optimizeDuration: use previous drug record to determine duration
#'
#' @param data drug records db table
#' @param maxDuration maximum value of duration
#'
optimizeDuration <- function(data, maxDuration = 180) {
  data %>%
    dplyr::group_by(person_id, drug_concept_id) %>%
    dbplyr::window_order(person_id, drug_concept_id, desc(drug_exposure_start_date)) %>%
    dplyr::mutate(drug_exposure_start_date_previous = dplyr::lag(drug_exposure_start_date)) %>%
    dplyr::rename(days_exposed_standard = days_exposed) %>%
    dplyr::mutate(days_exposed_previous = CDMConnector::datediff(
      start = "drug_exposure_start_date",
      end = "drug_exposure_start_date_previous") + 1) %>%
    dplyr::mutate(days_exposed = if_else(is.na(days_exposed_previous) | days_exposed_previous < 0 | days_exposed_previous > maxDuration,
                                         days_exposed_standard, days_exposed_previous)) %>%
    dplyr::select(-c(drug_exposure_start_date_previous, days_exposed_standard, days_exposed_previous)) %>%
    dplyr::ungroup()
}

#' Create dose summary and write to csv
#'
#' @param data drug records db table
#' @param outputFolder output folder
#'
writeDoseSummary <- function(data, outputFolder) {
  doseByDrug <- data %>%
    group_by(drug_type_concept_id, ingredient_concept_id, drug_concept_id, drug, drug_dose_type, dose_form,
             cut_medium, cut_high, numerator_value, amount_value) %>%
    summarise(n = n(),
              p25_quan = quantile(quantity, 0.25, na.rm = TRUE),
              median_quan = median(quantity, na.rm = TRUE),
              p75_quan = quantile(quantity, 0.75, na.rm = TRUE),
              p25_days = quantile(days_exposed, 0.25, na.rm = TRUE),
              median_days = median(days_exposed, na.rm = TRUE),
              p75_days = quantile(days_exposed, 0.75, na.rm = TRUE),
              p25_dose = quantile(dose, 0.25, na.rm = TRUE),
              median_dose = median(dose, na.rm = TRUE),
              p75_dose = quantile(dose, 0.75, na.rm = TRUE),
              missing_doses = sum(dplyr::case_when(is.na(dose) ~ 1, TRUE ~ 0), na.rm = TRUE),
              toolow = sum(dplyr::case_when((dose < cut_medium/10) ~ 1, TRUE ~ 0), na.rm = TRUE),
              toohigh = sum(dplyr::case_when((dose > 4*cut_high) ~ 1, TRUE ~ 0), na.rm = TRUE),
              low = sum(dplyr::case_when((dose >= cut_medium/10 & dose < cut_medium) ~ 1, TRUE ~ 0), na.rm = TRUE),
              medium = sum(dplyr::case_when((dose >= cut_medium & dose <= cut_high) ~ 1, TRUE ~ 0), na.rm = TRUE),
              high = sum(dplyr::case_when((dose > cut_high & dose <= 4*cut_high) ~ 1, TRUE ~ 0), na.rm = TRUE),
              high_all = sum(dplyr::case_when((dose>cut_high) ~ 1, TRUE ~ 0), na.rm = TRUE)
    ) %>%
    mutate(p_missing = 100*missing_doses/n,
           p_toolow = 100*toolow/n,
           p_toohigh = 100*toohigh/n,
           p_low = 100*low/n,
           p_medium = 100*medium/n,
           p_high = 100*high/n) %>%
    dplyr::collect()

  doseByDrug$n[doseByDrug$n > 0 & doseByDrug$n < minimum_counts] <- NA
  doseByDrug$missing_doses[doseByDrug$missing_doses > 0 & doseByDrug$missing_doses < minimum_counts] <- NA
  doseByDrug$p_missing[is.na(doseByDrug$missing_doses)] <- NA
  doseByDrug$toolow[doseByDrug$toolow > 0 & doseByDrug$toolow < minimum_counts] <- NA
  doseByDrug$p_toolow[is.na(doseByDrug$toolow)] <- NA
  doseByDrug$toohigh[doseByDrug$toohigh > 0 & doseByDrug$toohigh < minimum_counts] <- NA
  doseByDrug$p_toohigh[is.na(doseByDrug$toohigh)] <- NA
  doseByDrug$low[doseByDrug$low > 0 & doseByDrug$low < minimum_counts] <- NA
  doseByDrug$p_low[is.na(doseByDrug$low)] <- NA
  doseByDrug$medium[doseByDrug$medium > 0 & doseByDrug$medium < minimum_counts] <- NA
  doseByDrug$p_medium[is.na(doseByDrug$medium)] <- NA
  doseByDrug$high[doseByDrug$high > 0 & doseByDrug$high < minimum_counts] <- NA
  doseByDrug$p_high[is.na(doseByDrug$high)] <- NA
  doseByDrug$high_all[doseByDrug$high_all > 0 & doseByDrug$high_all < minimum_counts] <- NA

  write.csv(doseByDrug, paste0(outputFolder, "/ICS_drug_dose_summary.csv"))
}
