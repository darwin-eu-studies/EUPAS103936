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

#' Calculate survival rates and plots
#'
#' @param cdm cdm reference object
#' @param studyCohortTableName name of study cohort table
#' @param outcomesCohortTableName name of outcomes cohort table
#' @param cohortId Cohort for which analyses will be done, valid values 1,2 and 3
#' @param outputFolder output folder
#' @param minimum_counts min count
#' @param logger logger object
#'
SurvivalPart <- function(cdm,
                         studyCohortTableName,
                         outcomesCohortTableName,
                         cohortId,
                         outputFolder,
                         minimum_counts = 5,
                         logger) {

  # Outcome cohorts
  # 1 All cause mortality
  # 2 Fatal infections
  # 3 Fatal CV
  # 4 Serious CV
  # 5 MI
  # 6 Stroke
  # 7 Hosp HF

  info(logger, paste0("Start SurvivalPart for cohortId:", cohortId))
  # STEP 1 Death outcomes

  # Prepare status and time to death for all death outcomes
  cdm$severe_asthma_ana <- cdm[[studyCohortTableName]] %>%
    filter(cohort_definition_id == cohortId) %>%
    rename(start_date = cohort_start_date) %>%
    select(-cohort_definition_id, -cohort_end_date) %>%
    left_join(cdm$observation_period,by = c("subject_id"="person_id")) %>%
    select(subject_id, start_date, observation_period_end_date) %>%
    left_join((cdm[[outcomesCohortTableName]] %>%
                 filter(cohort_definition_id==1)), by = "subject_id") %>%
    mutate(death = !is.na(cohort_start_date),
           time_to_death = observation_period_end_date - start_date) %>%
    select(subject_id, start_date, observation_period_end_date, death, time_to_death) %>%
    left_join((cdm[[outcomesCohortTableName]] %>%
                 filter(cohort_definition_id==2)), by = "subject_id") %>%
    mutate(death_inf = !is.na(cohort_start_date)) %>%
    select(subject_id, start_date, observation_period_end_date, death, time_to_death, death_inf) %>%
    left_join((cdm[[outcomesCohortTableName]] %>%
                 filter(cohort_definition_id==3)), by = "subject_id") %>%
    mutate(death_cv = !is.na(cohort_start_date)) %>%
    select(subject_id, start_date, observation_period_end_date, death, time_to_death, death_inf, death_cv) %>%
    mutate(cr_event = case_when(!death ~ 0,
                                death_inf ~ 2,
                                death_cv ~ 3,
                                death ~ 1),
           period = case_when(start_date < "2020-01-01" ~ 1,
                              start_date >= "2020-01-01" ~ 2))

  severe_asthma_ana <- as.data.frame(cdm$severe_asthma_ana)
  severe_asthma_ana$cr_event <- factor(severe_asthma_ana$cr_event, 0:3, labels = c("censor", "death_other_cause", "death_inf", "death_cv"))
  severe_asthma_ana$period <- factor(severe_asthma_ana$period, 1:2, labels = c("Pre-pandemic", "Pandemic"))

  # Analysis overall survival
  overall <- survfit(Surv(time_to_death,death) ~ 1, data = severe_asthma_ana)

  est_overall <- summary(overall)
  cols_overall <- lapply(c(2:9), function(x) est_overall[x])
  tbl_overall <- do.call(data.frame,cols_overall)

  # Remove columns n.event and n.censor from table (because these will be often < 5)
  tbl_overall <- tbl_overall %>% select(-n.event,-n.censor)
  tbl_overall$n.risk[tbl_overall$n.risk > 0 & tbl_overall$n.risk < 5] <- NA
  write.csv(tbl_overall, paste0(getCohortFolder(cohortId, outputFolder), "/survival_estimates_overall_survival.csv"))

  png(filename = paste0(getCohortFolder(cohortId, outputFolder), "/Overall survival_", db_name, ".png"), width = 1000, height = 700)
  plot(overall,
       xlab = "Days since study entry)", ylab = "Survival probability", xaxt = "n")
  axis(1, at = c(0,365,730,1096,1461,1826,2192))
  grid(nx = 0, ny = NULL)
  dev.off()

  # Competing risk for cause-specific survival
  cr <- survfit(Surv(time_to_death,cr_event)~ 1, data = severe_asthma_ana)

  png(filename = paste0(getCohortFolder(cohortId, outputFolder), "/Cause specific mortality_",db_name,".png"),width = 1000, height = 700)
  plot(cr, col = c("blue","green","red"),
       xlab = "Days since study entry)", ylab = "Probability", xaxt = "n",
       ylim = c(0,0.5))
  axis(1, at = c(0,365,730,1096,1461,1826,2192))
  grid(nx = 0, ny = NULL)
  legend("top", c("Death other cause","Fatal infection","Fatal cardiovascular event"), lty = "solid", col = c("blue","green","red"))
  dev.off()

  # By period
  # Overall survival
  km_fit_period <- survfit(Surv(time_to_death,death) ~ period,data = severe_asthma_ana)
  png(filename = paste0(getCohortFolder(cohortId, outputFolder), "/Overall_survival_by_period_",db_name,".png"),width = 1000, height = 700)
  plot(km_fit_period, lty = c("solid"), col = c("blue","red"),
       xlab = "Days since study entry)", ylab = "Survival probability", xaxt = "n")
  axis(1, at = c(0,365,730,1096,1461,1826,2192))
  legend("center", c("Pre-pandemic","Pandemic"),lty = c("solid"), col = c("blue","red"))
  grid(nx = 0, ny = NULL)
  dev.off()

  # Competing risk for cause-specific survival
  cr_fit_period <- survfit(Surv(time_to_death,cr_event) ~ period,data = severe_asthma_ana)
  png(filename = paste0(getCohortFolder(cohortId, outputFolder), "/Cause_specific_mortality_by_period_",db_name,".png"),width = 1000, height = 700)
  plot(cr_fit_period, col = c("blue","green","red","blue","green","red"), lty = c("solid","solid","solid","dashed","dashed","dashed"),
       xlab = "Days since study entry)", ylab = "Probability", xaxt = "n",
       ylim = c(0,0.5))
  axis(1, at = c(0,365,730,1096,1461,1826,2192))
  grid(nx = 0, ny = NULL)
  legend("top", c("Pre-pandemic, death other cause","Pre-pandemic, fatal cardiovascular event","Pre-pandemic, fatal infection",
                  "Pandemic, death other cause","Pandemic, fatal cardiovascular event","Pandemic, fatal infection"),
         col = c("blue","green","red","blue","green","red"), lty = c("solid","solid","solid","dashed","dashed","dashed"))
  dev.off()

  # For other events
  SurvivalPartOtherEvents(cdm, studyCohortTableName, outcomesCohortTableName, severe_asthma_ana, cohortId, outputFolder, minimum_counts, logger)
}

#' Calculate survival rates and plots for other events
#'
#' @param cdm cdm reference object
#' @param studyCohortTableName name of study cohort table
#' @param outcomesCohortTableName name of outcomes cohort table
#' @param severeAsthmaTable severe asthma table
#' @param cohortId Cohort for which analyses will be done, valid values 1,2 and 3
#' @param outputFolder output folder
#' @param minimum_counts min count
#' @param logger logger object
#'
SurvivalPartOtherEvents <- function(cdm,
                                    studyCohortTableName,
                                    outcomesCohortTableName,
                                    severeAsthmaTable,
                                    cohortId,
                                    outputFolder,
                                    minimum_counts = 5,
                                    logger) {

  info(logger, paste0("Start SurvivalPartOtherEvents for cohortId:", cohortId))

  if (nrow(severeAsthmaTable) > 0) {
    for (outcomeId in c(4:7)) {
      event_name <- cohortSet(cdm[[outcomesCohortTableName]]) %>%
        filter(cohort_definition_id == outcomeId) %>%
        select(cohort_name) %>%
        collect()

      # Find first outcome event after entry in study cohort
      cdm$events <- cdm[[studyCohortTableName]] %>%
        filter(cohort_definition_id == cohortId) %>%
        rename(start_date = cohort_start_date) %>%
        select(-cohort_definition_id, -cohort_end_date) %>%
        inner_join((cdm[[outcomesCohortTableName]] %>%
                      filter(cohort_definition_id == outcomeId)), by = "subject_id") %>%
        filter(cohort_start_date > start_date) %>%
        rename(event_date = cohort_start_date)

      events <- as.data.frame(cdm$events)
      event<- events %>%
        group_by(subject_id) %>%
        arrange(event_date) %>%
        filter(row_number() == 1) %>%
        select(subject_id, event_date) %>%
        collect()

      if (nrow(event) > 0) {
        # Merge event data to cohort date
        severeAsthmaEventTable <- severeAsthmaTable %>%
          left_join(event, by = "subject_id")%>%
          mutate(event_status = !is.na(event_date),
                 time_to_event = as.numeric(event_date - start_date)) %>%
          mutate(time_to_event = ifelse(is.na(time_to_event), time_to_death, time_to_event)) %>%
          select(subject_id, start_date, observation_period_end_date, event_status, time_to_event, period)

        # Survival analyses and plots
        model <- survfit(Surv(time_to_event, event_status) ~ 1, data = severeAsthmaEventTable)

        estimates <- summary(model)
        cols <- lapply(c(2:9), function(x) estimates[x])
        tbl <- do.call(data.frame, cols)

        png(filename = paste0(getCohortFolder(cohortId, outputFolder), "/Survival_to_", event_name, "_", db_name, ".png"),width = 1000, height = 700)
        plot(model,
             xlab = "Days since study entry)", ylab = "Survival probability", xaxt = "n")
        axis(1, at = c(0,365,730,1096,1461,1826,2192))
        grid(nx = 0, ny = NULL)
        dev.off()

        # Remove columns n.event and n.censor from table (because these will be often < 5)
        tbl <- tbl %>% select(-n.event, -n.censor)
        tbl$n.risk[tbl$n.risk > 0 & tbl$n.risk < 5] <- NA
        write.csv(tbl, paste0(getCohortFolder(cohortId, outputFolder), "/survival_estimates_", event_name, "_", db_name, ".csv"))

        # By period
        model_period <- survfit(Surv(time_to_event, event_status) ~ period, data = severeAsthmaEventTable)
        png(filename = paste0(getCohortFolder(cohortId, outputFolder), "/Survival_by_period_", event_name, "_", db_name,".png"), width = 1000, height = 700)
        plot(model_period, col = c("blue","red") ,lty = c("solid"),
             xlab = "Days since study entry)", ylab = "Survival probability", xaxt = "n")
        axis(1, at = c(0,365,730,1096,1461,1826,2192))
        legend("center", c("Pre-pandemic", "Pandemic"), lty = c("solid"), col = c("blue","red"))
        grid(nx = 0, ny = NULL)
        dev.off()
      }
    }
  }
}
