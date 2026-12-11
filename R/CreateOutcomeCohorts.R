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

#' Create outcome cohorts from "OutcomeCohorts" folder
#'
#' @param cdm cdm reference object
#' @param cohortTableName cohort table name
#' @param logger logger object
#'
#' @return updated cdm object
#'
CreateOutcomeCohorts <- function(cdm, cohortTableName, logger) {
  path <- system.file("OutcomeCohorts", package = "P1C3001AsthmaBackgroundRates")
  cohortDefinition <- readCohortSet(path=path)

  # Names of these json files are 'general', but the 'death' files are all with 'asthma in history'
  info(logger, "Generating outcome cohorts")
  cdm <- generateCohortSet(
    cdm,
    cohortDefinition,
    name = cohortTableName,
    computeAttrition = FALSE,
    overwrite = TRUE
  )
  return(cdm)
}
