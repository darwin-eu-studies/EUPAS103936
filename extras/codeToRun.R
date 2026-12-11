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

# *******************************************************
# -----------------INSTRUCTIONS -------------------------
# *******************************************************
#
# This CodeToRun.R is the code to open, edit and run.
#
# Below you will find 3 sections: the 1st is for installing the study package and its dependencies,
# the 2nd for running the package, the 3rd is for sharing the results with the study coordinator.
#
# In section 2 below, you will also need to update the code to use your site specific values. Please scroll
# down for specific instructions.
#
#
# *******************************************************
# SECTION 1: Installing
# *******************************************************
#
# 1. See the instructions at https://ohdsi.github.io/Hades/rSetup.html for configuring your R environment, including Java and RStudio.
#
# 2. In RStudio, create a new project by cloning https://github.com/darwin-eu-studies/EUPAS103936
#
# 3. Install renv package
install.packages("renv")
#
# 4. Build the local library. This may take a while:
renv::restore()
#
# 5. Build the R package in the Build menu  -> Install

# *******************************************************
# SECTION 2: Running the package -------------------------------------------------------------------------------
# *******************************************************
#
# Edit the variables below to the correct values for your environment:

library(P1C3001AsthmaBackgroundRates)
library(CDMConnector)
library(CodelistGenerator)
library(DBI)
library(dplyr)
library(here)
library(tidyr)
library(DrugExposureDiagnostics)
library(lubridate)
library(survival)
library(IncidencePrevalence)
library(DrugUtilisation)
library(PatientProfiles)
library(log4r)
library(testthat)

# cohort properties
studyCohortTableName    <- "severe_asthma"
outcomesCohortTableName <- "outcomes_c3001"
charCohortTableName     <- "cohort1_with_char"

# database metadata and connection details -----
# The name/ acronym for the database
# IMPORTANT: to use names SIDIAP, IMASIS and EBB for these databases.
db_name <- " "

# Database connection details -----
# In this study we also use the DBI package to connect to the database
# set up the dbConnect details below (see https://dbi.r-dbi.org/articles/dbi for
# more details)
# you may need to install another package for this
# eg for postgres
# db <- dbConnect(
#   RPostgres::Postgres(),
#   dbname = server_dbi,
#   port = port,
#   host = host,
#   user = user,
#   password = password
# )
db_connect <- function() {
  DBI::dbConnect("....")
}

# The name of the schema that contains the OMOP CDM with patient-level data
cdm_database_schema <- "...."

# The name of the schema where results tables will be created
results_database_schema <- "...."

# Name of stem outcome table in the result schema where the outcome cohorts will
# be stored.
# Notes:
# - if there is an existing table in your results schema with the same names it
#   will be overwritten
# - more than one cohort will be created
# - name must be lower case

stem_table <- ""

# minimum counts that can be displayed according to data governance
minimum_counts <- 5

# phase 1
cohortIds <- 1
runStudyPhase1(db_connect(),
               cdm_database_schema,
               results_database_schema,
               db_name,
               cohortIds,
               studyCohortTableName,
               outcomesCohortTableName,
               stem_table,
               minimum_counts)

# phase 2
cohortIds <- c(1:3)
runStudyPhase2(db_connect(),
               cdm_database_schema,
               results_database_schema,
               db_name,
               cohortIds,
               studyCohortTableName,
               outcomesCohortTableName,
               stem_table,
               minimum_counts)

# phase 2B
if (db_name == "CPRD") {
  runStudyPhase2B(db_connect(),
                  cdm_database_schema,
                  results_database_schema,
                  db_name,
                  cohortIds,
                  studyCohortTableName,
                  outcomesCohortTableName,
                  stem_table,
                  minimum_counts)
}

# phase 3
cohortIds <- c(1,4:7)
runStudyPhase3(db_connect(),
               cdm_database_schema,
               results_database_schema,
               db_name,
               cohortIds,
               studyCohortTableName,
               outcomesCohortTableName,
               charCohortTableName,
               stem_table,
               minimum_counts)
