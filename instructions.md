
# Instructions for installing and running the study package

Below are the instructions for installing and then running the package.

## How to install the study package

There are several ways in which one could install the `P1C3001AsthmaBackgroundRates` package. However, we recommend using the `renv` package:

1. See the instructions [here](https://ohdsi.github.io/Hades/rSetup.html) for configuring your R environment, including Java and RStudio.

2. In RStudio, create a new project by cloning https://github.com/darwin-eu-studies/EUPAS103936

3. Install the latest version of renv:
```install.packages("renv") ```

4. Build the local library. This may take a while:
```renv::restore() ```

5. Build the R package in the Build menu  -> Install

6. All code below is in extras/codeToRun.R. Just open this file in RStudio.

## How to run the study package

Open the file extras/codeToRun.R and follow the instructions there
