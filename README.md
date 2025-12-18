# Meta-analysis of ecological and fisheries spillover around offshore wind farms

This repository contains the code used for the ecological and fisheries spillover analyses presented in my Master’s thesis at James Cook University.

The analyses investigate distance-dependent patterns in fish abundance (lnRR as effect size) around offshore wind farms (OWFs), and changes in fishing density derived from AIS data before and after OWF construction.

# Repository contents

- `Meta-AnalysisOWFspillover.R`  
  Main R script used for data cleaning, model fitting, and figure generation for the ecological spillover analysis.
  The first part investigates ecological spillover portential and the second part investigates fisheries spillover potential.
  

# Methods overview
- Effect sizes were calculated as log response ratios (lnRR).
- Relationship between lnRR and distance to the nearest turbine was modelled using generalized additive models (GAMs).
- Models include ecological and structural covariates such as habitat affinity, target status, trophic level, and scour protection layer (SPL).
- Random effects of study number were included to account for between-study variation.
- For fisheries spilliover analysis, KS-tests, CFDs, and ANOVA was used.

The modelling approach is inspired by:
Ohayon, S., Granot, I., & Belmaker, J. (2021). A meta-analysis reveals edge effects within marine protected areas. Nature Ecology & Evolution, 5(9), 1301-1308. https://doi.org/10.1038/s41559-021-01502-3 

# Author

Solveig Storfjell  
MSc Marine Biology, James Cook University
