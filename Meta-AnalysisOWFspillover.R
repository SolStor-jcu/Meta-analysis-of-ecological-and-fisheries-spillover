# SCRIPT MASTER THESIS 
#Solveig Storfjell
#______________________________________________________________
# THIS CODE WAS INSPIRED BY OHAYON ET AL., 2021.
# Ohayon, S., Granot, I., & Belmaker, J. (2021).
# A meta-analysis reveals edge effects within marine protected areas. 
# Nature Ecology & Evolution, 5(9), 1301-1308. https://doi.org/10.1038/s41559-021-01502-3 

######################################################################
# PART 1: ECOLOGICAL SPILLOVER ANALYSIS
######################################################################
#1: LOAD PACKAGES
#______________________________________________________________
#::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
library(ggplot2)
library(vegan)
library(tidyverse)
library(dplyr)
library(mgcv)
library(janitor)
library(car)
library(AICcmodavg)
library(readxl)
library(gratia)
library(patchwork)
library(nortest)
# 2; READ AND CLEAN DATASETS
#______________________________________________________________
#::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#Dataset with all datapoints
raws <- readxl::read_excel("DataSpecies.xlsx", sheet = "Sheet1") |>
  janitor::clean_names()
#Dataset with selected species with more than 12 points
raws2 <- readxl::read_excel("DataSpecies.xlsx", sheet = "selected") |>
  janitor::clean_names()
#quick look at data
plot(log(mean_value)~distance_to_turbine_m, data=raws)
plot(ln_rr~distance_to_turbine_m, data=raws)
plot(log(mean_value)~distance_to_turbine_m, data=raws2)
plot(ln_rr~distance_to_turbine_m, data=raws2)

# 3: PREPPING, SELECTING AND DEFINING VARIABLES FULL SET
#______________________________________________________________
#::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

data_for_gam <- raws |>
  transmute(
    study_number             = factor(as.character(study_number)),  
    distance_to_turbine_m    = as.numeric(distance_to_turbine_m),
    ln_rr                    = as.numeric(ln_rr),
    mean_value               = as.numeric(mean_value),
    fish_taxa                = as.factor(fish_taxa),
    owf_region               = as.factor(owf_region),
    target_status            = as.factor(target_status),
    habitat                  = as.factor(habitat),
    trophic_level            = as.numeric(trophic_level),
    turbine_type = case_when(
      turbine_type %in% c(
        "3 legged jacket",
        "4 legged jacket",
        "3 and 4 legged jacket",
        "3 and 4 legged jacket foundation",
        "4 and 3 legged jacket"
      ) ~ "jacket",
      TRUE ~ turbine_type
    ) |> factor(),
    total_transects          = as.numeric(total_transects),
    spl                      = factor(ifelse(spl == 1, "yes", "no"), levels = c("no","yes")),
    fshing_restriction       = factor(ifelse(fshing_restriction == 1, "yes", "no"), levels = c("no","yes")),
    country                  = factor(as.character(country)),
    study_month              = factor(as.character(study_month)),
    owf_size_n_turbines      = as.numeric(owf_size_n_turbines),
    trophic_level_factor     = as.factor(as.character(trophic_level_factor)),
    design                   = factor(as.character(design)),
    operating_years_of_study = as.numeric(operating_years_of_study)
  ) |>
  # make sure no values are missing
  filter(is.finite(distance_to_turbine_m), is.finite(ln_rr)) |>
  # weights are log(1 + total_transects), studies with more transects and samples have more to say
  # This is because so few studies rport SE
  mutate(
    wt_log = ifelse(is.finite(total_transects), log1p(total_transects), 1)
  )


str(data_for_gam)

#checking normality
hist(data_for_gam$ln_rr, breaks=100, xlim=c(-7, 7))#pretty much normal
qqnorm(data_for_gam$ln_rr); qqline(data_for_gam$ln_rr, col=2)
shapiro.test(data_for_gam$ln_rr)
ks.test(data_for_gam$ln_rr, pnorm, mean(data_for_gam$ln_rr), sd(data_for_gam$ln_rr))
nortest::ad.test(data_for_gam$ln_rr)


# 4: GAUSSIAN GAM MODELS W/LNRR FULL SET
#______________________________________________________________
#::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
#DISTANCE 
m_dist <- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, k=50, bs = "ad") + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist)
gam.check(m_dist)
gratia::draw(m_dist)

m_distk <- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    habitat*spl +
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)

summary(m_distk)
gam.check(m_distk)
gratia::draw(m_distk)


#SPL
#...............................................................................
m_dist2<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    spl + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist2)
gam.check(m_dist2)
gratia::draw(m_dist2)

m_dist2k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    spl + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist2k)
gam.check(m_dist2k)
gratia::draw(m_dist2k)

#TARGET STATUS
#...............................................................................
m_dist3<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    target_status + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist3)
gam.check(m_dist3)
gratia::draw(m_dist3)

m_dist3k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    target_status + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist3k)
gam.check(m_dist3k)
gratia::draw(m_dist3k)

#HABITAT
#...............................................................................
m_dist4<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    habitat + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist4)
gam.check(m_dist4)
gratia::draw(m_dist4)

m_dist4k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    habitat + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist4k)
gam.check(m_dist4k)
gratia::draw(m_dist4k)

#TROPHIC LEVEL
#...............................................................................
m_dist5<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    trophic_level + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist5)
gam.check(m_dist5)
gratia::draw(m_dist5)

m_dist5k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    trophic_level + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist5k)
gam.check(m_dist5k)
gratia::draw(m_dist5k)

#COUNTRY
#...............................................................................
m_dist6<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    country + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist6)
gam.check(m_dist6)
gratia::draw(m_dist6)

m_dist6k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    country + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist6k)
gam.check(m_dist6k)
gratia::draw(m_dist6k)

#STUDY MONTH
#...............................................................................
m_dist7<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    study_month + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist7)
gam.check(m_dist7)
gratia::draw(m_dist7)

m_dist7k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    study_month + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist7k)
gam.check(m_dist7k)
gratia::draw(m_dist7k)

#DESIGN
#...............................................................................
m_dist8<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    design + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist8)
gam.check(m_dist8)
gratia::draw(m_dist8)

m_dist8k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    design + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist8k)
gam.check(m_dist8k)
gratia::draw(m_dist8k)

# OPERATING YEARS OF STUDY
#...............................................................................
m_dist9<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    operating_years_of_study + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist9)
gam.check(m_dist9)
gratia::draw(m_dist9)

m_dist9k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    operating_years_of_study + 
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist9k)
gam.check(m_dist9k)
gratia::draw(m_dist9k)

#TARGET STATUS + TROPHIC LEVEL
#...............................................................................
m_dist10<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    target_status +
    trophic_level +
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist10)
gam.check(m_dist10)
gratia::draw(m_dist10)

m_dist10k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    target_status +
    trophic_level +
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist10k)
gam.check(m_dist10k)
gratia::draw(m_dist10k)

#TARGET STATUS * TROPHIC LEVEL
#...............................................................................
m_dist11<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    target_status *
    trophic_level +
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist11)
gam.check(m_dist11)
gratia::draw(m_dist11)

m_dist11k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    target_status *
    trophic_level +
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist11k)
gam.check(m_dist11k)
gratia::draw(m_dist11k)

#TARGET STATUS + TROPHIC LEVEL* HABITAT
#...............................................................................
m_dist12<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    target_status +
    trophic_level*habitat +
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist12)
gam.check(m_dist12)
gratia::draw(m_dist12)

m_dist12k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    target_status +
    trophic_level*habitat +
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist12k)
gam.check(m_dist12k)
gratia::draw(m_dist12k)

#TARGET STATUS * HABITAT
#...............................................................................
m_dist13<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    target_status*habitat+
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist13)
gam.check(m_dist13)
gratia::draw(m_dist13)

m_dist13k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    target_status*habitat+
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist13k)
gam.check(m_dist13k)
gratia::draw(m_dist13k)


#TARGET STATUS + TROPHIC LEVEL * SPL
#...............................................................................
m_dist14<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    target_status+
    trophic_level*spl+
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist14)
gam.check(m_dist14)
gratia::draw(m_dist14)

m_dist14k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    target_status+
    trophic_level*spl+
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist14k)
gam.check(m_dist14k)
gratia::draw(m_dist14k)

#TARGET STATUS * TROPHIC LEVEL + HABITAT
#...............................................................................
m_dist15<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    target_status*trophic_level+
    habitat +
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist15)
gam.check(m_dist15)
gratia::draw(m_dist15)

m_dist15k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    target_status*trophic_level+
    habitat +
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist15k)
gam.check(m_dist15k)
gratia::draw(m_dist15k)

#TARGET STATUS + TROPHIC LEVEL + HABITAT * SPL
#...............................................................................
m_dist16<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    target_status+
    trophic_level+
    habitat*spl +
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist16)
gam.check(m_dist16)
gratia::draw(m_dist16)

m_dist16k<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=100) +
    target_status+
    trophic_level+
    habitat*spl +
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist16k)
gam.check(m_dist16k)
gratia::draw(m_dist16k)

#OWF SIZE N TURBINES
#...............................................................................
m_dist17<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, bs = "ad", k=50) +
    owf_size_n_turbines +
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)

summary(m_dist17)
gam.check(m_dist17)
gratia::draw(m_dist17)

#TURBINE TYPE
#...............................................................................
m_dist18<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, by=turbine_type, bs = "ad", k=50) +
    turbine_type +
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist18)
gam.check(m_dist18)
gratia::draw(m_dist18)

#FISHING RESTRICTION
#...............................................................................
m_dist19<- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, by=fshing_restriction, bs = "ad", k=50) +
    fshing_restriction +
    s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist19)
gam.check(m_dist19)
gratia::draw(m_dist19)

#AIC TABLE
#...............................................................................
aic_tab_distonly <- dplyr::tibble(
  model = c("base","spl","target","habitat","trophic","country","month","design","opyrs",
            "target+trophic", "target*trophic", "target+trophic*habitat", "target*habitat",
            "target+trophic*spl", "target*trophic+habitat", "target+trophic+habitat*spl",
            "size", "turbinetype","fishres"),
  AICcdist  = c(AICcmodavg::AICc(m_dist), AICcmodavg::AICc(m_dist2), AICcmodavg::AICc(m_dist3),
                AICcmodavg::AICc(m_dist4), AICcmodavg::AICc(m_dist5), AICcmodavg::AICc(m_dist6),
                AICcmodavg::AICc(m_dist7), AICcmodavg::AICc(m_dist8),AICcmodavg::AICc(m_dist9),
                AICcmodavg::AICc(m_dist10), AICcmodavg::AICc(m_dist11), AICcmodavg::AICc(m_dist12),
                AICcmodavg::AICc(m_dist13), AICcmodavg::AICc(m_dist14),AICcmodavg::AICc(m_dist15),
                AICcmodavg::AICc(m_dist16), AICcmodavg::AICc(m_dist17), AICcmodavg::AICc(m_dist18), 
                AICcmodavg::AICc(m_dist19))
) |>
  dplyr::arrange(AICcdist) |>
  dplyr::mutate(delta = AICcdist - min(AICcdist))
print(aic_tab_distonly, n=40)

#summaries, checks and visuals
summary(m_dist)
gam.check(m_dist)
gratia::draw(m_dist)

summary(m_dist2)
gam.check(m_dist2)
gratia::draw(m_dist2)

summary(m_dist3)
gam.check(m_dist3)
gratia::draw(m_dist3)

summary(m_dist4)
gam.check(m_dist4)
gratia::draw(m_dist4)

summary(m_dist5)
gam.check(m_dist5)
gratia::draw(m_dist5)

summary(m_dist6)
gam.check(m_dist6)
gratia::draw(m_dist6)

summary(m_dist7)
gam.check(m_dist7)
gratia::draw(m_dist7)

summary(m_dist8)
gam.check(m_dist8)
gratia::draw(m_dist8)

summary(m_dist9)
gam.check(m_dist9)
gratia::draw(m_dist9)

summary(m_dist10)
gam.check(m_dist10)
gratia::draw(m_dist10)

summary(m_dist11)
gam.check(m_dist11)
gratia::draw(m_dist11)

summary(m_dist12)
gam.check(m_dist12)
gratia::draw(m_dist12)

summary(m_dist13)
gam.check(m_dist13)
gratia::draw(m_dist13)

summary(m_dist14)
gam.check(m_dist14)
gratia::draw(m_dist14)

summary(m_dist15)
gam.check(m_dist15)
gratia::draw(m_dist15)

summary(m_dist16)
gam.check(m_dist16)
gratia::draw(m_dist16)

summary(m_dist17)
gam.check(m_dist17)
gratia::draw(m_dist17)

summary(m_dist18)
gam.check(m_dist18)
gratia::draw(m_dist18)

summary(m_dist19)
gam.check(m_dist19)
gratia::draw(m_dist19)

summary(m_distk)
gam.check(m_distk)
gratia::draw(m_distk)

summary(m_dist2k)
gam.check(m_dist2k)
gratia::draw(m_dist2k)

summary(m_dist3k)
gam.check(m_dist3k)
gratia::draw(m_dist3k)

summary(m_dist4k)
gam.check(m_dist4k)
gratia::draw(m_dist4k)

summary(m_dist5k)
gam.check(m_dist5k)
gratia::draw(m_dist5k)

summary(m_dist6k)
gam.check(m_dist6k)
gratia::draw(m_dist6k)

summary(m_dist7k)
gam.check(m_dist7k)
gratia::draw(m_dist7k)

summary(m_dist8k)
gam.check(m_dist8k)
gratia::draw(m_dist8k)

summary(m_dist9k)
gam.check(m_dist9k)
gratia::draw(m_dist9k)

summary(m_dist10k)
gam.check(m_dist10k)
gratia::draw(m_dist10k)

summary(m_dist11k)
gam.check(m_dist11k)
gratia::draw(m_dist11k)

summary(m_dist12k)
gam.check(m_dist12k)
gratia::draw(m_dist12k)

summary(m_dist13k)
gam.check(m_dist13k)
gratia::draw(m_dist13k)

summary(m_dist14k)
gam.check(m_dist14k)
gratia::draw(m_dist14k)

summary(m_dist15k)
gam.check(m_dist15k)
gratia::draw(m_dist15k)

summary(m_dist16k)
gam.check(m_dist16k)
gratia::draw(m_dist16k)

# SMOOTHS WITH INTERACTIONS
#...............................................................................

#DISTANCE BY SPL
#...............................................................................
m_dist_SPL <- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, by=spl, bs = "ad", k=50) + s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist_SPL)
gam.check(m_dist_SPL)
gratia::draw(m_dist_SPL)

m_dist_SPLk <- mgcv::gam(
  ln_rr ~ s(distance_to_turbine_m, by=spl, bs = "ad", k=100) + s(study_number, bs = "re") ,
  data = data_for_gam, family = gaussian(), method = "REML", weights = wt_log
)
summary(m_dist_SPLk)
gam.check(m_dist_SPLk)
gratia::draw(m_dist_SPLk)

#DISTANCE BY SPL, FIXED: SPL + YEARS + DESIGN
#...............................................................................
m_spl_yrs_des<-mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = spl, bs = "ad", k = 50) + 
    spl +                              
    operating_years_of_study +         
    design +                           
    s(study_number, bs = "re"),        
  data    = data_for_gam,
  family  = gaussian(),
  method  = "REML",
  weights = wt_log                    
)
summary(m_spl_yrs_des)
gam.check(m_spl_yrs_des)
gratia::draw(m_spl_yrs_des)

# DISTANCE BY HABITAT:
# FIXED: SPL + HABITAT + OPERATING YEARS OF STUDY + DESIGN
#...............................................................................
m_habitat <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = habitat, bs = "ad", k = 50) + 
    spl +
    habitat +
    operating_years_of_study +
    design +
    s(study_number, bs = "re"), 
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

summary(m_habitat)
gam.check(m_habitat)
gratia::draw(m_habitat)

# DISTANCE BY HABITAT 2: 
# FIXED: SPL + HABITAT +TARGET STATUS + TROPHIC LEVEL + DESIGN
#...............................................................................
m_habitat2 <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = habitat, bs = "ad", k = 50) + 
    spl +
    habitat +
    target_status +
    trophic_level+
    design +
    s(study_number, bs = "re"), 
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

summary(m_habitat2)
gam.check(m_habitat2)
gratia::draw(m_habitat2)

# DISTNACE BY HABITAT 3:
# FIXED: HABITAT + TARGET STATUS * TROPHIC LEVEL + DESIGN
#...............................................................................
m_habitat3 <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = habitat, bs = "ad", k = 50) + 
    habitat +
    target_status*
    trophic_level+
    design +
    s(study_number, bs = "re"), 
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

summary(m_habitat3)
gam.check(m_habitat3)
gratia::draw(m_habitat3)

# DISTANCE BY HABITAT 4:
# FIXED: TARGET STATUS + TROPHIC LEVEL + HABITAT*SPL
#...............................................................................
m_habitat4 <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = habitat, bs = "ad", k = 50) + 
    target_status+
    trophic_level+
    habitat*spl +
    s(study_number, bs = "re"), 
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

summary(m_habitat4)
gam.check(m_habitat4)
gratia::draw(m_habitat4)

m_habitat4K <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = habitat, bs = "ad", k = 100) + 
    target_status+
    trophic_level+
    habitat*spl +
    s(study_number, bs = "re"), 
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

summary(m_habitat4K)
gam.check(m_habitat4K)
gratia::draw(m_habitat4K)

# DISTANCE BY TARGET STATUS:
# FIXED: SPL + HABITAT + TROPHIC LEVEL
#...............................................................................
m_target <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = target_status, bs = "ad", k = 50) +
    spl+
    habitat +
    trophic_level +
    s(study_number, bs = "re"),
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

summary(m_target)
gam.check(m_target)
gratia::draw(m_target)

# DISTANCE BY TARGET STATUS 2:
# FIXED: TARGET STATUS + TROPHIC LEVEL + HABITAT * SPL
#...............................................................................
m_target2 <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = target_status, bs = "ad", k = 50) +
    target_status+
    trophic_level+
    habitat*spl +
    s(study_number, bs = "re"),
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

summary(m_target2)
gam.check(m_target2)
gratia::draw(m_target2)

m_target25 <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = target_status, bs = "ad", k = 50) +
    target_status+
    trophic_level_factor+
    habitat*spl +
    s(study_number, bs = "re"),
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

summary(m_target25)
gam.check(m_target25)
gratia::draw(m_target25)

# DISTANCE BY TARGET STATUS 3:
# FIXED: TARGET STATUS + TROPHIC LEVEL + HABITAT + FISHING RESTRICTION
#...............................................................................
m_target3 <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = target_status, bs = "ad", k = 50) +
    target_status+
    trophic_level+
    habitat+
    fshing_restriction +
    s(study_number, bs = "re"),
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

summary(m_target3)
gam.check(m_target3)
gratia::draw(m_target3)

# DISTANCE BY TARGET STATUS 4:
# FIXED: TARGET STATUS + TROPHIC LEVEL + HABITAT + TURBINE TYPE
#...............................................................................
m_target4 <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = target_status, bs = "ad", k = 50) +
    target_status+
    trophic_level+
    habitat+
    turbine_type +
    s(study_number, bs = "re"),
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

summary(m_target4)
gam.check(m_target3)
gratia::draw(m_target3)


# DISTANCE BY DESIGN:
# FIXED: SPL + TROPHIC LEVEL + TARGET STATUS
#...............................................................................
m_design <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = design, bs = "ad", k = 50) +
    spl+
    trophic_level +
    target_status +
    s(study_number, bs = "re"),
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

summary(m_design)
gam.check(m_design)
gratia::draw(m_design)

# DISTANCE BY COUNTRY:
#...............................................................................
m_country <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = country, bs = "ad", k = 50) +
    s(study_number, bs = "re"),
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)
summary(m_country)
gam.check(m_country)
gratia::draw(m_country)

# DISTANCE BY MONTH:
#...............................................................................
m_month <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = study_month, bs = "ad", k = 50) +
    s(study_number, bs = "re"),
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

gratia::draw(m_month)
summary(m_month)
gam.check(m_month)

# DISTANCE AND TROPHIC LEVEL SMOOTHS:
#...............................................................................
m_trophic <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, bs = "ad", k = 50) +
    s(trophic_level, k=5) +
    s(study_number, bs = "re"),
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

gratia::draw(m_trophic)
summary(m_trophic)
gam.check(m_trophic)


# DISTANCE BY OWF REGION
#...............................................................................
m_region <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = owf_region, bs = "ad", k = 50),
  data = data_for_gam,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

gratia::draw(m_region)
summary(m_region)
gam.check(m_region)

#AIC TABLE
#...............................................................................

aic_tab_dist <- dplyr::tibble(
  model = c("base","spl","target","habitat","trophic","country","month","design","opyrs",
            "target+trophic", "target*trophic", "target+trophic*habitat", "target*habitat",
            "target+trophic*spl", "target*trophic+habitat", "target+trophic+habitat*spl",
            "size", "turbinetype","fishres", "byspl","byspl+yrs+des", "byhabitat","byhabitat2",
            "byhabitat3", "byhabitat4", "bytarget", "bytarget2", "bydesign", "bycountry", "bymonth",
            "addsmoothtrophic", "trophicfac", "targettrophac"),
  AICcdist  = c(AICcmodavg::AICc(m_dist), AICcmodavg::AICc(m_dist2), AICcmodavg::AICc(m_dist3),
                AICcmodavg::AICc(m_dist4), AICcmodavg::AICc(m_dist5), AICcmodavg::AICc(m_dist6),
                AICcmodavg::AICc(m_dist7), AICcmodavg::AICc(m_dist8),AICcmodavg::AICc(m_dist9),
                AICcmodavg::AICc(m_dist10), AICcmodavg::AICc(m_dist11), AICcmodavg::AICc(m_dist12),
                AICcmodavg::AICc(m_dist13), AICcmodavg::AICc(m_dist14),AICcmodavg::AICc(m_dist15),
                AICcmodavg::AICc(m_dist16), AICcmodavg::AICc(m_dist17), AICcmodavg::AICc(m_dist18), 
                AICcmodavg::AICc(m_dist19), AICcmodavg::AICc(m_dist_SPL), AICcmodavg::AICc(m_spl_yrs_des), 
                AICcmodavg::AICc(m_habitat), AICcmodavg::AICc(m_habitat2), AICcmodavg::AICc(m_habitat3), 
                AICcmodavg::AICc(m_habitat4),AICcmodavg::AICc(m_target), AICcmodavg::AICc(m_target2),
                AICcmodavg::AICc(m_design), AICcmodavg::AICc(m_country),AICcmodavg::AICc(m_month),
                AICcmodavg::AICc(m_trophic),AICcmodavg::AICc(m_trophicfac), AICcmodavg::AICc(m_target25))
) |>
  dplyr::arrange(AICcdist) |>
  dplyr::mutate(delta = AICcdist - min(AICcdist))
print(aic_tab_dist, n=40)

# MODELLING THE SELECTED SPECIES
# 5: PREPPING, SELECTING AND DEFINING VARIABLES SELECTED SPECIES
#______________________________________________________________
#::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

data_for_gam2 <- raws2 |>
  transmute(
    study_number             = factor(as.character(study_number)),   
    distance_to_turbine_m    = as.numeric(distance_to_turbine_m),
    ln_rr                    = as.numeric(ln_rr),
    mean_value               = as.numeric(mean_value),
    fish_taxa                = as.factor(fish_taxa),
    target_status            = as.factor(target_status),
    habitat                  = as.factor(habitat),
    trophic_level            = as.numeric(trophic_level),
    turbine_type             = factor(as.character(turbine_type)),
    total_transects          = as.numeric(total_transects),
    spl                      = factor(ifelse(spl == 1, "yes", "no"), levels = c("no","yes")),
    country                  = factor(as.character(country)),
    design                   = factor(as.character(design)),
    operating_years_of_study = as.numeric(operating_years_of_study)
  ) |>
  # make sure no values are missing
  filter(is.finite(distance_to_turbine_m), is.finite(ln_rr)) |>
  # weights are log(1 + total_transects), studies with more transects and samples have more to say
  # This is because so few studies rport SE
  mutate(
    wt_log = ifelse(is.finite(total_transects), log1p(total_transects), 1)
  )

str(data_for_gam2)

#checking normality
hist(data_for_gam2$ln_rr, breaks=100, xlim=c(-7, 7))#pretty much normal
qqnorm(data_for_gam2$ln_rr); qqline(data_for_gam2$ln_rr, col=2)
shapiro.test(data_for_gam2$ln_rr)

# 6: GAUSSIAN GAM MODELS W/LNRR SELECTED SPECIES - these take long to run
#____________________________________________________________________________________
#::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#DISTANCE BY TAXA
#...............................................................................
m_spec <- mgcv::gam(
  ln_rr ~ #response
    s(distance_to_turbine_m, 
      by = fish_taxa, 
      bs = "ad", 
      k = 50) + 
    s(study_number, bs = "re"), 
  data = data_for_gam2,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)
summary(m_spec)
gam.check(m_spec)

#DISTANCE BY TAXA 2:
# FIXED: SPL + HABITAT + TROPHIC LEVEL + TARGET STATUS
#...............................................................................
m_spec2 <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = fish_taxa, bs = "ad", k = 50) + 
    spl +
    habitat +
    trophic_level +
    target_status +
    s(study_number, bs = "re"), 
  data = data_for_gam2,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)
gratia::draw(m_spec2)
summary(m_spec2)
gam.check(m_spec2)


# DISTANCE BY TAXA 3:
# FIXED: SPL + OPERATING YEARS OF STUDY = DESIGN
#...............................................................................
m_spec3 <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = fish_taxa, bs = "ad", k = 50) + 
    spl +
    operating_years_of_study +         
    design +
    s(study_number, bs = "re"), #study is random effect
  data = data_for_gam2,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

gratia::draw(m_spec3)
summary(m_spec3)
gam.check(m_spec3)

# DISTANCE BY TAXA 4:
# FIXED: HABITAT + TARGET STATUS * TROPHIC LEVEL + DESIGN
#...............................................................................
m_spec4 <- mgcv::gam(
  ln_rr ~ 
    s(distance_to_turbine_m, by = fish_taxa, bs = "ad", k = 50) + #distance smooth by habitat
    habitat +
    target_status*
    trophic_level+
    design +
    s(study_number, bs = "re"), #study is random effect
  data = data_for_gam2,
  family = gaussian(),
  method = "REML",
  weights = wt_log
)

summary(m_spec4)
gratia::draw(m_spec4)
gam.check(m_spec4)

# AIC TABLE
#...............................................................................
aic_tab2 <- dplyr::tibble(
  model = c("1","2","3", "4"),
  AICc2  = c(AICcmodavg::AICc(m_spec), AICcmodavg::AICc(m_spec2), 
             AICcmodavg::AICc(m_spec3),AICcmodavg::AICc(m_spec4))
) |>
  dplyr::arrange(AICc2) |>
  dplyr::mutate(delta = AICc2 - min(AICc2))
print(aic_tab2)




# 7: PLOTS
#______________________________________________________________________________
#::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

#TARGET STATUS
#..............................................................................
# 1. Base theme
base_theme <- theme_bw() +
  theme(
    strip.text   = element_blank(),
    plot.title   = element_blank(),
    panel.grid   = element_blank(),
    plot.caption = element_blank(),
    
    axis.text.x  = element_text(size = 10),
    axis.text.y  = element_text(size = 10),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    plot.subtitle = element_text(size = 14, face = "bold")
  )

# 2. Extract each smooth 

# Highly commercial
p_high <- draw(m_target2,
          select = "s(distance_to_turbine_m):target_statusHighly_commercial") +
          geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey40", linewidth = 0.6) +
          labs(title = NULL, 
               subtitle= "Highly commercial", 
               x = NULL, 
               y = "Effect size (lnRR)") +
          base_theme

# Commercial
p_com <- draw(m_target2,
              select = "s(distance_to_turbine_m):target_statusCommercial") +
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey40", linewidth = 0.6) +
  labs(title = NULL, subtitle = "Commercial",
       y = NULL,
       x = NULL) +
  base_theme

# Minor commercial
p_minor <- draw(m_target2,
                select = "s(distance_to_turbine_m):target_statusMinor_commercial") +
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,subtitle = "Minor Commercial",
    x = "Distance to nearest turbine (m)",
    y = "Effect size (lnRR)"
  ) +
  base_theme

# Non-target
p_non <- draw(m_target2,
              select = "s(distance_to_turbine_m):target_statusNon_target") +
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,subtitle = "Non-target",
    x = "Distance to nearest turbine (m)",
    y = NULL
  ) +
  base_theme

# x-axis breaks
p_com   <- p_com   + scale_x_continuous(breaks = seq(0, 8000, by = 1000))
p_high  <- p_high  + scale_x_continuous(breaks = seq(0, 8000, by = 1000))
p_minor <- p_minor + scale_x_continuous(breaks = seq(0, 8000, by = 1000))
p_non   <- p_non   + scale_x_continuous(breaks = seq(0, 8000, by = 1000))

## 3. Combine
final_plot_target <- wrap_plots(
  p_high,p_com ,
  p_minor, p_non,
  ncol = 2
) + 
  plot_annotation(
    title = "Effect of distance to turbine on lnRR by target status"
  ) &
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  )

final_plot_target


# HABITAT
#..............................................................................

# 1. Base theme 
base_theme <- theme_bw() +
  theme(
    strip.text   = element_blank(),
    plot.title   = element_blank(),
    panel.grid   = element_blank(),
    plot.caption = element_blank(),
    
    axis.text.x  = element_text(size = 10),
    axis.text.y  = element_text(size = 10),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    plot.subtitle = element_text(size = 14, face = "bold")
  )

# Helper
make_main_line_dashed <- function(p) {
  line_idx <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomLine"), logical(1)))
  if (length(line_idx) > 0) {
    p$layers[[line_idx[1]]]$aes_params$linetype <- "dashed"
  }
  p
}

# 2. Extract each smooth
# Row 1
p_benthic_mixed <- draw(m_habitat4,
                        select = "s(distance_to_turbine_m):habitatBenthic_mixed"
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,subtitle = "Benthic mixed", x = NULL, y = "Effect size (lnRR)") +
  base_theme

p_benthic_reef <- draw(m_habitat4,
                       select = "s(distance_to_turbine_m):habitatBenthic_reef"
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,subtitle = "Benthic reef", x = NULL, y = NULL) +
  base_theme

# Row 2
p_benthic_sand <- draw(m_habitat4,
                       select = "s(distance_to_turbine_m):habitatBenthic_sand"
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,subtitle = "Benthic sand", x = NULL, y = NULL) +
  base_theme

p_benthopelagic_mixed <- draw(m_habitat4,
                              select = "s(distance_to_turbine_m):habitatBenthopelagic_mixed"
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,subtitle = "Benthopelagic mixed", x = NULL, y = "Effect size (lnRR)") +
  base_theme

# Row 3
p_benthopelagic_reef <- draw(m_habitat4,
                             select = "s(distance_to_turbine_m):habitatBenthopelagic_reef"
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,subtitle = "Benthopelagic reef", x = "Distance to nearest turbine (m)", y = NULL) +
  base_theme

p_benthopelagic_sand <- draw(m_habitat4,
                             select = "s(distance_to_turbine_m):habitatBenthopelagic_sand"
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,subtitle = "Benthopelagic sand", x = "Distance to nearest turbine (m)", y = NULL) +
  base_theme
p_benthopelagic_sand <- make_main_line_dashed(p_benthopelagic_sand)  # dashed main smooth = NON-SIGNIF

# Row 4 
p_pelagic <- draw(m_habitat4,
                  select = "s(distance_to_turbine_m):habitatPelagic"
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,subtitle = "Pelagic", x = "Distance to nearest turbine (m)", y = "Partial effect on lnRR") +
  base_theme
p_pelagic <- make_main_line_dashed(p_pelagic)  #dashed main smooth = NON-SIGNIF

p_spacer <- plot_spacer()

#x-axis breaks 
breaks_m <- seq(0, 8000, by = 1000)
p_benthic_mixed        <- p_benthic_mixed        + scale_x_continuous(breaks = breaks_m)
p_benthic_reef         <- p_benthic_reef         + scale_x_continuous(breaks = breaks_m)
p_benthic_sand         <- p_benthic_sand         + scale_x_continuous(breaks = breaks_m)
p_benthopelagic_mixed  <- p_benthopelagic_mixed  + scale_x_continuous(breaks = breaks_m)
p_benthopelagic_reef   <- p_benthopelagic_reef   + scale_x_continuous(breaks = breaks_m)
p_benthopelagic_sand   <- p_benthopelagic_sand   + scale_x_continuous(breaks = breaks_m)
p_pelagic              <- p_pelagic              + scale_x_continuous(breaks = breaks_m)

# 3. Combine 
final_plot_habitat <- wrap_plots(
  p_benthic_mixed,       p_benthic_reef,
  p_benthic_sand,        p_benthopelagic_mixed,
  p_benthopelagic_reef,  p_benthopelagic_sand,
  p_pelagic,             p_spacer,
  ncol = 3
) +
  plot_annotation(
    title = "Effect of distance to turbine on lnRR by habitat"
  ) &
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  )

final_plot_habitat


# TAXA
#..............................................................................

## 1. Base theme 
base_theme_spec <- theme_bw() +
  theme(
    strip.text    = element_blank(),
    plot.title    = element_blank(),
    panel.grid    = element_blank(),
    plot.caption  = element_blank(),
    plot.tag      = element_blank(),  
    
    axis.text.x   = element_text(size = 10),
    axis.text.y   = element_text(size = 10),
    axis.title.x  = element_text(size = 14),
    axis.title.y  = element_text(size = 14),
    plot.subtitle = element_text(size = 14, face = "bold")
  )

breaks_x <- seq(0, 8000, by = 1000)

## 2. Extract each smooth 

#  Row 1 

p_cod <- draw(m_spec2,
              select = "s(distance_to_turbine_m):fish_taxaAtlantic cod") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "Atlantic cod",
       x = NULL,
       y = "Effect size (lnRR)") +
  base_theme_spec +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))

p_goby <- draw(m_spec2,
               select = "s(distance_to_turbine_m):fish_taxaBlack goby") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "Black goby",
       x = NULL,
       y = NULL) +
  base_theme_spec +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))

p_eelpout <- draw(m_spec2,
                  select = "s(distance_to_turbine_m):fish_taxaEelpout") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "Eelpout",
       x = NULL,
       y = NULL) +   
  base_theme_spec +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))


# Row 2

p_flounder <- draw(m_spec2,
                   select = "s(distance_to_turbine_m):fish_taxaEuropean flounder") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "European flounder",
       x = NULL,
       y = NULL) +
  base_theme_spec +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))

p_crab <- draw(m_spec2,
               select = "s(distance_to_turbine_m):fish_taxaEuropean green crab") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "European green crab",
       x = NULL,
       y = "Effect size (lnRR)") +
  base_theme_spec +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))

p_plaice <- draw(m_spec2,
                 select = "s(distance_to_turbine_m):fish_taxaEuropean plaice") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "European plaice",
       x = NULL,
       y = NULL) +   
  base_theme_spec +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))


# Row 3

p_wrasse <- draw(m_spec2,
                 select = "s(distance_to_turbine_m):fish_taxaGoldsinny wrasse") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "Goldsinny wrasse",
       x = NULL,
       y = NULL) +
  base_theme_spec +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))

p_bullhead <- draw(m_spec2,
                   select = "s(distance_to_turbine_m):fish_taxaLong-spined bullhead") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "Long-spined bullhead",
       x = NULL,
       y = NULL) +
  base_theme_spec +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))

p_sculpin <- draw(m_spec2,
                  select = "s(distance_to_turbine_m):fish_taxaShorthorn sculpin") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "Shorthorn sculpin",
       x = NULL,
       y = "Effect size (lnRR)") +   
  base_theme_spec +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))


# Row 4 

p_eel <- draw(m_spec2,
              select = "s(distance_to_turbine_m):fish_taxaEuropean eel",
              linetype = "dashed") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "European eel",
       x = "Distance to nearest turbine (m)",
       y = NULL) +
  base_theme_spec +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))
p_eel <- make_main_line_dashed(p_eel)
p_raitts <- draw(m_spec2,
                 select = "s(distance_to_turbine_m):fish_taxaRaitt's sandeel",
                 linetype = "dashed") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "Raitt's sandeel",
       x = "Distance to nearest turbine (m)",
       y = NULL) +
  base_theme_spec +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))
p_raitts <- make_main_line_dashed(p_raitts)

p_sandeel <- draw(m_spec2,
                  select = "s(distance_to_turbine_m):fish_taxaSandeel",
                  linetype = "dashed") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "Sandeel",
       x = "Distance to nearest turbine (m)",
       y = NULL) +   
  base_theme_spec +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))
p_sandeel <- make_main_line_dashed(p_sandeel)

# Row 5 NON-significant at bottom

p_whiting <- draw(m_spec2,
                  select = "s(distance_to_turbine_m):fish_taxaWhiting",
                  linetype = "dashed") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "Whiting",
       x = "Distance to nearest turbine (m)",
       y = "Effect size (lnRR)") +
  base_theme_spec +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))
p_whiting <- make_main_line_dashed(p_whiting)

## 3. Combine
final_plot_species <- wrap_plots(
  p_cod,      p_goby,     p_eelpout,
  p_flounder, p_crab,     p_plaice,
  p_wrasse,   p_bullhead, p_sculpin,
  p_eel,      p_raitts,   p_sandeel,
  p_whiting,
  ncol = 3
) +
  plot_annotation(
    title = "Effect of distance to turbine on lnRR by taxa"
  ) &
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  )

final_plot_species

#SPL
#..............................................................................

## 1. Base theme 
base_theme_spl <- theme_bw() +
  theme(
    strip.text    = element_blank(),
    plot.title    = element_blank(),
    panel.grid    = element_blank(),
    plot.caption  = element_blank(),
    plot.tag      = element_blank(),
    
    axis.text.x   = element_text(size = 10),
    axis.text.y   = element_text(size = 10),
    axis.title.x  = element_text(size = 14),
    axis.title.y  = element_text(size = 14),
    plot.subtitle = element_text(size = 14, face = "bold")
  )

breaks_x <- seq(0, 8000, by = 1000)

# 2. Extract each smooth

# spl = no 
p_spl_no <- draw(m_dist_SPL,
                 select = "s(distance_to_turbine_m):splno") +
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "SPL: no",
       x = "Distance to nearest turbine (m)",
       y = "Effect size (lnRR)") +
  base_theme_spl +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))

# spl = yes 
p_spl_yes <- draw(m_dist_SPL,
                  select = "s(distance_to_turbine_m):splyes") +
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey40", linewidth = 0.6) +
  labs(title = NULL,
       subtitle = "SPL: yes",
       x = "Distance to nearest turbine (m)",
       y = NULL) +
  base_theme_spl +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))

# 3. Combine 
final_plot_spl <- wrap_plots(
  p_spl_no, p_spl_yes,
  ncol = 2
) +
  plot_annotation(
    title = "Effect of distance to turbine on lnRR by SPL"
  ) &
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  )

final_plot_spl


# DISTANCE ONLY (no interaction)
#..............................................................................

## 1. Base theme  
base_theme_dist <- theme_bw() +
  theme(
    strip.text    = element_blank(),
    plot.title    = element_blank(),
    panel.grid    = element_blank(),
    plot.caption  = element_blank(),
    plot.tag      = element_blank(),
    
    axis.text.x   = element_text(size = 10),
    axis.text.y   = element_text(size = 10),
    axis.title.x  = element_text(size = 14),
    axis.title.y  = element_text(size = 14),
    plot.subtitle = element_text(size = 14, face = "bold")
  )

breaks_x <- seq(0, 8000, by = 1000)

# 2. Single distance smooth  
p_dist <- draw(m_dist16,
               select = "s(distance_to_turbine_m)") +
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey40", linewidth = 0.6) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Distance to nearest turbine (m)",
    y = "Effect size (lnRR)"
  ) +
  base_theme_dist +
  scale_x_continuous(breaks = breaks_x, limits = c(0, 8000))

## 3. Final plot 
final_plot_dist <- p_dist +
  plot_annotation(
    title = "Effect of distance to turbine on lnRR"
  ) &
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  )

final_plot_dist

######################################################################
# PART 2: FISHERIES SPILLOVER ANALYSIS
######################################################################

# 1. PACKAGES
# ============================================================
library(readxl)
library(dplyr)
library(ggplot2)
library(janitor)
library(viridis)
library(lme4)
library(lmerTest)
library(broom)


# 2. IMPORT DATA
# ============================================================
df_raw <- read_excel(
  "FisheriesSpilloverFinal.xlsx",
  sheet = 1
) %>%
  clean_names()

# Inspect structure
str(df_raw)
unique(df_raw$year)
unique(df_raw$wind_farm_group)
table(df_raw$wind_farm_group, df_raw$ring_km)


# 3. DEFINE PERIOD + FACTORS
# ============================================================
df <- df_raw %>%
  mutate(
    period = if_else(year %in% c(2013, 2014), "2013/2014", "2023/2024"),
    period = factor(period, levels = c("2013/2014", "2023/2024")),
    wind_farm_group = factor(wind_farm_group),
    ring_km = as.numeric(ring_km)
  )

df_analysis <- df


# 4. DESCRIPTIVE PLOTS: MEAN DENSITY VS DISTANCE
# ============================================================
df_mean_period <- df_analysis %>%
  group_by(wind_farm_group, period, ring_km) %>%
  summarise(
    mean_density = mean(density_h_km2, na.rm = TRUE),
    .groups = "drop"
  )

ggplot(df_mean_period,
       aes(ring_km, mean_density, colour = period, group = period)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2) +
  facet_wrap(~ wind_farm_group) +
  scale_colour_viridis_d() +
  labs(
    title = "Mean fishing density vs distance by wind farm",
    x = "Distance from OWF (km)",
    y = "Mean fishing density (hours km⁻²)",
    colour = "Period"
  ) +
  theme_minimal(base_size = 12)

# Mean density vs distance across all wind farms
df_mean_period_all <- df_analysis %>%
  group_by(period, ring_km) %>%
  summarise(
    mean_density = mean(density_h_km2, na.rm = TRUE),
    .groups = "drop"
  )

ggplot(df_mean_period_all,
       aes(ring_km, mean_density, linetype = period, group = period)) +
  geom_line(colour = "black", linewidth = 1.1) +
  geom_point(colour = "black", size = 2) +
  scale_linetype_manual(
    values = c(
      "2013/2014" = "solid",
      "2023/2024" = "dashed"
    )
  ) +
  scale_x_continuous(breaks = 0:10) +
  labs(
    title = "Mean fishing density with distance from OWFs",
    x = "Distance from OWF (km)",
    y = expression("Mean fishing density (hours km"^{-2}*")"),
    linetype = "Period"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank()
  )

# Mean density vs distance across all wind farms + 95% CI
df_mean_period_all <- df_analysis %>%
  group_by(period, ring_km) %>%
  summarise(
    n = sum(!is.na(density_h_km2)),
    mean_density = mean(density_h_km2, na.rm = TRUE),
    sd_density   = sd(density_h_km2, na.rm = TRUE),
    se_density   = sd_density / sqrt(n),
    ci_low  = mean_density - 1.96 * se_density,
    ci_high = mean_density + 1.96 * se_density,
    .groups = "drop"
  )

ggplot(df_mean_period_all,
       aes(ring_km, mean_density, linetype = period, group = period)) +
  geom_ribbon(
    aes(ymin = ci_low, ymax = ci_high),
    fill = "grey70",
    alpha = 0.35,
    colour = NA
  ) +
  geom_line(colour = "black", linewidth = 0.7) +
  geom_point(colour = "black", size = 2) +
  scale_linetype_manual(
    values = c("2013/2014" = "solid",
               "2023/2024" = "dashed")
  ) +
  scale_x_continuous(breaks = 0:10) +
  labs(
    title = "Mean fishing density with distance from OWFs",
    x = "Distance from OWF (km)",
    y = expression("Mean fishing density (hours km"^{-2}*")"),
    linetype = "Period"
  ) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank())

# 5. CUMULATIVE FREQ. DIST. AND KOLMOGOROV-SMIRNOV
# ============================================================
x_max <- 10  
linetypes <- c("2013/2014" = "solid", "2023/2024" = "dashed")

# HELPER
make_cfd <- function(dat, group_vars) {
  dat %>%
    group_by(across(all_of(c(group_vars, "period", "ring_km")))) %>%
    summarise(effort = sum(density_h_km2, na.rm = TRUE), .groups = "drop") %>%
    arrange(across(all_of(c(group_vars, "period"))), ring_km) %>%
    group_by(across(all_of(c(group_vars, "period")))) %>%
    mutate(
      cfd   = cumsum(effort),
      total = sum(effort),
      cum_prob = ifelse(total > 0, cfd / total, NA_real_)
    ) %>%
    ungroup()
}

# ACROSS ALL OWFs TOTAL
#..............................................................................
cfd_total <- make_cfd(df_analysis, group_vars = character(0))

p_total <- ggplot(
  cfd_total,
  aes(x = ring_km, y = cum_prob, linetype = period, group = period)
) +
  geom_line(colour = "black", linewidth = 0.7) +
  geom_point(colour = "black", size = 1) +
  scale_linetype_manual(values = linetypes) +
  scale_x_continuous(breaks = 0:x_max, limits = c(0, x_max)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    title = "Cumulative fishing density with distance from OWFs",
    x = "Distance from OWF (km)",
    y = expression("Cumulative proportion of total fishing density (hours km"^-2*")"),
    linetype = "Period"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.6)
  )

p_total


total_cfd <- df_analysis %>%
  group_by(period, ring_km) %>%
  summarise(effort = sum(density_h_km2, na.rm = TRUE), .groups = "drop") %>%
  arrange(period, ring_km) %>%
  group_by(period) %>%
  mutate(
    cfd      = cumsum(effort),
    total    = sum(effort),
    cum_prob = ifelse(total > 0, cfd / total, NA_real_)
  ) %>%
  ungroup()
total_cfd_wide <- total_cfd %>%
  select(period, ring_km, cum_prob) %>%
  pivot_wider(names_from = period, values_from = cum_prob) %>%
  drop_na(`2013/2014`, `2023/2024`) %>% 
  arrange(ring_km)

ks_total <- ks.test(
  total_cfd_wide$`2013/2014`,
  total_cfd_wide$`2023/2024`,
  exact = FALSE
)
ks_total

# INDIVIDUAL OWFs
#..............................................................................
cfd_wf <- make_cfd(df_analysis, group_vars = c("wind_farm_group"))

p_wf <- ggplot(
  cfd_wf,
  aes(x = ring_km, y = cum_prob, linetype = period, group = period)
) +
  geom_line(colour = "black", linewidth = 0.7) +
  geom_point(colour = "black", size = 1) +
  facet_wrap(~ wind_farm_group) +
  scale_linetype_manual(values = linetypes) +
  scale_x_continuous(breaks = 0:x_max, limits = c(0, x_max)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    title = "Cumulative fishing density with distance from OWFs (OWF specific)",
    x = "Distance from OWF (km)",
    y = expression("Cumulative proportion of total fishing density (hours km"^-2*")"),
    linetype = "Period"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.6),
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold")
  )

p_wf

wf_cfd <- df_analysis %>%
  group_by(wind_farm_group, period, ring_km) %>%
  summarise(effort = sum(density_h_km2, na.rm = TRUE), .groups = "drop") %>%
  arrange(wind_farm_group, period, ring_km) %>%
  group_by(wind_farm_group, period) %>%
  mutate(
    cfd      = cumsum(effort),
    total    = sum(effort),
    cum_prob = ifelse(total > 0, cfd / total, NA_real_)
  ) %>%
  ungroup()

ks_by_wf <- wf_cfd %>%
  select(wind_farm_group, period, ring_km, cum_prob) %>%
  pivot_wider(names_from = period, values_from = cum_prob) %>%
  drop_na(`2013/2014`, `2023/2024`) %>%
  group_by(wind_farm_group) %>%
  summarise(
    ks = list(ks.test(`2013/2014`, `2023/2024`, exact = FALSE)),
    D  = ks[[1]]$statistic,
    p  = ks[[1]]$p.value,
    .groups = "drop"
  )

ks_by_wf




# 6. LINEAR MIXED-EFFECTS MODEL
# ============================================================

mod_lmer <- lmer(
  density_h_km2 ~ period * ring_km + (1 | wind_farm_group),
  data = df_analysis,
  REML = TRUE
)

summary(mod_lmer)
anova(mod_lmer)

# Model diagnostics
par(mfrow = c(2, 2))
plot(mod_lmer)
par(mfrow = c(1, 1))


# 7. WIND-FARM-SPECIFIC ANOVA 
## ============================================================

anova_wf <- df_analysis %>%
  group_by(wind_farm_group) %>%
  do({
    mod <- aov(density_h_km2 ~ period + ring_km, data = .)
    tidy(mod)
  })

print(anova_wf, n = 24)
