library("tidyverse")
library("haven")
library("mediation")
library("stargazer")

hrsvbs16subcyt <- read_dta("/Users/Jake/Desktop/HRS data/HRS2016VBSsupp_0/vbs16aa.dta")
hrsvbs16subcyt$il6ln <- log(hrsvbs16subcyt$PIL6)
hrsvbs16subcyt$il10ln <- log(hrsvbs16subcyt$PIL10)
hrsvbs16subcyt$tnfr1ln <- log(hrsvbs16subcyt$PTNFR1)
hrsvbs16subcyt$hhid <- as.numeric(hrsvbs16subcyt$hhid)
hrsvbs16subcyt$pid <- paste(hrsvbs16subcyt$hhid, substr(hrsvbs16subcyt$pn, 2, 3))

flow <- read_dta("/Users/Jake/Desktop/HRS data/FlowCyto2016/built/stata/FLOCYT2016.dta")
flow$cd4naiveln <- log(1+flow$pcd4n_count)
flow$cd8naiveln <- log(1+flow$pcd8n_count)
flow$hhid <- as.numeric(flow$hhid)
flow$pid <- paste(flow$hhid, substr(flow$pn, 2, 3))

hrsvbs <- read.csv("/Users/Jake/Desktop/HRS data/hrs16vbs.csv", header = T, check.names = F, sep = ",")
hrsvbs$vbsweight <- hrsvbs$PVBSWGTR
hrsvbs$hhid <- as.numeric(hrsvbs$HHID)
hrsvbs$pid <- paste(hrsvbs$hhid, hrsvbs$PN)
hrsvbs$wbc <- hrsvbs$PWBC
hrsvbs$leukocytosis <- ifelse(hrsvbs$PWBC > 11, 1, 0)
hrsvbs$cmvab <- log(hrsvbs$PCMVGE)

hrsage <- read.csv("/Users/Jake/Desktop/HRS data/hrs16covera.csv", header = T, check.names = F, sep = ",")
hrsage$age <- hrsage$PA019
hrsage$pid <- paste(hrsage$HHID, hrsage$PN)

hrssex <- read.csv("/Users/Jake/Desktop/HRS data/hrs16prr.csv", header = T, check.names = F, sep = ",")
hrssex$pid <- paste(hrssex$HHID, hrssex$PN)
hrssex$sex <- as.factor(ifelse(hrssex$PX060_R == 2, "Female", "Male"))

hrshealth <- read.csv("/Users/Jake/Desktop/HRS data/hrs16_health.csv", header = T, check.names = F, sep = ",")
hrshealth$hhid <- as.numeric(hrshealth$HHID)
hrshealth$pid <- paste(hrshealth$hhid, hrshealth$PN)
hrshealth$highBP <- ifelse(hrshealth$PC005 == 1, 1, ifelse(hrshealth$PC005 == 5, 0, NA))
hrshealth$diabetes <- ifelse(hrshealth$PC010 == 1, 1, ifelse(hrshealth$PC010 == 5, 0, NA))
hrshealth$cancer <- ifelse(hrshealth$PC018 == 1, 1, ifelse(hrshealth$PC018 == 5, 0, NA))
hrshealth$heartcondition <- ifelse(hrshealth$PC036 == 1, 1, ifelse(hrshealth$PC036 == 5, 0, NA))

hrs <- hrssex[,c("pid", "sex")]
hrs <- merge(hrs, hrsage[,c("pid", "age")], by = "pid", all.x = T)
hrs <- merge(hrs, hrsvbs16subcyt[,c("pid", "il6ln", "il10ln", "tnfr1ln")], by = "pid", all.x = T)
hrs <- merge(hrs, flow[,c("pid", "cd4naiveln", "cd8naiveln" )], by = "pid", all.x = T)
hrs <- merge(hrs, hrsvbs[,c("pid", "vbsweight", "leukocytosis", "cmvab")], by = "pid", all.x = T)
hrs <- merge(hrs, hrshealth[,c("pid", "highBP", "diabetes", 'cancer', "heartcondition")], by = "pid", all.x = T)
hrs <- filter(hrs, age >= 50)

hrs$il6ln <- as.numeric(scale(hrs$il6ln))
hrs$il10ln <- as.numeric(scale(hrs$il10ln))
hrs$tnfr1ln <- as.numeric(scale(hrs$tnfr1ln))

hrs$cd4naiveln <- as.numeric(scale(hrs$cd4naiveln))
hrs$cd8naiveln <- as.numeric(scale(hrs$cd8naiveln))
hrs$cmvab <- as.numeric(scale(hrs$cmvab))

hrs$male <- ifelse(hrs$sex == "Male", 1, 0)

hrs <- hrs[!is.na(hrs$il6ln) & !is.na(hrs$il10ln) & !is.na(hrs$tnfr1ln) & !is.na(hrs$cd4naiveln) & !is.na(hrs$cd8naiveln) & 
             !is.na(hrs$highBP) & !is.na(hrs$diabetes) & !is.na(hrs$cancer) & !is.na(hrs$heartcondition) & !is.na(hrs$lymphocytes),]

mean(hrs$leukocytosis)
# 0.02868901

hrs <- filter(hrs, leukocytosis == 0)

hrs$hyporheart <- ifelse(hrs$highBP == 1 | hrs$heartcondition == 1, 1, 0)

hrs$il6ln <- Winsorize(hrs$il6ln, val = quantile(hrs$il6ln, probs = c(0.01, 0.99)))
hrs$il10ln <- Winsorize(hrs$il10ln, val = quantile(hrs$il10ln, probs = c(0.01, 0.99)))
hrs$tnfr1ln <- Winsorize(hrs$tnfr1ln, val = quantile(hrs$tnfr1ln, probs = c(0.01, 0.99)))
hrs$cd4naiveln <- Winsorize(hrs$cd4naiveln, val = quantile(hrs$cd4naiveln, probs = c(0.01, 0.99)))
hrs$cd8naiveln <- Winsorize(hrs$cd8naiveln, val = quantile(hrs$cd8naiveln, probs = c(0.01, 0.99)))



m1 <- lm(il6ln ~ age + sex + hyporheart + diabetes + cancer, data = hrs, weights = vbsweight)
m2 <- lm(tnfr1ln ~ age + sex + hyporheart + diabetes + cancer, data = hrs, weights = vbsweight)

stargazer(m1, m2, 
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.05, 0.01, 0.001), 
          star.char = c("*", "**", "***"), 
          out = "/Users/Jake/Downloads/hrspredictcyt_91125.html")



m1 <- lm(il10ln ~ age + sex + hyporheart + diabetes + cancer, data = hrs, weights = vbsweight)
m2 <- lm(il10ln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = hrs, weights = vbsweight)

m3 <- lm(cd4naiveln ~ age + sex + hyporheart + diabetes + cancer, data = hrs, weights = vbsweight)
m4 <- lm(cd4naiveln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = hrs, weights = vbsweight)

m5 <- lm(cd8naiveln ~ age + sex + hyporheart + diabetes + cancer, data = hrs, weights = vbsweight)
m6 <- lm(cd8naiveln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = hrs, weights = vbsweight)

stargazer(m1, m2, m3, m4, m5, m6,
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.05, 0.01, 0.001), 
          star.char = c("*", "**", "***"), 
          out = "/Users/Jake/Downloads/hrspredict_93025.html")


m1 <- lm(cd4naiveln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = hrs, weights = vbsweight)
m2 <- lm(cd4naiveln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln + cmvab, data = hrs, weights = vbsweight) # log transformed due to positive skew (positive offset 2345 with 0)

m4 <- lm(cd8naiveln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = hrs, weights = vbsweight)
m5 <- lm(cd8naiveln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln + cmvab, data = hrs, weights = vbsweight) # log transformed due to positive skew (positive offset 2345 with 0)

stargazer(m1, m2, m4, m5,
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.05, 0.01, 0.001), 
          star.char = c("*", "**", "***"), 
          out = "/Users/Jake/Downloads/hrspredictnaivet_cmv_91725.html")



out <- lm(cd4naiveln ~ il6ln + tnfr1ln + age + sex + diabetes + cancer + hyporheart, 
          data = hrs, weights = vbsweight)
med <- lm(il6ln ~ tnfr1ln + age + sex + diabetes + cancer + hyporheart, data = hrs, weights = vbsweight)
medmod <- mediation::mediate(med, out, treat = "age", mediator = "il6ln", sims = 1000)
summary(medmod)












system("pip install pandas==1.3.5")
system("pip install dxpy --upgrade")

install.packages(c("readr", "dplyr", "mediation", "stargazer")) 

library(readr)
library(dplyr)
library(mediation)
library(stargazer)

projectid <- "project-XXXXXXXXXXXXXXXXXXXXXXXX"
rid <- "record-XXXXXXXXXXXXXXXXXXXXXXXX"
# Assign joint dataset project-id:record-id
dataset <- glue::glue("{projectid}:{rid}") # project id and record id will be unique to each application/project

cmd <- glue::glue("dx extract_dataset {dataset} -ddd")
cmd
system(cmd)

codings_file <- list.files(pattern="*.codings.csv")
codings_df <- read_csv(codings_file, show_col_types = FALSE)
head(codings_df)

entity_dict_file <- system("ls *.entity_dictionary.csv", intern=TRUE)
entity_dict_df <- read_csv(entity_dict_file, show_col_types = FALSE)
head(entity_dict_df)

data_dict_file <- list.files(pattern="*.data_dictionary.csv")
data_dict_df <- read_csv(data_dict_file, show_col_types = FALSE)
data_dict_df <- data_dict_df 

data_dict_df <- mutate(data_dict_df, ent_field = glue::glue("{entity}.{name}"))

filtered_dict <- data_dict_df %>%
  filter(
    grepl("Diagnoses - main ICD10", title) |
      grepl("cause of death", title) | 
      grepl("Date of death", title) | 
      grepl("COVID-19 vacc", title) | 
      grepl("Date lost", title)
  ) %>%
  arrange(title) 
filtered_dict <- filtered_dict[c(2:3,11:16),]

field_list <- filtered_dict %>%
  pull(ent_field)

field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list

cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o covid.csv"
cmd <- glue::glue(cohort_template)
cmd
system(cmd)

covid <- read_csv("covid.csv", show_col_types = FALSE)
colnames(covid) <- c("pid", "datelost", "datedeath", "mainicd10", "firstvac0", "firstvac1", 
                     "secondvac0","secondvac1", "primary_death_cause0")

covid$yeardeath <- as.numeric(substr(covid$datedeath, 1,4))

diedprepan <- covid[!is.na(covid$yeardeath) & covid$yeardeath < 2020,"pid"]

lost <- covid[!is.na(covid$datelost),"pid"]

covidhospital <- covid[!is.na(covid$mainicd10) & grepl("U071", covid$mainicd10),"pid"]
coviddeath <- covid[!is.na(covid$primary_death_cause0) & covid$primary_death_cause0 == "U071","pid"]

filtered_dict <- data_dict_df %>%
  filter(
    grepl("GDF15", title) | 
      grepl("IL10;I", title) | 
      grepl("IL1B", title) | 
      grepl("TNF;Tumor", title) | 
      grepl("IL6;I", title) | 
      grepl("TNFRSF1A", title) | 
      grepl("GFRAL", title)
  ) %>%
  arrange(title) 

field_list <- filtered_dict %>%
  pull(ent_field)

field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list

cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o olink.csv"
cmd <- glue::glue(cohort_template)
cmd
system(cmd)

olink <- read_csv("olink.csv", show_col_types = FALSE)
colnames(olink) <- c("pid", "gdf150", "gdf152", "gdf153", "gfral0", "il100", "il102", "il103",
                     "il1b0", "il1b2", "il1b3", "il60", "il62", "il63", "tnfa0", "tnfa2", "tnfa3",
                     "tnfr10", "tnfr12", "tnfr13")

filtered_dict <- data_dict_df %>%
  filter(
    grepl("Age at recruitment", title) | 
      grepl("Age when attended assessment centre", title) | 
      grepl("Sex", title) | 
      grepl("Townsend", title)
  ) %>%
  arrange(title) 
filtered_dict <- filtered_dict[c(1:5,7,18),]

field_list <- filtered_dict %>%
  pull(ent_field)

field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list


cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o demo.csv"
cmd <- glue::glue(cohort_template)
cmd
system(cmd)

demo <- read_csv("demo.csv", show_col_types = FALSE)
colnames(demo) <- c("pid", "agerecruit", "age0", "age1", "age2", "age3", "sex", "ses")

filtered_dict <- data_dict_df %>%
  filter(
    grepl("Lymphocyte count", title) | 
      grepl("White blood cell", title)
  ) %>%
  arrange(title) 
filtered_dict <- filtered_dict[c(11:13,24:26),]

field_list <- filtered_dict %>%
  pull(ent_field)

field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list


cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o wbc.csv"
cmd <- glue::glue(cohort_template)
cmd
system(cmd)

wbc <- read_csv("wbc.csv", show_col_types = FALSE)
colnames(wbc) <- c("pid", "lymph0", "lymph1", "lymph2", "wbc0", "wbc1", "wbc2")

filtered_dict <- data_dict_df %>%
  filter(
    grepl("Cancer diagnosed", title) | 
      grepl("Diabetes diagnosed", title) | 
      grepl("Vascular/heart problems", title) | 
      grepl("Blood clot, DVT", title)
  ) %>%
  arrange(title) 

field_list <- filtered_dict %>%
  pull(ent_field)

field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list

cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o health.csv"
cmd <- glue::glue(cohort_template)
cmd
system(cmd)

health <- read_csv("health.csv", show_col_types = FALSE)
colnames(health) <- c("pid", "lung0", "lung1", "lung2", "lung3", 
                      "cancer0", "cancer1", "cancer2", "cancer3",
                      "diabetes0", "diabetes1", "diabetes2", "diabetes3",
                      "heart0", "heart1", "heart2")

d <- merge(demo, health, by = "pid")
d <- merge(d, wbc, by = "pid")
d <- merge(d, olink, by = "pid")
d <- merge(d, cmv, by = "pid")

d$covidhospital <- ifelse(d$pid %in% covidhospital$pid, 1, 0)
d$coviddeath <- ifelse(d$pid %in% coviddeath$pid, 1, 0)

d$diabetes0 <- ifelse(d$diabetes0 < 0, NA, d$diabetes0)
d$cancer0 <- ifelse(d$cancer0 < 0, NA, d$cancer0)
d$lung0 <- ifelse(grepl("-3", d$lung0), NA, ifelse(grepl("-7", d$lung0), 0, 1))
d$heart0 <- ifelse(grepl("-3", d$heart0), NA, ifelse(grepl("-7", d$heart0), 0, 1))

d$leukocytosis <- ifelse(d$wbc0 > 11, 1, 0)

d <- filter(d, !is.na(gdf150) & !is.na(il1b0) & !is.na(il60) & !is.na(tnfa0) & !is.na(tnfr10) & !is.na(il100) & !is.na(cancer0) & !is.na(lung0) & !is.na(diabetes0) & !is.na(heart0) & leukocytosis == 0)
# 0.0237 with leukocytosis 

d$gdf150 <- as.numeric(scale(d$gdf150))
d$il100 <- as.numeric(scale(d$il100))
d$il1b0 <- as.numeric(scale(d$il1b0))
d$il60 <- as.numeric(scale(d$il60))
d$tnfa0 <- as.numeric(scale(d$tnfa0))
d$tnfr10 <- as.numeric(scale(d$tnfr10))

d$il60 <- Winsorize(d$il60, val = quantile(d$il60, probs = c(0.01, 0.99)))
d$gdf150 <- Winsorize(d$gdf150, val = quantile(d$gdf150, probs = c(0.01, 0.99)))
d$il100 <- Winsorize(d$il100, val = quantile(d$il100, probs = c(0.01, 0.99)))
d$il1b0 <- Winsorize(d$il1b0, val = quantile(d$il1b0, probs = c(0.01, 0.99)))
d$tnfa0 <- Winsorize(d$tnfa0, val = quantile(d$tnfa0, probs = c(0.01, 0.99)))
d$tnfr10 <- Winsorize(d$tnfr10, val = quantile(d$tnfr10, probs = c(0.01, 0.99)))

d$diedprepan <- ifelse(d$pid %in% diedprepan$pid, 1, 0)
d <- filter(d, diedprepan == 0)

d$covid <- ifelse(d$coviddeath == 1 | d$covidhospital == 1, 1, 0)
# 552 covid (out of 40643)

d$lost <- ifelse(d$pid %in% lost$pid, 1, 0) # n = 110
d <- filter(d, lost == 0)

dnd <- filter(d, heart0 == 0 & lung0 == 0 & cancer0 == 0 & diabetes0 == 0)
# 17666 with no disease 
# 154 covid


m1 <- lm(il1b0 ~ sex + age0 + heart0 + cancer0 + diabetes0, data = d)
m2 <- lm(il60 ~ sex + age0 + heart0 + cancer0 + diabetes0, data = d)
m3 <- lm(tnfa0 ~ sex + age0 + heart0 + cancer0 + diabetes0, data = d)
m4 <- lm(tnfr10 ~ sex + age0 + heart0 + cancer0 + diabetes0, data = d)

stargazer(m1, m2, m3, m4, 
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.05, 0.01, 0.001), 
          star.char = c("*", "**", "***"), 
          out = "/home/rstudio-server/agediseasecytmodels_91225.html")


m1 <- lm(il100 ~ sex + age0 + heart0 + cancer0 + diabetes0, data = d)
m2 <- lm(il100 ~ sex + age0 + heart0 + cancer0 + diabetes0 + il1b0 + il60 + tnfa0 + tnfr10, data = d)
m3 <- lm(gdf150 ~ sex + age0 + heart0 + cancer0 + diabetes0, data = d)
m4 <- lm(gdf150 ~ sex + age0 + heart0 + cancer0 + diabetes0 + il1b0 + il60 + tnfa0 + tnfr10, data = d)

stargazer(m1, m2, m3, m4, 
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.05, 0.01, 0.001), 
          star.char = c("*", "**", "***"), 
          out = "/home/rstudio-server/agediseaseil10gdf15models_10125.html")


m1 <- glm(covid ~ sex + age0 + heart0 + cancer0 + diabetes0, family=binomial(link="logit"),
          data = d)
m2 <- glm(covid ~ sex + age0 + heart0 + cancer0 + diabetes0 + il1b0 + il60 + tnfa0 + tnfr10, 
          family=binomial(link="logit"),
          data = d)
m3 <- glm(covid ~ sex + age0 + heart0 + cancer0 + diabetes0 + il1b0 + il60 + tnfa0 + tnfr10 + il100 + gdf150, 
          family=binomial(link="logit"),
          data = d)

m4 <- glm(covid ~ sex + age0, family=binomial(link="logit"),
          data = dnd)
m5 <- glm(covid ~ sex + age0 + il1b0 + il60 + tnfa0 + tnfr10, 
          family=binomial(link="logit"),
          data = dnd)
m6 <- glm(covid ~ sex + age0 + il1b0 + il60 + tnfa0 + tnfr10 + il100 + gdf150, 
          family=binomial(link="logit"),
          data = dnd)

stargazer2 <- function(model, odd.ratio = F, ...) {
  if(!("list" %in% class(model))) model <- list(model)
  
  if (odd.ratio) {
    coefOR2 <- lapply(model, function(x) exp(coef(x)))
    seOR2 <- lapply(model, function(x) exp(coef(x)) * summary(x)$coef[, 2])
    p2 <- lapply(model, function(x) summary(x)$coefficients[, 4])
    stargazer(model, coef = coefOR2, se = seOR2, p = p2, ...)
    
  } else {
    stargazer(model, ...)
  }
}

models <- list(m1, m2, m3, m4, m5, m6)

stargazer2(models, odd.ratio = T, 
           align = T, single.row = T, digits = 2, star.cutoffs = c(0.05, 0.01, 0.001), 
           star.char = c("*", "**", "***"), ci = TRUE, ci.level = 0.95, 
           out = "/home/rstudio-server/covidcytmodels_91225.html")


out <- glm(covid ~ sex + age0 + heart0 + cancer0 + diabetes0 + il1b0 + il60 + tnfa0 + tnfr10, 
           family=binomial(link="logit"),
           data = d)
med <- lm(il60 ~ sex + age0 + heart0 + cancer0 + diabetes0 + il1b0 + tnfa0 + tnfr10, data = d)
medmod <- mediation::mediate(med, out, treat = "age0", mediator = "il60", sims = 1000)
summary(medmod)


