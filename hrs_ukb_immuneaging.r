###############################################################################

## US HRS analysis 

###############################################################################
library("tidyverse")
library("haven")
library(stargazer)
library(robustbase)

hrsvbs16subcyt <- read_dta("/filepath/vbs16aa.dta")
hrsvbs16subcyt$il6ln <- log(hrsvbs16subcyt$pil6)
hrsvbs16subcyt$il10ln <- log(hrsvbs16subcyt$pil10)
hrsvbs16subcyt$tnfr1ln <- log(hrsvbs16subcyt$ptnfr1)
hrsvbs16subcyt$hhid <- as.numeric(hrsvbs16subcyt$hhid)
hrsvbs16subcyt$pid <- paste(hrsvbs16subcyt$hhid, substr(hrsvbs16subcyt$pn, 2, 3))

flow <- read_dta("/filepath/FLOCYT2016.dta")
flow$cd4naiveln <- log(1+flow$pcd4n_count)
flow$cd8naiveln <- log(1+flow$pcd8n_count)
flow$hhid <- as.numeric(flow$hhid)
flow$pid <- paste(flow$hhid, substr(flow$pn, 2, 3))

hrsvbs <- read.csv("/filepath/hrs16vbs.csv", header = T, check.names = F, sep = ",")
hrsvbs$vbsweight <- hrsvbs$PVBSWGTR
hrsvbs$hhid <- as.numeric(hrsvbs$HHID)
hrsvbs$pid <- paste(hrsvbs$hhid, hrsvbs$PN)
hrsvbs$wbc <- hrsvbs$PWBC
hrsvbs$leukocytosis <- ifelse(hrsvbs$PWBC > 11, 1, 0)
hrsvbs$cmvstatus <- ifelse(hrsvbs$PCMVGINT == 3, 1, ifelse(hrsvbs$PCMVGINT == 2, 0, NA))
hrsvbs$cmvab <- hrsvbs$PCMVGE
hrsvbs$rbc <- hrsvbs$PRBC
hrsvbs$plat <- hrsvbs$PPLT

hrsage <- read.csv("/filepath/hrs16covera.csv", header = T, check.names = F, sep = ",")
hrsage$age <- hrsage$PA019
hrsage$pid <- paste(hrsage$HHID, hrsage$PN)

hrssex <- read.csv("/filepath/hrs16prr.csv", header = T, check.names = F, sep = ",")
hrssex$pid <- paste(hrssex$HHID, hrssex$PN)
hrssex$sex <- as.factor(ifelse(hrssex$PX060_R == 2, "Female", "Male"))

hrshealth <- read.csv("/filepath/hrs16_health.csv", header = T, check.names = F, sep = ",")
hrshealth$hhid <- as.numeric(hrshealth$HHID)
hrshealth$pid <- paste(hrshealth$hhid, hrshealth$PN)
hrshealth$highBP <- ifelse(hrshealth$PC005 == 1, 1, ifelse(hrshealth$PC005 == 5, 0, NA))
hrshealth$diabetes <- ifelse(hrshealth$PC010 == 1, 1, ifelse(hrshealth$PC010 == 5, 0, NA))
hrshealth$cancer <- ifelse(hrshealth$PC018 == 1, 1, ifelse(hrshealth$PC018 == 5, 0, NA))
hrshealth$lungdisease <- ifelse(hrshealth$PC030 == 1, 1, ifelse(hrshealth$PC030 == 5, 0, NA))
hrshealth$heartcondition <- ifelse(hrshealth$PC036 == 1, 1, ifelse(hrshealth$PC036 == 5, 0, NA))

hrshealth$weight <- ifelse(hrshealth$PC139 > 400, NA, hrshealth$PC139*0.453592)

hrshealth$cancerremiss <- ifelse(hrshealth$PC023 == 7, 1, 0)
hrshealth$cancerremiss <- ifelse(is.na(hrshealth$cancerremiss), 0, hrshealth$cancerremiss)

hrshealth$cancerbetter <- ifelse(hrshealth$PC023 == 1, 1, 0)
hrshealth$cancerbetter <- ifelse(is.na(hrshealth$cancerbetter), 0, hrshealth$cancerbetter)

hrs <- hrssex[,c("pid", "sex")]
hrs <- merge(hrs, hrsage[,c("pid", "age")], by = "pid", all.x = T)
hrs <- merge(hrs, hrsvbs16subcyt[,c("pid","il6ln", "tnfr1ln","il10ln","pil6","pil10","ptnfr1")], by = "pid", all.x = T)
hrs <- merge(hrs, flow[,c("pid", "cd4naiveln", "cd8naiveln", "pcd4n_count","pcd8n_count")], by = "pid", all.x = T)
hrs <- merge(hrs, hrsvbs[,c("pid", "vbsweight", "leukocytosis", "cmvstatus", "cmvab", "rbc", "plat")], by = "pid", all.x = T)
hrs <- merge(hrs, hrshealth[,c("pid", "highBP", "diabetes", 'cancer', "lungdisease", "heartcondition","weight","cancerremiss","cancerbetter")], 
             by = "pid", all.x = T)

hrs <- filter(hrs, age >= 50)

hrs <- hrs[!is.na(hrs$il6ln) & !is.na(hrs$il10ln) & !is.na(hrs$tnfr1ln) & !is.na(hrs$cd4naiveln) & !is.na(hrs$cd8naiveln) & 
             !is.na(hrs$highBP) & !is.na(hrs$diabetes) & !is.na(hrs$cancer) & !is.na(hrs$lungdisease) & !is.na(hrs$heartcondition) & 
             !is.na(hrs$rbc) & !is.na(hrs$plat) & !is.na(hrs$weight) & !is.na(hrs$cmvab),]

hrs <- filter(hrs, leukocytosis == 0)

hrs$weight <- as.numeric(scale(hrs$weight))
hrs$rbc <- as.numeric(scale(hrs$rbc))
hrs$plat <- as.numeric(scale(hrs$plat))
hrs$il6ln <- as.numeric(scale(hrs$il6ln))
hrs$il10ln <- as.numeric(scale(hrs$il10ln))
hrs$tnfr1ln <- as.numeric(scale(hrs$tnfr1ln))
hrs$cd4naiveln <- as.numeric(scale(hrs$cd4naiveln))
hrs$cd8naiveln <- as.numeric(scale(hrs$cd8naiveln))
hrs$cmvstatus <- ifelse(is.na(hrs$cmvstatus), 1, hrs$cmvstatus)
hrs$hyporheart <- ifelse(hrs$highBP == 1 | hrs$heartcondition == 1, 1, 0)
hrs$cancer <- ifelse(hrs$cancerbetter == 1 | hrs$cancerremiss == 1, 0, hrs$cancer)
hrs$male <- ifelse(hrs$sex == "Male", 1, 0)

gdf <- read_dta("filepath/HCAPBIOPILOTA_R.dta")

gdf$hhid <- as.numeric(gdf$hhid)
gdf$pid <- paste(gdf$hhid, substr(gdf$pn, 2, 3))
gdf$gdf15ln <- log(gdf$pGDF_15)

hrs <- merge(hrs, gdf[,c("pid", "gdf15ln","pGDF_15")], by = "pid", all.x = T)
hrs$gdf15ln <- as.numeric(scale(hrs$gdf15ln))

gdf <- filter(hrs, !is.na(gdf15ln)) 


il6hist1 <- gghistogram(hrs, x = "pil6", rug = TRUE, fill = "brown") + xlab("IL-6 (raw)")
il6hist2 <- gghistogram(hrs, x = "il6ln", rug = TRUE, fill = "brown") + xlab("IL-6 (logged)")

tnfr1hist1 <- gghistogram(hrs, x = "ptnfr1", rug = TRUE, fill = "red") + xlab("TNFR1 (raw)")
tnfr1hist2 <- gghistogram(hrs, x = "tnfr1ln", rug = TRUE, fill = "red") + xlab("TNFR1 (logged)")

il6tnfr1hist <- ggarrange(il6hist1, il6hist2, tnfr1hist1, tnfr1hist2,
                          ncol = 2,
                          nrow = 2)
il6tnfr1hist

ggsave("/Users/Jake/Downloads/il6tnfr1hist.png", plot = il6tnfr1hist, dpi = "retina",
       height = 6, width = 8)


il10hist1 <- gghistogram(hrs, x = "pil10", rug = TRUE, fill = "dodgerblue4") + xlab("IL-10 (raw)")
il10hist2 <- gghistogram(hrs, x = "il10ln", rug = TRUE, fill = "dodgerblue4") + xlab("IL-10 (logged)")

gdf15hist1 <- gghistogram(gdf, x = "pGDF_15", rug = TRUE, fill = "dodgerblue") + xlab("GDF-15 (raw)")
gdf15hist2 <- gghistogram(gdf, x = "gdf15ln", rug = TRUE, fill = "dodgerblue") + xlab("GDF-15 (logged)")

il10gdf15hist <- ggarrange(il10hist1, il10hist2, gdf15hist1, gdf15hist2, 
                           ncol = 2,
                           nrow = 2)
il10gdf15hist

ggsave("/Users/Jake/Downloads/il10gdf15hist.png", plot = il10gdf15hist, dpi = "retina",
       height = 6, width = 8)


cd4thist1 <- gghistogram(hrs, x = "pcd4n_count", rug = TRUE, fill = "orchid4") + xlab("Naive CD4T (raw)")
cd4thist2 <- gghistogram(hrs, x = "cd4naiveln", rug = TRUE, fill = "orchid4") + xlab("Naive CD4T (logged)")

cd8thist1 <- gghistogram(hrs, x = "pcd8n_count", rug = TRUE, fill = "orchid") + xlab("Naive CD8T (raw)")
cd8thist2 <- gghistogram(hrs, x = "cd8naiveln", rug = TRUE, fill = "orchid") + xlab("Naive CD8T (logged)")

naivethist <- ggarrange(cd4thist1, cd4thist2, cd8thist1, cd8thist2, 
                        ncol = 2,
                        nrow = 2)
naivethist

ggsave("/Users/Jake/Downloads/naivethist.png", plot = naivethist, dpi = "retina",
       height = 6, width = 8)


rbchist <- gghistogram(hrs, x = "rbc", rug = TRUE, fill = "red4") + xlab("Red Blood Cells")
plathist <- gghistogram(hrs, x = "plat", rug = TRUE, fill = "brown1") + xlab("Platelets")
weighthist <- gghistogram(hrs, x = "weight", rug = TRUE, fill = "dodgerblue") + xlab("Weight")

histplots <- ggarrange(rbchist, plathist, weighthist, 
                       ncol = 1,
                       nrow = 3)
histplots

ggsave("/Users/Jake/Downloads/hrsrbcplatweighthist.png", plot = histplots, dpi = "retina",
       height = 10, width = 10)


gdf15hist1 <- gghistogram(hrs, x = "pGDF_15", rug = TRUE, fill = "dodgerblue") + xlab("GDF-15 (raw)")
gdf15hist2 <- gghistogram(hrs, x = "gdf15ln", rug = TRUE, fill = "dodgerblue") + xlab("GDF-15 (logged)")
gdf15hist3 <- gghistogram(hrs[hrs$gdf15ln >= -4 & hrs$gdf15ln <= 4,], x = "gdf15ln", rug = TRUE, fill = "dodgerblue") + 
  xlab("GDF-15 (outliers trimmed)")
gdf15plots <- ggarrange(gdf15hist1, gdf15hist2, gdf15hist3,
                        ncol = 3)
gdf15plots

ggsave("/Users/Jake/Downloads/hrsgdf15hist.png", plot = gdf15plots, dpi = "retina",
       height = 4, width = 10)


weighted.mean(hrs$age, hrs$vbsweight)
weighted.mean(hrs$male, hrs$vbsweight)
weighted.mean(hrs$hyporheart, hrs$vbsweight)
weighted.mean(hrs$diabetes, hrs$vbsweight)
weighted.mean(hrs$cancer, hrs$vbsweight)

weighted.mean(gdf$age, gdf$vbsweight)
weighted.mean(gdf$male, gdf$vbsweight)
weighted.mean(gdf$hyporheart, gdf$vbsweight)
weighted.mean(gdf$diabetes, gdf$vbsweight)
weighted.mean(gdf$cancer, gdf$vbsweight)

cor.test(hrs$il6ln, hrs$il10ln)
cor.test(hrs$il6ln, hrs$tnfr1ln)
cor.test(hrs$tnfr1ln, hrs$il10ln)

cor.test(gdf$gdf15ln, gdf$il10ln)
cor.test(gdf$gdf15ln, gdf$il6ln)
cor.test(gdf$gdf15ln, gdf$tnfr1ln)


m1 <- lmrob(il6ln ~ age + sex + hyporheart + diabetes + cancer, data = hrs, weights = vbsweight)
m2 <- lmrob(tnfr1ln ~ age + sex + hyporheart + diabetes + cancer, data = hrs, weights = vbsweight)

stargazer(m1, m2, 
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.05, 0.01, 0.001), 
          star.char = c("*", "**", "***"), 
          out = "/Users/Jake/Downloads/hrspredictcyt_3826.html")


m1 <- lmrob(il10ln ~ age + sex + hyporheart + diabetes + cancer, data = hrs, weights = vbsweight)
m2 <- lmrob(il10ln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = hrs, weights = vbsweight)
m3 <- lmrob(gdf15ln ~ age + sex + hyporheart + diabetes + cancer, data = gdf, weights = vbsweight)
m4 <- lmrob(gdf15ln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = gdf, weights = vbsweight)
m5 <- lmrob(cd4naiveln ~ age + sex + hyporheart + diabetes + cancer, data = hrs, weights = vbsweight)
m6 <- lmrob(cd4naiveln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = hrs, weights = vbsweight)
m7 <- lmrob(cd8naiveln ~ age + sex + hyporheart + diabetes + cancer, data = hrs, weights = vbsweight)
m8 <- lmrob(cd8naiveln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = hrs, weights = vbsweight)

stargazer(m1, m2, m3, m4, m5, m6, m7, m8,
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.05, 0.01, 0.001), 
          star.char = c("*", "**", "***"), 
          out = "/Users/Jake/Downloads/hrspredict_3826.html")


m1 <- lmrob(il10ln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = hrs, weights = vbsweight)
m2 <- lmrob(il10ln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln + weight + rbc + plat + cmvstatus, data = hrs, weights = vbsweight)
m3 <- lmrob(gdf15ln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = gdf, weights = vbsweight)
m4 <- lmrob(gdf15ln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln + weight + rbc + plat + cmvstatus, data = gdf, weights = vbsweight)
m5 <- lmrob(cd4naiveln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = hrs, weights = vbsweight)
m6 <- lmrob(cd4naiveln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln + weight + rbc + plat + cmvstatus, data = hrs, weights = vbsweight)
m7 <- lmrob(cd8naiveln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = hrs, weights = vbsweight)
m8 <- lmrob(cd8naiveln ~ age + sex + hyporheart + diabetes + cancer + il6ln + tnfr1ln + weight + rbc + plat + cmvstatus, data = hrs, weights = vbsweight)

stargazer(m1, m2, m3, m4, m5, m6, m7, m8,
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.05, 0.01, 0.001), 
          star.char = c("*", "**", "***"), 
          out = "/Users/Jake/Downloads/hrspredictcmv_3826.html")


m1 <- lmrob(cd4naiveln ~ age + sex + hyporheart + diabetes + cancer, data = gdf, weights = vbsweight)
m2 <- lmrob(cd4naiveln ~ age + sex + hyporheart + diabetes + cancer + gdf15ln, data = gdf, weights = vbsweight)
m3 <- lmrob(cd8naiveln ~ age + sex + hyporheart + diabetes + cancer, data = gdf, weights = vbsweight)
m4 <- lmrob(cd8naiveln ~ age + sex + hyporheart + diabetes + cancer + gdf15ln, data = gdf, weights = vbsweight)

stargazer(m1, m2, m3, m4, 
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.05, 0.01, 0.001), 
          star.char = c("*", "**", "***"), 
          out = "/Users/Jake/Downloads/hrspredictgdf15_3826.html")


hrs$age68 <- hrs$age - 68
gdf$age68 <- gdf$age - 68

m1 <- lmrob(il10ln ~ sex + age68 + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = hrs, weights = vbsweight)
m2 <- lmrob(il10ln ~  sex + age68 + hyporheart*age68 + diabetes*age68 + cancer*age68 + il6ln*age68 + tnfr1ln*age68, data = hrs, weights = vbsweight)
m3 <- lmrob(gdf15ln ~ sex + age68 + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = gdf, weights = vbsweight)
m4 <- lmrob(gdf15ln ~  sex + age68 + hyporheart*age68 + diabetes*age68 + cancer*age68 + il6ln*age68 + tnfr1ln*age68, data = gdf, weights = vbsweight)

m5 <- lmrob(cd4naiveln ~ sex + age68 + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = hrs, weights = vbsweight)
m6 <- lmrob(cd4naiveln ~  sex + age68 + hyporheart*age68 + diabetes*age68 + cancer*age68 + il6ln*age68 + tnfr1ln*age68, data = hrs, weights = vbsweight)
m7 <- lmrob(cd8naiveln ~ sex + age68 + hyporheart + diabetes + cancer + il6ln + tnfr1ln, data = hrs, weights = vbsweight)
m8 <- lmrob(cd8naiveln ~  sex + age68 + hyporheart*age68 + diabetes*age68 + cancer*age68 + il6ln*age68 + tnfr1ln*age68, data = hrs, weights = vbsweight)

stargazer(m1, m2, m3, m4, m5, m6, m7, m8,  
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.05, 0.01, 0.001), 
          star.char = c("*", "**", "***"), 
          out = "/Users/Jake/Downloads/hrspredictint_3826.html")




###############################################################################

## UKB analysis 

###############################################################################
system("pip install pandas==1.3.5")
system("pip install dxpy --upgrade")

install.packages(c("readr", "dplyr", "ggplot2", "mediation", "stargazer", "broom", "DescTools", "jtools", "ggpubr", "robustbase")) 

library(readr)
library(dplyr)
library(ggplot2)
library(stargazer)
library(ggpubr)
library(robustbase)

projectid <- "project-XXXXXXXXXXXXXXXXXXXXXXXX"
rid <- "record-XXXXXXXXXXXXXXXXXXXXXXXX"
dataset <- glue::glue("{projectid}:{rid}") 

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
      grepl("TNFRSF1A", title) 
  ) %>%
  arrange(title) 

filtered_dict <- filter(filtered_dict, grepl("instance_0", entity))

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
colnames(olink) <- c("pid", "gdf150", "il100",
                     "il1b0", "il60", "tnfa0",
                     "tnfr10")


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
      grepl("Monocyte count", title) | 
      grepl("Basophill count", title) | 
      grepl("Eosinophill count", title) | 
      grepl("Neutrophill count", title) | 
      grepl("Platelet count", title) | 
      grepl("cyte) count", title) | 
      grepl("White blood cell", title)
  ) %>%
  arrange(title) 

filtered_dict <- filter(filtered_dict, !is.na(units))
filtered_dict <- filter(filtered_dict, grepl("Instance 0", title))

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
colnames(wbc) <- c("pid", "bas", "eos", "lymph", "mono", "neut", "plat","rbc","wbc")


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

#field_list <- field_list[200:210]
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

d$covidhospital <- ifelse(d$pid %in% covidhospital$pid, 1, 0)
d$coviddeath <- ifelse(d$pid %in% coviddeath$pid, 1, 0)


filtered_dict <- data_dict_df %>%
  filter(
    grepl("Weight", title)
  ) %>%
  arrange(title) 

filtered_dict <- filter(filtered_dict, !is.na(units))
filtered_dict <- filter(filtered_dict, grepl("Instance 0", title))

field_list <- filtered_dict %>%
  pull(ent_field)

field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list

cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o bodycomp.csv"
cmd <- glue::glue(cohort_template)
cmd
system(cmd)

bodycomp <- read_csv("bodycomp.csv", show_col_types = FALSE)
colnames(bodycomp) <- c("pid", filtered_dict$title)

d <- merge(d, bodycomp, by = "pid")


filtered_dict <- data_dict_df %>%
  filter(
    grepl("Type of cancer: ICD10", title) | 
      grepl("Cancer code, self-reported", title)
  ) %>%
  arrange(title) 

filtered_dict <- filter(filtered_dict, grepl("Instance 0", title))

field_list <- filtered_dict %>%
  pull(ent_field)

field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list

cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o cancer.csv"
cmd <- glue::glue(cohort_template)
cmd
system(cmd)

cancer <- read_csv("cancer.csv", show_col_types = FALSE)
colnames(cancer) <- c("pid", filtered_dict$title)

d <- merge(d, cancer, by = "pid")

# 1060 1061 1062 code for non-melanoma skin cancer 
d$cancertype <- ifelse(is.na(d$`Cancer code, self-reported | Instance 0 | Array 0`), 0, d$`Cancer code, self-reported | Instance 0 | Array 0`)
d$nonmelskin <- ifelse(d$cancertype == 1060 | d$cancertype == 1061 | d$cancertype == 1062, 1, 0)


d$diabetes0 <- ifelse(d$diabetes0 < 0, NA, d$diabetes0)
d$cancer0 <- ifelse(d$cancer0 < 0, NA, d$cancer0)
d$cancer0 <- ifelse(d$nonmelskin == 1, 0, d$cancer0)

#  for lung coding 
# 5	Blood clot in the leg (DVT)
# 7	Blood clot in the lung
# 6	Emphysema/chronic bronchitis
# 8	Asthma
# 9	Hayfever, allergic rhinitis or eczema
# -7	None of the above
# -3	Prefer not to answer
d$lung0 <- ifelse(grepl("-3", d$lung0), NA, ifelse(grepl("-7", d$lung0), 0, 1))

# for heart coding 
# 1	Heart attack
# 2	Angina
# 3	Stroke
# 4	High blood pressure
# -7	None of the above
# -3	Prefer not to answer
d$heart0 <- ifelse(grepl("-3", d$heart0), NA, ifelse(grepl("-7", d$heart0), 0, 1))


d$leukocytosis <- ifelse(d$wbc > 11, 1, 0)


# sex is coded 0=female, 1=male

d <- filter(d, !is.na(gdf150) & !is.na(il1b0) & !is.na(il60) & !is.na(tnfa0) & !is.na(tnfr10) & !is.na(il100) & !is.na(cancer0) & 
              !is.na(lung0) & !is.na(diabetes0) & !is.na(heart0) & leukocytosis == 0)
# 0.0237 with leukocytosis 

d$weight <- d$`Weight | Instance 0`

d <- filter(d, !is.na(rbc) & !is.na(plat) & !is.na(weight))


d$gdf150 <- as.numeric(scale(d$gdf150))
d$il100 <- as.numeric(scale(d$il100))
d$il1b0 <- as.numeric(scale(d$il1b0))
d$il60 <- as.numeric(scale(d$il60))
d$tnfa0 <- as.numeric(scale(d$tnfa0))
d$tnfr10 <- as.numeric(scale(d$tnfr10))
d$rbc <- as.numeric(scale(d$rbc))
d$plat <- as.numeric(scale(d$plat))
d$weight <- as.numeric(scale(d$weight))


d$diedprepan <- ifelse(d$pid %in% diedprepan$pid, 1, 0)
d <- filter(d, diedprepan == 0)


d$covid <- ifelse(d$coviddeath == 1 | d$covidhospital == 1, 1, 0)

d$lost <- ifelse(d$pid %in% lost$pid, 1, 0) 
d <- filter(d, lost == 0)


cor.test(d$il60, d$tnfr10)
cor.test(d$il60, d$il100)
cor.test(d$il60, d$gdf150)
cor.test(d$tnfr10, d$il100)
cor.test(d$tnfr10, d$gdf150)
cor.test(d$il100, d$gdf150)
cor.test(d$il1b0, d$il60)
cor.test(d$il1b0, d$tnfr10)
cor.test(d$il1b0, d$il100)
cor.test(d$il1b0, d$gdf150)
cor.test(d$il1b0, d$tnfa0)
cor.test(d$tnfa0, d$il60)
cor.test(d$tnfa0, d$tnfr10)
cor.test(d$tnfa0, d$il100)
cor.test(d$tnfa0, d$gdf150)


il1bhist <- gghistogram(d, x = "il1b0", rug = TRUE, fill = "red") + xlab(expression(paste("IL-1",beta)))
il6hist <- gghistogram(d, x = "il60", rug = TRUE, fill = "red4") + xlab("IL-6")
tnfahist <- gghistogram(d, x = "tnfa0", rug = TRUE, fill = "brown") + xlab(expression(paste("TNF-",alpha)))
tnfr1hist <- gghistogram(d, x = "tnfr10", rug = TRUE, fill = "brown1") + xlab("TNFR1")
il10hist <- gghistogram(d, x = "il100", rug = TRUE, fill = "dodgerblue") + xlab("IL-10")
gdf15hist <- gghistogram(d, x = "gdf150", rug = TRUE, fill = "dodgerblue3") + xlab("GDF-15")

histplots <- ggarrange(il1bhist, il6hist, tnfahist, tnfr1hist, il10hist, gdf15hist, 
                       ncol = 2,
                       nrow = 3)
histplots

ggsave("/home/rstudio-server/histplots.png", plot = histplots, dpi = "retina",
       height = 10, width = 10)


rbchist <- gghistogram(d, x = "rbc", rug = TRUE, fill = "red4") + xlab("Red Blood Cells")
plathist <- gghistogram(d, x = "plat", rug = TRUE, fill = "brown1") + xlab("Platelets")
weighthist <- gghistogram(d, x = "weight", rug = TRUE, fill = "dodgerblue") + xlab("Weight")

histplots <- ggarrange(rbchist, plathist, weighthist, 
                       ncol = 1,
                       nrow = 3)
histplots

ggsave("/home/rstudio-server/histplots2.png", plot = histplots, dpi = "retina",
       height = 10, width = 10)


m1 <- lmrob(il1b0 ~ sex + age0 + heart0 + cancer0 + diabetes0, data = d)
m2 <- lmrob(il60 ~ sex + age0 + heart0 + cancer0 + diabetes0, data = d)
m3 <- lmrob(tnfa0 ~ sex + age0 + heart0 + cancer0 + diabetes0, data = d)
m4 <- lmrob(tnfr10 ~ sex + age0 + heart0 + cancer0 + diabetes0, data = d)

stargazer(m1, m2, m3, m4, 
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.05, 0.01, 0.001), 
          star.char = c("*", "**", "***"), 
          out = "/home/rstudio-server/ukbagediseaseproinf_3826.html")


m1 <- lmrob(il100 ~ sex + age0 + heart0 + cancer0 + diabetes0, data = d)
m2 <- lmrob(il100 ~ sex + age0 + heart0 + cancer0 + diabetes0 + il1b0 + il60 + tnfa0 + tnfr10, data = d)
m3 <- lmrob(il100 ~ sex + age0 + heart0 + cancer0 + diabetes0 + il1b0 + il60 + tnfa0 + tnfr10 + rbc + plat + weight, data = d)
m4 <- lmrob(gdf150 ~ sex + age0 + heart0 + cancer0 + diabetes0, data = d)
m5 <- lmrob(gdf150 ~ sex + age0 + heart0 + cancer0 + diabetes0 + il1b0 + il60 + tnfa0 + tnfr10, data = d)
m6 <- lmrob(gdf150 ~ sex + age0 + heart0 + cancer0 + diabetes0 + il1b0 + il60 + tnfa0 + tnfr10 + rbc + plat + weight, data = d)

stargazer(m1, m2, m3, m4, m5, m6,
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.05, 0.01, 0.001), 
          star.char = c("*", "**", "***"), 
          out = "/home/rstudio-server/ukbagediseaseil10gdf15_3826.html")


d$age58 <- d$age0 - 58

m1 <- lmrob(il100 ~ sex + age58 + heart0*age58 + cancer0*age58 + diabetes0*age58 + il1b0*age58 + il60*age58 + tnfa0*age58 + tnfr10*age58, data = d)
m2 <- lmrob(gdf150 ~ sex + age58 + heart0*age58 + cancer0*age58 + diabetes0*age58 + il1b0*age58 + il60*age58 + tnfa0*age58 + tnfr10*age58, data = d)

stargazer(m1, m2, 
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.05, 0.01, 0.001), 
          star.char = c("*", "**", "***"), 
          out = "/home/rstudio-server/ukbagediseaseil10gdf15int_3826.html")


m1 <- glmrob(covid ~ sex + age0 + heart0 + cancer0 + diabetes0, data = d, family = "binomial")
m2 <- glmrob(covid ~ sex + age0 + heart0 + cancer0 + diabetes0 + il1b0 + il60 + tnfa0 + tnfr10, data = d, family = "binomial")
m3 <- glmrob(covid ~ sex + age0 + heart0 + cancer0 + diabetes0 + il1b0 + il60 + tnfa0 + tnfr10 + il100 + gdf150, data = d, family = "binomial")
m4 <- glmrob(covid ~ sex + age0 + heart0 + cancer0 + diabetes0 + il1b0 + il60 + tnfa0 + tnfr10 + il100 + gdf150 + rbc + plat + weight, data = d, family = "binomial")

dnd <- filter(d, heart0 == 0 & lung0 == 0 & cancer0 == 0 & diabetes0 == 0)

m5 <- glmrob(covid ~ sex + age0, data = dnd, family = "binomial")
m6 <- glmrob(covid ~ sex + age0 + il1b0 + il60 + tnfa0 + tnfr10, data = dnd, family = "binomial")
m7 <- glmrob(covid ~ sex + age0 + il1b0 + il60 + tnfa0 + tnfr10 + il100 + gdf150, data = dnd, family = "binomial")
m8 <- glmrob(covid ~ sex + age0 + il1b0 + il60 + tnfa0 + tnfr10 + il100 + gdf150 + rbc + plat + weight, data = dnd, family = "binomial")


stargazer(m1, m2, m3, m4, m5, m6, m7, m8,
          coef = list(exp(coef(m1)), exp(coef(m2)), exp(coef(m3)), exp(coef(m4)), exp(coef(m5)), exp(coef(m6)), exp(coef(m7)), exp(coef(m8))), 
          ci = TRUE, ci.level = 0.95, 
          ci.custom = list(exp(tidy(m1, conf.int = TRUE, conf.level = 0.95)[,6:7]), 
                           exp(tidy(m2, conf.int = TRUE, conf.level = 0.95)[,6:7]),
                           exp(tidy(m3, conf.int = TRUE, conf.level = 0.95)[,6:7]),
                           exp(tidy(m4, conf.int = TRUE, conf.level = 0.95)[,6:7]),
                           exp(tidy(m5, conf.int = TRUE, conf.level = 0.95)[,6:7]),
                           exp(tidy(m6, conf.int = TRUE, conf.level = 0.95)[,6:7]),
                           exp(tidy(m7, conf.int = TRUE, conf.level = 0.95)[,6:7]),
                           exp(tidy(m8, conf.int = TRUE, conf.level = 0.95)[,6:7])), 
          p = list(summary(m1)$coefficients[, 4], summary(m2)$coefficients[, 4], summary(m3)$coefficients[, 4], summary(m4)$coefficients[, 4],
                   summary(m5)$coefficients[, 4], summary(m6)$coefficients[, 4], summary(m7)$coefficients[, 4], summary(m8)$coefficients[, 4]),
          align = T, single.row = T, digits = 2, star.cutoffs = c(0.05, 0.01, 0.001),
          star.char = c("*", "**", "***"), 
          out = "/home/rstudio-server/cytcovid_3826.html")


m1 <- glm(covid ~ sex + age58 + heart0*age58 + cancer0*age58 + diabetes0*age58 + il1b0*age58 + il60*age58 + tnfa0*age58 + tnfr10*age58 + il100*age58 + gdf150*age58, data = d, family = "binomial")

stargazer(m1,  
          coef = list(exp(coef(m1))), 
          ci = TRUE, ci.level = 0.95, 
          ci.custom = list(exp(tidy(m1, conf.int = TRUE, conf.level = 0.95)[,6:7])), 
          p = list(summary(m1)$coefficients[, 4]),
          align = T, single.row = T, digits = 2, star.cutoffs = c(0.05, 0.01, 0.001),
          star.char = c("*", "**", "***"), 
          out = "/home/rstudio-server/cytcovidint1_3826.html")

