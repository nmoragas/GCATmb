


library(dplyr)
dades2024<- read.table("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/data/Ids_GCATMicrobioma_BGI_Proquinorte_sexe_edat_municipi_1300_label.csv", sep = ",", header = TRUE)

dades_est_ingressos<-read.table("/mnt/typhon/data/GCAT/GCAT_Freeze_September2022/bl/questionari_nivell1.csv", sep=";", header = T)  

dades_bmi_who<-read.table("/mnt/typhon/data/GCAT/GCAT_Freeze_September2022/bl/mesures_nivell1.csv", sep=";", header = T)
dades_bmi_who_subset<-dades_bmi_who[,c(1,8)]
# Removing the = notation

dades_est_ingressos$entity_id<-gsub("^=E","E", dades_est_ingressos$entity_id)
dades_bmi_who_subset$entity_id<-gsub("^=E","E", dades_bmi_who_subset$entity_id)

# Subsetegem:

dades_est_ingressos_subset<-dades_est_ingressos[,c(1,22,28)]

class(dades_est_ingressos_subset$ESTUDIOS)
character
levels(dades_est_ingressos_subset$ESTUDIOS)

dades_est_ingressos_subset$ESTUDIOS<-as.factor(dades_est_ingressos_subset$ESTUDIOS)
levels(dades_est_ingressos_subset$ESTUDIOS)
# [1] "0"    "1"    "2"    "3"    "4"    "5"    "6"    "7"    "NULL"


# if your CSV file uses "NULL" to denote missing values instead of "NA", you should convert these "NULL" values to "NA" so that R recognizes them correctly as missing values.

# If you have multiple columns or want to convert NULL values in the entire dataframe:
dades_est_ingressos_subset[dades_est_ingressos_subset == "NULL"] <- NA
levels(dades_est_ingressos_subset$ESTUDIOS)

dades_est_ingressos_subset$ESTUDIOS <- factor(dades_est_ingressos_subset$ESTUDIOS)
levels(dades_est_ingressos_subset$ESTUDIOS)

# Drop unused levels
dades_est_ingressos_subset$ESTUDIOS <- droplevels(dades_est_ingressos_subset$ESTUDIOS)
levels(dades_est_ingressos_subset$ESTUDIOS)

# [1] "0" "1" "2" "3" "4" "5" "6" "7"

# No surt NA, com s'espera en R

#
dades_est_ingressos_subset$ESTUDIOS <- factor(dades_est_ingressos_subset$ESTUDIOS)
table(dades_est_ingressos_subset$ESTUDIOS)
# 0    1    2    3    4    5    6    7 
# 60   76 2194 1999 2136 2799 2759 7243 --> Suma 19266


table(is.na(dades_est_ingressos_subset$ESTUDIOS))
# 104 NA 
# Convert empty strings to NA

# Victor em comenta que els NA haurien d'anar a No response.

# Victor(email 07/08/24) m'ha dit que ho sumi a No response tots els NA

dades_est_ingressos_subset$ESTUDIOS[is.na(dades_est_ingressos_subset$ESTUDIOS)]<-"7"

library(forcats)
dades_est_ingressos_subset$ESTUDIOS <- fct_recode(dades_est_ingressos_subset$ESTUDIOS, 
                                                  "No studies" = "0",
                                                  "Primary studies" = "1",
                                                  "Secondary studies" = "2",
                                                  "Professional education" = "3",
                                                  "Sixth Form" = "4",
                                                  "Professional education" ="5",
                                                  "Higher education" = "6",
                                                  "No response" = "7")  

table(dades_est_ingressos_subset$ESTUDIOS)
# No studies        Primary studies      Secondary studies Professional education             Sixth Form 
# 60                     76                   2194                   4798                   2136 
# Higher education            No response 
# 2759                   7347 

# Now, no reponse include NA.

desired_order<-c("No studies","Primary studies","Secondary studies", "Sixth Form", "Professional education", "Higher education", "No response" )


dades_est_ingressos_subset$ESTUDIOS<-factor(dades_est_ingressos_subset$ESTUDIOS, levels=desired_order)

table(dades_est_ingressos_subset$ESTUDIOS)

# No studies        Primary studies      Secondary studies             Sixth Form Professional education 
# 60                     76                   2194                   2136                   4798 
# Higher education            No response 
# 2759                   7347 


###### Variable INGRESOS

table(dades_est_ingressos_subset$INGRESOS)

table(is.na(dades_est_ingressos_subset$INGRESOS))

# 105 amb NA.

# Victor me indicó de reducir número de niveles, aquí tenemos 6 niveles + no respuesta. Lo paso a 4


# Función para recodificar los números en cadenas de caracteres
recodificar <- function(valor) {
  if (is.na(valor)) {
    return("NA")
  } else if (valor == 1) {
    return("<18000€")
  } else if (valor == 2) {
    return("18000 - 30999€")
  } else if (valor == 3) {
    return("31000 - 51999€")
  } else if (valor == 4) {
    return(">=52000€")
  } else if (valor == 5) {
    return(">=52000€")
  } else if (valor == 0) {
    return("No response")
  } else {
    return("NA")
  }
}

dades_est_ingressos_subset <- dades_est_ingressos_subset %>%
  mutate(INGRESOS_num = sapply(INGRESOS, recodificar))

# NULL seran NA, i ho passem a No response seguint indicacions. N'hi ha un valor semblant a l'altra variable.

table(dades_est_ingressos_subset$INGRESOS_num)
# <18000€       >=52000€ 18000 - 30999€ 31000 - 51999€             NA    No response 
# 2852           3770           5584           5620            105           1439 



dades_est_ingressos_subset$INGRESOS_num[dades_est_ingressos_subset$INGRESOS_num == "NA"]<-"No response"


desired_order<-c("<18000€","18000 - 30999€","31000 - 51999€", ">=52000€", "No response" )


dades_est_ingressos_subset$INGRESOS_num<-factor(dades_est_ingressos_subset$INGRESOS_num, levels=desired_order)

table(dades_est_ingressos_subset$INGRESOS_num)
# <18000€ 18000 - 30999€ 31000 - 51999€       >=52000€    No response 
# 2852           5584           5620           3770           1544

dades_est_ingressos_def<-dades_est_ingressos_subset[,-3]

metadata_SCD_2024<-merge(dades2024,dades_est_ingressos_def, by="entity_id")
metadata_SCD_2024<-merge(metadata_SCD_2024,dades_bmi_who_subset, by="entity_id")

table(metadata_SCD_2024$shotgun_bgi)
#1300 all data

metadata_SCD_2024<- metadata_SCD_2024[,-c(3,4,5)]

colnames(metadata_SCD_2024)[colnames(metadata_SCD_2024) == "admin_participant_gender"] <- "Sex"
colnames(metadata_SCD_2024)[colnames(metadata_SCD_2024) == "icf_part_age"] <- "Age"
colnames(metadata_SCD_2024)[colnames(metadata_SCD_2024) == "icf_part_city"] <- "City"
colnames(metadata_SCD_2024)[colnames(metadata_SCD_2024) == "icf_part_postalcode"] <- "Postal_code"
colnames(metadata_SCD_2024)[colnames(metadata_SCD_2024) == "icf_part_provincia"] <- "Province"
colnames(metadata_SCD_2024)[colnames(metadata_SCD_2024) == "ESTUDIOS"] <- "Studies"
colnames(metadata_SCD_2024)[colnames(metadata_SCD_2024) == "INGRESOS_num"] <- "Annual_income"
colnames(metadata_SCD_2024)[colnames(metadata_SCD_2024) == "BMI_WHO"] <- "BMI"
######
# Correcting the Barcelona province postal code (adding a leading 0)
metadata_SCD_2024 <- metadata_SCD_2024 %>%
  mutate(Postal_code = as.character(Postal_code), # Ensure it's in character format
         Postal_code = ifelse(substr(Postal_code, 1, 1) == "8", 
                              paste0("0", Postal_code), 
                              Postal_code))


### Dades municipals:

# https://www.idescat.cat/serveis/biblioteca/publicacions/b1698505 # Volum 2021. El més actual a 08/08/2024
# municipis2021.csv
library(readr)
# ruralisme <- read_csv("municipis2021.csv", locale = locale(encoding = "UTF-8"))
ruralisme <- read_delim("municipis2021.csv", delim=";", locale = locale(encoding = "ISO-8859-1"))


table(metadata_SCD_2024$City %in% ruralisme$Municipi)

# FALSE  TRUE 
# 1  1299 
missing_items <- metadata_SCD_2024$City[!metadata_SCD_2024$City %in% ruralisme$Municipi]

# Tenim informat codi postal: 43151. Els Pallaresos

metadata_SCD_2024$City[metadata_SCD_2024$Postal_code == 43151] <- "Pallaresos, els"

table(metadata_SCD_2024$City %in% ruralisme$Municipi)
# TRUE 
# 1300 

metadata_SCD_2024_def<-merge(metadata_SCD_2024, ruralisme, by.x="City", by.y="Municipi")
metadata_SCD_2024_def<-metadata_SCD_2024_def[,-c(11,12)]

colnames(metadata_SCD_2024_def)[colnames(metadata_SCD_2024_def) == "Classificació degurba"] <- "Exposome_urbanization"
colnames(metadata_SCD_2024_def)[colnames(metadata_SCD_2024_def) == "City"] <- "Locality"

# Rearranging table

new_order<-c(2,3,4,5,1,6,7,8,9,10,11)

metadata_SCD_2024_def<-metadata_SCD_2024_def[,new_order]

# Hi ha un error Àger com a Barcelona NOP ;D 

metadata_SCD_2024_def$Postal_code[metadata_SCD_2024_def$Locality =="Àger"]<- "25691"

metadata_SCD_2024_def$Province[metadata_SCD_2024_def$Locality =="Àger"]<- "Lleida"

# Renaming:

# Arees rural<- Rural_zone
# Arees semidenses  <- Semidense_area
# Ciutats <- Cities


library(forcats)
metadata_SCD_2024_def$Exposome_urbanization<-as.factor(metadata_SCD_2024_def$Exposome_urbanization)
metadata_SCD_2024_def$Exposome_urbanization <- fct_recode(metadata_SCD_2024_def$Exposome_urbanization, 
                                                   "Rural_areas" =  "Àrees rurals",
                                                  "Cities" =  "Ciutats",
                                                  "Semidense_area" =   "Localitats i àrees semidenses") 












# Hem d'introduir les comarques pel mapa:

# https://www.idescat.cat/codis/?id=50&n=9&lang=es
#Fitxer descarregat mpiscatalunya.csv (separated by ,)
# He transformat en excel perquè sortia com una taca d'aigua idescat.
library(openxlsx)
comarques<-read.xlsx("mpiscatalunya.xlsx")

colnames(metadata_SCD_2024_def)
colnames(comarques)


names(comarques)[names(comarques) == "Nom"] <- "Locality"


metadata_SCD_2024_def<-merge(metadata_SCD_2024_def, comarques, by="Locality")         


# creating Age per ranks as new variable in df:

metadata_SCD_2024_def <- metadata_SCD_2024_def %>%
  mutate(AgeGroup = case_when(
    Age >=43 & Age <=53 ~ "43-53",
    Age >= 54 & Age <= 64 ~ "54-64",
    Age >= 65 & Age <= 73 ~ "65-73",
  ))


# Rearranging table

new_order<-c(2,3,4,5,15, 10,8,9,11,1,6,14,7)

metadata_SCD_2024_def<-metadata_SCD_2024_def[,new_order]

# REPASSOS FINALS:

metadata_SCD_2024<-metadata_SCD_2024_def
str(metadata_SCD_2024)
metadata_SCD_2024$Sex<-as.factor(metadata_SCD_2024$Sex)
metadata_SCD_2024$AgeGroup<-as.factor(metadata_SCD_2024$AgeGroup)
metadata_SCD_2024$Locality<-as.factor(metadata_SCD_2024$Locality)
metadata_SCD_2024$Province<-as.factor(metadata_SCD_2024$Province)
metadata_SCD_2024$Nom.comarca<-as.factor(metadata_SCD_2024$Nom.comarca)
metadata_SCD_2024$Postal_code<-as.factor(metadata_SCD_2024$Postal_code)
metadata_SCD_2024$BMI<-as.factor(metadata_SCD_2024$BMI)

str(metadata_SCD_2024)

# Surprisme BMI 5 levels. The NULL

metadata_SCD_2024$BMI[metadata_SCD_2024$BMI == "NULL"] <- NA
levels(metadata_SCD_2024$BMI)

# Drop unused levels
metadata_SCD_2024$BMI <- droplevels(metadata_SCD_2024$BMI)
levels(metadata_SCD_2024$BMI)

str(metadata_SCD_2024$BMI)
# Factor w/ 4 levels "1","2","3","4": 3 3 3 4 3 3 2 3 2 4 ...


saveRDS(metadata_SCD_2024,"metadata_SCD_2024_ps.rds")

write.table(metadata_SCD_2024_def, file = "metadata_SCD_2024.txt", sep = ";", row.names = FALSE, col.names = TRUE, quote = FALSE)

writexl::write_xlsx(metadata_SCD_2024_def, path = "metadata_SCD_2024.xlsx")
