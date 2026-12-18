

library(writexl)
library(apyramid)
library(dplyr)

metadata_SCD_2024<-read.delim("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/0_metadata_preprocessing/metadata_SCD_2024.txt", sep=";", header = T) # always open txt, excel porta problemes de lectura

#Pyramid population Catalonia, 1st semester 2024. https://www.idescat.cat/pub/?id=ep&n=9123&lang=en
#ep-9123-21460-cat
hist(metadata_SCD_2024$Age)


catalunya_2024<-read.delim("ep-9123-21460-cat.txt",  sep = "\t",header=T)

catalunya_2024$Age<-gsub("years","",catalunya_2024$Age)
catalunya_2024$Age<-gsub("year","",catalunya_2024$Age)


#GCAT

ggplot(data=metadata_SCD_2024, mapping = aes(x = Age, fill = Sex))+
  geom_histogram(data = metadata_SCD_2024 %>% filter(Sex == "Female"),
                 breaks = seq(0,100,5),
                 mapping = aes(y = ..count..*(-1)),
                 colour = "white") +
  
    geom_histogram(data = metadata_SCD_2024 %>% filter(Sex == "Male"),
                 breaks = seq(0,100,5),
                 colour = "white") +
  
  # flip the X and Y axes
  coord_flip() +theme_minimal()












# Catalonia
library(tidyr)




ggplot(data=metadata_SCD_2024, mapping = aes(x = Age, fill = Sex))+
  geom_histogram(data = metadata_SCD_2024 %>% filter(Sex == "Female"),
                 breaks = seq(0,100,5),
                 mapping = aes(y = ..count..*(-1)),
                 colour = "white") +
  
    geom_histogram(data = metadata_SCD_2024 %>% filter(Sex == "Male"),
                 breaks = seq(0,100,5),
                 colour = "white") +
  
  # flip the X and Y axes
  coord_flip() +theme_minimal()



ggplot(data=metadata_SCD_2024, mapping = aes(x = Age, fill = Sex))+
  geom_histogram(data = metadata_SCD_2024 %>% filter(Sex == "Female"),
                 breaks = seq(0,100,5),
                 mapping = aes(y = ..count..*(-1)),
                 colour = "white") +
  
  geom_histogram(data = metadata_SCD_2024 %>% filter(Sex == "Male"),
                 breaks = seq(0,100,5),
                 colour = "white") +
  
  
  geom_histogram(data = metadata_SCD_2024 %>% filter(Sex == "Male", Age > 30),
                 aes(y = ..count..),  # Normal orientation for overlay
                 breaks = seq(0, 100, 5),
                 fill = "blue", alpha = 0.5,  # Adjust color and transparency
                 colour = "black") +
  
  
  coord_flip() +
  theme_minimal() 
  
  geom_histogram(data = catalunya_2024 %>% filter(Males),
                 aes(y = ),  # Normal orientation for overlay
                 breaks = seq(0, 100, 5),
                 fill = "white", alpha = 0.05,  # Adjust color and transparency
                 colour = "black") +
  
  
  
  # flip the X and Y axes
  coord_flip() +
theme_minimal()  





ggplot(data=metadata_SCD_2024, mapping = aes(x = Age, fill = Sex))+
  geom_histogram(data = metadata_SCD_2024 %>% filter(Sex == "Female"),
                 breaks = seq(0,100,5),
                 mapping = aes(y = ..count..*(-1)),
                 colour = "white") +
  
  geom_histogram(data = metadata_SCD_2024 %>% filter(Sex == "Male"),
                 breaks = seq(0,100,5),
                 colour = "white") +
  
  geom_histogram(data = catalunya_2024_longformat %>% filter(Sex == "Male"),
                 aes(y = ..count..),  # Normal orientation for overlay
                 breaks = seq(0, 100, 5),
                 fill = "blue", alpha = 0,  # Adjust color and transparency
                 colour = "black") +
  
  
  coord_flip() +
  theme_minimal() 



#########################
#### ARREGLOS BASE DE DADES IDESCAT
# https://rfortherestofus.com/2024/07/population-pyramid-part-1

# Categoria 100 and over in age variable. Transform to 100 (to be all numerical)  
#Catalonia 2024 IDESCAT

catalunya_2024$Age <- as.character(catalunya_2024$Age)

# Apply the replacement
catalunya_2024$Age <- gsub("100  and over", "100", catalunya_2024$Age)
catalunya_2024$Age <- as.numeric(as.character(catalunya_2024$Age)) 


# Create repeated data for males
males_data <- catalunya_2024 %>%
  select(Age, Males) %>%
  uncount(Males) %>%
  mutate(Sex = "Male")

# Create repeated data for females
females_data <- catalunya_2024 %>%
  select(Age, Females) %>%
  uncount(Females) %>%
  mutate(Sex = "Female")

# Combine male and female data
catalunya_2024_longformat <- bind_rows(females_data, males_data)



library(tidyverse)
# Define the levels for the 'Sex' variable
sex_levels <- c("Male", "Female")

expanded_data <- catalunya_2024_longformat %>%
  distinct(Age) %>%
  expand_grid(Sex = sex_levels) %>%
  arrange(Age, Sex)


# Count the number of each sex for each age
counts <- catalunya_2024_longformat %>%
  group_by(Age, Sex) %>%
  summarise(Count = n(), .groups = 'drop')

# Join the expanded data with the counts
final_data <- expanded_data %>%
  left_join(counts, by = c("Age", "Sex")) %>%
  replace_na(list(Count = 0)) %>%
  mutate(Result = Count)

final_data<-final_data[,-3]


str(final_data)
# For avoid problems in graphics:

 final_data$Age<-as.factor(final_data$Age)
final_data$Sex<-as.factor(final_data$Sex)


final_data |>
  ggplot(aes(x=Result,y=Age, fill=Sex)) + geom_col()


final_data <-
  final_data  |>
  mutate(Result = if_else(Sex == "Male", Result, -Result)) # left females, right males





pdef<-final_data |>
  ggplot(
    aes(
      x = Result,
      y = Age,
      fill = Sex
    )
  ) +
   geom_col() + 
  scale_x_continuous(breaks = c(-50000, -25000, 0 , 25000, 50000),
                     labels = c("50000", "25000", "0","25000","50000"))+
  scale_y_discrete(breaks = seq(0, 100, by = 10)  # Adjust `by` to set interval of breaks
  ) +
  scale_fill_manual(
    values = c("Male" = "#a1a3dd", "Female" = "#5d48b8")  # Replace with your desired hex colors
  )+
  labs(
    x = "2024 Catalonia population",
    y = "Age",
    fill = "Sex")+
  annotate(
    geom = "label",
    x = -50000,
    y = 90,
    label = "Women",
    fill = "#5d48b8",
    color = "white",
    label.size = 0,
    label.padding = unit(0.3, "lines")
  ) +
    
  annotate(
    geom = "label",
    x = 50000,
    y = 90,
    label = "Men",
    fill = "#a1a3dd",
    color = "white",
    label.size = 0,
    label.padding = unit(0.3, "lines")
  ) +
  
  theme_minimal() + theme(
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(),  # Remove minor grid lines
    panel.background = element_blank(),  # Remove the panel background
    plot.background = element_blank()# Remove the plot background
  ) +guides(fill = "none") 

pdef
### GCAT

colnames(metadata_SCD_2024)

metadata_GCAT<- metadata_SCD_2024[,c(3,4)]

metadata_GCAT_count <- metadata_GCAT %>%
  group_by(Age, Sex) %>%
  summarise(Count = n(), .groups = 'drop')

sum(metadata_GCAT_count$Count)
#1300 it is ok

gcat_data<-metadata_GCAT_count

names(gcat_data) <- c("Age", "Sex","Result")

gcat_data$Age<-as.factor(gcat_data$Age)
gcat_data$Sex<-as.factor(gcat_data$Sex)


gcat_data |>
  ggplot(aes(x=Result,y=Age, fill=Sex)) + geom_col()

gcat_data <-
  gcat_data  |>
  mutate(Result = if_else(Sex == "Male", Result, -Result)) 




  
  
plot1<-ggplot(data=gcat_data,
    aes(
      x = Result,
      y = Age,
      fill = Sex
    )
  ) +
  geom_col() + 
  scale_x_continuous(breaks = c(-100,  0 , 100),
                     labels = c("100", "0","100"))+
  scale_y_discrete(breaks = seq(0, 100, by = 10)  # Adjust `by` to set interval of breaks
  ) +
  scale_fill_manual(
    values = c("Male" = "#a1a3dd", "Female" = "#5d48b8")  # Replace with your desired hex colors
  )+
  labs(
    x = "2024 GCAT",
    y = "Age",
    fill = "Sex")+
  annotate(
    geom = "label",
    x = -500,
    y = 90,
    label = "Women",
    fill = "#5d48b8",
    color = "white",
    label.size = 0,
    label.padding = unit(0.3, "lines")
  ) +
  
  annotate(
    geom = "label",
    x = 500,
    y = 90,
    label = "Men",
    fill = "#a1a3dd",
    color = "white",
    label.size = 0,
    label.padding = unit(0.3, "lines")
  ) +
  
  theme_minimal() + theme(
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(),  # Remove minor grid lines
    panel.background = element_blank(),  # Remove the panel background
    plot.background = element_blank()# Remove the plot background
  ) +guides(fill = "none") 

plot1


plot2<-ggplot(data=gcat_data,
         aes(
           x = Result,
           y = Age,
           fill = Sex
         )
  ) +
  geom_col() + 
  scale_x_continuous()+
  scale_y_discrete(breaks = seq(0, 100, by = 5))+  # Adjust `by` to set interval of breaks
  scale_fill_manual(
    values = c("Male" = "#a1a3dd", "Female" = "#5d48b8")  # Replace with your desired hex colors
  )+
  labs(x=NULL,
    y = NULL,
    fill = NULL) +
  
  theme_minimal() + theme(
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(),  # Remove minor grid lines
    panel.background = element_blank(),  # Remove the panel background
    plot.background = element_blank()# Remove the plot background
  ) +guides(fill = "none") 


plot2

#~~~~~~~~~~~~~~~~~~~~~~~~

plot_gcat<-ggplot(data=gcat_data,
              aes(
                x = Result,
                y = Age,
                fill = Sex)) +
  geom_col() + 
  scale_x_continuous()+
  scale_y_discrete(limits = as.character(0:100),breaks = seq(0, 100, by = 10))+  # Ensure y-axis includes all ages from 0 to 100+

  scale_fill_manual(
    values = c("Male" = "#a1a3dd", "Female" = "#5d48b8")  # Replace with your desired hex colors
  )+
  labs( x= NULL,
    y = NULL,
    fill = "Sex") +
  
  theme_minimal() + theme(
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(),  # Remove minor grid lines
    panel.background = element_blank(),  # Remove the panel background
    plot.background = element_blank()# Remove the plot background
  ) +guides(fill = "none") 



ggsave(plot = pdef, filename = "figures/Catalonia_2024_pyramid.jpeg", dpi=300)  
ggsave(plot = plot_gcat, filename = "figures/GCAT_pyramid.jpeg", dpi=300) 
ggsave(plot=plot2, filename="figures/GCAT_pyramid_second.jpeg", dpi=300)

