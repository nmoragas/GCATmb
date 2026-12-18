

metadata_SCD_2024<-readRDS("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/0_metadata_preprocessing/metadata_SCD_2024_ps.rds")




library(ggplot2)
library(RColorBrewer)

# Create test data.
data <- data.frame(
  category = c("Female", "Male"),
  count = c(683, 617)
)

# Compute percentages
data$fraction <- data$count / sum(data$count)

# Compute the cumulative percentages (top of each rectangle)
data$ymax <- cumsum(data$fraction)

# Compute the bottom of each rectangle
data$ymin <- c(0, head(data$ymax, n = -1))

# Compute label position
data$labelPosition <- (data$ymax + data$ymin) / 2

# Compute a good label
data$label <- paste0(data$category, "\n n=", data$count)

# Reorder the data so that "Female" comes before "Male"
data <- data[order(data$category, decreasing = TRUE),]

# Make the plot
pie1<-ggplot(data, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = category)) +
  geom_rect() +
  geom_text(x = 3.5, aes(y = labelPosition, label = label), label.size = NA, size = 3,fontface = "bold") +
  scale_fill_manual(values = c("Female" = "#5d48b8", "Male" = "goldenrod")) +
  coord_polar(theta = "y", start = pi) +  # Adjust start angle to rotate the plot
  xlim(c(2, 4)) +
  theme_void() +
  theme(legend.position = "none")
pie1

ggsave(plot = pie1, filename = "Sex_donutchart.jpeg", dpi=300)  




############################

sa <- metadata_SCD_2024 %>%
  group_by(Sex, AgeGroup) %>%
  summarize(count = n(), .groups = 'drop')


sa_male <- subset(sa, sa$Sex=="Male")

sa_female <- subset(sa, sa$Sex=="Female")



# FEMALE

# Load the necessary library
library(ggplot2)
library(tibble)  # For tibble data frame

# Create the tibble with the provided data
data <- tibble(
  Sex = c("Female", "Female", "Female"),
  AgeGroup = c("43-53", "54-64", "65-73"),
  count = c(233, 335, 115)
)

# Compute percentages
data$fraction <- data$count / sum(data$count)

# Compute the cumulative percentages (top of each rectangle)
data$ymax <- cumsum(data$fraction)

# Compute the bottom of each rectangle
data$ymin <- c(0, head(data$ymax, n = -1))

# Compute label position
data$labelPosition <- (data$ymax + data$ymin) / 2

# Create a label
data$label <- paste0("Age rank: ", data$AgeGroup, "\n n=", data$count)

# Make the pie chart with labels
pie_chart_fem <- ggplot(data, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = AgeGroup)) +
  geom_rect() +
  geom_text(x = 3.5, aes(y = labelPosition, label = label), label.size = NA, size = 3, fontface = "bold") +
  scale_fill_manual(values = c("#C2BBE4", "#AA9FDA", "#7A69C5")) +  # Custom colors for AgeGroups
  coord_polar("y", start = 0) +  # Transform to pie chart
  xlim(c(2.5, 4)) +
  theme_void() +
  theme(legend.position = "none")

pie_chart_fem

ggsave(plot = pie_chart_fem, filename = "Femmes_agerank.jpeg", dpi=300)  






# MALE

# Load the necessary library
library(ggplot2)
library(tibble)  # For tibble data frame

# Create the tibble with the provided data
data <- tibble(
  Sex = c("M", "M", "M"),
  AgeGroup = c("43-53", "54-64", "65-73"),
  count = c(166, 298, 153)
)

# Compute percentages
data$fraction <- data$count / sum(data$count)

# Compute the cumulative percentages (top of each rectangle)
data$ymax <- cumsum(data$fraction)

# Compute the bottom of each rectangle
data$ymin <- c(0, head(data$ymax, n = -1))

# Compute label position
data$labelPosition <- (data$ymax + data$ymin) / 2

# Create a label
data$label <- paste0("Age rank: ", data$AgeGroup, "\n n=", data$count)

# Make the pie chart with labels
pie_chart_masc <- ggplot(data, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 3, fill = AgeGroup)) +
  geom_rect() +
  geom_text(x = 3.5, aes(y = labelPosition, label = label), label.size = NA, size = 3, fontface = "bold") +
  scale_fill_manual(values = c("#e8c15f", "#e1af33", "#c4941d")) +  # Custom colors for AgeGroups
  coord_polar("y", start = 0) +  # Transform to pie chart
  xlim(c(2.5, 4)) +
  theme_void() +
  theme(legend.position = "none")

pie_chart_masc

ggsave(plot = pie_chart_masc, filename = "Hommes_agerank.jpeg", dpi=300)  


##############################################################################################################################
#############################################################################################################################


# 1. Sex summary



sex_summary<-metadata_SCD_2024 %>%
  count(Sex) %>%
  rename(count=n)

bar_plot_sex <- ggplot(sex_summary, aes(x = Sex, y = count, fill = Sex)) +
  geom_bar(stat = "identity", show.legend = FALSE) +
  scale_fill_manual(values = c("Female" = "#5d48b8", "Male" = "goldenrod")) +  # Custom colors for categories
  labs( y = "Count", x=NULL) +
  theme_minimal() +theme(
    # Remove grid lines
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
        # Remove panel background
    panel.background = element_blank(),
    # Remove plot background
    plot.background = element_blank(),
    # Remove legend (if desired)
    legend.position = "none",axis.text = element_text(face = "bold")
  )
bar_plot_sex

ggsave(plot = bar_plot_sex, filename = "bar_plot_sex.jpeg", dpi=300)  



# 2. Age rank summary


agerank_summary <- metadata_SCD_2024 %>%
  group_by(Sex, AgeGroup) %>%  # Group by Sex and AgeGroup
  count() %>%                  # Count occurrences
  rename(count = n)            # Rename count column

# Print the summary data
print(agerank_summary)

# Create a bar plot of the summarized data
bar_plot_agesrank <- ggplot(agerank_summary, aes(x = AgeGroup, y = count, fill = Sex)) +
  geom_bar(stat = "identity", position = "dodge") +  # Use position = "dodge" to separate bars for each Sex
  scale_fill_manual(values = c("Female" = "#5d48b8", "Male" = "goldenrod")) +
  labs(x = "Age Range", y = "Count", ) +
  theme_minimal() +
  theme(
    axis.text = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.title = element_blank()
  ) +theme(
    # Remove grid lines
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    # Remove panel background
    panel.background = element_blank(),
    # Remove plot background
    plot.background = element_blank(),
    # Remove legend (if desired)
    legend.position = "none",axis.text = element_text(face = "bold")
  )

ggsave(plot = bar_plot_agesrank, filename = "bar_plot_agesrank.jpeg", dpi=300)



# 3. BMI


bmi_summary <- metadata_SCD_2024 %>%
  drop_na(Sex,BMI) %>%
  group_by(Sex, BMI) %>%  # Group by Sex and AgeGroup
  count() %>%                  # Count occurrences
  rename(count = n)            # Rename count column

# Print the summary data
print(bmi_summary)

# Create a bar plot of the summarized data
bar_plot_bmi<- ggplot(bmi_summary, aes(x = BMI, y = count, fill = Sex)) +
  geom_bar(stat = "identity", position = "dodge") +  # Use position = "dodge" to separate bars for each Sex
  scale_fill_manual(values = c("Female" = "#5d48b8", "Male" = "goldenrod")) +
  labs(x = "Body Mass Index", y = "Count", caption= "1: Underweight\n2: Healthy Weight\n3: Overweight\n4: Obesity") +
  theme_minimal() +
  theme(
    axis.text = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.title = element_blank()
  ) +theme(
    plot.caption = element_text(hjust = 0,vjust = 45),
    # Remove grid lines
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    # Remove panel background
    panel.background = element_blank(),
    # Remove plot background
    plot.background = element_blank(),
    # Remove legend (if desired)
    legend.position = "none",axis.text = element_text(face = "bold")
  )
bar_plot_bmi


ggsave(plot = bar_plot_bmi, filename = "bar_plot_bmi.jpeg", dpi=300)



# 4. Studies


studies_summary <- metadata_SCD_2024 %>%
  drop_na(Sex,Studies) %>%
  group_by(Sex, Studies) %>%  # Group by Sex and AgeGroup
  count() %>%                  # Count occurrences
  rename(count = n)            # Rename count column

# Print the summary data
print(studies_summary)

# Create a bar plot of the summarized data
bar_plot_studies<- ggplot(studies_summary, aes(x = Studies, y = count, fill = Sex)) +
  geom_bar(stat = "identity", position = "dodge") +  # Use position = "dodge" to separate bars for each Sex
  scale_fill_manual(values = c("Female" = "#5d48b8", "Male" = "goldenrod")) +
  labs(x = NULL, y = "Count") +
  theme_minimal() +
  theme(
    axis.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.title = element_blank()
  ) +theme(
    # Remove grid lines
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    # Remove panel background
    panel.background = element_blank(),
    # Remove plot background
    plot.background = element_blank(),
    # Remove legend (if desired)
    legend.position = "none",axis.text = element_text(face = "bold")
  )
bar_plot_studies


ggsave(plot = bar_plot_studies, filename = "bar_plot_studies.jpeg", dpi=300)


# 5. Urbanization degree


urban_summary <- metadata_SCD_2024 %>%
  drop_na(Sex,Exposome_urbanization) %>%
  group_by(Sex, Exposome_urbanization) %>%  # Group by Sex and AgeGroup
  count() %>%                  # Count occurrences
  rename(count = n)            # Rename count column

# Print the summary data
print(urban_summary)


# Define the desired order for Exposome_urbanization
desired_order <- c("Rural_areas", "Semidense_area", "Cities")

# Reorder the Exposome_urbanization factor levels
urban_summary$Exposome_urbanization <- factor(urban_summary$Exposome_urbanization, levels = desired_order)


# Create a bar plot of the summarized data
bar_plot_urban<- ggplot(urban_summary, aes(x = Exposome_urbanization, y = count, fill = Sex)) +
  geom_bar(stat = "identity", position = "dodge") +  # Use position = "dodge" to separate bars for each Sex
  scale_fill_manual(values = c("Female" = "#5d48b8", "Male" = "goldenrod")) +
  scale_x_discrete(labels = c("Rural_areas" = "Rural areas",
                             "Semidense_area" = "Semidense areas",
                             "Cities" = "Cities"))+
  labs(x = NULL, y = "Count") +
  theme_minimal() +
  theme(
    axis.text = element_text(face = "bold"),
    axis.text.x = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.title = element_blank()
  ) +theme(
    # Remove grid lines
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    # Remove panel background
    panel.background = element_blank(),
    # Remove plot background
    plot.background = element_blank(),
    # Remove legend (if desired)
    legend.position = "none",axis.text = element_text(face = "bold")
  )
bar_plot_urban


ggsave(plot = bar_plot_urban, filename = "bar_plot_urban.jpeg", dpi=300)

