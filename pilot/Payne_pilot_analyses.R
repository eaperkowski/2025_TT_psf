##########################################################################
## Load libraries and import data
##########################################################################
# Libraries
library(tidyverse)
library(emmeans)
library(car)
library(tidyverse)
library(MuMIn)
library(multcomp)
library(multcompView)

# Read and clean dataset
df <- read.csv("Payne_pilot_isotope_results.csv") %>%
  dplyr::select(id = Identifier.1, mass_sample = Amount, leaf_n_content = X.N, d15N = d15Nair, 
         leaf_c_content = X.C, d13C = d13Cvpdb) %>%
  filter(id != "UT729" & id != "LGlu4510" & id != "ureaJT") %>%
  slice(1:39) %>%
  separate(id, into = c("myc_treat", "n_treat", "light_treat", "rep"), remove = FALSE) %>%
  mutate(myc_n_trt = str_c(myc_treat, "_", n_treat))
head(df)

df_onlyShade <- subset(df, light_treat == "SHADE")

##########################################################################
## Some visualizations
##########################################################################

ggplot(data = df_onlyShade, 
       aes(x = factor(myc_n_trt, levels = c("NM_14N", "AM_14N",
                                            "NM_15N", "AM_15N")), 
           y = d15N)) +
  geom_boxplot(fill = c("ivory", "lightgrey", "darkgrey", "grey4")) +
  scale_x_discrete(labels = c("14N,\nnot inoculated",
                              "14N,\nAM inoculated",
                              "15N,\nnon inoculated",
                              "15N,\nAM inoculated")) +
  labs(x = "Treatment",
       y = expression(bold("Leaf "*delta*""^"15"*"N"))) +
  theme_classic(base_size = 22) +
  theme(axis.title = element_text(face = "bold"))


ggplot(data = df_onlyShade, 
       aes(x = n_treat, 
           y = d15N)) +
  geom_boxplot(fill = c("ivory", "darkgrey")) +
  scale_x_discrete(labels = c("14N",
                              "15N")) +
  labs(x = "Fertilizer type",
       y = expression(bold("Leaf "*delta*""^"15"*"N"))) +
  theme_classic(base_size = 22) +
  theme(axis.title = element_text(face = "bold"))





##########################################################################
## Run models
##########################################################################
# Model
d15N_model <- lm(d15N ~ myc_treat * n_treat * light_treat, data = df)

# Test some assumptions
plot(d15N_model)
shapiro.test(residuals(d15N_model))

# Summarize model result
Anova(d15N_model)

# Extract compact letters
cld(emmeans(d15N_model, pairwise~*light_treat))




ggplot(data = df_onlyShade, 
       aes(x = n_treat,
           y = d15N,
           fill = myc_treat)) +
  geom_boxplot()
  
  
  
  geom_boxplot(fill = c("ivory", "lightgrey", "darkgrey", "grey4")) +
  scale_x_discrete(labels = c(expression(""^"14"*"N, not inoculated"),
                              expression(""^"14"*"N, AM inoculated"),
                              expression(""^"15"*"N, not inoculated"),
                              expression(""^"15"*"N, AM inoculated"))) +
  labs(x = "Treatment",
       y = expression(bold("Leaf "*delta*""^"15"*"N"))) +
  theme_classic(base_size = 22) +
  theme(axis.title = element_text(face = "bold"))
