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

# Remove outlier
df_onlyShade$d15N[df_onlyShade$id == "NM_14N_SHADE_24"] <- NA

##########################################################################
## Some visualizations
##########################################################################
# Create summary sheets
df_onlyShade_summary <- df_onlyShade %>%
  group_by(myc_n_trt) %>%
  summarize(d15n_mean = mean(d15N, na.rm = TRUE),
            d15n_se = sd(d15N, na.rm = TRUE) / sqrt(5),
            d15n_ci = d15n_se * 1.96,
            d15n_lowerCL = d15n_mean - d15n_ci,
            d15n_upperCL = d15n_mean + d15n_ci) %>%
  mutate(myc_n_trt = factor(myc_n_trt, levels = c("NM_14N", "AM_14N", "NM_15N", "AM_15N")))

# Plot actual experiment data
plot_data <- ggplot(data = df_onlyShade, 
       aes(x = factor(myc_n_trt, levels = c("NM_14N", "AM_14N",
                                            "NM_15N", "AM_15N")), 
           y = d15N)) +
  # geom_rect(aes(xmin = -Inf, xmax = 2.5, y = d15N, 
  #               ymin = -Inf, ymax = Inf), 
  #           alpha = 0.3, fill = "ivory") +
  # geom_rect(aes(xmin = 2.5, xmax = Inf, y = d15N, 
  #               ymin = -Inf, ymax = Inf), 
  #           alpha = 0.3, fill = "tomato") +
  geom_rect(data = subset(df_onlyShade_summary, myc_n_trt == "NM_14N"),
            aes(xmin = -Inf, xmax = Inf, y = d15n_mean, 
                ymin = d15n_lowerCL, ymax = d15n_upperCL), 
            alpha = 0.3, fill = "gray") +
  geom_errorbar(data = df_onlyShade_summary,
                aes(y = d15n_mean, ymin = d15n_lowerCL, ymax = d15n_upperCL),
                width = 0.25, linewidth = 1.5) +
  geom_point(data = df_onlyShade_summary, aes(y = d15n_mean, fill = myc_n_trt), 
             size = 7, shape = 21, stroke = 2) +
  geom_jitter(aes(fill = myc_n_trt), size = 2, shape = 21, width = 0.05, alpha = 0.7) +
  geom_text(label = "Observed responses", x = 0.5, y = 12, fontface = "bold", hjust = 0) +
  scale_x_discrete(labels = c("Not enriched,\nuninoculated",
                              "Not enriched,\ninoculated",
                              "Enriched,\nuninoculated",
                              "Enriched,\ninoculated")) +
  scale_y_continuous(limits = c(-2, 12)) +
  scale_fill_manual(values = c("ivory", "pink", "red1", "darkred")) +
  labs(x = "Treatment",
       y = expression(bold("Leaf "*delta*""^"15"*"N"))) +
  guides(fill = "none") +
  theme_classic(base_size = 20) +
  theme(axis.title = element_text(face = "bold"))
plot_data

##########################################################################
## Hypothesis figure
##########################################################################
# Create summary file for hypothesis figure
df_hyp <- data.frame(myc_n_trt = c("NM_14N", "AM_14N", "NM_15N", "AM_15N"),
                     d15n = c(0, -6, 6, 12)) %>%
  mutate(myc_n_trt = factor(myc_n_trt,
                            levels = c("NM_14N", "AM_14N", "NM_15N", "AM_15N")))
head(df_hyp)

# Create hypothesis figure
plot_hyp <- ggplot(data = df_hyp, 
                   aes(x = myc_n_trt, y = d15n)) +
  geom_rect(aes())
  geom_hline(aes(yintercept = 0), linetype = "dashed", linewidth = 1, color = "black") +
  geom_point(size = 7) +
  geom_segment(data = subset(df_hyp, myc_n_trt %in% c("NM_15N", "AM_15N")),
               aes(xend = myc_n_trt, y = 0, yend = d15n - 0.6),
               arrow = arrow(length = unit(0.2, "inches"), type = "closed"),
               linewidth = 1) +
  geom_segment(data = subset(df_hyp, myc_n_trt %in% c("AM_14N")),
               aes(xend = myc_n_trt, y = 0, yend = d15n + 0.6),
               arrow = arrow(length = unit(0.2, "inches"), type = "closed")) +
  geom_text(label = "Hypothesized responses", x = 0.5, y = 12, fontface = "bold", hjust = 0) +
  geom_label(aes(label = sapply("AM fungi discriminate against heavier isotope, reducing\nleaf δ15N", 
                                function(x) paste(strwrap(x, width = 25), collapse = "\n"))),
             x = 2, y = -2.5, hjust = 0.5, size = 4) + 
  geom_label(aes(label = sapply("AM fungi in unsterilized soils increase enriched fertilizer uptake, increasing leaf δ15N", 
                                function(x) paste(strwrap(x, width = 25), collapse = "\n"))),
             x = 3, y = 2.5, hjust = 0.5, size = 4) + 
  geom_label(aes(label = sapply("AM fungi increase enriched fertilizer uptake, increasing leaf δ15N", 
                                function(x) paste(strwrap(x, width = 25), collapse = "\n"))),
             x = 4, y = 7, hjust = 0.5, size = 4) +
  scale_x_discrete(labels = c("Not enriched,\nuninoculated",
                              "Not enriched,\ninoculated",
                              "Enriched,\nuninoculated",
                              "Enriched,\ninoculated")) +
  scale_y_continuous(limits = c(-6, 12)) +
  labs(x = "Treatment",
       y = expression(bold("Leaf "*delta*""^"15"*"N"))) +
  theme_classic(base_size = 20) +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title = element_text(face = "bold"))
plot_hyp

png("Payne_pilot_plot_merged.png", width = 14, height = 6, 
    units = "in", res = 600)
ggarrange(plot_hyp, plot_data, ncol = 2, labels = c("(a)", "(b)"),
          font.label = list(size = 22), hjust = 0)
dev.off()

##########################################################################
## Run models
##########################################################################

# Model
d15N_model <- lm(d15N ~ myc_treat * n_treat, data = df_onlyShade)

# Test some assumptions
plot(d15N_model)
shapiro.test(residuals(d15N_model))
outlierTest(d15N_model)

# Summarize model result
Anova(d15N_model)

# Extract compact letters
cld(emmeans(d15N_model, pairwise~n_treat*myc_treat), alpha = 0.1)

# Plot prep
plot_prep <- cld(emmeans(d15N_model, pairwise~n_treat*myc_treat), Letters = LETTERS) %>%
  mutate(myc_n_trt = factor(str_c(myc_treat, n_treat, sep = "_"),
                            levels = c("NM_14N", "AM_14N", "NM_15N", "AM_15N")),
         .group = trimws(.group, "both"))