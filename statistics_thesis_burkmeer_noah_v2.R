# ============================================================
# STEPS: Read, parse BDL, convert mg/L -> mg/kg, structure
# Thesis: heavy metal bioaccumulation in Typha, Burkmeer
# ============================================================

# ---- Step 1: packages and read ----

setwd("C:/Users/31615/OneDrive/thesis_burkmeer/data/processed/")

install.packages(c(
  "ggplot2",    # data visualization
  "car",        # Levene's test, VIF
  "effectsize", # eta-squared, standardized coefficients
  "dplyr",      # data manipulation
  "tidyr",      # wide to long format
  "FSA",        # dunnTest
  "writexl",    # Write to excel
  "extrafont"   # More fonts
))

library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(car)
library(effectsize)
library(FSA)
library(extrafont)
library(writexl)

# adjust the paths if your files live elsewhere
icp_raw <- read.csv("cleaned_data_icp_thesis_noah_20260527.csv",
                    stringsAsFactors = FALSE)

dig <- read.csv("digestion_data_noah_20260518.csv",
                stringsAsFactors = FALSE)

# look at the structure of each
str(icp_raw)
head(icp_raw)

str(dig)
head(dig)

# ---- Step 2: parse BDL values, keep a flag, substitute full detection limit ----
icp <- icp_raw %>%
  mutate(
    bdl      = str_detect(Concentration, "<"),
    conc_mgL = as.numeric(str_remove(str_trim(Concentration), "^<\\s*"))
  )

# integrity check: did anything fail to parse that shouldn't have?
cat("Unexpected NA after parsing:",
    sum(is.na(icp$conc_mgL) & !is.na(icp$Concentration)), "\n")

# see the flag and the parsed numbers together
head(icp, 6)

# look specifically at some BDL rows to confirm substitution worked
icp %>% filter(bdl) %>% head(6)

# ---- Step 3: attach masses/volumes, convert mg/L -> mg/kg dry weight ----
dig_clean <- dig %>%
  select(Sample, net_w_g, final_vol_mL, aliquot_mL, batch)

icp_conv <- icp %>%
  left_join(dig_clean, by = "Sample") %>%
  mutate(
    conc_mgkg = conc_mgL * (final_vol_mL / 1000) / (net_w_g / 1000)
  )

# integrity check: every non-blank sample should have found a mass
missing_mass <- icp_conv %>%
  filter(!str_starts(Sample, "B_"), is.na(net_w_g)) %>%
  distinct(Sample)
cat("Non-blank samples missing mass (should be 0):", nrow(missing_mass), "\n")

# look at the conversion for soil sample S_1
icp_conv %>% filter(Sample == "S_1") %>%
  select(Sample, Element, conc_mgL, net_w_g, final_vol_mL, conc_mgkg) %>%
  head(6)

# ---- Step 4: split blanks, add organ factor ----

# blanks kept aside in mg/L for the QC check
blanks <- icp_conv %>% filter(str_starts(Sample, "B_"))

# real samples: tag each with its organ
organ_levels <- c("Soil", "Root", "Rhizome", "Stem", "Leaf", "Flower")
prefix_map <- c(S = "Soil", R = "Root", Rz = "Rhizome",
                St = "Stem", L = "Leaf", F = "Flower")

samples_long <- icp_conv %>%
  filter(!str_starts(Sample, "B_")) %>%
  mutate(
    prefix = str_extract(Sample, "^[A-Za-z]+"),
    organ  = factor(prefix_map[prefix], levels = organ_levels)
  )

# check the organ assignment is correct
samples_long %>% distinct(Sample, prefix, organ) %>% head(12)

# confirm 6 samples per organ
samples_long %>% distinct(Sample, organ) %>% count(organ)

# ---- Step 5a: censoring check (Zeno) - BDL proportion per metal ----

targets <- c("Cd", "Cu", "Zn", "Pb", "Ni", "Al", "Mn", "Cr", "Fe")

# how many of each metal's plant+soil samples were below detection?
censor_summary <- samples_long %>%
  filter(Element %in% targets) %>%
  group_by(Element) %>%
  summarise(
    n          = n(),
    n_bdl      = sum(bdl),
    pct_bdl    = round(100 * mean(bdl), 1),
    .groups = "drop"
  ) %>%
  arrange(desc(pct_bdl))

print(censor_summary)

# break it down per organ, so we see WHERE the censoring sits
censor_by_organ <- samples_long %>%
  filter(Element %in% targets, bdl) %>%
  count(Element, organ) %>%
  arrange(Element, organ)

print(censor_by_organ)

# ---- Step 5b: outlier check (Olivia) - per metal, across organs ----

anova_metals <- c("Al", "Cr", "Cu", "Fe", "Mn", "Zn", "Ni", "Pb")

# boxplots: one panel per metal, organs on the x-axis

samples_long %>%
  filter(Element %in% anova_metals) %>%
  ggplot(aes(x = organ, y = conc_mgkg)) +
  geom_boxplot(outlier.colour = "red") +
  facet_wrap(~ Element, scales = "free_y") +
  labs(title = "Outlier check: concentration per organ, per metal",
       x = "Organ", y = "Concentration (mg/kg dry wt)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# numeric flag: IQR rule applied WITHIN each organ x metal group
outlier_flags <- samples_long %>%
  filter(Element %in% anova_metals) %>%
  group_by(Element, organ) %>%
  mutate(
    Q1   = quantile(conc_mgkg, 0.25),
    Q3   = quantile(conc_mgkg, 0.75),
    IQRv = IQR(conc_mgkg),
    is_outlier = conc_mgkg < Q1 - 1.5 * IQRv | conc_mgkg > Q3 + 1.5 * IQRv
  ) %>%
  ungroup()

# show only the flagged points
outlier_flags %>%
  filter(is_outlier) %>%
  select(Sample, Element, organ, conc_mgkg, bdl) %>%
  arrange(Element, organ) %>%
  as.data.frame() %>%
  print()

# ---- Step 5c: homogeneity of variance (Valerie) - Levene's test ----

# Run Levene's test per metal, ACROSS THE FIVE PLANT ORGANS only
# (soil excluded: it is the substrate / BAF denominator, not a plant organ,
#  and its high spatial spread would dominate the variance comparison)
plant_organs <- c("Root", "Rhizome", "Stem", "Leaf", "Flower")

levene_results <- lapply(anova_metals, function(m) {
  d <- samples_long %>%
    filter(Element == m, organ %in% plant_organs) %>%
    mutate(organ = droplevels(organ))
  lt <- leveneTest(conc_mgkg ~ organ, data = d)
  data.frame(
    Element = m,
    F       = round(lt$`F value`[1], 3),
    df1     = lt$Df[1],
    df2     = lt$Df[2],
    p_value = round(lt$`Pr(>F)`[1], 4),
    homogeneous = ifelse(lt$`Pr(>F)`[1] > 0.05, "yes", "NO - violated")
  )
})

levene_table <- do.call(rbind, levene_results)
print(levene_table)

# ---- Step 5d: normality (Normand) - Shapiro-Wilk on residuals + QQ ----

# Shapiro-Wilk on the residuals of the one-way organ model, per metal
shapiro_results <- lapply(anova_metals, function(m) {
  d <- samples_long %>%
    filter(Element == m, organ %in% plant_organs) %>%
    mutate(organ = droplevels(organ))
  mod <- lm(conc_mgkg ~ organ, data = d)
  sw  <- shapiro.test(residuals(mod))
  data.frame(
    Element = m,
    W       = round(sw$statistic, 3),
    p_value = round(sw$p.value, 4),
    normal  = ifelse(sw$p.value > 0.05, "yes", "NO - violated")
  )
})

shapiro_table <- do.call(rbind, shapiro_results)
rownames(shapiro_table) <- NULL
print(shapiro_table)

# QQ-plots of residuals, one panel per metal
resid_df <- do.call(rbind, lapply(anova_metals, function(m) {
  d <- samples_long %>%
    filter(Element == m, organ %in% plant_organs) %>%
    mutate(organ = droplevels(organ))
  mod <- lm(conc_mgkg ~ organ, data = d)
  data.frame(Element = m, resid = residuals(mod))
}))

ggplot(resid_df, aes(sample = resid)) +
  stat_qq() + stat_qq_line(col = "red") +
  facet_wrap(~ Element, scales = "free") +
  labs(title = "Normality check: QQ-plots of organ-model residuals",
       x = "Theoretical quantiles", y = "Sample quantiles") +
  theme_minimal()

# ---- Step 5e: log-transform, recheck Levene + Shapiro ----

# first, safety check: are there any zero or negative values that would break log()?
samples_long %>%
  filter(Element %in% anova_metals, organ %in% plant_organs) %>%
  summarise(min_conc = min(conc_mgkg),
            n_zero_or_neg = sum(conc_mgkg <= 0))
# expect min > 0 and n_zero_or_neg = 0, because BDL was substituted with the
# detection limit (a small positive number), not zero

# build a log-transformed response (natural log)
log_data <- samples_long %>%
  filter(Element %in% anova_metals, organ %in% plant_organs) %>%
  mutate(organ = droplevels(organ),
         log_conc = log(conc_mgkg))

# recheck BOTH assumptions on the log scale, per metal
recheck <- lapply(anova_metals, function(m) {
  d <- log_data %>% filter(Element == m)
  lev <- leveneTest(log_conc ~ organ, data = d)
  mod <- lm(log_conc ~ organ, data = d)
  sw  <- shapiro.test(residuals(mod))
  data.frame(
    Element       = m,
    levene_p      = round(lev$`Pr(>F)`[1], 4),
    var_ok        = ifelse(lev$`Pr(>F)`[1] > 0.05, "yes", "NO"),
    shapiro_p     = round(sw$p.value, 4),
    normal_ok     = ifelse(sw$p.value > 0.05, "yes", "NO")
  )
})

recheck_table <- do.call(rbind, recheck)
rownames(recheck_table) <- NULL
print(recheck_table)

# ---- Step 6a: Track A - one-way ANOVA on log scale (Al, Pb) ----

track_a_metals <- c("Al", "Pb")

for (m in track_a_metals) {
  cat("\n=====================", m, "=====================\n")
  d <- log_data %>% filter(Element == m)   # log_conc, 5 plant organs
  
  mod <- aov(log_conc ~ organ, data = d)
  
  cat("--- ANOVA table ---\n")
  print(summary(mod))
  
  cat("\n--- Effect size (eta-squared) ---\n")
  print(eta_squared(mod))
  
  cat("\n--- Tukey HSD pairwise (on log scale) ---\n")
  print(TukeyHSD(mod))
}

# ---- Step 6b: Track B - Kruskal-Wallis + Dunn's test (6 metals) ----

track_b_metals <- c("Cr", "Cu", "Fe", "Mn", "Zn", "Ni")

for (m in track_b_metals) {
  cat("\n=====================", m, "=====================\n")
  d <- samples_long %>%
    filter(Element == m, organ %in% plant_organs) %>%
    mutate(organ = droplevels(organ))
  
  cat("--- Kruskal-Wallis test ---\n")
  kw <- kruskal.test(conc_mgkg ~ organ, data = d)
  print(kw)
  
  cat("\n--- Effect size (rank epsilon-squared) ---\n")
  print(rank_epsilon_squared(conc_mgkg ~ organ, data = d))
  
  cat("\n--- Dunn's post-hoc (Holm-adjusted) ---\n")
  dn <- dunnTest(conc_mgkg ~ organ, data = d, method = "holm")
  print(dn$res)
}

# ---- Step 7: BCF = mean root concentration / mean soil concentration ----
# Definition follows Bonanno & Cirelli (2017): BCF = [root] / [sediment]

bcf_metals <- c("Al","Cr","Cu","Fe","Mn","Zn","Ni","Pb","Cd")  # Cd descriptive only

# mean soil and mean root concentration per metal
means_for_bcf <- samples_long %>%
  filter(organ %in% c("Soil","Root"), Element %in% bcf_metals) %>%
  group_by(Element, organ) %>%
  summarise(mean_conc = mean(conc_mgkg), .groups = "drop") %>%
  pivot_wider(names_from = organ, values_from = mean_conc)

# BCF = root / soil
bcf_table <- means_for_bcf %>%
  mutate(BCF = round(Root / Soil, 3)) %>%
  arrange(match(Element, bcf_metals))

print(as.data.frame(bcf_table))

cat("\n--- Metals with BCF > 1 (root concentrates metal above soil level) ---\n")
bcf_table %>% filter(BCF > 1) %>% arrange(desc(BCF)) %>%
  as.data.frame() %>% print()

# ---- Step 8: TF = mean organ concentration / mean root concentration ----
# Definition follows Bonanno & Cirelli (2017): TF = [leaf] / [root]
# Extended here to all above-ground organs (stem, leaf, flower) and rhizome

tf_metals <- c("Al","Cr","Cu","Fe","Mn","Zn","Ni","Pb","Cd")  # Cd descriptive only

# mean concentration per metal x organ
organ_means <- samples_long %>%
  filter(organ %in% plant_organs, Element %in% tf_metals) %>%
  group_by(Element, organ) %>%
  summarise(mean_conc = mean(conc_mgkg), .groups = "drop") %>%
  pivot_wider(names_from = organ, values_from = mean_conc)

# TF for each above-ground organ (and rhizome) relative to root
tf_table <- organ_means %>%
  mutate(
    TF_rhizome = round(Rhizome / Root, 3),
    TF_stem    = round(Stem    / Root, 3),
    TF_leaf    = round(Leaf    / Root, 3),
    TF_flower  = round(Flower  / Root, 3)
  ) %>%
  select(Element, TF_rhizome, TF_stem, TF_leaf, TF_flower) %>%
  arrange(match(Element, tf_metals))

print(as.data.frame(tf_table))

cat("\n--- Organ x metal combinations with TF > 1 (organ exceeds root) ---\n")
tf_long <- tf_table %>%
  pivot_longer(-Element, names_to = "organ", values_to = "TF")
tf_long %>% filter(TF > 1) %>% arrange(desc(TF)) %>%
  as.data.frame() %>% print()

# ---- Step 9a: Table 1 - mean +/- SD concentrations per organ ----

target_metals <- c("Al","Cr","Cu","Fe","Mn","Zn","Ni","Pb","Cd")
all_organs    <- c("Soil","Root","Rhizome","Stem","Leaf","Flower")

# compute mean and SD per metal x organ, format as "mean +/- sd"
table1 <- samples_long %>%
  filter(Element %in% target_metals, organ %in% all_organs) %>%
  group_by(Element, organ) %>%
  summarise(
    cell = paste0(signif(mean(conc_mgkg), 3), " \u00b1 ", signif(sd(conc_mgkg), 2)),
    .groups = "drop"
  ) %>%
  pivot_wider(names_from = organ, values_from = cell) %>%
  arrange(match(Element, target_metals)) %>%
  select(Element, all_of(all_organs))

print(as.data.frame(table1))

write_xlsx(table1, "table1_concentrations.xlsx")

# ---- Step 9b: Table 2 - BCF and TF, Bonanno-style layout ----

# bcf_table and tf_table already exist from Steps 7 and 8
# Combine into a single Bonanno-style table: rows = metals, columns = BCF + TFs
table2 <- bcf_table %>%
  select(Element, BCF) %>%
  left_join(tf_table, by = "Element") %>%
  arrange(match(Element, target_metals)) %>%
  select(Element, BCF, TF_rhizome, TF_stem, TF_leaf, TF_flower)

# rename columns for the final table
names(table2) <- c("Element", "BCF", "TF Rhizome", "TF Stem", "TF Leaf", "TF Flower")

print(as.data.frame(table2))

write_xlsx(table2, "table2_bcf_tf.xlsx")

# ---- Step 9c (locked style): Figure 1 - BCF bar chart ----

library(ggplot2)

fig1_data <- bcf_table %>%
  select(Element, BCF) %>%
  arrange(BCF) %>%
  mutate(
    Element   = factor(Element, levels = Element),
    above_one = BCF > 1,
    BCF_lab   = sprintf("%.2f", BCF)
  )

n_metals <- nrow(fig1_data)

fig1 <- ggplot(fig1_data, aes(x = BCF, y = Element, fill = above_one)) +
  geom_col(width = 0.7, colour = "grey20", linewidth = 0.3) +
  geom_text(aes(label = BCF_lab),
            hjust = -0.2, size = 3.2, family = "Cambria", colour = "grey20") +
  geom_vline(xintercept = 1, linetype = "dashed",
             colour = "grey30", linewidth = 0.4) +
  annotate("text",
           x = 1, y = n_metals + 0.7, label = "BCF = 1",
           hjust = 0.5, vjust = 0, size = 3, family = "Cambria",
           colour = "grey30", fontface = "italic") +
  scale_fill_manual(values = c("FALSE" = "grey92", "TRUE" = "grey55"),
                    guide = "none") +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.18)),
    breaks = c(0, 0.5, 1, 1.5, 2, 2.5, 3)
  ) +
  coord_cartesian(clip = "off") +
  labs(x = "Bioconcentration factor (BCF)", y = NULL) +
  theme_classic(base_size = 11, base_family = "Cambria") +
  theme(
    axis.line.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    axis.text.y        = element_text(face = "bold", colour = "grey20"),
    axis.text.x        = element_text(colour = "grey20"),
    axis.title.x       = element_text(margin = margin(t = 8)),
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin        = margin(18, 16, 10, 10)
  )

print(fig1)

ggsave("figure1_bcf.png", fig1,
       width = 14, height = 9.5, units = "cm", dpi = 300)
ggsave("figure1_bcf.pdf", fig1,
       width = 14, height = 9.5, units = "cm")

# ---- Step 9d (revised): Figure 2 - plant organs only, 8 metals, 4x2 grid ----

metal_order_fig2  <- c("Al","Pb","Fe","Cr",   # row 1
                       "Cu","Ni","Mn","Zn")   # row 2
plant_organs_fig2 <- c("Root","Rhizome","Stem","Leaf","Flower")

fig2_data <- samples_long %>%
  filter(Element %in% metal_order_fig2,
         organ %in% plant_organs_fig2) %>%
  mutate(
    Element = factor(Element, levels = metal_order_fig2),
    organ   = factor(organ,   levels = plant_organs_fig2)
  )

fig2 <- ggplot(fig2_data, aes(x = organ, y = conc_mgkg)) +
  geom_boxplot(fill = "grey92", colour = "grey20",
               width = 0.6, linewidth = 0.3,
               outlier.size = 1, outlier.colour = "grey30") +
  facet_wrap(~ Element, scales = "free_y", ncol = 4) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  labs(x = NULL, y = "Concentration (mg/kg dry weight)") +
  theme_classic(base_size = 10, base_family = "Cambria") +
  theme(
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text       = element_text(face = "bold", size = 10),
    axis.text.x      = element_text(angle = 35, hjust = 1, colour = "grey20"),
    axis.text.y      = element_text(colour = "grey20"),
    axis.title.y     = element_text(margin = margin(r = 8)),
    panel.spacing.x  = unit(0.7, "lines"),
    panel.spacing.y  = unit(1.0, "lines"),
    plot.margin      = margin(10, 12, 10, 10)
  )

print(fig2)

ggsave("figure2_concentrations.png", fig2,
       width = 18, height = 11, units = "cm", dpi = 300)
ggsave("figure2_concentrations.pdf", fig2,
       width = 18, height = 11, units = "cm")

# ---- Step 9e (final clean): Figure 3 - grouped bars, baseline at TF = 1 ----

library(ggplot2)

heatmap_metals <- c("Al","Pb","Fe","Cr","Cu","Ni","Mn","Zn")

fig3_data <- tf_table %>%
  filter(Element %in% heatmap_metals) %>%
  pivot_longer(cols = c(TF_rhizome, TF_stem, TF_leaf, TF_flower),
               names_to = "organ", values_to = "TF") %>%
  mutate(
    Element = factor(Element, levels = heatmap_metals),
    organ   = factor(tools::toTitleCase(sub("^TF_", "", organ)),
                     levels = c("Rhizome","Stem","Leaf","Flower"))
  )

fig3 <- ggplot(fig3_data, aes(x = Element, y = TF, fill = organ)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75,
           colour = "grey20", linewidth = 0.3) +
  scale_fill_manual(values = c(
    "Rhizome" = "grey55",
    "Stem"    = "grey75",
    "Leaf"    = "grey90",
    "Flower"  = "white"
  )) +
  scale_y_log10(
    breaks = c(0.001, 0.01, 0.1, 1, 10),
    labels = c("0.001","0.01","0.1","1","10")
  ) +
  annotation_logticks(sides = "l", colour = "grey40",
                      short = unit(0.1,"cm"),
                      mid   = unit(0.15,"cm"),
                      long  = unit(0.2,"cm")) +
  coord_cartesian(ylim = c(0.005, 20)) +
  labs(x = NULL, y = "Translocation factor (TF, log scale)",
       fill = "Organ") +
  theme_classic(base_size = 11, base_family = "Cambria") +
  theme(
    axis.text.x        = element_text(face = "bold", colour = "grey20"),
    axis.text.y        = element_text(colour = "grey20"),
    axis.title.y       = element_text(margin = margin(r = 8)),
    legend.position    = "right",
    legend.title       = element_text(face = "bold", colour = "grey20"),
    legend.text        = element_text(colour = "grey20"),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    plot.margin        = margin(10, 12, 10, 10)
  )

print(fig3)

ggsave("figure3_tf_bars.png", fig3, width = 17, height = 10, units = "cm", dpi = 300)
ggsave("figure3_tf_bars.pdf", fig3, width = 17, height = 10, units = "cm")

