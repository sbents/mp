# Peru multipathogen analysis 

########################################################
library(here)
source(here("0-config.R"))
source(here("0-functions.R"))
library(mixtools)

#####################################################################################
# JANUARY 5TH #######################################################################
# MANUSCRIPT FIGURES 

# Load disease data. 
peru_serology = readr::read_csv(file = here("projects/6-multipathogen-burden/data/peru", "perusero.csv")) %>%
  mutate(Sample = as.numeric(Sample)) %>%
  distinct(Sample, .keep_all = TRUE)
length(unique(peru_serology$Sample))
head(peru_serology)
colnames(peru_serology)

# Calculate percent of intervention need by antigen 
# Cutoffs from the table; key = column name with "(nn)" and spaces removed, lowercased
cutoffs <- tribble(
  ~key,                ~antigen,            ~cutoff,
  "pgp3",              "Pgp3",              212,
  "ct694",             "CT694",             108,
  "tmpa",              "TmpA",              235,
  "rp17",              "rp17",               86,
  "cp23",              "Cp23",              830,
  "cp17",              "Cp17",              132,
  "vsp3",              "VSP3",               99,
  "vsp5",              "VSP5",              148,
  "pfmsp1-19",         "Pf MSP1-19",        339,
  "pfama",             "PfAMA",             531,
  "pfhrp2",            "HRP2",               62,
  "pfglurpr0",         "GlurpRO",            32,
  "pflsa1",            "LSA1",                2,
  "pfcsp",             "PfCSP",            1759,
  "pmmsp1-19",         "Pm MSP1-19",        428,
  "pmcsp",             "PmCSP",              20,
  "pvmsp1-19",         "Pv MSP1-19",        106,
  "bm33",              "Bm33",             14070,  # this is mixture model 375,
  "bm14",              "Bm14",              107,
  "wb123",             "Wb123",              401, # this is mixture model      #  58,
  "ov16",              "Ov16",              422,
  "ov33",              "Ov33",              306,
  "nie",               "NIE",               738, # this is from mixture model, was 155 
  "ctl-1",             "CTL-1",              18,
  "sag2a",             "Sag2A",             140, # sag2a is classic 
  "t24h",              "T24H",              188,  # this is from mixture model     #  19,
  "res33",             "ES33",               14,
  "tetanustoxoid",     "Tetanus toxoid",     27,
  "diphtheriatoxoid",  "Diphtheria toxoid", 102,
  "measleswmev",       "wMEV",              255,
  "rubellawruv",       "RuV",               172,
  "rbd541",            "RBD541",            357,
  "spike",             "S Protein",         125,
  "rbd591",            "RBD591",            482,
  "nucleo",            "N Protein",         579)

# Match table entries to actual column names
key_of <- function(x) tolower(gsub("\\s*\\(\\d+\\)|\\s+", "", x))
lookup <- setNames(names(peru_serology), key_of(names(peru_serology)))
cutoffs$col <- unname(lookup[cutoffs$key])

# Positive/negative matrix (NA kept as NA)
pos <- mapply(function(col, cut) as.numeric(peru_serology[[col]]) > cut,
              cutoffs$col, cutoffs$cutoff)
colnames(pos) <- cutoffs$antigen

# Double positives (the two "Double Positive" rows in the table)
pos <- cbind(pos,
             "Cp23 & Cp17 (both)"   = pos[, "Cp23"] & pos[, "Cp17"],
             "Cp23 | Cp17 (either)" = pos[, "Cp23"] | pos[, "Cp17"],
             "VSP3 & VSP5 (both)"   = pos[, "VSP3"] & pos[, "VSP5"],
             "VSP3 | VSP5 (either)" = pos[, "VSP3"] | pos[, "VSP5"])

seroprev <- tibble(
  antigen = colnames(pos),
  n       = colSums(!is.na(pos)),
  n_pos   = colSums(pos, na.rm = TRUE),
  pct_pos = round(100 * n_pos / n, 1))
seroprev


# plot distribution of titers 

# Keep only cutoffs that matched a column in the data
cut_matched <- cutoffs %>% filter(!is.na(col))
if (any(is.na(cutoffs$col))) {
  warning("No matching column for: ",
          paste(cutoffs$antigen[is.na(cutoffs$col)], collapse = ", "))
}

# Long format: one row per sample x antigen
titers_long <- peru_serology %>%
  dplyr::select(Sample, all_of(cut_matched$col)) %>%
  mutate(across(-Sample, ~ suppressWarnings(as.numeric(.x)))) %>%
  pivot_longer(-Sample, names_to = "col", values_to = "titer") %>%
  filter(!is.na(titer)) %>%
  left_join(cut_matched, by = "col")

# Facet labels with seroprevalence, e.g. "Pgp3 (12.4%)"
facet_labs <- cut_matched %>%
  left_join(seroprev, by = "antigen") %>%
  mutate(label = paste0(antigen, " (", pct_pos, "%)"))

titers_long <- titers_long %>%
  mutate(antigen = factor(antigen, levels = facet_labs$antigen,
                          labels = facet_labs$label))
cut_lines <- facet_labs %>%
  mutate(antigen = factor(antigen, levels = facet_labs$antigen,
                          labels = facet_labs$label))

head(titers_long)
# Plot. MFI values are very right-skewed, so the x-axis is log10..
p_titers <- ggplot(titers_long, aes(x = log10(titer))) +
  geom_histogram(bins = 50, fill = "grey70", colour = "grey30", linewidth = 0.2) +
  geom_vline(data = cut_lines, aes(xintercept = log10(cutoff)),
             colour = "red", linetype = "dashed", linewidth = 0.6) +
  scale_x_log10(labels = scales::label_comma()) +
  xlim(c(0,5)) + 
  facet_wrap(~ antigen, scales = "free", ncol = 5) +
#  labs(x = "Titer (MFI-bg + 1, log10 scale)", y = "Number of samples",
    #   title = "Distribution of antibody titers by antigen",
    #   subtitle = "Dashed red line = seropositivity cutoff; % positive in panel title") +
  theme_bw(base_size = 9) +
  ylab("Count") + xlab("Log10 titer") +
  theme(strip.text = element_text(face = "bold"))
p_titers
# 1200 x 900


#####################################################################################
# FINITE MIXTURE MODEL CUTOFFS (2-component Gaussian, mixtools::normalmixEM)
# Run after the code above (uses titers_long and cut_matched)
# Cutoff = mean + 3 SD of the lower (seronegative) component, fit on log10(titer)

# Plain antigen names (no % in the label), in the original table order
titers_long <- titers_long %>%
  mutate(antigen = factor(cut_matched$antigen[match(col, cut_matched$col)],
                          levels = cut_matched$antigen))

# Fit a 2-component normal mixture to log10 titers for one antigen ------------------
fit_mix_cutoff <- function(titer, k = 2, n_sd = 3, maxit = 1000, seed = 1234) {
  x <- log10(titer[is.finite(titer) & titer > 0])   # log10 undefined for <= 0
  
  empty <- tibble(n_fit = length(x),
                  mu_low = NA_real_, sd_low = NA_real_, lambda_low = NA_real_,
                  mu_high = NA_real_, sd_high = NA_real_, lambda_high = NA_real_,
                  converged = NA, mix_cutoff = NA_real_)
  if (length(unique(x)) < 10) return(empty)
  
  set.seed(seed)
  converged <- TRUE
  fit <- tryCatch(
    withCallingHandlers(
      normalmixEM(x, k = k, maxit = maxit, verb = FALSE),
      warning = function(w) {
        if (grepl("not convergent", conditionMessage(w))) converged <<- FALSE
        invokeRestart("muffleWarning")
      }),
    error = function(e) NULL)
  if (is.null(fit)) return(empty)
  
  # "Lowest" component = component with the smallest mean
  lo <- which.min(fit$mu); hi <- which.max(fit$mu)
  
  tibble(n_fit = length(x),
         mu_low = fit$mu[lo],  sd_low = fit$sigma[lo],  lambda_low = fit$lambda[lo],
         mu_high = fit$mu[hi], sd_high = fit$sigma[hi], lambda_high = fit$lambda[hi],
         converged = converged,
         mix_cutoff = 10^(fit$mu[lo] + n_sd * fit$sigma[lo]))  # back to MFI scale
}

# Fit per antigen -------------------------------------------------------------------
mix_cuts <- titers_long %>%
  group_by(antigen) %>%
  group_modify(~ fit_mix_cutoff(.x$titer)) %>%
  ungroup()

failed <- mix_cuts$antigen[is.na(mix_cuts$mix_cutoff) | !mix_cuts$converged %in% TRUE]
if (length(failed) > 0) {
  warning("Mixture model did not converge / could not be fit for: ",
          paste(failed, collapse = ", "))
}

# Positivity per sample under each cutoff -------------------------------------------
pos_long <- titers_long %>%
  left_join(dplyr::select(mix_cuts, antigen, mix_cutoff), by = "antigen") %>%
  mutate(pos_provided = titer > cutoff,
         pos_mixture  = titer > mix_cutoff)

sum_or_na <- function(x) if (all(is.na(x))) NA_integer_ else sum(x, na.rm = TRUE)

seroprev_antigen <- pos_long %>%
  group_by(antigen) %>%
  summarise(n            = n(),
            n_pos_prov   = sum_or_na(pos_provided),
            n_pos_mix    = sum_or_na(pos_mixture),
            .groups = "drop")

# Double positives / either-positive, under each cutoff ------------------------------
wide <- pos_long %>%
  dplyr::select(Sample, antigen, pos_provided, pos_mixture) %>%
  pivot_wider(names_from = antigen, values_from = c(pos_provided, pos_mixture),
              names_sep = "__")

combo_row <- function(label, a, b, op) {
  get <- function(method, ag) wide[[paste0(method, "__", ag)]]
  prov <- op(get("pos_provided", a), get("pos_provided", b))
  mix  <- op(get("pos_mixture",  a), get("pos_mixture",  b))
  tibble(antigen = label, n = sum(!is.na(prov)),
         n_pos_prov = sum_or_na(prov), n_pos_mix = sum_or_na(mix))
}

seroprev_combo <- bind_rows(
  combo_row("Cp23 & Cp17 (both)",   "Cp23", "Cp17", `&`),
  combo_row("Cp23 | Cp17 (either)", "Cp23", "Cp17", `|`),
  combo_row("VSP3 & VSP5 (both)",   "VSP3", "VSP5", `&`),
  combo_row("VSP3 | VSP5 (either)", "VSP3", "VSP5", `|`))

# Summary table ---------------------------------------------------------------------
seroprev_compare <- bind_rows(
  seroprev_antigen %>% mutate(antigen = as.character(antigen)),
  seroprev_combo) %>%
  left_join(cut_matched %>% dplyr::select(antigen, cutoff_provided = cutoff),
            by = "antigen") %>%
  left_join(mix_cuts %>% transmute(antigen = as.character(antigen),
                                   cutoff_mixture = round(mix_cutoff)),
            by = "antigen") %>%
  mutate(pct_pos_prov = round(100 * n_pos_prov / n, 1),
         pct_pos_mix  = round(100 * n_pos_mix  / n, 1),
         diff_pct     = round(pct_pos_mix - pct_pos_prov, 1)) %>%
  dplyr::select(antigen, n,
                cutoff_provided, n_pos_prov, pct_pos_prov,
                cutoff_mixture,  n_pos_mix,  pct_pos_mix,
                diff_pct)

print(seroprev_compare, n = Inf)

knitr::kable(seroprev_compare,
             col.names = c("Antigen", "N",
                           "Cutoff (provided)", "n pos", "% pos",
                           "Cutoff (mixture)",  "n pos", "% pos",
                           "Difference (pp)"),
             caption = "Seroprevalence using provided vs. mixture-model cutoffs")

# Optional: save
# readr::write_csv(seroprev_compare, "seroprev_provided_vs_mixture.csv")

# Plot ------------------------------------------------------------------------------
vlines <- cut_matched %>%
  dplyr::select(antigen, Provided = cutoff) %>%
  left_join(mix_cuts %>% transmute(antigen = as.character(antigen),
                                   `Mixture model` = mix_cutoff),
            by = "antigen") %>%
  pivot_longer(-antigen, names_to = "cutoff_type", values_to = "cutoff") %>%
  filter(!is.na(cutoff), cutoff > 0) %>%
  mutate(antigen     = factor(antigen, levels = cut_matched$antigen),
         cutoff_type = factor(cutoff_type, levels = c("Provided", "Mixture model")))

p_titers_mix <- titers_long %>%
  filter(titer > 0) %>%
  ggplot(aes(x = log10(titer))) +
  geom_histogram(bins = 50, fill = "grey70", colour = "grey30", linewidth = 0.2) +
  geom_vline(data = vlines,
             aes(xintercept = log10(cutoff), colour = cutoff_type),
             linetype = "dashed", linewidth = 0.6) +
  scale_colour_manual(values = c("Provided" = "red", "Mixture model" = "blue"),
                      name = "Seropositivity cutoff") +
  coord_cartesian(xlim = c(0, 5)) +       # zooms without dropping data/lines
  facet_wrap(~ antigen, scales = "free_y", ncol = 5) +
  theme_bw(base_size = 9) +
  ylab("Count") + xlab("Log10 titer") +
  theme(strip.text = element_text(face = "bold"),
        legend.position = "bottom")
p_titers_mix
# 1200 x 950
# 1200 x 950



# age data 
peru_age = readr::read_csv(file = here("projects/6-multipathogen-burden/data/peru", "loretodata_swabs.csv")) %>%
  mutate(Sample = as.numeric(dbs.filtercode)) %>%
  dplyr::select(age, Sample)
head(peru_age)

# ---- 0. Join age onto serology by Sample ----
peru_age <- peru_age %>%
  mutate(age = as.numeric(age)) %>%
  filter(!is.na(Sample), !is.na(age)) %>%
  distinct(Sample, .keep_all = TRUE)

# Check how many serology samples found an age
sum(unique(peru_serology$Sample) %in% peru_age$Sample)
anti_join(distinct(peru_serology, Sample), peru_age, by = "Sample")  # unmatched samples

# ---- 1. Age vs IgG scatter with smooth, one panel per antigen ----
titers_age <- titers_long %>%
  inner_join(peru_age, by = "Sample") %>%
  mutate(titer_plot = pmax(titer, 1))   # MFI-bg can be <= 0; floor at 1 for the log axis

p_age_igg <- ggplot(titers_age, aes(x = age, y = log10(titer_plot))) +
  geom_point(alpha = 0.15, size = 0.6) +
  geom_smooth(method = "loess", se = TRUE, colour = "blue", linewidth = 0.7) +
  geom_hline(data = cut_lines, aes(yintercept = log10(cutoff)),
             colour = "red", linetype = "dashed", linewidth = 0.5) +
  scale_y_log10(labels = label_comma()) +
  facet_wrap(~ antigen, scales = "free_y", ncol = 5) +
  labs(x = "Age (years)", y = "Log10 MFI value") +
  theme_bw(base_size = 9) +
  ylim(c(0, 5)) +
  theme(strip.text = element_text(face = "bold"))
p_age_igg
# 1200 x 900

# measles 
print(unique(titers_age$antigen))
policy_lines <- tibble(
  age   = c(41, 18, 14),
  label = c("Measles vaccine in routine program (PAI)",
            "MMR (SPR) introduced",
            "2nd MMR dose (18 mo)")
)

mes = ggplot(titers_age %>% filter(antigen == "wMEV (61%)"),
             aes(x = age, y = log10(titer_plot))) +
  # Optional: 2006 catch-up campaign band, once the target ages are confirmed
  # (2020 ages = 2006 ages + 14; e.g. 15-39 in 2006 -> 29-53)
  # annotate("rect", xmin = 29, xmax = 53, ymin = -Inf, ymax = Inf,
  #          fill = "orange", alpha = 0.12) +
  geom_point(alpha = 0.1, size = 2.5) +
  geom_smooth(method = "loess", se = TRUE, colour = "blue", linewidth = 0.7) +
  geom_hline(data = cut_lines %>% filter(antigen == "wMEV (61%)"),
             aes(yintercept = log10(cutoff)),
             colour = "red", linetype = "dashed", linewidth = 0.5) +
  geom_vline(data = policy_lines, aes(xintercept = age),
             colour = "grey30", linetype = "dotted", linewidth = 0.6) +
  geom_text(data = policy_lines, aes(x = age, y = Inf, label = label),
            inherit.aes = FALSE, angle = 90, hjust = 1.05, vjust = -0.4,
            size = 4.0, colour = "grey20") +
  ggtitle("Measles (wMEV)") +
 # facet_wrap(~ antigen, scales = "free_y", ncol = 5) +
  scale_x_continuous(breaks = seq(0, 90, by = 10)) +
  labs(x = "Age (years)", y = "Log10 MFI value") +
  coord_cartesian(ylim = c(0, 5)) +
  theme_bw(base_size = 14) +
  theme(strip.text  = element_text(face = "bold", size = 14),
        axis.title  = element_text(size = 15),
        axis.text   = element_text(size = 13))
mes

# ---- 2. Age-seroprevalence curves, one panel per antigen ----
# Long 0/1 positivity from the existing pos matrix (includes the double-positive combos)
pos_names <- colnames(pos)

pos_long <- as_tibble(pos) %>%
  mutate(Sample = peru_serology$Sample) %>%
  pivot_longer(-Sample, names_to = "antigen", values_to = "pos") %>%
  filter(!is.na(pos)) %>%
  mutate(pos = as.numeric(pos),
         antigen = factor(antigen, levels = pos_names)) %>%
  inner_join(peru_age, by = "Sample")

table(pos_long$antigen, useNA = "ifany")  # quick check: counts per antigen, no NA

prev_by_antigen <- pos_long %>%
  filter(antigen %in% cutoffs$antigen) %>%
  mutate(antigen = factor(antigen, levels = cutoffs$antigen))
p_age_prev <- ggplot(prev_by_antigen, aes(x = age, y = pos)) +
  geom_jitter(width = 0, height = 0.03, alpha = 0.15, size = 0.6) +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 5),
              method.args = list(family = binomial),
              colour = "blue", fill = "lightblue", linewidth = 0.7) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  facet_wrap(~ antigen, ncol = 5) +
  labs(x = "Age (years)", y = "Seroprevalence") +
  theme_bw(base_size = 9) +
  theme(strip.text = element_text(face = "bold"))
p_age_prev



# Pull in meta-data 
peru_meta = readr::read_csv(file = here("projects/6-multipathogen-burden/data/peru", "loretodata_swabs.csv")) %>%
  mutate(Sample = as.numeric(dbs.filtercode)) %>%
  dplyr::select(gps_long, gps_lat, Sample) %>%
  distinct()
length(unique(peru_meta$Sample))

# Join together 
antigens_of_interest = c("pgp3", "cp23", "Cp17   (55)",  "vsp3" , 
                         "vsp5", "Pf MSP1-19     (20)" ,
                         "Pm MSP1-19       (27)" , "Wb123 (45)" , 
                         "Ov16     (28)", "NIE       (74)" , 
                         "Tetanus toxoid (76)", "Diphtheria toxoid (26)" , 
                         "Measles wMeV (72)", "Rubella wRuV (57)", 
                         "Pv MSP1-19 (30)", "Bm14 (43)", "Bm33 (12)", "Sag2A                (66)", "T24H                 (13)")

# new 12/4
antigens_of_interest = c("pgp3", "cp23", "Cp17   (55)",  "vsp3" , 
                         "vsp5", "Pf MSP1-19     (20)" ,
                         "Pm MSP1-19       (27)" , "Wb123 (45)" , 
                         "Ov16     (28)", "NIE       (74)" , 
                         "Tetanus toxoid (76)", "Diphtheria toxoid (26)" , 
                         "Measles wMeV (72)", "Rubella wRuV (57)", 
                         "Pv MSP1-19 (30)", "Bm14 (43)", "Bm33 (12)", "Sag2A                (66)")

peru_dat = left_join(peru_serology, peru_meta, by = c("Sample")) %>%
  pivot_longer(cols = pgp3:rbd591_pos, names_to = "antigen", values_to = "value")  %>%
  filter(!str_detect(antigen, "_pos$")) %>%
  mutate(antigen = as.character(antigen)) %>%
  filter(antigen %in% antigens_of_interest ) 
head(peru_dat)

antigen = print(unique(peru_dat$antigen))
#cutoff = c(212, 830, 132, 99, 148, 339, 
#           428, 106, 107, 375, 58, 422, 155, 140,19, 27, 102, 255, 172)
cutoff = c(212, 830, 132, 99, 148, 339, 
           428, 106, 107, 375, 58, 422, 738, 140, 27, 102, 255, 172) # nie now 738 from micxture model, going to remove taenia and then LF
cutoff_table = data.frame(antigen, cutoff)

vax_antigen = c("Tetanus toxoid (76)", "Diphtheria toxoid (26)" , 
                "Measles wMeV (72)", "Rubella wRuV (57)")

### check LF
check_LF = left_join(peru_dat, cutoff_table, by = "antigen") %>%
  mutate(infection = ifelse(value < cutoff , 0, 1)) %>% 
  filter(antigen %in% c("Bm14 (43)", "Bm33 (12)","Wb123 (45)" ))
cutoffs <- check_LF %>%
  distinct(antigen, cutoff)


# Define LF seropositivity as positive to Bm14 and Wb123
#lf_seropositivity = left_join(peru_dat, cutoff_table, by = "antigen") %>%
#  mutate(infection = ifelse(value < cutoff , 0, 1)) %>%
#  filter(!antigen %in%  c("Bm33 (43)", "Bm33 (12)")) %>% 
#  group_by(Sample) %>%
#  mutate(lf_pos_antigens = sum(
#      antigen %in% c("Bm14 (43)", "Wb123 (45)") & value > cutoff),
#    infection = ifelse(lf_pos_antigens > 1, infection, 0)) %>%
#  ungroup() %>%
##  filter(antigen %in% c("Bm14 (43)", "Wb123 (45)")) %>%
#  mutate(antigen = "LF") %>%
#  mutate(infection = ifelse(lf_pos_antigens >= 1, 1, 0)) %>%
#  ungroup() %>%
#  drop_na(value) %>% drop_na(Sample) %>%
#  distinct(Plate, Sample, nucleo_pos, sex, age, district, community, agegroup, cluster_id, dummy, gps_long, gps_lat, antigen, infection)
#head(lf_seropositivity)

# to all three 
#lf_seropositivity = left_join(peru_dat, cutoff_table, by = "antigen") %>%
#  mutate(infection = ifelse(value < cutoff , 0, 1)) %>%
#  filter(!antigen %in%  c("Bm33 (32)")) %>% 
#  group_by(Sample) %>%
#  mutate(lf_pos_antigens = sum(
#    antigen %in% c( "Bm14 (43)", "Wb123 (45)") & value > cutoff),
#    infection = ifelse(lf_pos_antigens >= 2, infection, 0)) %>%
#  ungroup() %>%
#  filter(antigen %in% c( "Bm14 (43)", "Wb123 (45)")) %>%
#  mutate(antigen = "LF") %>%
#  mutate(infection = ifelse(lf_pos_antigens >= 2, 1, 0)) %>%
#  ungroup() %>%
#  drop_na(value) %>% drop_na(Sample) %>%
#  distinct(Plate, Sample, nucleo_pos, sex, age, district, community, agegroup, cluster_id, dummy, gps_long, gps_lat, antigen, infection)
#head(lf_seropositivity)

# cleaner 
lf_seropositivity <- peru_dat %>%
  left_join(cutoff_table, by = "antigen") %>%
  filter(antigen %in% c("Wb123 (45)", "Bm14 (43)")) %>%
  group_by(Sample) %>%
  mutate(
    lf_pos_antigens = sum(value > cutoff, na.rm = TRUE),
    infection = as.integer(lf_pos_antigens >= 2)) %>%
  ungroup() %>%
  mutate(antigen = "LF") %>%
  drop_na(value, Sample) %>%
  distinct(
    Plate, Sample, nucleo_pos, sex, age, district, community,
    agegroup, cluster_id, dummy, gps_long, gps_lat, antigen, infection)

# Other pathogens 
path_seropositivity = left_join(peru_dat, cutoff_table, by = "antigen") %>%
  filter(!antigen %in% c( "Bm33 (43)","Wb123 (45)",  "Bm14 (43)", "Bm33 (12)")) %>% 
  mutate(infection = ifelse(value > cutoff & !antigen %in% vax_antigen, 1, 
                            ifelse(value < cutoff & antigen %in% vax_antigen, 1, 0))) %>%
  filter(antigen != "Cp17   (55)" ) %>%
  filter(antigen != "vsp3" ) %>%
  drop_na(value) %>% drop_na(Sample) %>% dplyr::select(-cutoff, -value)

# Full dataset 
peru_seropositivity = rbind(path_seropositivity, lf_seropositivity ) %>%
  group_by(antigen, community) %>%
  mutate(percent_need_intervention = mean(infection, na.rm = TRUE)) %>%
  mutate(mean_lat = mean(gps_lat, na.rm = TRUE), 
         mean_long = mean(gps_long, na.rm = TRUE)) %>% ungroup()
head(peru_seropositivity)

########################################## and giardia 
# Collapse two antigens into one: seropositive only if positive to BOTH
combine_both_positive <- function(dat, antigens, new_name, keep_row = antigens[1]) {
  dat %>%
    filter(antigen %in% antigens) %>%
    group_by(Sample) %>%
    filter(n_distinct(antigen) == length(antigens)) %>%   # only samples with all antigens measured
    mutate(infection = as.numeric(all(infection == 1))) %>%
    filter(antigen == keep_row) %>%                       # one row per sample
    mutate(antigen = new_name) %>%
    ungroup()
}

cp_antigens    <- c("cp23", "Cp17   (55)")
vsp_antigens   <- c("vsp5", "vsp3")

# Score every antigen (Cp17 and vsp3 no longer filtered out)
path_scored = left_join(peru_dat, cutoff_table, by = "antigen") %>%
  filter(!antigen %in% c("Bm33 (43)", "Wb123 (45)", "Bm14 (43)", "Bm33 (12)")) %>%
  mutate(infection = ifelse(value > cutoff & !antigen %in% vax_antigen, 1,
                            ifelse(value < cutoff & antigen %in% vax_antigen, 1, 0))) %>%
  drop_na(value) %>% drop_na(Sample) %>%
  dplyr::select(-cutoff, -value)

cp_combined     = combine_both_positive(path_scored, cp_antigens,  "Cp")
giardia_combined = combine_both_positive(path_scored, vsp_antigens, "Giardia")

path_seropositivity = path_scored %>%
  filter(!antigen %in% c(cp_antigens, vsp_antigens)) %>%
  bind_rows(cp_combined, giardia_combined)



# Full dataset 
peru_seropositivity = rbind(path_seropositivity) %>%
  group_by(antigen, community) %>%
  mutate(percent_need_intervention = mean(infection, na.rm = TRUE)) %>%
  mutate(mean_lat = mean(gps_lat, na.rm = TRUE), 
         mean_long = mean(gps_long, na.rm = TRUE)) %>% ungroup()
head(peru_seropositivity)



# age seroprevalence curves by community and pathogen for supp
Figure1A = peru_seropositivity %>%
  mutate( age_group = cut( age,
                           breaks = seq(0, 90, by = 10),
                           labels = seq(10, 90, by = 10),
                           right = FALSE ) ) %>%
  group_by(community, antigen) %>%
  mutate(seropositive = mean(infection, na.rm = TRUE)) %>%
#  filter(antigen %in% c("pgp3", "cp23",  "vsp5" , "Pv MSP1-19 (30)" , "LF", "NIE       (74)", 
  #                      "Measles wMeV (72)", "Rubella wRuV (57)","Tetanus toxoid (76)", "Sag2A                (66)", 
         #               "T24H                 (13)"))  %>% # oncho very low 
  filter(antigen %in% c("pgp3", "Cp",  "Giardia" , "Pv MSP1-19 (30)" ,  "NIE       (74)", 
                        "Measles wMeV (72)", "Rubella wRuV (57)","Tetanus toxoid (76)", "Sag2A                (66)"))  %>% # oncho very low 
  mutate(antigen = replace(antigen, antigen == "Sag2A                (66)", "Toxoplasma gondii" )) %>%
  mutate(antigen = replace(antigen, antigen == "pgp3", "Chlamydia trachomatis" )) %>%
  mutate(antigen = replace(antigen, antigen == "T24H                 (13)", "Taenia solium" )) %>%
  mutate(antigen = replace(antigen, antigen == "Pv MSP1-19 (30)", "Plasmodium vivax" )) %>%
  mutate(antigen = replace(antigen, antigen == "LF", "LF (B. malai, W. bancrofti)" )) %>%
  mutate(antigen = replace(antigen, antigen == "NIE       (74)", "Strongyloides stercoralis" )) %>%
  mutate(antigen = replace(antigen, antigen == "Measles wMeV (72)", "Measles seronegative" )) %>%
  mutate(antigen = replace(antigen, antigen == "Rubella wRuV (57)", "Rubella seronegative" )) %>%
  mutate(antigen = replace(antigen, antigen == "Tetanus toxoid (76)", "Tetanus seronegative" )) %>%
  mutate(antigen = replace(antigen, antigen == "Cp", "Cryptosporidium parvum" )) %>%
  mutate(antigen = replace(antigen, antigen == "Giardia", "Giardia duodenalis" )) %>%
  mutate(antigen = factor(antigen, levels = c("Chlamydia trachomatis", "Cryptosporidium parvum", "Giardia duodenalis",
                                              "LF (B. malai, W. bancrofti)" , "Plasmodium vivax", 
                                              "Strongyloides stercoralis","Taenia solium" , "Toxoplasma gondii", "Measles seronegative", "Rubella seronegative", "Tetanus seronegative"))) %>%
  drop_na(community) %>%
  mutate(Community = community)%>% distinct(community, antigen, seropositive)

fig_1a_boxplots = ggplot(data = Figure1A %>% distinct(community, antigen, seropositive))+
  #  geom_point(aes(x = antigen, y = seropositive*100), cex = 2) +
  geom_boxplot(aes(x = antigen, y = seropositive*100)) +
  geom_jitter(
    aes(x = antigen, y = seropositive * 100),
    col = "darkslategray4",
    width = 0.2,   # horizontal jitter
    height = 0,    # no vertical jitter
    size = 2,
    alpha = 0.6  ) +
  theme_minimal() +
  ylab("Intervention need (%)") +
  xlab("") +
  theme(
    axis.text.x = element_text(size = 16, angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    axis.title.x = element_text(size = 16) ) + # +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = c(0,20, 40, 60, 80, 100 )) +
  theme(legend.position = "bottom") +
  coord_flip() 
fig_1a_boxplots


#### by prev 
library(forcats)
plot_df <- Figure1A |>
  distinct(community, antigen, seropositive) |>
  mutate(antigen = fct_reorder(antigen, seropositive, .fun = median, na.rm = TRUE))

ord <- c("LF (B. malai, W. bancrofti)", "Tetanus seronegative",
          "Giardia duodenalis", "Rubella seronegative", "Plasmodium vivax",
         "Chlamydia trachomatis", "Strongyloides stercoralis",  "Measles seronegative",
         "Cryptosporidium parvum", "Toxoplasma gondii",
         "Taenia solium")

plot_df$antigen <- factor(as.character(plot_df$antigen), levels = ord)
levels(plot_df$antigen)   # should now be in that order, not alphabetical

fig_1a_boxplots <- ggplot(plot_df) +
  geom_boxplot(aes(x = antigen, y = seropositive*100)) +
  geom_jitter(
    aes(x = antigen, y = seropositive * 100),
    col = "darkslategray4",
    width = 0.2,
    height = 0,
    size = 2,
    alpha = 0.6) +
  theme_minimal() +
  ylab("Intervention need (%)") +
  xlab("") +
  scale_y_continuous(limits = c(0, 100), breaks = c(0, 20, 40, 60, 80, 100)) +
  theme(
    axis.text.x  = element_text(size = 16),
    axis.text.y  = element_text(size = 16),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    legend.position = "bottom") +
  coord_flip()
fig_1a_boxplots

# population level seropositivity 
peru_pop_seropositivity = rbind(path_seropositivity, lf_seropositivity ) %>%
  group_by(antigen) %>%
  mutate(percent_need_intervention = mean(infection, na.rm = TRUE)) %>%
  mutate(mean_lat = mean(gps_lat, na.rm = TRUE), 
         mean_long = mean(gps_long, na.rm = TRUE)) %>% ungroup() %>%
  distinct(antigen, percent_need_intervention)
#  wb123 = 25.4
#  bm14  = 17.3
#  bm33 = 32.7                            - dont do 43 
# "Bm33 (12)", "Wb123 (45)" = 11.1 
# "Bm33 (12)", "Bm14 (43)"  = 7.8
# "Wb123 (45)", "Bm14 (43)" = 6.8
# all three: 3.7

lat_long = peru_seropositivity %>%
  distinct(mean_lat, mean_long)
#write.csv(lat_long, "lat_long.csv")
head(peru_seropositivity)

lat_long_id = peru_seropositivity %>%
  distinct(community, mean_lat, mean_long)

# Lat and long 
ggplot(data = peru_seropositivity) +
  geom_point(aes(x = mean_long, y = mean_lat, col = percent_need_intervention  ), cex = 5) +
  facet_wrap(vars(antigen)) + ylab("Latitude") + xlab('Longtitude') + 
  theme_bw() +
  scale_color_gradientn(
    #  colors = c("#08306B", "#2171B5", "skyblue", "orange", "red", "darkred"),
    colors = c(  "aquamarine", "blue4")) 

#antigens_of_interest = c("pgp3", "cp23", "Cp17   (55)",  "vsp3" , 
#                         "vsp5", "Pf MSP1-19     (20)" ,
#                         "Pm MSP1-19       (27)" , "Wb123 (45)" , 
#                         "Ov16     (28)", "NIE       (74)" , 
#                         "Tetanus toxoid (76)", "Diphtheria toxoid (26)" , 
#                         "Measles wMeV (72)", "Rubella wRuV (57)", 
#                         "Pv MSP1-19 (30)")
# PLot only pathogens with spatial variation + measles 
#rao_antigen = c("pgp3", "cp23",  "vsp5" , "Pv MSP1-19 (30)" , "LF", "NIE       (74)", 
 #               "Measles wMeV (72)", "Rubella wRuV (57)", "Tetanus toxoid (76)", "Sag2A                (66)",
   #          "T24H                 (13)")
rao_antigen = c("pgp3", "cp23",  "vsp5" , "Pv MSP1-19 (30)" ,  "NIE       (74)", 
                "Measles wMeV (72)", "Rubella wRuV (57)", "Tetanus toxoid (76)", "Sag2A                (66)",
                "Giardia", "Cp")
ggplot(data = peru_seropositivity %>%
         filter(antigen %in% rao_antigen) %>% 
         mutate( "Percent targeted" = percent_need_intervention*100) %>%
         mutate(antigen = replace(antigen, antigen == "Sag2A                (66)", "Toxoplasma gondii" )) %>%
         mutate(antigen = replace(antigen, antigen == "pgp3", "Chlamydia trachomatis" )) %>%
         mutate(antigen = replace(antigen, antigen == "T24H                 (13)", "Taenia solium" )) %>%
         mutate(antigen = replace(antigen, antigen == "Pv MSP1-19 (30)", "Plasmodium vivax" )) %>%
         mutate(antigen = replace(antigen, antigen == "LF", "LF (B. malai, W. bancrofti)" )) %>%
         mutate(antigen = replace(antigen, antigen == "NIE       (74)", "Strongyloides stercoralis" )) %>%
         mutate(antigen = replace(antigen, antigen == "Measles wMeV (72)", "Measles seronegative" )) %>%
      #   mutate(antigen = replace(antigen, antigen == "cp23", "Cryptosporidium parvum" )) %>%
         mutate(antigen = replace(antigen, antigen == "Cp", "Cryptosporidium parvum" )) %>%
       #  mutate(antigen = replace(antigen, antigen == "vsp5", "Giardia duodenalis" )) %>%
         mutate(antigen = replace(antigen, antigen == "Giardia", "Giardia duodenalis" )) %>%
         mutate(antigen = replace(antigen, antigen == "Rubella wRuV (57)", "Rubella seronegative" )) %>%
         mutate(antigen = replace(antigen, antigen == "Tetanus toxoid (76)", "Tetanus seronegative" )) %>%
         mutate(antigen = factor(antigen, levels = c("Chlamydia trachomatis", "Cryptosporidium parvum", "Giardia duodenalis",
                                                     "LF (B. malai, W. bancrofti)" , "Plasmodium vivax", 
                                                     "Strongyloides stercoralis", "Taenia solium", "Toxoplasma gondii",  "Measles seronegative", "Rubella seronegative",
                                                     "Tetanus seronegative")))) %>%  +
  geom_point(aes(x = mean_long, y = mean_lat, col = percent_need_intervention*100 ), cex = 6) +
  facet_wrap(vars(antigen), ncol = 3) + ylab("Latitude") + xlab('Longtitude') + 
  theme_bw() +
  scale_color_gradientn(
    colors = c(  "gold1",  "brown4"), name = "Intervention need (%)", 
    limits = c(0, 100),
    breaks = c(0, 20, 40, 60, 80, 100))  +
  theme(legend.position = "bottom") + theme(
    strip.background = element_rect(fill = "white", color = NA),
    strip.text = element_text(color = "black") ) +
  theme(
    strip.text = element_text(size = 16),
    axis.text.x = element_text(size =10),
    axis.text.y = element_text(size = 10),
    axis.title.y = element_text(size = 14),
    axis.title.x = element_text(size = 14), 
    legend.text = element_text(size = 10, color = "black"),
    legend.title = element_text(size = 14, color = "black")) 
# 1000 x 1000

##########################################
# Calculate Rao
head(peru_seropositivity)

# Number of non-NA measurements assessed total by pathogen 
parasite_denom = peru_seropositivity  %>%
  group_by(antigen) %>% 
  summarise(non_na_count = sum(!is.na(infection))) %>%
  ungroup()

# Number of parasite instances by block
parasite_numer = peru_seropositivity %>%
  group_by(community, antigen) %>%
  summarize(across(infection, ~sum(.x, na.rm = TRUE))) %>%
  ungroup()

# Join together and calculate fraction prevalence and fraction if disease was distributed evenly amongst blocks. 
#exclude = c("Diphtheria toxoid (26)",  "Ov16     (28)"  , "Pf MSP1-19     (20)"  , 
#            "Pm MSP1-19       (27)", 
#            "Cp17   (55)" ,  "vsp3" , "T24H                 (13)" )
#exclude = c("Diphtheria toxoid (26)",  "Ov16     (28)"  , "Pf MSP1-19     (20)"  , 
#            "Pm MSP1-19       (27)", 
#            "Cp17   (55)" ,  "vsp3" , "T24H                 (13)", "LF" )

parasite_prevalence_block = left_join(parasite_denom, parasite_numer, by = c("antigen")) %>%
  mutate(pathogen = antigen, presence = infection) %>%
  mutate(fraction = presence/non_na_count ) %>% # fraction = proportion of total pathogen prevalence accounted for by each block
  ungroup() %>%
  group_by(pathogen) %>%
  mutate(pop_presence = sum(presence), even_prevalence = (pop_presence/non_na_count)/100) %>%
  dplyr::select(-non_na_count) %>% ungroup() %>%
  filter(pathogen %in% rao_antigen) %>%
  drop_na(community)
head(parasite_prevalence_block)

#######
prev_overall = parasite_prevalence_block %>%
  mutate(prev = even_prevalence*100) %>%
  distinct(pathogen, prev)
head(prev_overall)



#######################################################
# Calculate Rao diversity at each block. 
product_results = list()

community_n = print(unique(parasite_prevalence_block$community))

for (i in seq_along(community_n)) {
  
  i_community <- community_n[i]
  print(i_community)
  
  
  # Subset the data for the current block
  block_subset <- parasite_prevalence_block %>%
    mutate(fraction_mirrored = fraction) %>%
    ungroup() %>%
    filter(community == i_community) %>%
    dplyr::select(fraction_mirrored, fraction)
  
  # Get unique combinations of pathogen prevalences 
  fractions <- block_subset$fraction
  unique_combinations <- t(combn(fractions, 2, simplify = TRUE))  # Get pairs (no duplicates)
  
  # Compute products for each pair
  products <- apply(unique_combinations, 1, prod)
  
  products_df <- data.frame(
    community = i_community, 
    fraction_mirrored = unique_combinations[, 1],
    fraction = unique_combinations[, 2],
    product = products )
  # Store the results in the list
  print(products_df)
  product_results[[i]] <- products_df
  
}


# Combine all results into a single data frame
product_results <- do.call(rbind, product_results)


# Sum by block
block_prevalence_final = product_results %>%
  group_by(community) %>%
  summarize(across(product, ~sum(.x)))
head(block_prevalence_final)

# Calculate expected rao diversity for a given block.
block_subset = parasite_prevalence_block %>% 
  mutate(even_prevalence_mirrored = even_prevalence) %>%
  ungroup() %>% filter(community == "Bethel") %>%
  dplyr::select(even_prevalence_mirrored, even_prevalence)

even_prevalences = block_subset$even_prevalence
unique_combinations <- t(combn(even_prevalences, 2, simplify = TRUE))  # Get pairs (no duplicates)


# Compute products for each pair
products <- apply(unique_combinations, 1, prod)
null_rao = sum(products)

# Compare observed rao to expected rao and add gps data. 
method1 = block_prevalence_final %>%
  mutate(rao = product/null_rao) %>%
  ungroup()
head(method1)
summary(method1$rao)  


# Rejoin with data points 
rao_gps = left_join(method1, peru_seropositivity %>%
                      filter(antigen %in% rao_antigen), by = c("community")) %>%
  mutate(antigen = replace(antigen, antigen == "Sag2A                (66)", "Toxoplasma gondii" )) %>%
  mutate(antigen = replace(antigen, antigen == "T24H                 (13)", "Taenia solium" )) %>%
  mutate(antigen = replace(antigen, antigen == "pgp3", "Chlamydia trachomatis" )) %>%
  mutate(antigen = replace(antigen, antigen == "Pv MSP1-19 (30)", "Plasmodium vivax" )) %>%
  mutate(antigen = replace(antigen, antigen == "LF", "LF (B. malai, W. bancrofti)")) %>%
  mutate(antigen = replace(antigen, antigen == "NIE       (74)", "Strongyloides stercoralis" )) %>%
  mutate(antigen = replace(antigen, antigen == "Measles wMeV (72)", "Measles seronegative" )) %>%
  mutate(antigen = replace(antigen, antigen == "Rubella wRuV (57)", "Rubella seronegative" )) %>%
  mutate(antigen = replace(antigen, antigen == "Tetanus toxoid (76)", "Tetanus seronegative" )) %>%
 # mutate(antigen = replace(antigen, antigen == "cp23", "Cryptosporidium parvum" )) %>%
 # mutate(antigen = replace(antigen, antigen == "vsp5", "Giardia duodenalis" ))
  mutate(antigen = replace(antigen, antigen == "Cp", "Cryptosporidium parvum" )) %>%
  mutate(antigen = replace(antigen, antigen == "Giardia", "Giardia duodenalis" ))
head(rao_gps)



ggplot(data = rao_gps, aes(x =  mean_long, y = mean_lat, col = rao)) +
  geom_point(cex = 6) +
  theme_bw() + 
  scale_color_gradientn(
    #  colors = c("#08306B", "#2171B5", "skyblue", "orange", "red", "darkred"),
    colors = c(  "aquamarine", "blue4"))  +
  ylab("Latitude") + xlab('Longtitude') 

######################################################### 

# Prioritization by pathogen 
#plot_strat_all = list()
# Run this in a loop
#antigens = unique(rao_gps$antigen)
#print(antigens)
#antigens = c("Chlamydia trachomatis","Cryptosporidium parvum" ,
#             "Giardia duodenalis" , "LF (B. malai, W. bancrofti)", 
#             "Plasmodium vivax"  , "Strongyloides stercoralis" ,"Taenia solium"  , "Toxoplasma gondii"  , 
 #            "Measles seronegative", "Rubella seronegative", "Tetanus seronegative" )

#print(antigens)

#for(i in 1:length(antigens)){
  
 # antigen_name = antigens[i]
  
 # rao_strategy = rao_gps %>%
#    filter(antigen == antigen_name  ) %>% 
#    group_by(community) %>%
#    mutate(community_cases = sum(infection), 
#           non_na_count = sum(!is.na(infection))) %>%
#    distinct(community, community_cases, rao, non_na_count, percent_need_intervention) %>%
#    ungroup() %>%
#    mutate(community_prop = community_cases/non_na_count) %>%
#    arrange(-rao) %>%
#    mutate(cum_cases_rao = cumsum(community_cases))  %>%
#    mutate(community = seq(1, 21, 1))
  
#  optimal_strategy = rao_gps %>%
#    filter(antigen == antigen_name   ) %>% 
#    group_by(community) %>%
#    mutate(community_cases = sum(infection), 
#           non_na_count = sum(!is.na(infection))  ) %>%
#    distinct(community, community_cases, rao, non_na_count) %>%
#    ungroup() %>%
#    mutate(community_prop = community_cases/non_na_count) %>%
#    arrange(-community_cases ) %>%
#    mutate(cum_cases_opt = cumsum(community_cases)) %>%
#    mutate(community = seq(1, 21, 1))
  
#  measles_strat_order = rao_gps %>%
#    filter(antigen == "Measles seronegative") %>%
#    group_by(community) %>%
#    mutate(community_cases = sum(infection), 
#           non_na_count = sum(!is.na(infection))  ) %>%
#    distinct(community, community_cases, rao, non_na_count) %>%
#    ungroup() %>%
#    mutate(community_prop = community_cases/non_na_count) %>%
#    arrange(-community_cases ) 
#  order_measles <- measles_strat_order$community
  
#  measles_strategy = rao_gps %>%
#    filter(antigen == antigen_name  ) %>%
#    mutate(community = factor(community, levels = order_measles)) %>%
#    arrange(community) %>%
#    group_by(community) %>%
#    mutate(community_cases = sum(infection), 
#           non_na_count = sum(!is.na(infection))  ) %>%
#    distinct(community, community_cases, non_na_count) %>%
#    ungroup() %>%
#    mutate(cum_cases_measles = cumsum(community_cases))  %>%
#    mutate(community = seq(1, 21, 1))
  
#  show_x <- i > 6  # Show x-axis for plots 5, 6, 7 (bottom row)
#  show_y <- i %in% c(1, 4,7)  # Show y-axis for plots 1, 4, 7 (leftmost column)
  
 # plot_strategies = ggplot() +
#    geom_line(data = measles_strategy, aes(x = community, y = cum_cases_measles/max(cum_cases_measles), col = "Measles" ), lwd =1.2)  +
#    geom_line(data = optimal_strategy, aes(x = community, y = cum_cases_opt/max(cum_cases_opt), col = "Optimal" ), lwd =1.2)  +
#    geom_line(data = rao_strategy, aes(x = community, y = cum_cases_rao/max(cum_cases_rao), col = "Rao" ), lwd = 1.2) +
#    theme_bw() +
#    ggtitle(paste(antigen_name)) +
#    geom_abline(slope = 1/21, intercept = 0, color = "gray", lty = "dashed")  +
#    scale_color_manual(values = c("Rao" = "orange", "Measles" = "paleturquoise3", "Optimal" = "black")) +
#    ylab("Fraction targeted by intervention") + 
#    theme(
#      strip.text = element_text(size = 15),
#      plot.title = element_text(size = 14),
#      # axis.text.x = element_text(size = 8),
#      #  axis.text.y = element_text(size = 12),
#      axis.text.y = if(show_y) element_text(size = 14) else element_blank(),
#      axis.text.x = if(show_x) element_text(size = 14) else element_blank(),
#      axis.title.y = element_blank(),
#      axis.title.x = element_blank(),
#      axis.ticks.y = if(!show_y) element_blank() else element_line(),
#      axis.ticks.x = if(!show_x) element_blank() else element_line(),
#      # axis.title.y = if(show_y) element_text() else element_blank(),
#      legend.position = "none" ) + # +
#    scale_y_continuous(
#      limits = c(0, 1),
#      breaks = c(0, .2, .4, .6, .8,1 ))
  #
#  plot_strat_all[[i]] = plot_strategies
  
#}


#peru_plot_1b = plot_grid(plot_strat_all[[1]], plot_strat_all[[2]], plot_strat_all[[3]], 
#                         plot_strat_all[[4]], plot_strat_all[[5]], plot_strat_all[[6]], 
#                         plot_strat_all[[7]], plot_strat_all[[8]], plot_strat_all[[9]], 
#                         ncol = 3, 
#                         align = "hv", 
#                         axis = "tblr")
#peru_plot_1b

#y_axis <- ggdraw() +
#  draw_label(
#    "Fraction targeted by intervention",
#    angle = 90,
#    size = 14 )

# Combine y-axis label, plot grid, and shared legend
#peru_plot_1b_final <- plot_grid(
#  y_axis, 
#  peru_plot_1b,
#  # legend,
#  nrow = 1,
#  rel_widths = c(.05, .7)
#  # rel_heights = c(1, 0.05),
#  # nrow = 2
#)
#peru_plot_1b_final

#x_axis <- ggdraw() +
#  draw_label(
#    "Communities",
#    size = 14 )

# Combine y-axis label, plot grid, and shared legend
#peru_plot_1b_final_final <- plot_grid(
#  peru_plot_1b_final,
##  x_axis,
#  ncol = 1,
#  rel_heights = c(.9, .05)
#  # rel_heights = c(1, 0.05),
#  # nrow = 2
#)
#peru_plot_1b_final_final


#legend_plot1 <- ggplot() +
#  geom_line(aes(x = 1:10, y = 1:10, color = "Rao"), lwd =2) +
#  geom_line(aes(x = 1:10, y = 2:11, color = "Measles", lty= "dashed"), lwd = 2) +
#  geom_line(aes(x = 1:10, y = 2:11, color = "Optimal"), lwd = 2) +
#  scale_color_manual( name = "Strategy",
#                      values = c("Rao" = "orange", 
#                                 "Measles" = "paleturquoise3", 
#                                 "Optimal" = "black")) +
#  theme_minimal() +
#  theme(
#    legend.text = element_text(size = 12), legend.title = element_text(size = 13))  + 
#  scale_linetype_manual(values = c("Rao" = "solid", "Measles" = "dashed", "Optimal" = "solid") ) +
#  theme(legend.position = "bottom", name = "Strategy")
#legend_plot1

# Extract the legend
#legend <- get_legend(legend_plot1)

# Combine the plot with the legend below
#peru_plot_1b_final_final_final <- plot_grid(
#  peru_plot_1b_final_final,
#  legend,
#  ncol = 1,
#  rel_heights = c(1, 0.05) # Adjust these to control relative sizes
#)
#peru_plot_1b_final_final_final



################################################################

# FIGURE 1A 
################################################################
library(tidyverse)
library(sf)
library(osmdata)
library(elevatr)
library(raster)
library(here)
library(geoperu)
library(ggspatial)


# Get Peru borders using geoperu
loreto <- geoperu::get_geo_peru(geography = "LORETO", level = "dep", simplified = FALSE)
sanmartin <- geoperu::get_geo_peru(geography = "SAN MARTIN", level = "dep", simplified = FALSE)

# Combine and filter for Alto Amazonas districts
ls <- rbind(loreto, sanmartin) %>% st_transform(., 5387)
aa_districts <- loreto %>% 
  filter(provincia=="ALTO AMAZONAS") %>%
  st_transform(., 5387)

# Get elevation data for hillshade (level 8)
aa_districts_union <- aa_districts %>% st_union()
aa_districts_union.sp <- as(aa_districts_union, "Spatial")
elevationjk8 <- get_elev_raster(aa_districts, z = 8)
dem.raster8 <- raster::crop(elevationjk8, as(aa_districts_union.sp, 'Spatial'), snap='out')
slope.raster8 <- terrain(dem.raster8, opt='slope')
aspect.raster8 <- terrain(dem.raster8, opt='aspect')
hill.raster8 <- hillShade(slope.raster8, aspect.raster8, 40, 270)
hill.m8 <- rasterToPoints(hill.raster8)
hill.df8 <- data.frame(hill.m8)
colnames(hill.df8) <- c("lon", "lat", "hill")

# Get river data
#rivers_query <- opq(bbox = "Alto Amazonas, Peru") %>%
#  add_osm_feature(key = "waterway", value = c("river"))

#rivers_query <- opq(
#  bbox = c(-76.8945371, -6.1619049,
 #          -75.3855658, -3.6815357),
# # timeout = 180) |>
#  add_osm_feature(
#    key = "waterway",
#    value = c("river", "stream"))

#rivers_query <- opq(bbox = c(-76.8945371, -6.1619049, -75.3855658, -3.6815357),
 #                   timeout = 300) |>
 # add_osm_feature(key = "waterway", value = "river")

#if (!file.exists("peru_rivers.rds")) {
 # peru_rivers <- osmdata_sf(rivers_query)
 # saveRDS(peru_rivers, "peru_rivers.rds")
#}
#peru_rivers <- readRDS("peru_rivers.rds")

#peru_rivers <- osmdata_sf(rivers_query)
#rivers_query
#peru_rivers <- osmdata_sf(rivers_query)
#river_lines <- peru_rivers$osm_lines %>% 
#  st_transform(., crs = st_crs(aa_districts))

# river workaround 
gdb <- here("projects/6-multipathogen-burden/data/peru",
            "HydroRIVERS_v10_sa.gdb", "HydroRIVERS_v10_sa.gdb")

st_layers(gdb)

aoi <- st_bbox(c(xmin = -76.9, ymin = -6.17, xmax = -75.39, ymax = -3.68),
               crs = 4326) |> st_as_sfc()

peru_rivers <- st_read(gdb, wkt_filter = st_as_text(aoi)) |>
  filter(ORD_FLOW <= 6)

river_lines <- st_transform(peru_rivers, st_crs(aa_districts))
  

# Read Rao data
rao_sf <- st_as_sf(rao_gps, coords = c("mean_long", "mean_lat"), crs = 4326)
rao_sf_proj <- st_transform(rao_sf, 5387)
# Get bounding box
bbox <- st_bbox(aa_districts)

# Create final plot
final_plot_1a <- ggplot() +
  annotate(geom="raster", x=hill.df8$lon, y=hill.df8$lat, alpha=.9,
           fill = scales::colour_ramp(c("seagreen","transparent"))(hill.df8$hill), 
           col = "black", size = .4) +
  geom_sf(data = river_lines, color = "deepskyblue4", size = 0.25, alpha = .95) + 
  geom_sf(data=aa_districts, alpha=0.5, fill="white", color = "black", size = .5) +
  theme_void() +
  geom_sf(data = rao_sf_proj, aes(color = rao/max(rao)), size = 6,  shape = 17) +
  scale_color_gradientn(
    colors = c("gold1", "brown4"), 
    name = "Multipathogen index", 
    limits = c(0, 1),
    breaks = c(0, .2, .4, .6, .8, 1)) +
  coord_sf(xlim = c(bbox["xmin"], bbox["xmax"]),
           ylim = c(bbox["ymin"], bbox["ymax"]),
           expand =FALSE) +
  ggtitle('      Alto Amazonas, Peru') + 
  theme(
    legend.text = element_text(size = 11), legend.title = element_text(size = 13)) +
  theme(
    # theme(plot.title = element_text(face = "bold", 
    #                               size = 14), 
    legend.position = "bottom") +annotation_scale(
      location = "bl",      # bottom left
      width_hint = 0.25,    # relative width of the bar
      unit_category = "metric",
      text_cex = 0.8,
      pad_x = unit(0.5, "cm"),
      pad_y = unit(0.5, "cm")) +
  theme(
    plot.title = element_text(size =20), 
    legend.title = element_text(size = 16)) 
final_plot_1a


#############################################
# make inset 

data("peru")
districts_sf <- st_as_sf(peru)
# regions
# Optional: also remove Z or M dimensions if present
districts_sf <- st_as_sf(peru)
# Drop Z/M dimensions
districts_sf <- st_zm(districts_sf)
# Make geometries valid
districts_sf <- st_make_valid(districts_sf)
# Fix degenerate edges with zero-width buffer
districts_sf <- st_buffer(districts_sf, 0)
# Force to POLYGON type to avoid nested issues
districts_sf <- st_cast(districts_sf, "MULTIPOLYGON")
# Group and dissolve into regions
regions_sf <- districts_sf %>%
  group_by(provincia) %>%   # or departamento / region column
  summarise(geometry = st_union(geometry), .groups = "drop")
# Plot
plot(regions_sf["provincia"])

aa_districts_4326 <- st_transform(aa_districts, 4326)
bbox_4326 <- st_bbox(aa_districts_4326)
# Create a polygon from the bounding box
bbox_polygon <- st_as_sfc(bbox_4326)

region_map = ggplot(data = regions_sf) +
  geom_sf(fill = "white", color = "gray42", size = 0.2) +
  # labs(title = "Peru provinces") +
  #  coord_sf(
  #    xlim = c(-77, -75),   # longitudes (W)
  #    ylim = c(-6.5, -4.7)      # latitudes (S, negative)
  #  ) +
  theme_bw() +
  geom_sf(data = bbox_polygon, fill = NA, color = "darkred", size = 0.8, lwd = 1) + 
  scale_x_continuous(labels = function(x) abs(x), 
                     breaks = c(-70, -75, -80) ) +  # Remove W, show absolute values
  scale_y_continuous(labels = function(x) abs(x), 
                     breaks = c(0, -5, -10, -15, -20) )  + 
  theme( panel.grid.major = element_blank(),
         plot.margin      = unit(c(0, 0, 0, 0), "cm"),
                       panel.grid.minor = element_blank(),
                       axis.text.x  = element_blank(),
                       axis.text.y  = element_blank(),
                       axis.ticks.x = element_blank(),
                       axis.ticks.y = element_blank(),
                       axis.title.x = element_blank(),
                       axis.title.y = element_blank() )
#  xlab("Longitude") +
# ylab("Latitude") +
# theme_void() #+  
# theme(legend.position = "none", 
#        axis.text.x = element_text(size = 4), 
#        axis.text.y = element_text(size = 4 ),
#       axis.title.x  = element_blank(), 
#        axis.title.y = element_blank(), 
#        axis.ticks.length = unit(-0.1, "cm")) 
region_map


final_plot_1a_with_inset <- ggdraw(final_plot_1a) +
  draw_plot(region_map, 
            x = 0.62,      # Distance from left edge (0 to 1)
            y = 0.63,      # Distance from bottom edge (0 to 1)
            width = 0.32,   # Width of inset (0 to 1)
            height = 0.319)  # Height of inset (0 to 1)

final_plot_1a_with_inset

title <- ggdraw() + 
  draw_label("B", fontface = 'bold', size = 16, x = 0.02, hjust = 0)

peru_plot_1a_done<- plot_grid(
 # title,
  final_plot_1a_with_inset,
  ncol = 1,
  rel_heights = c(0.05, 1))
peru_plot_1a_done


# plot figure 1 
#plot_grid(peru_plot_1a_done, peru_plot_1b_done, 
#         rel_widths = c(.5, .8))

# Final Fiure 1 
plot_grid(fig_1a_boxplots, peru_plot_1a_done, labels = c("A", "B"), 
          rel_widths = c(.65, .4),  label_size = 20)
# 1350 x 850



################################################################
################################################################

# Figure 2, wealth: 
varlist_peru = c("ss.blender" , "ss.dresser", "ss.window", "ss.cell", "ss.floortype", "ss.cook", "ss.latrine", "ss.handwash", 
                 "ss.water", "ss.soap", "ss.floor.f", "ss.cook.f", "ss.hohjob.f",
                 "ss.latrine.f", "td.drinksource.f", "td.childfeces", "td.defecate.f")

df= readr::read_csv(file = here("projects/6-multipathogen-burden/data/peru", "loretodata_swabs.csv")) %>%
  mutate(Sample = as.numeric(dbs.filtercode)) %>%
  dplyr::select(all_of(varlist_peru), district, community) 
head(df)

####################################
# Check for variables with little variation 
check_dominant_vars <- function(df, threshold = 0.8) {
  
  results <- data.frame(
    variable = character(),
    dominant_value = character(),
    prop = numeric() )
  
  for (v in names(df)) {
    tab <- table(df[[v]], useNA = "ifany")
    if (length(tab) > 0) {
      prop <- max(prop.table(tab, margin = NULL))
      if (prop >= threshold) {
        dom_val <- names(tab)[which.max(tab)]
        results <- rbind(
          results,
          data.frame(variable = v, dominant_value = dom_val, prop = round(prop, 3))
        )
      }
    }
  }
  results
}

dominant_vars <- check_dominant_vars(df, threshold = 0.8)
dominant_vars
# Not removing any variables since there were only 2 above 80% similarity 

####################################
# Check for lots of missingness 
check_na_props <- function(df) {
  na_perc <- sapply(df, function(x) mean(is.na(x)))
  data.frame(
    variable = names(na_perc),
    na_prop = round(na_perc, 3)
  )
}

# Run it
na_summary <- check_na_props(df)
na_summary
# remove ss.water and ss.soap

df = df %>% dplyr::select(-ss.water, -ss.soap) %>%
  dplyr::select(-ss.hohjob.f) %>% # not directly related to WASH
  dplyr::select(-td.childfeces) %>% # UNCLEAR HOW THESE WERE CODED
  dplyr::select(-ss.latrine) %>% # UNCLEAR HOW THESE WERE CODED
  dplyr::select(-ss.cook) %>%
  dplyr::select(-ss.floortype)
head(df)

# Turn categorical variables into numerical variables (having the asset = 1)
table(df$ss.floor.f)
table(df$ss.cook.f)
table(df$ss.latrine.f)
table(df$td.drinksource.f)
table(df$td.childfeces)
table(df$td.defecate.f)
table(df$ss.cook)
table(df$ss.floortype)


df = df %>%
  mutate(floor_recode = ifelse(ss.floor.f == "dirt/sand", 1,
                               ifelse(ss.floor.f == "wood", 2, 
                                      ifelse(ss.floor.f == "cement/brick", 3, NA)))) %>%
  mutate(cook_recode = ifelse(ss.cook.f == "wood", 1,
                              ifelse(ss.cook.f == "natural gas", 2,
                                     ifelse(ss.cook.f == "liquid gas", 3, 
                                            ifelse(ss.cook.f == "elestricity", 4, NA))))) %>%
  mutate(latrine_recode = ifelse(ss.latrine.f == "no facilities/bush/field/surface water", 1,
                                 ifelse(ss.latrine.f == "pit latrine without slab/open pit" |
                                          ss.latrine.f == "pit latrine with slab", 2,
                                        ifelse(ss.latrine.f == "ventilation improved pit latrine", 3,
                                               ifelse(ss.latrine.f == "flush/pour to septic tank" |
                                                        ss.latrine.f == "flush/pour to open drains" | 
                                                        ss.latrine.f == "flush/pour to unkown place"|
                                                        ss.latrine.f == "flush/pour to pit latrine", 4, NA))))) %>%
  mutate(drink_recode = ifelse(td.drinksource.f == "surface water", 1,
                               ifelse(td.drinksource.f == "unprotected dug well" |
                                        td.drinksource.f == "unprotected spring", 2,
                                      ifelse(td.drinksource.f == "protected well" |
                                               td.drinksource.f == "protected spring", 3, 
                                             ifelse(td.drinksource.f == "public tap/stand pipe"|
                                                      td.drinksource.f == "piped to compound/plot", 4, NA))))) %>%
  mutate(defecate_recode = ifelse(td.defecate.f == "no structure/outside", 1,
                                  ifelse(td.defecate.f == "shared or public latrine", 2,
                                         ifelse(td.defecate.f == "private latrine", 3, NA )))) %>%
  dplyr::select(-ss.floor.f,  -ss.cook.f, -ss.latrine.f, -td.drinksource.f, -td.defecate.f )

district = print(df$district)
community = print(df$community)
district_community = data.frame(district, community)


df_full = df %>% 
  dplyr::select(-district, -community) %>%
  mutate(across(
    ss.blender:ss.handwash,           # range of columns
    ~ ifelse(. %in% c(0, 1), ., NA)  # keep 0 or 1, else NA
  )) %>%
  mutate(across(
    .cols = where(is.numeric),            
    .fns = ~ ifelse(is.na(.), mean(., na.rm = TRUE), .)))
head(df_full)


# convert data into matrix 
## Convert the data into matrix ##

df_matrix <-as.matrix(df_full)

pca_matrix <- princomp(df_matrix) 
summary(pca_matrix)
screeplot(pca_matrix)

## To get the first principal component in a variable ##
load <- loadings(pca_matrix)[,1] 
print(load)

# Look at all loadings:
all_loadings <- loadings(pca_matrix)
print(all_loadings[,1:3])

pr.cp <- df_matrix %*% load  ## Matrix multiplication of the input data with the loading for the 1st PC gives us the 1st PC in matrix form. 
HHwealth <- as.numeric(pr.cp) ## Gives us the 1st PC in numeric form in pr.
summary(HHwealth)

# Append wealth to district and community 
head(method1)
wealth_loc = district_community %>%
  mutate(wealth = HHwealth) %>%
  group_by(community) %>%
  summarize(across(wealth, ~ mean(.x, na.rm = TRUE))) %>%
  drop_na(community) %>%
  left_join(method1, by = "community") %>%
  mutate(wealth = wealth - min(wealth))
head(wealth_loc)

# Test wealth and rao relationship 
cor.test(wealth_loc$rao, wealth_loc$wealth, method = "spearman")
pc_peru = round(cor(wealth_loc$rao, wealth_loc$wealth, method = "spearman"), digits =2 )
print(pc_peru)

peru_wealth = ggplot(data = wealth_loc, aes(x = wealth/max(wealth), y = rao/max(rao) )) + 
  geom_point(cex = 2, alpha = .60) +
  ylab("Multipathogen index") +
  theme_minimal() +
  geom_smooth( col = "darkgoldenrod3", span = 1, lwd = 2) +
  xlab("Community wealth score") + 
  annotate("text", x = .92, y = max(wealth_loc$rao, na.rm = TRUE), 
           label = paste("ρ =", pc_peru), hjust = 1, size = 6.5) +
  theme(axis.text = element_text(size = 12, color = "black"),
        axis.title = element_text(size = 12, color = "black"),
        axis.line = element_blank(),
        axis.ticks = element_line(color = "black"),
        plot.title = element_text(colour = "black", size = 8, face = "bold"),
        plot.title.position = "plot",
        plot.subtitle = element_text(colour = "black", size = 12.5),
        # legend.position = "right",
        legend.key.width = unit(0.5, "cm"),
        legend.text = element_text(size = 12, color = "black"),
        legend.title = element_text(size = 12, color = "black"),
        strip.text = element_text(colour = "black", size = 10, hjust = 0),
        strip.background = element_rect(colour="white", fill="white"),
        panel.border = element_rect(colour = "white", fill=NA)) +
  coord_cartesian(ylim = c(-0, 1)) +
  scale_y_continuous( breaks = c(0, .2, .4, .6, .8,1 )) +
  scale_x_continuous(
    limits = c(0, 1),breaks = c(0, .2, .4, .6, .8,1 ))  +
  ggtitle("") +
  theme(
    axis.text.x = element_text(size =14),
    axis.text.y = element_text(size = 14),
    axis.title.y = element_text(size = 18),
    axis.title.x = element_text(size = 18) ) 

peru_wealth
# 800 x 600

#title <- ggdraw() + 
#  draw_label("B", fontface = 'bold', size = 16, x = 0.02, hjust = 0)

#peru_1b_real <- plot_grid(
#  title,
#  peru_wealth,
#  ncol = 1,
#  rel_heights = c(0.05, 1))
#peru_1b_real 



##########################################################
# anotha figure 

varlist_peru = c("ss.blender" , "ss.dresser", "ss.window", "ss.cell", "ss.floortype", "ss.cook", "ss.latrine", "ss.handwash", 
                 "ss.water", "ss.soap", "ss.floor.f", "ss.cook.f", "ss.hohjob.f",
                 "ss.latrine.f", "td.drinksource.f", "td.childfeces", "td.defecate.f")

df= readr::read_csv(file = here("projects/6-multipathogen-burden/data/peru", "loretodata_swabs.csv")) %>%
  mutate(Sample = as.numeric(dbs.filtercode)) %>%
  dplyr::select(all_of(varlist_peru), district, community) 
head(df)

####################################
# Check for variables with little variation 
check_dominant_vars <- function(df, threshold = 0.8) {
  
  results <- data.frame(
    variable = character(),
    dominant_value = character(),
    prop = numeric() )
  
  for (v in names(df)) {
    tab <- table(df[[v]], useNA = "ifany")
    if (length(tab) > 0) {
      prop <- max(prop.table(tab, margin = NULL))
      if (prop >= threshold) {
        dom_val <- names(tab)[which.max(tab)]
        results <- rbind(
          results,
          data.frame(variable = v, dominant_value = dom_val, prop = round(prop, 3))
        )
      }
    }
  }
  results
}

dominant_vars <- check_dominant_vars(df, threshold = 0.8)
dominant_vars
# Not removing any variables since there were only 2 above 80% similarity 

####################################
# Check for lots of missingness 
check_na_props <- function(df) {
  na_perc <- sapply(df, function(x) mean(is.na(x)))
  data.frame(
    variable = names(na_perc),
    na_prop = round(na_perc, 3)
  )
}

# Run it
na_summary <- check_na_props(df)
na_summary
# remove ss.water and ss.soap

#df = df %>% dplyr::select(-ss.water, -ss.soap) %>%
#  dplyr::select(-ss.hohjob.f) %>% # not directly related to WASH
##  dplyr::select(-td.childfeces) %>% # UNCLEAR HOW THESE WERE CODED
##  dplyr::select(-ss.latrine) %>% # UNCLEAR HOW THESE WERE CODED
#  dplyr::select(-ss.cook) %>%
#  dplyr::select(-ss.floortype)
#head(df)

# Turn categorical variables into numerical variables (having the asset = 1)
table(df$ss.floor.f)

table(df$ss.cook.f)
table(df$ss.latrine.f)
table(df$td.drinksource.f)
table(df$td.childfeces)
table(df$td.defecate.f)
table(df$ss.cook)
table(df$ss.floortype)


df = df %>%
  mutate(floor_recode = ifelse(ss.floor.f == "dirt/sand", 0,
                               ifelse(ss.floor.f == "wood", 1, 
                                      ifelse(ss.floor.f == "cement/brick", 1, NA)))) %>%
  mutate(cook_recode = ifelse(ss.cook.f == "wood", 0,
                              ifelse(ss.cook.f == "natural gas", 0,
                                     ifelse(ss.cook.f == "liquid gas", 0, 
                                            ifelse(ss.cook.f == "electricity", 1, NA))))) %>%
  mutate(latrine_recode = ifelse(ss.latrine.f == "no facilities/bush/field/surface water", 0,
                                 ifelse(ss.latrine.f == "pit latrine without slab/open pit" |
                                          ss.latrine.f == "pit latrine with slab", 0,
                                        ifelse(ss.latrine.f == "ventilation improved pit latrine", 1,
                                               ifelse(ss.latrine.f == "flush/pour to septic tank" |
                                                        ss.latrine.f == "flush/pour to open drains" | 
                                                        ss.latrine.f == "flush/pour to unkown place"|
                                                        ss.latrine.f == "flush/pour to pit latrine", 1, NA))))) %>%
  mutate(drink_recode = ifelse(td.drinksource.f == "surface water", 0,
                               ifelse(td.drinksource.f == "unprotected dug well" |
                                        td.drinksource.f == "unprotected spring", 0,
                                      ifelse(td.drinksource.f == "protected well" |
                                               td.drinksource.f == "protected spring", 1, 
                                             ifelse(td.drinksource.f == "public tap/stand pipe"|
                                                      td.drinksource.f == "piped to compound/plot", 1, NA))))) %>%
  mutate(defecate_recode = ifelse(td.defecate.f == "no structure/outside", 0,
                                  ifelse(td.defecate.f == "shared or public latrine", 0,
                                         ifelse(td.defecate.f == "private latrine", 1, NA )))) %>%
  mutate(improved_sanitation = ifelse(defecate_recode== 1 & latrine_recode == 1, 1, 0)) %>%
  dplyr::select(-ss.floor.f,  -ss.cook.f, -ss.latrine.f, -td.drinksource.f, -td.defecate.f ) %>%
  group_by(community) %>%
  mutate(mean_improved_floor = mean(floor_recode, na.rm = TRUE), 
         mean_improved_latrine = mean(latrine_recode, na.rm = TRUE),
         mean_improved_water = mean(drink_recode, na.rm = TRUE),
         mean_improved_defecation = mean(defecate_recode, na.rm = TRUE), 
         mean_improved_sanitation = mean(improved_sanitation, na.rm = TRUE))

#### JMP defintions, 11/9
df = df %>%
  mutate(
    # Floor (DHS-style: finished = improved; not a JMP indicator)
    floor_recode = case_when(
      ss.floor.f == c("dirt/sand")             ~ 0,
      ss.floor.f %in% c("cement/brick",  "wood") ~ 1 ),
    
    # Cooking fuel (WHO clean fuels; not a JMP indicator)
    cook_recode = case_when(
      ss.cook.f == "wood"                                          ~ 0,
      ss.cook.f %in% c("natural gas", "liquid gas", "electricity") ~ 1 ),
    
    # Sanitation facility type (JMP improved vs. unimproved)
    latrine_recode = case_when(
      ss.latrine.f %in% c("flush/pour to septic tank",
                          "flush/pour to pit latrine",
                          "flush/pour to unkown place",
                          "ventilation improved pit latrine",
                          "pit latrine with slab",
                          "composting toilet")                     ~ 1,
      ss.latrine.f %in% c("flush/pour to open drains",
                          "pit latrine without slab/open pit",
                          "no facilities/bush/field/surface water") ~ 0
    ),
    
    # Drinking water source (JMP improved vs. unimproved; unchanged)
    drink_recode = case_when(
      td.drinksource.f %in% c("protected well", "protected spring",
                              "public tap/stand pipe",
                              "piped to compound/plot")   ~ 1,
      td.drinksource.f %in% c("surface water", "unprotected dug well",
                              "unprotected spring")       ~ 0
    ),
    
    # Private (not shared) facility
    defecate_recode = case_when(
      td.defecate.f == "private latrine"                               ~ 1,
      td.defecate.f %in% c("no structure/outside",
                           "shared or public latrine")                 ~ 0
    ),
    
    # JMP "basic sanitation" = improved facility not shared with other households
    improved_sanitation = case_when(
      latrine_recode == 1 & defecate_recode == 1 ~ 1,
      latrine_recode == 0 | defecate_recode == 0 ~ 0
    )
  ) %>%
  dplyr::select(-ss.floor.f, -ss.cook.f, -ss.latrine.f, -td.drinksource.f, -td.defecate.f) %>%
  group_by(community) %>%
  mutate(mean_improved_floor      = mean(floor_recode, na.rm = TRUE),
         mean_improved_latrine    = mean(latrine_recode, na.rm = TRUE),
         mean_improved_water      = mean(drink_recode, na.rm = TRUE),
         mean_improved_defecation = mean(defecate_recode, na.rm = TRUE),
         mean_improved_sanitation = mean(improved_sanitation, na.rm = TRUE))


improved_status = df %>%
  ungroup() %>% 
  dplyr::select(community, mean_improved_floor,mean_improved_water,  mean_improved_latrine, mean_improved_defecation,  mean_improved_sanitation) %>%
  distinct(community, mean_improved_floor, mean_improved_water, mean_improved_latrine, mean_improved_defecation,  mean_improved_sanitation)
head(improved_status)


wealth_loc = district_community %>%
  mutate(wealth = HHwealth) %>%
  group_by(community) %>%
  summarize(across(wealth, ~ mean(.x, na.rm = TRUE))) %>%
  drop_na(community) %>%
  left_join(method1, by = "community") %>%
  mutate(wealth = wealth - min(wealth))
head(wealth_loc)

rao_top50 = wealth_loc %>%
  arrange(-rao)
head(rao_top50)

# take low multipathogen burden
com_top50 = print(rao_top50$community[12:21])
improved_status_top50 = improved_status %>%
  filter(community %in% com_top50)

# Take mean overall 
mean(improved_status_top50$mean_improved_floor)
mean(improved_status_top50$mean_improved_water)
mean(improved_status_top50$mean_improved_latrine)
mean(improved_status_top50$mean_improved_defecation)
mean(improved_status_top50$mean_improved_sanitation)

improved_tophalf = improved_status_top50 %>%
  mutate("Improved flooring" = mean_improved_floor, 
         "Improved water" = mean_improved_water, 
         "Improved sanitation" = mean_improved_latrine, 
         "Private toilet" = mean_improved_defecation )%>%
  dplyr::select(-mean_improved_floor, -mean_improved_water, - mean_improved_latrine, -mean_improved_defecation,
                -mean_improved_sanitation) %>%
  pivot_longer(cols = c("Improved water","Improved flooring", "Improved sanitation","Private toilet"),
               # pivot_longer(cols = c(Flooring, Water, Latrine, Defecation),
               names_to  = "Condition",
               values_to = "Value") %>%
  mutate(Setting = "Low")
head(improved_tophalf)


unimproved_status_top50 = improved_status %>%
  filter(!community %in% com_top50)
head(unimproved_status_top50)

mean(unimproved_status_top50$mean_improved_floor)
mean(unimproved_status_top50$mean_improved_water)
mean(unimproved_status_top50$mean_improved_latrine)
mean(unimproved_status_top50$mean_improved_defecation)
mean(unimproved_status_top50$mean_improved_sanitation)


unimproved_bottomhalf = unimproved_status_top50  %>%
  mutate("Improved flooring" = mean_improved_floor, 
         "Improved water" = mean_improved_water, 
         "Improved sanitation" = mean_improved_latrine, 
         "Private toilet" = mean_improved_defecation)%>%
  dplyr::select(-mean_improved_floor, -mean_improved_water, - mean_improved_latrine, -mean_improved_defecation, 
                -mean_improved_sanitation) %>%
  pivot_longer(cols = c("Improved flooring","Improved water", "Improved sanitation","Private toilet"),
               names_to  = "Condition",
               values_to = "Value") %>%
  mutate(Setting = "High")
head(unimproved_bottomhalf )

head(improved_tophalf)

# plot bar chart 

#wash_conditions = c("Water", "Water", "Flooring", "Flooring", "Latrine", "Latrine", "Defecation", "Defecation")
#mean_value = c(.61, .66, .01, .002, .05, .13, .36, .50 )
#setting = c("High multipathogen burden", "Low multipathogen burden", "High multipathogen burden", "Low multipathogen burden", "High multipathogen burden", "Low multipathogen burden", "High multipathogen burden", "Low multipathogen burden")

#compare_con = data.frame(wash_conditions, mean_value, setting)
#ggplot(data = compare_con, aes( x = wash_conditions, y = mean_value, fill = setting)) +
#  geom_col(position = "dodge") + theme_bw() +
#  xlab("Wash condition") +
#  ylab("Mean percent of communities with improved WASH conditions") +
#  scale_fill_manual(values = c( "orange", "paleturquoise3")) +
#  theme(legend.position = "bottom")


# plot 

fig1c = rbind(improved_tophalf, unimproved_bottomhalf) %>%
  filter(!Condition %in% c("Defecation", "Latrine"))  %>%
  group_by(Setting, Condition) %>% #%>% %>%
  mutate(median = median(Value)) %>%
  distinct(Setting, Condition, median)
# summarise(
#   q25 = quantile(Value, 0.25, na.rm = TRUE),
##   q75 = quantile(Value, 0.75, na.rm = TRUE)
# ) %>%
#  distinct(Setting, Condition, q25, q75)
# mutate(median = median(Value))

quantiles = rbind(improved_tophalf, unimproved_bottomhalf) %>%
  filter(!Condition %in% c("Defecation", "Latrine"))  %>%
  group_by(Setting, Condition) %>% #%>% %>%
  summarise(
    q25 = quantile(Value, 0.25, na.rm = TRUE),
    q75 = quantile(Value, 0.75, na.rm = TRUE)
  ) %>%
  distinct(Setting, Condition, q25, q75)
# mutate(median = median(Value))

head(fig1c)

fig1c = rbind(improved_tophalf, unimproved_bottomhalf)  %>%
  mutate(Condition = factor(Condition, levels = c("Improved flooring", "Private toilet", "Improved sanitation", "Improved water"))) %>%
  distinct(Setting, Condition, Value, community)

wash_condition = ggplot(data = fig1c, aes( x = Condition, y = Value*100, fill = factor(Setting, levels = c("High", "Low")))) +
  geom_boxplot(position = "dodge") +  theme_minimal() +
  geom_point(
    aes(group = Setting),
    position = position_dodge(width = 0.75),
    color = "black",
    size = 2, alpha = .4) +
  labs(x = NULL) +
  ylab("Community access (%)") +
  scale_fill_manual(name = "Multipathogen index", values = c("orange", "paleturquoise3")) +
  scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) +
  theme(legend.position = "bottom") +
  theme(axis.text = element_text(size = 11, color = "black"),
        axis.title = element_text(size = 13, color = "black"),
        axis.line = element_blank(),
        axis.ticks = element_line(color = "black"),
        plot.title = element_text(colour = "black", size = 13.5, face = "bold"),
        plot.title.position = "plot",
        plot.subtitle = element_text(colour = "black", size = 12.5), 
        legend.text = element_text(size = 18, color = "black"),
        legend.title = element_text(size = 18, color = "black")) +
  geom_point(aes(x = Condition, y = Value)) +
  ggtitle("") +
  theme(
    axis.text.x = element_text(size =14),
    axis.text.y = element_text(size = 14),
    axis.title.y = element_text(size = 18),
    axis.title.x = element_text(size = 18) ) 

wash_condition

title <- ggdraw() + 
  draw_label("C", fontface = 'bold', size = 16, x = 0.02, hjust = 0)

peru_1b_wash<- plot_grid(
 # title,
  wash_condition,
  ncol = 1,
  rel_heights = c(0.05, 1))
peru_1b_wash







# finish plot 1 

#fig1_bc = plot_grid(peru_1b_real, peru_1c_real, ncol = 1)

#figure1_voila = plot_grid(peru_plot_1a_done , fig1_bc, rel_widths = c(.4, .45))
#figure1_voila


##########################################################################
# Distance to healthcare 
library(malariaAtlas)
library(terra)

# Find the exact dataset IDs for the friction surfaces
rl <- listRaster()
rl[grepl("friction", rl$dataset_id, ignore.case = TRUE), c("dataset_id", "title")]

# Study box: lon -77.7 to -74.5, lat -7.2 to -3.6
ext <- matrix(c(-77.7, -7.2, -74.5, -3.6), nrow = 2,
              dimnames = list(c("x", "y"), c("min", "max")))

motor <- getRaster(dataset_id = "Explorer__2020_motorized_friction_surface",
                   extent = ext)
walk  <- getRaster(dataset_id = "Explorer__2020_walking_only_friction_surface",
                   extent = ext)

writeRaster(motor, "friction_motorized_alto_amazonas.tif", overwrite = TRUE)
writeRaster(walk,  "friction_walking_alto_amazonas.tif",  overwrite = TRUE)

peru_facility = readr::read_csv(file = here("projects/13-multipathogen-peru/data", "nearest_facility_2020.csv")) 
head(peru_facility)

head(rao_gps)
print(unique(rao_gps$mean_long))
print(unique(peru_facility$lon))


facility_dat = peru_facility %>%
  mutate(community = lat_long_id$community) %>%
  left_join(rao_gps, by = c("community")) %>%
  drop_na()

##########################################################################
# Is community-level `rao` associated with healthcare access?
# Input: facility_dat (individual x antigen rows, access metrics joined by community).
# rao is not antigen-specific, so the data are collapsed to one value per community.

access_vars <- c(
  "any_km", "public_km", "physician_km", "n_facilities_within_5km",
  "any_motor_min", "public_motor_min", "physician_motor_min",
  "any_walk_min",  "public_walk_min",  "physician_walk_min")

# ---- 0. Sanity checks --------------------------------------------------------
# Access metrics and rao-per-person should not vary across antigen rows; both should return 0 rows.
facility_dat %>%
  group_by(community) %>%
  summarise(across(all_of(access_vars), n_distinct)) %>%
  filter(if_any(all_of(access_vars), ~ .x > 1))

facility_dat %>%
  group_by(community, Sample) %>%
  summarise(n_rao = n_distinct(rao), .groups = "drop") %>%
  filter(n_rao > 1)

# Drop metrics identical to another (e.g. public == any in this area)
comm_access <- distinct(facility_dat, community, .keep_all = TRUE)[c("community", access_vars)]
dup <- access_vars[duplicated(as.list(comm_access[access_vars]))]
if (length(dup)) message("Dropping duplicate metrics: ", paste(dup, collapse = ", "))
access_vars <- setdiff(access_vars, dup)

# ---- 1. One row per community ------------------------------------------------
# Collapse to one row per person first so people aren't counted once per antigen.
people <- facility_dat %>%
  filter(!is.na(rao)) %>%
  distinct(community, Sample, .keep_all = TRUE)

comm <- people %>%
  group_by(community) %>%
  summarise(
    n_people = n(),
    rao      = mean(rao),
    across(all_of(access_vars), first),
    .groups  = "drop") %>%
  filter(!if_all(all_of(access_vars), is.na))   # drops the community with no GPS
head(comm)

# ---- 2. Spearman correlations: rao vs each access metric ---------------------
cors <- comm %>%
  pivot_longer(all_of(access_vars), names_to = "metric", values_to = "value") %>%
  group_by(metric) %>%
  summarise(
    n_comm = sum(complete.cases(rao, value)),
    rho    = cor(rao, value, method = "spearman", use = "complete.obs"),
    p      = suppressWarnings(cor.test(rao, value, method = "spearman", exact = FALSE)$p.value),
    .groups = "drop"
  ) %>%
  mutate(p_fdr = p.adjust(p, method = "BH")) %>%
  arrange(p)

print(cors)

# Correlation plot (* = raw p < 0.05, ** = FDR < 0.05)
ggplot(cors, aes(rho, fct_reorder(metric, rho))) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_point(size = 3) +
  geom_text(aes(label = case_when(p_fdr < 0.05 ~ "**", p < 0.05 ~ "*", TRUE ~ "")),
            nudge_y = 0.25) +
  xlim(-1, 1) +
  labs(x = "Spearman rho with rao", y = NULL,
       title = "Community rao vs healthcare access",
       subtitle = paste0("n = ", max(cors$n_comm), " communities; * p < 0.05, ** FDR < 0.05")) +
  theme_minimal()

# Scatterplots (log x-axis: travel times are skewed)
comm %>%
  ungroup() %>%
  dplyr::select(any_km, physician_walk_min, physician_km, community, rao, any_km ) %>%
  pivot_longer(any_km:physician_km, names_to = "metric", values_to = "value") %>%
  mutate(metric = replace(metric, metric == "any_km", "Any healthcare post (km)")) %>%
  mutate(metric = replace(metric, metric == "physician_km", "Physician-based facility (km)")) %>%
  mutate(metric = replace(metric, metric == "physician_walk_min", "Physician-based facility (min)")) %>%
  ggplot(aes(value + 1, rao/max(rao))) +
  geom_point(cex = 2)+
  geom_smooth(aes(x = value + 1, y = rao/max(rao)),
              method = "glm", formula = y ~ x,
              method.args = list(family = gaussian(link = "log")),
              se = TRUE, color = "#F4A862") +
 # geom_point(aes(size = n_people), alpha = 0.6) +
 # geom_smooth(method = "", se = FALSE, linewidth = 0.5) +
  scale_x_log10() +
  facet_wrap(~ metric, scales = "free_x") +
  labs(x = "Access metric (m)", y = "Multipathogen index", size = "People") +
  theme_bw(base_size = 9) +
  theme(axis.text = element_text(size = 11, color = "black"),
        axis.title = element_text(size = 13, color = "black"),
        axis.line = element_blank(),
        axis.ticks = element_line(color = "black"),
        plot.title = element_text(colour = "black", size = 13.5, face = "bold"),
        plot.title.position = "plot",
        strip.text = element_text(size = 18),
        plot.subtitle = element_text(colour = "black", size = 12.5), 
        legend.text = element_text(size = 18, color = "black"),
        legend.title = element_text(size = 18, color = "black")) +
  ggtitle("") +
  theme(
    axis.text.x = element_text(size =14),
    axis.text.y = element_text(size = 14),
    axis.title.y = element_text(size = 18),
    axis.title.x = element_text(size = 18) ) 

# Add correlation
plot_long <- comm %>%
  ungroup() %>%
  dplyr::select(community, rao, any_km, physician_km, physician_walk_min) %>%
  pivot_longer(c(any_km, physician_km, physician_walk_min),
               names_to = "metric", values_to = "value")  %>%
  mutate(metric = replace(metric, metric == "any_km", "Any healthcare post (km)")) %>%
  mutate(metric = replace(metric, metric == "physician_km", "Physician-based facility (km)")) %>%
  mutate(metric = replace(metric, metric == "physician_walk_min", "Physician-based facility (min)")) 
head(plot_long)

lab_df <- plot_long %>%
  group_by(metric) %>%
  summarise(
    n   = sum(complete.cases(rao, value)),
    rho = cor(rao, value, method = "spearman", use = "complete.obs"),
    p   = suppressWarnings(
      cor.test(rao, value, method = "spearman", exact = FALSE)$p.value),
    x   = max(value + 1, na.rm = TRUE),
    .groups = "drop") %>%
  mutate(label = sprintf("\u03c1 = %.2f\np = %.3f", rho, p))


ggplot(plot_long, aes(value + 1, rao/max(rao))) +
  geom_point(cex = 2, color = "gray43", alpha = .8) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = gaussian(link = "log")),
              se = TRUE, color = "#F4A862") +
  geom_text(data = lab_df,
            aes(x = x, y = Inf, label = label),
            hjust = 1, vjust = 1.3, size = 4.5,
            inherit.aes = FALSE) +
  scale_x_log10() +
  facet_wrap(~ metric, scales = "free_x", ncol =1 ) +
  labs(x = "Access metric", y = "Multipathogen index") +
  theme_bw(base_size = 9) +
  theme(axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 18, color = "black"),
        strip.text = element_text(size = 18),
        strip.background = element_rect(fill = "white", color = NA))
# 1500 x 500

dist = ggplot(plot_long %>% filter(metric != "Physician-based facility (min)") %>%
              filter(metric != "Any healthcare post (km)"), aes(value + 1, rao/max(rao))) +
  geom_point(cex = 2, color = "gray43", alpha = .8) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = gaussian(link = "log")),
              se = TRUE, color = "#F4A862") +
  geom_text(data = lab_df  %>% filter(metric != "Any healthcare post (km)" & metric != "Physician-based facility (min)"),
            aes(x = x, y = Inf, label = label),
            hjust = 1, vjust = 1.3, size = 4.5,
            inherit.aes = FALSE) +
  scale_x_log10() +
  facet_wrap(~ metric, scales = "free_x", ncol =1 ) +
  labs(x = "Distance (km)", y = "Multipathogen index") +
  theme_bw(base_size = 9) +
  theme(axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 18, color = "black"),
        strip.text = element_text(size = 18),
        strip.background = element_rect(fill = "white", color = NA))
dist



title_a <- ggdraw() + 
  draw_label("A", fontface = 'bold', size = 16, x = 0.02, hjust = 0)

dist_plot <- plot_grid(
  title_a,
  dist,
  ncol = 1,
  rel_heights = c(0.05, 1))
dist_plot


plot_grid(dist_plot, peru_1b_wash, ncol = 1 )






####


### friction surface model 
fs = ggplot(plot_long %>% filter(metric == "Physician-based facility (min)"), aes(value + 1, rao/max(rao))) +
  geom_point(cex = 2, color = "gray43", alpha = .8) +
  geom_smooth(method = "glm", formula = y ~ x,
              method.args = list(family = gaussian(link = "log")),
              se = TRUE, color = "#F4A862") +
  geom_text(data = lab_df  %>% filter(metric == "Physician-based facility (min)"),
            aes(x = x, y = Inf, label = label),
            hjust = 1, vjust = 1.3, size = 4.5,
            inherit.aes = FALSE) +
  scale_x_log10() +
  facet_wrap(~ metric, scales = "free_x", ncol =1 ) +
  labs(x = "Travel time (min)", y = "Multipathogen index") +
  theme_bw(base_size = 9) +
  theme(axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 18, color = "black"),
        strip.text = element_text(size = 18),
        strip.background = element_rect(fill = "white", color = NA))
fs


# just try to map 
fac <- read_csv(here("projects/13-multipathogen-peru/data",
                     "renipress_2020_alto_amazonas.csv")) %>%
  mutate(type = if_else(is_physician == 1, "Physician-based (I-2+)", "Health post (I-1)")) %>%
  st_as_sf(coords = c("lon","lat"), crs = 4326)


# ---- Facilities layer ------------------------------------------------------
fac <- readr::read_csv(
  here("projects/13-multipathogen-peru/data", "renipress_2020_alto_amazonas.csv"),
  show_col_types = FALSE) %>%
  filter(category != "0") %>%                      # 2 rows with no valid category
  mutate(fac_type = if_else(is_physician == 1,
                            "Physician-based (I-2+)",
                            "Health post (I-1)")) %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(st_crs(aa_districts)) %>%
  st_filter(aa_districts)                          # keep only your study districts

nrow(fac)   # sanity check before plotting
head(fac)
# ---- Map -------------------------------------------------------------------
healthcare <- ggplot() +
  annotate(geom = "raster", x = hill.df8$lon, y = hill.df8$lat, alpha = .9,
           fill = scales::colour_ramp(c("seagreen", "transparent"))(hill.df8$hill)) +
  geom_sf(data = river_lines, color = "deepskyblue4", size = 0.2, alpha = .9) + 
  geom_sf(data = rao_sf_proj, aes(color = rao/max(rao)), color = "black", size = 6,  shape = 2, 
          fill = "transparent") +
  geom_sf(data=aa_districts, alpha=0.5, fill="white", color = "black", size = .5) +
  geom_sf(data = fac %>% filter(fac_type == "Physician-based (I-2+)"), aes(shape = fac_type, fill = fac_type),
          color = "black", size = 3.8, stroke = 0.4, alpha = .8) +
 # geom_sf(data = rao_sf_proj, aes(color = rao / max(rao)), shape = 17, size = 4) +
  scale_shape_manual(values = c("Health post (I-1)" = 21,
                                "Physician-based (I-2+)" = 22), name = NULL) +
  scale_fill_manual(values = c("Health post (I-1)" = "burlywood2",
                               "Physician-based (I-2+)" = "#1F4E5F"), name = NULL) +
  scale_shape_manual(values = c("Health post (I-1)" = 21,
                                "Physician-based (I-2+)" = 22),
                     labels = c("Health post (I-1)" = "Health post (I-1)",
                                "Physician-based (I-2+)" = "Physician-based facility"),
                     name = NULL) +
  scale_fill_manual(values = c("Health post (I-1)" = "white",
                               "Physician-based (I-2+)" = "#1F4E5F"),
                    labels = c("Health post (I-1)" = "Health post (I-1)",
                               "Physician-based (I-2+)" = "Physician-based facility"),
                    name = NULL) +
  #scale_color_gradientn(colors = c("gold1", "brown4"),
    #                    name = "Multipathogen burden (Rao)  ",
       #                 limits = c(0, 1), breaks = c(0, .2, .4, .6, .8, 1)) +
  coord_sf(xlim = c(bbox["xmin"], bbox["xmax"]),
           ylim = c(bbox["ymin"], bbox["ymax"]), expand = FALSE) +
 # ggtitle("Alto Amazonas, Peru") +
  annotation_scale(location = "tr", width_hint = 0.25, unit_category = "metric",
                   text_cex = 0.8, pad_x = unit(0.5, "cm"), pad_y = unit(0.5, "cm")) +
  theme_void() +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 17),
        legend.title = element_text(size = 16),
        plot.title = element_text(size = 26)) +
  guides(shape = guide_legend(override.aes = list(size = 3.5)))
healthcare

left = plot_grid(dist, peru_1b_wash, labels = c("A", "C"), ncol = 1, label_size = 20)
full = plot_grid(left, healthcare, labels = c("", "B"), label_size = 20, 
                 rel_widths = c(.5, .5))
full


plot_grid(dist, healthcare, labels = c("A", "B"), label_size = 20)
# 1100, 800

names(aa_districts)

final_plot_1a +
  geom_sf_text(data = aa_districts, aes(label = distrito),
               size = 3.5, fontface = "italic", color = "grey20")

# spatial autocoreelatino 
library(spdep)
gps <- rao_gps %>%
  group_by(community) %>%
  summarise(mean_long = first(mean_long),
            mean_lat  = first(mean_lat), .groups = "drop")

comm_sf <- comm %>%
  left_join(gps, by = "community") %>%
  filter(!is.na(mean_long)) %>%
  st_as_sf(coords = c("mean_long", "mean_lat"), crs = 4326) %>%
  st_transform(5387)

nrow(comm_sf)                              # expect 21
sum(duplicated(st_coordinates(comm_sf)))   # expect 0

coords <- st_coordinates(comm_sf)
lw <- nb2listw(knn2nb(knearneigh(coords, k = 4)), style = "W")
moran.mc(comm_sf$rao, lw, nsim = 9999)
