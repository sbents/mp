########################################################
#_______________________________________________________
# @Organization --  UCSF 
# @Project -- Cambodia multipathogen burden
# @Author -- Samantha Bents, sjbents@stanford.edu, November 30, 2024 
# @Description -- Assess integrated intervention using rao diversity 
#_______________________________________________________
########################################################
library(here)
source(here("0-config.R"))
source(here("0-functions.R"))


#######################################################
# Load disease data. 
cambodia_serology_public = readr::read_csv(file = here("projects/6-multipathogen-burden/data/cambodia", "cambodia_serology_public.csv"))
#ttmb     : Tetanous toxoid
#bm14     : Lymphatic filariasis bm14
#bm33     : Lymphatic filariasis bm33
#wb123    : Lymphatic filariasis wb123
#nie      : Strongyloides stercoralis NIE
#sag2a    : Toxoplasma gondii SAG2A
#t24      : Taenia solium T24
#pfmsp19  : Plasmodium falciparum MSP-1(19)
#pvmsp19  : Plasmodium vivax MSP-1(19)
# Load location data 
gps_cambodia =   readr::read_csv(file = here("projects/6-multipathogen-burden/data/cambodia", "cambodia_ea_dhs.csv")) 

load(file = here("projects/6-multipathogen-burden/data/cambodia/cambodia_serology.Rdata"))
gps_dat = cambodia_serology %>%
  dplyr::select(dhsclust, psuid) %>% distinct()

#######################################################
# Transform into seropositive vs seronegative using: https://journals.plos.org/plosntds/article?id=10.1371/journal.pntd.0004699#pntd-0004699-t001
# https://journals.asm.org/doi/10.1128/cvi.00052-16#T1 for tetanus
cambodia_seropositivity = cambodia_serology_public %>%
  mutate(tetanus_unprotected = ifelse(ttmb >= 100, 0,1 )) %>% # indicates were vaccinated I think 
  mutate(lymph14 = ifelse(bm14 >= 65, 1, 0 )) %>%
  mutate(lymph123 = ifelse(wb123 >= 115, 1, 0 )) %>%
  mutate(lymph33 = ifelse(bm33 >= 966, 1, 0 )) %>%
  mutate(strong = ifelse(nie  >= 792, 1, 0 )) %>%
  mutate(toxo = ifelse(sag2a  >= 159, 1, 0 )) %>%
  mutate(cyst = ifelse(t24  >= 486, 1, 0 )) %>%
  mutate(malaria_f = ifelse(pfmsp19  >= 343, 1, 0 )) %>%
  mutate(malaria_v = ifelse(pvmsp19  >= 196, 1, 0 )) %>%
  dplyr::select(region, psuid, age, tetanus_unprotected, lymph14, lymph123, 
                lymph33, strong, toxo, cyst, malaria_f, malaria_v) %>%
  mutate(malaria_any = ifelse(malaria_f == 1 | malaria_v == 1, 1, 0)) %>%
  mutate(lymph_any = ifelse(lymph14 == 1 | lymph123 == 1| lymph33 == 1, 1, 0)) %>%
  mutate(psuid = psuid + 1)

head(cambodia_seropositivity)
round(colSums(cambodia_seropositivity[4:14])/length(cambodia_seropositivity), digits = 2) 
psuid_n = length(unique(cambodia_seropositivity$psuid))

#######################################################
# Method 1: Population-level denominator and assess each STH independently. 
#exlcude = c("lymph14", "lymph123", "lymph33", "malaria_f", "malaria_v",  "cyst", "toxo")
exlcude = c("lymph14", "lymph123", "lymph33", "malaria_any", "tetanus_unprotected", "cyst", "toxo")

# discordant pathogens 
exlcude = c("lymph14", "lymph123", "lymph33", "malaria_any", "cyst", "toxo")

# Number of non-NA measurements assessed total by pathogen 
parasite_denom = cambodia_seropositivity  %>%
  pivot_longer(cols=c('tetanus_unprotected', 'lymph14', 'lymph123', 'lymph33', 'strong', 'toxo', 'cyst',
                      'malaria_f', 'malaria_v', 'malaria_any',  'lymph_any'),
               names_to='pathogen',
               values_to='presence') %>%
  group_by(pathogen) %>% # assess by overall prevalence in population
  summarise(non_na_count = sum(!is.na(presence))) %>%
  filter(!pathogen %in% exlcude)

# Number of parasite instances by block
parasite_numer = cambodia_seropositivity %>%
  pivot_longer(cols=c('tetanus_unprotected', 'lymph14', 'lymph123', 'lymph33', 'strong', 'toxo', 'cyst',
                      'malaria_f', 'malaria_v', 'malaria_any',  'lymph_any'),
               names_to='pathogen',
               values_to='presence') %>%
  group_by(psuid, pathogen) %>%
  summarize(across(presence, ~sum(.x, na.rm = TRUE)))  %>%
  filter(!pathogen %in% exlcude)

# Join together and calculate fraction prevalence and fraction if disease was distributed evenly amongst blocks. 
parasite_prevalence_block = left_join(parasite_denom, parasite_numer, by = c("pathogen")) %>%
  mutate(fraction = presence/non_na_count ) %>% # fraction = proportion of total pathogen prevalence accounted for by each block
  ungroup() %>%
  group_by(pathogen) %>%
  mutate(pop_presence = sum(presence), even_prevalence = (pop_presence/non_na_count)/psuid_n) %>%
  dplyr::select(-non_na_count)
head(parasite_prevalence_block)


#######################################################
# Calculate Rao diversity at each block. 
product_results = list()

for (i in 1:psuid_n) {
  
  print(i)
  # Subset the data for the current block
  block_subset <- parasite_prevalence_block %>%
    mutate(fraction_mirrored = fraction) %>%
    ungroup() %>%
    filter(psuid == i) %>%
    dplyr::select(fraction_mirrored, fraction)
  
  # Get unique combinations of pathogen prevalences 
  fractions <- block_subset$fraction
  unique_combinations <- t(combn(fractions, 2, simplify = TRUE))  # Get pairs (no duplicates)
  
  # Compute products for each pair
  products <- apply(unique_combinations, 1, prod)
  
  products_df <- data.frame(
   psuid = i, 
    fraction_mirrored = unique_combinations[, 1],
    fraction = unique_combinations[, 2],
    product = products
  )
  # Store the results in the list
  print(products_df)
  product_results[[i]] <- products_df
  
}


# Combine all results into a single data frame
product_results <- do.call(rbind, product_results)

# Sum by block
block_prevalence_final = product_results %>%
  group_by(psuid) %>%
  summarize(across(product, ~sum(.x)))
head(block_prevalence_final)

# Calculate expected rao diversity for a given block.
block_subset = parasite_prevalence_block %>% 
  mutate(even_prevalence_mirrored = even_prevalence) %>%
  ungroup() %>% filter(psuid == 1) %>%
  dplyr::select(even_prevalence_mirrored, even_prevalence)

even_prevalences = block_subset$even_prevalence
unique_combinations <- t(combn(even_prevalences, 2, simplify = TRUE))  # Get pairs (no duplicates)

# Compute products for each pair
products <- apply(unique_combinations, 1, prod)
null_rao = sum(products)

# Compare observed rao to expected rao and add gps data. 
method1 = block_prevalence_final %>%
  mutate(rao = product/null_rao) 
summary(method1$rao)  


#######################################################
#######################################################
# Method 3: Pathogens-specific denominator and assess each STH independently. 

# Number of non-NA measurements assessed total by pathogen 
parasite_denom = cambodia_seropositivity  %>%
  pivot_longer(cols=c('tetanus_unprotected', 'lymph14', 'lymph123', 'lymph33', 'strong', 'toxo', 'cyst',
                      'malaria_f', 'malaria_v', 'malaria_any',  'lymph_any'),
               names_to='pathogen',
               values_to='presence') %>%
  group_by(pathogen) %>% # assess by overall prevalence in population
  summarise(non_na_count = sum(presence, na.rm = TRUE))  %>%
  filter(!pathogen %in% exlcude)

# Number of total parasite instances by block
# Number of parasite instances by block
parasite_numer = cambodia_seropositivity %>%
  pivot_longer(cols=c('tetanus_unprotected', 'lymph14', 'lymph123', 'lymph33', 'strong', 'toxo', 'cyst',
                      'malaria_f', 'malaria_v', 'malaria_any',  'lymph_any'),
               names_to='pathogen',
               values_to='presence') %>%
  group_by(psuid, pathogen) %>%
  summarize(across(presence, ~sum(.x, na.rm = TRUE)))  %>%
  filter(!pathogen %in% exlcude)

# Join together and calculate fraction unvaccinated and fraction unvaccinated if disease was distributed evenly amongst blocks. 
parasite_prevalence_block = left_join(parasite_denom, parasite_numer, by = c("pathogen")) %>%
  mutate(fraction = presence/non_na_count ) %>% # fraction = proportion of total prevalence accounted for by each block
  ungroup() %>%
  group_by(pathogen) %>%
  mutate(pop_presence = sum(presence), even_prevalence = 1/psuid_n) %>%
  dplyr::select(-non_na_count) 

#######################################################
# Calculate Rao diversity at each block. 
product_results = list()

for (i in 1:psuid_n) {
  
  # Subset the data for the current block
  block_subset <- parasite_prevalence_block %>%
    mutate(fraction_mirrored = fraction) %>%
    ungroup() %>%
    filter(psuid == i) %>%
    dplyr::select(fraction_mirrored, fraction)
  
  # Get unique combinations of pathogen prevalences 
  fractions <- block_subset$fraction
  unique_combinations <- t(combn(fractions, 2, simplify = TRUE))  # Get pairs (no duplicates)
  
  # Compute products for each pair
  products <- apply(unique_combinations, 1, prod)
  
  products_df <- data.frame(
    psuid = i, 
    fraction_mirrored = unique_combinations[, 1],
    fraction = unique_combinations[, 2],
    product = products
  )
  
  # Store the results in the list
  product_results[[i]] <- products_df
}


# Combine all results into a single data frame
product_results <- do.call(rbind, product_results)

# Sum by block
block_prevalence_final = product_results %>%
  group_by(psuid) %>%
  summarize(across(product, ~sum(.x)))
head(block_prevalence_final)

# Calculate expected rao diversity for a given block.
block_subset = parasite_prevalence_block  %>% 
  mutate(even_prevalence_mirrored = even_prevalence) %>%
  ungroup() %>% filter(psuid == 1) %>%
  dplyr::select(even_prevalence_mirrored, even_prevalence)

even_prevalences = block_subset$even_prevalence
unique_combinations <- t(combn(even_prevalences, 2, simplify = TRUE))  # Get pairs (no duplicates)

# Compute products for each pair
products <- apply(unique_combinations, 1, prod)
null_rao = sum(products)

# Compare observed rao to expected rao and add gps data. 
method3 = block_prevalence_final %>%
  mutate(rao = product/null_rao) 
summary(method3$rao)


#######################################################
# Compare method efficiency. 
efficiency_list <- list()
methods = list(method1 = method1, method3 = method3)

for(i in seq_along(methods)){
  
  method_df = methods[[i]]
  
  compare_strategy = left_join(parasite_prevalence_block, method_df, by = "psuid")
  
  # Tetanus strategy 
  tetanus_motivated = compare_strategy %>% 
    filter(pathogen == "tetanus_unprotected") %>%
    arrange(-fraction) %>% # Arrange from highest prevalence block to lowest 
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  rao_tetanus_motivated = compare_strategy %>% 
    filter(pathogen == "tetanus_unprotected") %>%
    arrange(-rao) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  tetanus = ggplot(data = tetanus_motivated, aes(x = block_label/psuid_n, y = target)) +
    geom_point(aes(col = "Tetanus targeted"), cex = 2) +
    geom_point(data = rao_tetanus_motivated, aes(x = block_label/psuid_n, y = target, col = "Rao targeted"), cex = 2) + 
    theme_bw() +
    xlab("Percent clusters targeted") +
    ylab("Percent vaccinated") +
    scale_color_manual(values = c("Tetanus targeted" = "slategray2", "Rao targeted" = "slategray4")) +
    guides(color =guide_legend(title="Cluster prioritization strategy")) +
    geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
    ggtitle("Tetanus")+
    theme(legend.position = "bottom")
  
  # strong strategy
  strong_motivated = compare_strategy %>% 
    filter(pathogen == "strong") %>%
    arrange(-fraction) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  rao_strong_motivated = compare_strategy %>% 
    filter(pathogen == "strong") %>%
    arrange(-rao) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
 strong = ggplot(data = strong_motivated, aes(x = block_label/psuid_n, y = target)) +
    geom_point(aes(col = "Strongyloides targeted"), cex = 2) +
    geom_point(data = rao_strong_motivated, aes(x = block_label/psuid_n, y = target, col = "Rao targeted"), cex = 2) + 
    theme_bw() +
    xlab("Percent clusters targeted") +
    ylab("Percent disease targeted") +
    scale_color_manual(values = c("Strongyloides targeted" = "slategray2", "Rao targeted" = "slategray4")) +
    guides(color =guide_legend(title="Cluster prioritization strategy")) +
    geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
    ggtitle("Strongyloides")+
    theme(legend.position = "bottom")
  
  # LF
  lymph_motivated = compare_strategy %>% 
    filter(pathogen == "lymph_any") %>%
    arrange(-fraction) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  rao_lymph_motivated = compare_strategy %>% 
    filter(pathogen == "lymph_any") %>%
    arrange(-rao) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
 lymph = ggplot(data = lymph_motivated, aes(x = block_label/psuid_n, y = target)) +
    geom_point(aes(col = "LF targeted"), cex = 2) +
    geom_point(data = rao_lymph_motivated, aes(x = block_label/psuid_n, y = target, col = "Rao targeted"), cex = 2) + 
    theme_bw() +
    xlab("Percent blocks targeted") +
    ylab("Percent disease targeted") +
    scale_color_manual(values = c("LF targeted" = "slategray2", "Rao targeted" = "slategray4")) +
    guides(color =guide_legend(title="Block prioritization strategy")) +
    geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
    ggtitle("Lymphatic Filariasis")+
    theme(legend.position = "bottom")
  
  # malaria
  malaria_motivated = compare_strategy %>% 
    filter(pathogen == "malaria_any") %>%
    arrange(-fraction) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  rao_malaria_motivated = compare_strategy %>% 
    filter(pathogen == "malaria_any") %>%
    arrange(-rao) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  malaria = ggplot(data = malaria_motivated, aes(x = block_label/psuid_n, y = target)) +
    geom_point(aes(col = "Malaria targeted"), cex = 2) +
    geom_point(data = rao_malaria_motivated , aes(x = block_label/psuid_n, y = target, col = "Rao targeted"), cex = 2) + 
    theme_bw() +
    xlab("Percent clusters targeted") +
    ylab("Percent disease targeted") +
    scale_color_manual(values = c("Malaria targeted" = "slategray2", "Rao targeted" = "slategray4")) +
    guides(color =guide_legend(title="Cluster prioritization strategy")) +
    geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
    ggtitle("Malaria")+
    theme(legend.position = "bottom")
  
  four_path_plot = plot_grid(tetanus, strong, lymph, malaria)
  efficiency_list[[i]] = four_path_plot 
}

# Plot efficiency of single-pathogen strategies vs rao strategies. 
method1_efficiency <- plot_grid(efficiency_list = efficiency_list[[1]], ncol = 2)
method1_efficiency 
method2_efficiency <- plot_grid(efficiency_list = efficiency_list[[2]], ncol = 2)
method2_efficiency


#######################################################
# Compare method efficiency. 
print(unique(parasite_numer$pathogen))

efficiency_list <- list()
methods = list(method1 = method1, method3 = method3)

for(i in seq_along(methods)){
  
  method_df = methods[[i]]
  
  compare_strategy = left_join(parasite_prevalence_block, method_df, by = "psuid")
  
  # Malaria f strategy 
  # motivated by itself
  malf_motivated = compare_strategy %>% 
    filter(pathogen == "malaria_f") %>%
    arrange(-fraction) %>% # Arrange from highest prevalence block to lowest 
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  order_malf = print(malf_motivated$psuid)
  
  # rao motivated 
  rao_malf_motivated = compare_strategy %>% 
    filter(pathogen == "malaria_f") %>%
    arrange(-rao) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  #Other pathogens - motivated by malv v
  order_malv = compare_strategy %>%
    filter(pathogen == "malaria_v") %>%
    arrange(-fraction) 
  order_malv = print(order_malv$psuid)
  
  malf_malv_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_malv) %>%
    filter(pathogen == "malaria_f") %>%
    arrange(order_malv) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  # Other pathogens = lf
  order_lf = compare_strategy %>%
    filter(pathogen == "lymph_any") %>%
    arrange(-fraction) 
  order_lf = print(order_lf$psuid)
  malf_lf_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_lf) %>%
    filter(pathogen == "malaria_f") %>%
    arrange(order_lf) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  malf = ggplot(data = malf_motivated, aes(x = block_label/psuid_n, y = target)) +
    geom_point(aes(col = "Mal f."), cex = 2) +
    geom_point(data = rao_malf_motivated, aes(x = block_label/psuid_n, y = target, col = "Rao"), cex = 2) + 
    geom_point(data = malf_malv_motivated, aes(x = block_label/psuid_n, y = target, col = "Mal v."), cex = 2) + 
    geom_point(data = malf_lf_motivated, aes(x = block_label/psuid_n, y = target, col = "LF"), cex = 2) + 
    theme_bw() +
    xlab("Percent clusters targeted") +
    ylab("Percent disease targeted") +
    scale_color_manual(values = c("Mal f." = "black", "Rao" = "slategray4",
                                  "Mal v." = "darkred", "LF" = "salmon")) +
    guides(color =guide_legend(title="Cluster prioritization strategy")) +
    geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
    ggtitle("Malaria falciparum")+
    theme(legend.position = "bottom")
  
  # Calculate AUC for malf 
  auc_malf <- trapz(malf_motivated$block_label/psuid_n, malf_motivated$target)
  auc_malf_rao <- trapz(rao_malf_motivated$block_label/psuid_n, rao_malf_motivated$target)
  auc_malf_malv <- trapz(malf_malv_motivated$block_label/psuid_n, malf_malv_motivated$target)
  auc_malf_lf <- trapz(malf_lf_motivated$block_label/psuid_n, malf_lf_motivated$target)
  malf_auc = list(auc_malf,auc_malf_rao, auc_malf_malv, auc_malf_lf )
  print(malf_auc)
  
  # strong strategy
  strong_motivated = compare_strategy %>% 
    filter(pathogen == "strong") %>%
    arrange(-fraction) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  rao_strong_motivated = compare_strategy %>% 
    filter(pathogen == "strong") %>%
    arrange(-rao) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  #Other pathogens - motivated by malv v
  strong_malv_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_malv) %>%
    filter(pathogen == "strong") %>%
    arrange(order_malv) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  # Other pathogens = lf
  strong_lf_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_lf) %>%
    filter(pathogen == "strong") %>%
    arrange(order_lf) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  # Other pathogens = malf
  strong_malf_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_malf) %>%
    filter(pathogen == "strong") %>%
    arrange(order_malf) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  strong = ggplot(data = strong_motivated, aes(x = block_label/psuid_n, y = target)) +
    geom_point(aes(col = "Strongy"), cex = 2) +
    geom_point(data = rao_strong_motivated, aes(x = block_label/psuid_n, y = target, col = "Rao"), cex = 2) + 
    geom_point(data = strong_malv_motivated, aes(x = block_label/psuid_n, y = target, col = "Mal v."), cex = 2) + 
    geom_point(data = strong_lf_motivated, aes(x = block_label/psuid_n, y = target, col = "LF"), cex = 2) + 
    geom_point(data = strong_malf_motivated, aes(x = block_label/psuid_n, y = target, col = "Mal f."), cex = 2) + 
    theme_bw() +
    xlab("Percent clusters targeted") +
    ylab("Percent disease targeted") +
    scale_color_manual(values = c("Strongy" = "black", "Rao" = "slategray4", "Mal f." = "slategray2",
                                  "Mal v." = "darkred", "LF" = "salmon")) +
    guides(color =guide_legend(title="Cluster prioritization strategy")) +
    geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
    ggtitle("Strongyloides")+
    theme(legend.position = "bottom")
  
  # Calculate AUC for strongy  
  auc_strong <- trapz(strong_motivated$block_label/psuid_n, strong_motivated$target)
  auc_strong_rao <- trapz(rao_strong_motivated$block_label/psuid_n, rao_strong_motivated$target)
  auc_strong_malv <- trapz(strong_malv_motivated$block_label/psuid_n, strong_malv_motivated$target)
  auc_strong_malf <- trapz(strong_malf_motivated$block_label/psuid_n, strong_malf_motivated$target)
  auc_strong_lf <- trapz(strong_lf_motivated$block_label/psuid_n, strong_lf_motivated$target)
  strong_auc = list(auc_strong,  auc_strong_rao, auc_strong_malv, auc_strong_malf,  auc_strong_lf  )
  print(strong_auc)
  
  
  # LF
  lymph_motivated = compare_strategy %>% 
    filter(pathogen == "lymph_any") %>%
    arrange(-fraction) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  rao_lymph_motivated = compare_strategy %>% 
    filter(pathogen == "lymph_any") %>%
    arrange(-rao) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  # Other pathogens = malf
  lf_malf_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_malf) %>%
    filter(pathogen == "lymph_any") %>%
    arrange(order_malf) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  # Other pathogens - mal v 
  lf_malv_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_malv) %>%
    filter(pathogen == "lymph_any") %>%
    arrange(order_malv) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  lymph = ggplot(data = lymph_motivated, aes(x = block_label/psuid_n, y = target)) +
    geom_point(aes(col = "LF"), cex = 2) +
    geom_point(data = rao_lymph_motivated, aes(x = block_label/psuid_n, y = target, col = "Rao"), cex = 2) + 
    geom_point(data = lf_malv_motivated, aes(x = block_label/psuid_n, y = target, col = "Mal v."), cex = 2) + 
    geom_point(data = lf_malf_motivated, aes(x = block_label/psuid_n, y = target, col = "Mal f."), cex = 2) + 
    theme_bw() +
    xlab("Percent blocks targeted") +
    ylab("Percent disease targeted") +
    scale_color_manual(values = c("LF" = "black", "Rao" = "slategray4",
                                  "Mal v." = "darkred", "Mal f." = "slategray2")) +
    guides(color =guide_legend(title="Block prioritization strategy")) +
    geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
    ggtitle("Lymphatic Filariasis")+
    theme(legend.position = "bottom")
  
  # Calculate AUC for malf 
  auc_lf <- trapz(lymph_motivated$block_label/psuid_n, lymph_motivated$target)
  auc_lf_rao <- trapz(rao_lymph_motivated$block_label/psuid_n, rao_lymph_motivated$target)
  auc_lf_malv <- trapz(lf_malv_motivated$block_label/psuid_n,lf_malv_motivated$target)
  auc_lf_malf <- trapz(lf_malf_motivated$block_label/psuid_n, lf_malf_motivated$target)
  lf_auc = list(auc_lf, auc_lf_rao, auc_lf_malv, auc_lf_malf )
  print(lf_auc)
  
  # malaria vivax 
  malv_motivated = compare_strategy %>% 
    filter(pathogen == "malaria_v") %>%
    arrange(-fraction) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  rao_malv_motivated = compare_strategy %>% 
    filter(pathogen == "malaria_v") %>%
    arrange(-rao) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  malv_lf_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_lf) %>%
    filter(pathogen == "malaria_v") %>%
    arrange(order_lf) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  # Other pathogens - mal v 
  malv_malf_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_malf) %>%
    filter(pathogen == "malaria_v") %>%
    arrange(order_malf) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  malv = ggplot(data = malv_motivated, aes(x = block_label/psuid_n, y = target)) +
    geom_point(aes(col = "Mal v."), cex = 2) +
    geom_point(data = rao_malv_motivated , aes(x = block_label/psuid_n, y = target, col = "Rao"), cex = 2) + 
    geom_point(data = malv_lf_motivated, aes(x = block_label/psuid_n, y = target, col = "LF"), cex = 2) + 
    geom_point(data = malv_malf_motivated, aes(x = block_label/psuid_n, y = target, col = "Mal f."), cex = 2) + 
    theme_bw() +
    xlab("Percent clusters targeted") +
    ylab("Percent disease targeted") +
    scale_color_manual(values = c("Mal v." = "black", "Rao" = "slategray4", "Mal f." = "slategray2",
                                  "LF" = "salmon")) +
    guides(color =guide_legend(title="Cluster prioritization strategy")) +
    geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
    ggtitle("Malaria vivax")+
    theme(legend.position = "bottom")
  
  # Calculate AUC for malv
  auc_malv <- trapz(malv_motivated$block_label/psuid_n, malv_motivated$target)
  auc_malv_rao <- trapz(rao_malv_motivated$block_label/psuid_n, rao_malv_motivated$target)
  auc_malv_malf <- trapz(malv_malf_motivated$block_label/psuid_n, malv_malf_motivated$target)
  auc_malv_lf <- trapz(malv_lf_motivated$block_label/psuid_n, malv_lf_motivated$target)
  malv_auc = list( auc_malv, auc_malv_rao,  auc_malv_malf, auc_malv_lf )
  print(malv_auc)
  
  
  four_path_plot = plot_grid(malf, strong, lymph, malv)
  efficiency_list[[i]] = four_path_plot 
}



# Plot efficiency of single-pathogen strategies vs rao strategies. 
method1_efficiency <- plot_grid(efficiency_list = efficiency_list[[1]], ncol = 2)
method1_efficiency 
method2_efficiency <- plot_grid(efficiency_list = efficiency_list[[2]], ncol = 2)
method2_efficiency



# Plot AUC 
area_under_curve = c(.92, 0.8954598, 0.3882184, 0.5726437, 
                     0.638369, 0.5681765, 0.5095989, 0.4833102, 0.4970053,
                     0.6479896, 0.5933854, 0.5041042, 0.4966979, 
                     0.8481579, 0.8203509, 0.5224123, 0.507193)
optimal = c(rep(.92, 4), rep(0.638369, 5), rep(0.6479896, 4), rep(0.8481579, 4))
pathogen = c(rep("Malaria f.", 4), rep("Strongy", 5), rep("LF", 4), rep("Malaria v.", 4))
target =c("Optimal", "Rao", "Malaria v.", "LF", 
          "Optimal", "Rao", "Malaria v.", "Malaria f.", "LF",
          "Optimal", "Rao", "Malaria v.", "Malaria f.", 
          "Optimal", "Rao","Malaria f.", "LF" )
auc_plot = data.frame(area_under_curve, optimal, pathogen, target) %>%
  mutate(prop = area_under_curve/optimal)


auc_list <- list()
pathogen = print(unique(auc_plot$pathogen))
for(i in pathogen){
 
   auc_fig = ggplot(data = auc_plot %>% filter(pathogen == i), aes(x = reorder(target, -area_under_curve), y = area_under_curve)) +
    geom_col(fill = "slategray3") +
    theme_bw() +
    ggtitle(i) +
    ylim(c(0,1)) +
    ylab("Area under efficiency curve") +
    xlab("Prioritization strategy")
   
   # As proprtion of optimal
   auc_fig = ggplot(data = auc_plot %>% filter(pathogen == i) %>%
                      filter(target != "Optimal"), aes(x = reorder(target, -area_under_curve), y = area_under_curve/optimal)) +
     geom_col(fill = "sandybrown") +
     theme_bw() +
     ggtitle(i) +
     ylim(c(0,1)) +
     ylab("AUC Relative to optimal") +
     xlab("Prioritization strategy")
  
  print(auc_fig)
  auc_list[[i]] = auc_fig
  
}

auc1_efficiency <- plot_grid(auc_list = auc_list[[1]])
auc2_efficiency <- plot_grid(auc_list = auc_list[[2]])
auc3_efficiency <- plot_grid(auc_list = auc_list[[3]])
auc4_efficiency <- plot_grid(auc_list = auc_list[[4]])


plot_grid(auc1_efficiency ,auc2_efficiency, auc3_efficiency , auc4_efficiency )





#######################################################
#######################################################
# Compare method efficiency. 
# include tetanus here now to see the impact! 
print(unique(parasite_numer$pathogen))
head(parasite_prevalence_block)

efficiency_list <- list()
methods = list(method1 = method1, method3 = method3)

for(i in seq_along(methods)){
  
  method_df = methods[[i]]
  
  compare_strategy = left_join(parasite_prevalence_block, method_df, by = "psuid")
  
  # Malaria f strategy 
  # motivated by itself
  malf_motivated = compare_strategy %>% 
    filter(pathogen == "malaria_f") %>%
    arrange(-fraction) %>% # Arrange from highest prevalence block to lowest 
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  order_malf = print(malf_motivated$psuid)
  
  # rao motivated 
  rao_malf_motivated = compare_strategy %>% 
    filter(pathogen == "malaria_f") %>%
    arrange(-rao) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  #Other pathogens - motivated by malv v
  order_malv = compare_strategy %>%
    filter(pathogen == "malaria_v") %>%
    arrange(-fraction) 
  order_malv = print(order_malv$psuid)
  
  malf_malv_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_malv) %>%
    filter(pathogen == "malaria_f") %>%
    arrange(order_malv) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  # Other pathogens = lf
  order_lf = compare_strategy %>%
    filter(pathogen == "lymph_any") %>%
    arrange(-fraction) 
  order_lf = print(order_lf$psuid)
  malf_lf_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_lf) %>%
    filter(pathogen == "malaria_f") %>%
    arrange(order_lf) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  malf = ggplot(data = malf_motivated, aes(x = block_label/psuid_n, y = target)) +
    geom_point(aes(col = "Mal f."), cex = 2) +
    geom_point(data = rao_malf_motivated, aes(x = block_label/psuid_n, y = target, col = "Rao"), cex = 2) + 
    geom_point(data = malf_malv_motivated, aes(x = block_label/psuid_n, y = target, col = "Mal v."), cex = 2) + 
    geom_point(data = malf_lf_motivated, aes(x = block_label/psuid_n, y = target, col = "LF"), cex = 2) + 
    theme_bw() +
    xlab("Percent clusters targeted") +
    ylab("Percent disease targeted") +
    scale_color_manual(values = c("Mal f." = "black", "Rao" = "slategray4",
                                  "Mal v." = "darkred", "LF" = "salmon")) +
    guides(color =guide_legend(title="Cluster prioritization strategy")) +
    geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
    ggtitle("Malaria falciparum")+
    theme(legend.position = "bottom")
  
  # Calculate AUC for malf 
  auc_malf <- trapz(malf_motivated$block_label/psuid_n, malf_motivated$target)
  auc_malf_rao <- trapz(rao_malf_motivated$block_label/psuid_n, rao_malf_motivated$target)
  auc_malf_malv <- trapz(malf_malv_motivated$block_label/psuid_n, malf_malv_motivated$target)
  auc_malf_lf <- trapz(malf_lf_motivated$block_label/psuid_n, malf_lf_motivated$target)
  malf_auc = list(auc_malf,auc_malf_rao, auc_malf_malv, auc_malf_lf )
  print(malf_auc)
  
  # strong strategy
  strong_motivated = compare_strategy %>% 
    filter(pathogen == "strong") %>%
    arrange(-fraction) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  rao_strong_motivated = compare_strategy %>% 
    filter(pathogen == "strong") %>%
    arrange(-rao) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  #Other pathogens - motivated by malv v
  strong_malv_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_malv) %>%
    filter(pathogen == "strong") %>%
    arrange(order_malv) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  # Other pathogens = lf
  strong_lf_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_lf) %>%
    filter(pathogen == "strong") %>%
    arrange(order_lf) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  # Other pathogens = malf
  strong_malf_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_malf) %>%
    filter(pathogen == "strong") %>%
    arrange(order_malf) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  strong = ggplot(data = strong_motivated, aes(x = block_label/psuid_n, y = target)) +
    geom_point(aes(col = "Strongy"), cex = 2) +
    geom_point(data = rao_strong_motivated, aes(x = block_label/psuid_n, y = target, col = "Rao"), cex = 2) + 
    geom_point(data = strong_malv_motivated, aes(x = block_label/psuid_n, y = target, col = "Mal v."), cex = 2) + 
    geom_point(data = strong_lf_motivated, aes(x = block_label/psuid_n, y = target, col = "LF"), cex = 2) + 
    geom_point(data = strong_malf_motivated, aes(x = block_label/psuid_n, y = target, col = "Mal f."), cex = 2) + 
    theme_bw() +
    xlab("Percent clusters targeted") +
    ylab("Percent disease targeted") +
    scale_color_manual(values = c("Strongy" = "black", "Rao" = "slategray4", "Mal f." = "slategray2",
                                  "Mal v." = "darkred", "LF" = "salmon")) +
    guides(color =guide_legend(title="Cluster prioritization strategy")) +
    geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
    ggtitle("Strongyloides")+
    theme(legend.position = "bottom")
  
  # Calculate AUC for strongy  
  auc_strong <- trapz(strong_motivated$block_label/psuid_n, strong_motivated$target)
  auc_strong_rao <- trapz(rao_strong_motivated$block_label/psuid_n, rao_strong_motivated$target)
  auc_strong_malv <- trapz(strong_malv_motivated$block_label/psuid_n, strong_malv_motivated$target)
  auc_strong_malf <- trapz(strong_malf_motivated$block_label/psuid_n, strong_malf_motivated$target)
  auc_strong_lf <- trapz(strong_lf_motivated$block_label/psuid_n, strong_lf_motivated$target)
  strong_auc = list(auc_strong,  auc_strong_rao, auc_strong_malv, auc_strong_malf,  auc_strong_lf  )
  print(strong_auc)
  
  
  # tetanus strategy
  tetanus_motivated = compare_strategy %>% 
    filter(pathogen == "tetanus_unprotected") %>%
    arrange(-fraction) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  rao_tetanus_motivated = compare_strategy %>% 
    filter(pathogen == "tetanus_unprotected") %>%
    arrange(-rao) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  #Other pathogens - motivated by malv v
  tet_malv_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_malv) %>%
    filter(pathogen == "tetanus_unprotected") %>%
    arrange(order_malv) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  # Other pathogens = lf
  tet_lf_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_lf) %>%
    filter(pathogen == "tetanus_unprotected") %>%
    arrange(order_lf) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  # Other pathogens = malf
  tet_malf_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_malf) %>%
    filter(pathogen == "tetanus_unprotected") %>%
    arrange(order_malf) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  tet = ggplot(data = tetanus_motivated, aes(x = block_label/psuid_n, y = target)) +
    geom_point(aes(col = "Tetanus"), cex = 2) +
    geom_point(data = rao_tetanus_motivated, aes(x = block_label/psuid_n, y = target, col = "Rao"), cex = 2) + 
    geom_point(data = tet_malv_motivated, aes(x = block_label/psuid_n, y = target, col = "Mal v."), cex = 2) + 
    geom_point(data = tet_lf_motivated, aes(x = block_label/psuid_n, y = target, col = "LF"), cex = 2) + 
    geom_point(data = tet_malf_motivated, aes(x = block_label/psuid_n, y = target, col = "Mal f."), cex = 2) + 
    theme_bw() +
    xlab("Percent clusters targeted") +
    ylab("Percent unvaccinated targeted") +
    scale_color_manual(values = c("Tetanus" = "black", "Rao" = "slategray4", "Mal f." = "slategray2",
                                  "Mal v." = "darkred", "LF" = "salmon")) +
    guides(color =guide_legend(title="Cluster prioritization strategy")) +
    geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
    ggtitle("Tetanus")+
    theme(legend.position = "bottom")
  
  # Calculate AUC for strongy  
  auc_tet <- trapz(tetanus_motivated$block_label/psuid_n, tetanus_motivated$target)
  auc_tet_rao <- trapz(rao_tetanus_motivated$block_label/psuid_n, rao_tetanus_motivated$target)
  auc_tet_malv <- trapz(tet_malv_motivated$block_label/psuid_n, tet_malv_motivated$target)
  auc_tet_malf <- trapz(tet_malf_motivated$block_label/psuid_n, tet_malf_motivated$target)
  auc_tet_lf <- trapz(tet_lf_motivated$block_label/psuid_n, tet_lf_motivated$target)
  tet_auc = list(auc_tet,  auc_tet_rao, auc_tet_malv, auc_tet_malf,  auc_tet_lf )
  print(tet_auc)
  
  
  
  # LF
  lymph_motivated = compare_strategy %>% 
    filter(pathogen == "lymph_any") %>%
    arrange(-fraction) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  rao_lymph_motivated = compare_strategy %>% 
    filter(pathogen == "lymph_any") %>%
    arrange(-rao) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  # Other pathogens = malf
  lf_malf_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_malf) %>%
    filter(pathogen == "lymph_any") %>%
    arrange(order_malf) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  # Other pathogens - mal v 
  lf_malv_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_malv) %>%
    filter(pathogen == "lymph_any") %>%
    arrange(order_malv) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  lymph = ggplot(data = lymph_motivated, aes(x = block_label/psuid_n, y = target)) +
    geom_point(aes(col = "LF"), cex = 2) +
    geom_point(data = rao_lymph_motivated, aes(x = block_label/psuid_n, y = target, col = "Rao"), cex = 2) + 
    geom_point(data = lf_malv_motivated, aes(x = block_label/psuid_n, y = target, col = "Mal v."), cex = 2) + 
    geom_point(data = lf_malf_motivated, aes(x = block_label/psuid_n, y = target, col = "Mal f."), cex = 2) + 
    theme_bw() +
    xlab("Percent blocks targeted") +
    ylab("Percent disease targeted") +
    scale_color_manual(values = c("LF" = "black", "Rao" = "slategray4",
                                  "Mal v." = "darkred", "Mal f." = "slategray2")) +
    guides(color =guide_legend(title="Block prioritization strategy")) +
    geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
    ggtitle("Lymphatic Filariasis")+
    theme(legend.position = "bottom")
  
  # Calculate AUC for malf 
  auc_lf <- trapz(lymph_motivated$block_label/psuid_n, lymph_motivated$target)
  auc_lf_rao <- trapz(rao_lymph_motivated$block_label/psuid_n, rao_lymph_motivated$target)
  auc_lf_malv <- trapz(lf_malv_motivated$block_label/psuid_n,lf_malv_motivated$target)
  auc_lf_malf <- trapz(lf_malf_motivated$block_label/psuid_n, lf_malf_motivated$target)
  lf_auc = list(auc_lf, auc_lf_rao, auc_lf_malv, auc_lf_malf )
  print(lf_auc)
  
  # malaria vivax 
  malv_motivated = compare_strategy %>% 
    filter(pathogen == "malaria_v") %>%
    arrange(-fraction) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  rao_malv_motivated = compare_strategy %>% 
    filter(pathogen == "malaria_v") %>%
    arrange(-rao) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  malv_lf_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_lf) %>%
    filter(pathogen == "malaria_v") %>%
    arrange(order_lf) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  # Other pathogens - mal v 
  malv_malf_motivated = compare_strategy %>% 
    mutate(customorder = factor(psuid), levels = order_malf) %>%
    filter(pathogen == "malaria_v") %>%
    arrange(order_malf) %>%
    mutate(total_fraction = sum(fraction)) %>%
    mutate(cum = cumsum(fraction)) %>%
    mutate(target = cum/total_fraction) %>%
    mutate(block_label = seq(1, psuid_n, 1))
  
  malv = ggplot(data = malv_motivated, aes(x = block_label/psuid_n, y = target)) +
    geom_point(aes(col = "Mal v."), cex = 2) +
    geom_point(data = rao_malv_motivated , aes(x = block_label/psuid_n, y = target, col = "Rao"), cex = 2) + 
    geom_point(data = malv_lf_motivated, aes(x = block_label/psuid_n, y = target, col = "LF"), cex = 2) + 
    geom_point(data = malv_malf_motivated, aes(x = block_label/psuid_n, y = target, col = "Mal f."), cex = 2) + 
    theme_bw() +
    xlab("Percent clusters targeted") +
    ylab("Percent disease targeted") +
    scale_color_manual(values = c("Mal v." = "black", "Rao" = "slategray4", "Mal f." = "slategray2",
                                  "LF" = "salmon")) +
    guides(color =guide_legend(title="Cluster prioritization strategy")) +
    geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
    ggtitle("Malaria vivax")+
    theme(legend.position = "bottom")
  
  # Calculate AUC for malv
  auc_malv <- trapz(malv_motivated$block_label/psuid_n, malv_motivated$target)
  auc_malv_rao <- trapz(rao_malv_motivated$block_label/psuid_n, rao_malv_motivated$target)
  auc_malv_malf <- trapz(malv_malf_motivated$block_label/psuid_n, malv_malf_motivated$target)
  auc_malv_lf <- trapz(malv_lf_motivated$block_label/psuid_n, malv_lf_motivated$target)
  malv_auc = list( auc_malv, auc_malv_rao,  auc_malv_malf, auc_malv_lf )
  print(malv_auc)
  
  
  four_path_plot = plot_grid(malf, strong, lymph, malv, tet)
  efficiency_list[[i]] = four_path_plot 
}



# Plot efficiency of single-pathogen strategies vs rao strategies. 
method1_efficiency <- plot_grid(efficiency_list = efficiency_list[[1]], ncol = 2)
method1_efficiency 
method2_efficiency <- plot_grid(efficiency_list = efficiency_list[[2]], ncol = 2)
method2_efficiency



# Plot AUC 
area_under_curve = c(.92, 0.8837356, 0.3882184, 0.5726437,  # drop .01
                     0.638369, 0.5652888, 0.5095989, 0.4833102, 0.4970053,
                     0.7040845, 0.5620246, 0.5324824, 0.5239789, 0.5300352, 
                     0.6479896, 0.5787187, 0.5041042, 0.4966979, # drop .02
                     0.8481579, 0.8191228, 0.5224123, 0.507193) # drop .01
optimal = c(rep(.92, 4), rep(0.638369, 5), rep(0.7040845, 5), rep(0.6479896, 4), rep(0.8481579, 4))
pathogen = c(rep("Malaria f.", 4), rep("Strongy", 5), rep("Tetatnus", 5), rep("LF", 4), rep("Malaria v.", 4))
target =c("Optimal", "Rao", "Malaria v.", "LF", 
          "Optimal", "Rao", "Malaria v.", "Malaria f.", "LF",
          "Optimal", "Rao", "Malaria v.", "Malaria f.", "LF",
          "Optimal", "Rao", "Malaria v.", "Malaria f.", 
          "Optimal", "Rao","Malaria f.", "LF" )
auc_plot2 = data.frame(area_under_curve, optimal, pathogen, target) %>%
  mutate(prop = area_under_curve/optimal)


auc_list <- list()
pathogen = print(unique(auc_plot$pathogen))
for(i in pathogen){
  
  auc_fig = ggplot(data = auc_plot %>% filter(pathogen == i), aes(x = reorder(target, -area_under_curve), y = area_under_curve)) +
    geom_col(fill = "slategray3") +
    theme_bw() +
    ggtitle(i) +
    ylim(c(0,1)) +
    ylab("Area under efficiency curve") +
    xlab("Prioritization strategy")
  
  # As proprtion of optimal
  auc_fig = ggplot(data = auc_plot %>% filter(pathogen == i) %>%
                    filter(target != "Optimal"), aes(x = reorder(target, -area_under_curve), y = area_under_curve/optimal)) +
    geom_col(fill = "sandybrown") +
    theme_bw() +
    ggtitle(i) +
    ylim(c(0,1)) +
    ylab("AUC Relative to optimal") +
    xlab("Prioritization strategy")
  
  print(auc_fig)
  auc_list[[i]] = auc_fig
  
}

auc1_efficiency <- plot_grid(auc_list = auc_list[[1]])
auc2_efficiency <- plot_grid(auc_list = auc_list[[2]])
auc3_efficiency <- plot_grid(auc_list = auc_list[[3]])
auc4_efficiency <- plot_grid(auc_list = auc_list[[4]])
auc5_efficiency <- plot_grid(auc_list = auc_list[[5]])

plot_grid(auc1_efficiency ,auc2_efficiency, auc3_efficiency , auc4_efficiency,auc5_efficiency )


#######################################################
# Map out diseases 
cambodia_count = 
  cambodia_seropositivity %>%
  count(psuid) 
count_n = print(cambodia_count$n)

cambodia_case = 
  cambodia_seropositivity %>%
  group_by(psuid) %>%
  summarize(across(tetanus_unprotected:lymph_any, ~sum(.x, na.rm = TRUE))) %>%
  mutate(across(tetanus_unprotected:lymph_any, ~ .x / count_n))
  
cambodia_locations = left_join(cambodia_case %>% mutate(psuid = psuid -1), gps_dat, by = "psuid") %>%
  left_join(gps_cambodia, by = "dhsclust" )
head(cambodia_locations)


tet = ggplot(data = cambodia_locations, aes(x = dhslat, y = dhslon) ) +
  geom_point(aes(color =  tetanus_unprotected), cex = 4.5) + 
  theme_bw() +  guides(color =guide_legend(title="Percent unvaccinated")) +
  xlab("lat") + ylab("long") + ggtitle("Tetanus") +
  scale_color_viridis(option = "D", direction = 1,
                     limits = c(0, 1))
tet

lf = ggplot(data = cambodia_locations, aes(x = dhslat, y = dhslon) ) +
  geom_point(aes(color =  lymph_any), cex = 4.5) + 
  theme_bw() +  guides(color =guide_legend(title="Percent infected")) +
  xlab("lat") + ylab("long") + ggtitle("Lymphatic filariasis") +
  scale_color_viridis(option = "D", direction = 1,
                      limits = c(0, 1))
lf

mal = ggplot(data = cambodia_locations, aes(x = dhslat, y = dhslon) ) +
  geom_point(aes(color =  malaria_any), cex = 4.5) + 
  theme_bw() +  guides(color =guide_legend(title="Percent infected")) +
  xlab("lat") + ylab("long") + ggtitle("Malaria") +
  scale_color_viridis(option = "D", direction = 1,
                      limits = c(0, 1))
mal

stro = ggplot(data = cambodia_locations, aes(x = dhslat, y = dhslon) ) +
  geom_point(aes(color =strong), cex = 4.5) + 
  theme_bw() +  guides(color =guide_legend(title="Percent infected")) +
  xlab("lat") + ylab("long") + ggtitle("Strongyloides") +
  scale_color_viridis(option = "D", direction = 1,
                      limits = c(0, 1))
stro

to = ggplot(data = cambodia_locations, aes(x = dhslat, y = dhslon) ) +
  geom_point(aes(color =toxo), cex = 4.5) + 
  theme_bw() +  guides(color =guide_legend(title="Percent infected")) +
  xlab("lat") + ylab("long") + ggtitle("Toxoplasmosis") +
  scale_color_viridis(option = "D", direction = 1,
                      limits = c(0, 1))

to

cyst = ggplot(data = cambodia_locations, aes(x = dhslat, y = dhslon) ) +
  geom_point(aes(color =cyst), cex = 4.5) + 
  theme_bw() +  guides(color =guide_legend(title="Percent infected")) +
  xlab("lat") + ylab("long") + ggtitle("Cysticercosis") +
  scale_color_viridis(option = "D", direction = 1,
                      limits = c(0, 1))
cyst

plot_grid(tet, lf, mal, stro, to, cyst)



# rao plot 
head(gps_dat)

rao_plot = left_join(method3 %>% mutate(psuid = psuid -1), gps_dat, by = "psuid")  %>%
  left_join(gps_cambodia, by = "dhsclust" )
head(rao_plot)

rao1 = ggplot(data = rao_plot %>% filter(rao > summary(rao_plot$rao)[2]), aes(x = dhslat, y = dhslon) ) +
  geom_point(aes(color =rao), cex = 4.5) + 
  theme_bw() +  guides(color =guide_legend(title="Rao diversity")) +
  xlab("lat") + ylab("long") + ggtitle("Rao diversity > 1st quartile") +
  scale_color_viridis(option = "D", direction = 1)
rao1

rao2 = ggplot(data = rao_plot %>% filter(rao > summary(rao_plot$rao)[3]), aes(x = dhslat, y = dhslon) ) +
  geom_point(aes(color =rao), cex = 4.5) + 
  theme_bw() +  guides(color =guide_legend(title="Rao diversity")) +
  xlab("lat") + ylab("long") + ggtitle("Rao diversity > median") +
  scale_color_viridis(option = "D", direction = 1)
rao2

rao3 = ggplot(data = rao_plot %>% filter(rao > summary(rao_plot$rao)[4]), aes(x = dhslat, y = dhslon) ) +
  geom_point(aes(color =rao), cex = 4.5) + 
  theme_bw() +  guides(color =guide_legend(title="Rao diversity")) +
  xlab("lat") + ylab("long") + ggtitle("Rao diversity > 3rd quartile") +
  scale_color_viridis(option = "D", direction = 1)
rao3

plot_grid(rao1, rao2, rao3, ncol = 1)


# rao plot 
rao_plot = left_join(method3, gps_cambodia, by = "psuid")

rao2 = ggplot(data = rao_plot, aes(x = dhslat, y = dhslon) ) +
  geom_point(aes(color =rao), cex = 4.5) + 
  theme_bw() +  guides(color =guide_legend(title="Percent infected")) +
  xlab("lat") + ylab("long") + ggtitle("Rao diversity") +
  scale_color_viridis(option = "D", direction = 1)
rao2



