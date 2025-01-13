########################################################
#_______________________________________________________
# @Organization --  UCSF 
# @Project -- WASH Benefits Bangladesh multipathogen burden
# @Author -- Samantha Bents, sjbents@stanford.edu, November 30, 2024 
# @Description -- Assess integrated intervention for measles vaccination and soil-transmitted helminths. 
# (hookworm, trichuris, ascaris) using rao diversity 
#_______________________________________________________
########################################################
library(here)
source(here("0-config.R"))
source(here("0-functions.R"))

#######################################################
# Load disease data. 
sth = readr::read_csv(file = here("data/bangl/parasites/untouched", "bangl_analysis_parasite.csv"))%>%
  dplyr::select(dataid, clusterid, block, personid, tr, al, tt, giar, hw, sth) 

prot = readr::read_csv(file = here("data/bangl/parasites/untouched", "washb-bangladesh-protozoa-public.csv")) %>%
  dplyr::select(dataid, clusterid, block, personid, tr, poseh , poscr) %>% #entamoeba, crypto
  mutate(poscr = replace(poscr, poscr == 9, NA)) %>% # 9 indicates the sample was missing 
  mutate(poseh = replace(poseh, poseh == 9, NA)) 

# Load measles data from final vacciantion records. 
vax = readr::read_csv(file = here("data/bangl/vaccination/final", "washb_bangl_vax_records_midline.csv"))

# Load public id and gps data
public_ids = readr::read_csv(file = here("data/bangl/public_ids", "public-ids.csv"))
gps_dat = read_dta(file = here("data/bangl/gps/untouched", "6. WASHB_Baseline_gps.dta")) %>%
  left_join(public_ids, by = "dataid") %>%
  dplyr::select(block, block_r, qgpslong, qgpslat) %>%
  group_by(block) %>%
  mutate(med_qgpslong = median(qgpslong), med_qgpslat = median(qgpslat)) %>%
  distinct(block, block_r, med_qgpslong, med_qgpslat)

#######################################################
# Join disease data and filter for control clusters. 
disease_dat = left_join(sth, prot, by = c("dataid", "clusterid", "block", "tr", "personid"))  %>%# %>%
  filter(tr == "Control") 
block_n = length(unique(disease_dat$block))

#######################################################
#######################################################
# Method 1: Population-level denominator and assess each STH independently. 

# Number of non-NA measurements assessed total by pathogen 
parasite_denom = disease_dat %>%
  pivot_longer(cols=c('al', 'tt', 'hw', 'giar', 'poscr', 'poseh', 'sth'),
               names_to='pathogen',
               values_to='presence') %>%
  group_by(pathogen) %>% # assess by overall prevalence in population
  summarise(non_na_count = sum(!is.na(presence))) %>%
  filter(pathogen != "sth" & pathogen != "giar" & pathogen != "poscr" & pathogen != "poseh")

# Number of parasite instances by block
parasite_numer = disease_dat %>%
  pivot_longer(cols=c('al', 'tt', 'hw', 'giar', 'poscr', 'poseh', 'sth'),
               names_to='pathogen',
               values_to='presence') %>%
  group_by(block, pathogen) %>%
  summarize(across(presence, ~sum(.x, na.rm = TRUE))) %>%
  filter(pathogen != "sth" & pathogen != "giar" & pathogen != "poscr" & pathogen != "poseh")
head(parasite_numer)

# Join together and calculate fraction prevalence and fraction if disease was distributed evenly amongst blocks. 
parasite_prevalence_block = left_join(parasite_denom, parasite_numer, by = c("pathogen")) %>%
  mutate(fraction = presence/non_na_count ) %>% # fraction = proportion of total pathogen prevalence accounted for by each block
  mutate(block_r = block) %>% dplyr::select(-block) %>% #specify that the blocks here are public
  ungroup() %>%
  group_by(pathogen) %>%
  mutate(pop_presence = sum(presence), even_prevalence = (pop_presence/non_na_count)/block_n) %>%
  dplyr::select(-non_na_count)
head(parasite_prevalence_block)

# Measles vaccination. 
measles_denom_block = vax %>%
  group_by(block_r) %>%
  summarise(non_na_count = sum(!is.na(measles))) %>%
  mutate(pathogen = "measles")

measles_numer_block = vax %>%
  group_by(block_r) %>%
  summarize(across(measles, ~sum(.x, na.rm = TRUE))) %>%
  mutate(presence = measles, pathogen = "measles") %>%
  dplyr::select(-measles)

#Join together and calculate fraction unvaccinated and fraction unvaccinated if disease was distributed evenly amongst blocks. 
measles_prevalence_block = left_join(measles_denom_block, measles_numer_block, by = c("pathogen", "block_r")) %>%
  mutate(unvaccinated = non_na_count - presence) %>%
  dplyr::select(-presence) %>%
  mutate(total_assessed = sum(non_na_count), pop_presence = sum(unvaccinated)) %>%
  mutate(presence = unvaccinated) %>% #presence indicates number of unvaccinated individuals 
  mutate(fraction = unvaccinated/total_assessed, even_prevalence = (pop_presence /total_assessed)/block_n) %>%
  dplyr::select(pathogen, block_r, fraction, even_prevalence, pop_presence, presence)
head(measles_prevalence_block)

# Join measles vaccination and STH data. 
measles_path1 = rbind(parasite_prevalence_block, measles_prevalence_block ) %>%
  arrange(block_r)

#######################################################
# Calculate Rao diversity at each block. 
product_results = list()

for (i in 1:block_n) {
  
  # Subset the data for the current block
  block_subset <- measles_path1 %>%
    mutate(fraction_mirrored = fraction) %>%
    ungroup() %>%
    filter(block_r == i) %>%
    dplyr::select(fraction_mirrored, fraction)
  
  # Get unique combinations of pathogen prevalences 
  fractions <- block_subset$fraction
  unique_combinations <- t(combn(fractions, 2, simplify = TRUE))  # Get pairs (no duplicates)
  
  # Compute products for each pair
  products <- apply(unique_combinations, 1, prod)
  
  products_df <- data.frame(
    block_r = i, 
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
  group_by(block_r) %>%
  summarize(across(product, ~sum(.x)))
head(block_prevalence_final)

# Calculate expected rao diversity for a given block.
block_subset = measles_path1 %>% 
  mutate(even_prevalence_mirrored = even_prevalence) %>%
  ungroup() %>% filter(block_r == 1) %>%
  dplyr::select(even_prevalence_mirrored, even_prevalence)

even_prevalences = block_subset$even_prevalence
unique_combinations <- t(combn(even_prevalences, 2, simplify = TRUE))  # Get pairs (no duplicates)

# Compute products for each pair
products <- apply(unique_combinations, 1, prod)
null_rao = sum(products)

# Compare observed rao to expected rao and add gps data. 
method1 = block_prevalence_final %>%
  mutate(rao = product/null_rao) %>%
  left_join(gps_dat, by = "block_r")
summary(method1$rao)

#######################################################
#######################################################
# Method 2: Population-level denominator and assess STH overall
parasite_numer = disease_dat %>%
  pivot_longer(cols=c('al', 'tt', 'hw', 'giar', 'poscr', 'poseh', 'sth'),
               names_to='pathogen',
               values_to='presence') %>%
  group_by(block, pathogen) %>%
  summarize(across(presence, ~sum(.x, na.rm = TRUE))) %>%
  filter(pathogen == "sth")

# Number of non-NA measurements assessed total by pathogen 
parasite_denom = disease_dat %>%
  pivot_longer(cols=c('al', 'tt', 'hw', 'giar', 'poscr', 'poseh', 'sth'),
               names_to='pathogen',
               values_to='presence') %>%
  group_by(pathogen) %>% # assess by overall prevalence in population
  summarise(non_na_count = sum(!is.na(presence))) %>%
  filter(pathogen == "sth")

# Join together and calculate fraction prevalence and fraction if disease was distributed evenly amongst blocks. 
parasite_prevalence_block = left_join(parasite_denom, parasite_numer, by = c("pathogen")) %>%
  mutate(fraction = presence/non_na_count ) %>% # fraction = proportion of total pathogen prevalence accounted for by each block
  mutate(block_r = block) %>% dplyr::select(-block) %>% #specify that the blocks here are public
  ungroup() %>%
  group_by(pathogen) %>%
  mutate(pop_presence = sum(presence), even_prevalence = (pop_presence/non_na_count)/block_n) %>%
  dplyr::select(-non_na_count)
head(parasite_prevalence_block)

# Join measles vaccination and STH data. 
measles_path2 = rbind(parasite_prevalence_block, measles_prevalence_block ) %>%
  arrange(block_r)

#######################################################
# Calculate Rao diversity at each block. 
product_results = list()

for (i in 1:block_n) {
  
  # Subset the data for the current block
  block_subset <- measles_path2 %>%
    mutate(fraction_mirrored = fraction) %>%
    ungroup() %>%
    filter(block_r == i) %>%
    dplyr::select(fraction_mirrored, fraction)
  
  # Get unique combinations of pathogen prevalences 
  fractions <- block_subset$fraction
  unique_combinations <- t(combn(fractions, 2, simplify = TRUE))  # Get pairs (no duplicates)
  
  # Compute products for each pair
  products <- apply(unique_combinations, 1, prod)
  
  products_df <- data.frame(
    block_r = i, 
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
  group_by(block_r) %>%
  summarize(across(product, ~sum(.x)))
head(block_prevalence_final)

# Calculate expected rao diversity for a given block.
block_subset = measles_path2 %>% 
  mutate(even_prevalence_mirrored = even_prevalence) %>%
  ungroup() %>% filter(block_r == 1) %>%
  dplyr::select(even_prevalence_mirrored, even_prevalence)

even_prevalences = block_subset$even_prevalence
unique_combinations <- t(combn(even_prevalences, 2, simplify = TRUE))  # Get pairs (no duplicates)

# Compute products for each pair
products <- apply(unique_combinations, 1, prod)
null_rao = sum(products)

# Compare observed rao to expected rao and add gps data. 
method2 = block_prevalence_final %>%
  mutate(rao = product/null_rao) %>%
  left_join(gps_dat, by = "block_r")
summary(method2$rao)


#######################################################
#######################################################
# Method 3: Pathogens-specific denominator and assess each STH independently. 

# Number of non-NA measurements assessed total by pathogen 
parasite_denom = disease_dat %>%  filter(tr == "Control") %>%
  pivot_longer(cols=c('al', 'tt', 'hw', 'giar', 'poscr', 'poseh', 'sth'),
               names_to='pathogen',
               values_to='presence') %>%
  group_by(pathogen) %>% # assess by overall prevalence in population
  summarise(non_na_count = sum(presence, na.rm = TRUE)) %>%
  filter(pathogen != "sth" & pathogen != "giar" & pathogen != "poscr" & pathogen != "poseh")
head(parasite_denom)

# Number of total parasite instances by block
parasite_numer = disease_dat %>%
  filter(tr == "Control") %>%
  pivot_longer(cols=c('al', 'tt', 'hw', 'giar', 'poscr', 'poseh', 'sth'),
               names_to='pathogen',
               values_to='presence') %>%
  group_by(block, pathogen) %>%
  summarize(across(presence, ~sum(.x, na.rm = TRUE))) %>%
  filter(pathogen != "sth" & pathogen != "giar" & pathogen != "poscr" & pathogen != "poseh")

# Join together and calculate fraction unvaccinated and fraction unvaccinated if disease was distributed evenly amongst blocks. 
parasite_prevalence_block = left_join(parasite_denom, parasite_numer, by = c("pathogen")) %>%
  mutate(fraction = presence/non_na_count ) %>% # fraction = proportion of total prevalence accounted for by each block
  mutate(block_r = block) %>% dplyr::select(-block) %>%
  ungroup() %>%
  group_by(pathogen) %>%
  mutate(pop_presence = sum(presence), even_prevalence = 1/block_n) %>%
  dplyr::select(-non_na_count) 

# Measles unvaccinated. 
measles_denom_block = vax %>%
  group_by(block_r) %>%
  summarise(non_na_count = sum(!is.na(measles))) %>%
  mutate(pathogen = "measles")

measles_numer_block = vax %>%
  group_by(block_r) %>%
  summarize(across(measles, ~sum(.x, na.rm = TRUE))) %>%
  mutate(presence = measles, pathogen = "measles") %>%
  dplyr::select(-measles)

measles_prevalence_block = left_join(measles_denom_block, measles_numer_block, by = c("pathogen", "block_r")) %>%
  mutate(unvaccinated = non_na_count - presence) %>%
  dplyr::select(-presence) %>%
  mutate(total_assessed = sum(non_na_count), pop_presence = sum(unvaccinated)) %>%
  mutate(presence = unvaccinated) %>%
  mutate(fraction = unvaccinated/pop_presence, even_prevalence = 1/block_n) %>%
  dplyr::select(pathogen, block_r, fraction, even_prevalence, pop_presence, presence)
head(measles_prevalence_block)

### Join measles and STH 
measles_path3 = rbind(parasite_prevalence_block, measles_prevalence_block ) %>%
  arrange(block_r)

#######################################################
# Calculate Rao diversity at each block. 
product_results = list()

for (i in 1:block_n) {
  
  # Subset the data for the current block
  block_subset <- measles_path3 %>%
    mutate(fraction_mirrored = fraction) %>%
    ungroup() %>%
    filter(block_r == i) %>%
    dplyr::select(fraction_mirrored, fraction)
  
  # Get unique combinations of pathogen prevalences 
  fractions <- block_subset$fraction
  unique_combinations <- t(combn(fractions, 2, simplify = TRUE))  # Get pairs (no duplicates)
  
  # Compute products for each pair
  products <- apply(unique_combinations, 1, prod)
  
  products_df <- data.frame(
    block_r = i, 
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
  group_by(block_r) %>%
  summarize(across(product, ~sum(.x)))
head(block_prevalence_final)

# Calculate expected rao diversity for a given block.
block_subset = measles_path3 %>% 
  mutate(even_prevalence_mirrored = even_prevalence) %>%
  ungroup() %>% filter(block_r == 1) %>%
  dplyr::select(even_prevalence_mirrored, even_prevalence)

even_prevalences = block_subset$even_prevalence
unique_combinations <- t(combn(even_prevalences, 2, simplify = TRUE))  # Get pairs (no duplicates)

# Compute products for each pair
products <- apply(unique_combinations, 1, prod)
null_rao = sum(products)

# Compare observed rao to expected rao and add gps data. 
method3 = block_prevalence_final %>%
  mutate(rao = product/null_rao) %>%
  left_join(gps_dat, by = "block_r")
summary(method3$rao)

#######################################################
#######################################################
# Method 4: Pathogens-specific denominator and assess STH overall. 
parasite_denom = disease_dat %>%
  pivot_longer(cols=c('al', 'tt', 'hw', 'giar', 'poscr', 'poseh', 'sth'),
               names_to='pathogen',
               values_to='presence') %>%
  group_by(pathogen) %>% # assess by overall prevalence in population
  summarise(non_na_count = sum(presence, na.rm = TRUE)) %>%
  filter(pathogen == "sth")

# Number of total parasite instances by block
parasite_numer = disease_dat %>%
  pivot_longer(cols=c('al', 'tt', 'hw', 'giar', 'poscr', 'poseh', 'sth'),
               names_to='pathogen',
               values_to='presence') %>%
  group_by(block, pathogen) %>%
  summarize(across(presence, ~sum(.x, na.rm = TRUE))) %>%
  filter(pathogen == "sth")

# Join together and calculate fraction unvaccinated and fraction unvaccinated if disease was distributed evenly amongst blocks. 
parasite_prevalence_block = left_join(parasite_denom, parasite_numer, by = c("pathogen")) %>%
  mutate(fraction = presence/non_na_count ) %>% # fraction = proportion of total prevalence accounted for by each block
  mutate(block_r = block) %>% dplyr::select(-block) %>%
  ungroup() %>%
  group_by(pathogen) %>%
  mutate(pop_presence = sum(presence), even_prevalence = 1/block_n) %>%
  dplyr::select(-non_na_count) 

### Join measles and STH 
measles_path4 = rbind(parasite_prevalence_block, measles_prevalence_block ) %>%
  arrange(block_r)

#######################################################
# Calculate Rao diversity at each block. 
product_results = list()

for (i in 1:block_n) {
  
  # Subset the data for the current block
  block_subset <- measles_path4 %>%
    mutate(fraction_mirrored = fraction) %>%
    ungroup() %>%
    filter(block_r == i) %>%
    dplyr::select(fraction_mirrored, fraction)
  
  # Get unique combinations of pathogen prevalences 
  fractions <- block_subset$fraction
  unique_combinations <- t(combn(fractions, 2, simplify = TRUE))  # Get pairs (no duplicates)
  
  # Compute products for each pair
  products <- apply(unique_combinations, 1, prod)
  
  products_df <- data.frame(
    block_r = i, 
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
  group_by(block_r) %>%
  summarize(across(product, ~sum(.x)))
head(block_prevalence_final)

# Calculate expected rao diversity for a given block.
block_subset = measles_path4 %>% 
  mutate(even_prevalence_mirrored = even_prevalence) %>%
  ungroup() %>% filter(block_r == 1) %>%
  dplyr::select(even_prevalence_mirrored, even_prevalence)

even_prevalences = block_subset$even_prevalence
unique_combinations <- t(combn(even_prevalences, 2, simplify = TRUE))  # Get pairs (no duplicates)

# Compute products for each pair
products <- apply(unique_combinations, 1, prod)
null_rao = sum(products)

# Compare observed rao to expected rao and add gps data. 
method4 = block_prevalence_final %>%
  mutate(rao = product/null_rao) %>%
  left_join(gps_dat, by = "block_r")
summary(method4$rao)

#######################################################
# Map methods visually.
plot_list <- list()
methods = list(method1 = method1, method2 = method2, method3 = method3, method4 = method4)

for(i in seq_along(methods)){

  method_df = methods[[i]]
  
  #Retriece map
  admin_b_study <- get_map("district")
  
  dbgps_block = method_df %>% 
    mutate(lat = med_qgpslat, lon = med_qgpslong) %>%
    dplyr::select(block_r, lon, lat) %>%
    dplyr::distinct()  %>% mutate(block = block_r) %>%
    dplyr::select(-block_r)
  
  dbgps = method_df  %>%
    mutate(lat = med_qgpslat, lon = med_qgpslong) %>%
    ungroup() %>%
    dplyr::select(block_r, rao, lat, lon) %>%
    distinct() %>% mutate(block = block_r)  %>%
    dplyr::select(-block_r)
  
  # Create bonding box from the shapefile. 
  b_boxgrid <- st_make_grid(admin_b_study,
                            n=c(100,100), #this is the number of rows and col to split the shapefile into. 
                            what = "centers" #this means that the function will return the center points of each grid, alternatively the shape file would be returned. 
  )
  
  # Transform cluster centroids into shape file. 
  dbgps_sf_utm = dbgps_block %>%
    ungroup() %>%
    st_as_sf(coords = c("lon", "lat"), crs=4326) %>% # crs=4326 specifies that lat and long are coordinates
    dplyr::select(geometry) %>%  
    st_transform("+proj=utm +zone=46 +datum=WGS84 +units=km") # transforms the spatial data from WGS84 coordinates (longitude and latitude) to UTM coordinates
  
  # Identify a buffer of 10 km (based on Arnold et al. 2024).
  cl_buff <- st_buffer(dbgps_sf_utm, dist=10) %>%  # creates a buffer of 10km around each center 
    summarise(geometry = st_union(geometry)) %>%  # identify their union, then convert to a single polygon that merges overlapping areas of the buffers into one continuous polygon.
    st_cast("POLYGON") %>% # set the CRS back to WGS84 lat and long coordinates 
    st_transform(crs=4326) # this transforms the geometry back to the WGS84 coordinate reference system (EPSG:4326), which uses degrees of latitude and longitude. 
  
  # Fit the model 
  b_fit_rao <- spaMM::fitme(rao ~  lat + lon + Matern(1|lat + lon), # Matern spatial random effect which is fixed 
                            data = dbgps,
                            family = gaussian(link = "identity")) 
  # if you do not specify Matern parameters, spaMM defaults to v = .5 (exponential decay of smoothness)
  # ϕ is the scale parameter, which controls the distance over which the correlation decays
  # Bessel function ensures covariance declines with distance between points, gamma function ensures normalization
  print(summary(b_fit_rao))
  
  #outputs nu and rho parameters, nu indiciates spatial smoothness, rho indicates spatial influence for the correlations modeled by the Matern function.
  plot_materncor <- plot_matern_corr(b_fit_rao) 
  print(plot_materncor)
  
  # this function predicts the response variable = pred and the variance = pred_var over the grid delineated earlier for each shapefile center. 
  b_preds_rao <- get_grid_preds(input_grid=b_boxgrid, 
                                spamm_model_fit = b_fit_rao)
  b_preds_rao_coords <- st_coordinates(b_preds_rao)
  head(b_preds_rao_coords ) # converts shape file centers back to coordinates.
  
  b_preds_rao_raster <- points_to_raster( #for each of the 100 x 100 gridlines, 
    x = b_preds_rao_coords[,1],
    y = b_preds_rao_coords[,2],
    z = b_preds_rao$pred, # was multiplied by 100 before 
    mask1 = admin_b_study,
    mask2 = cl_buff,
    crop1 = admin_b_study
  )
  
  b_preds_rao_raster2 <- raster_to_tibble(b_preds_rao_raster)
  print(head(b_preds_rao_raster2 ))

map_rao <- ggplot(data= b_preds_rao_raster2 %>% filter(value > 1)) + 
  geom_tile(aes(x=x,y=y,fill=value), na.rm=TRUE) +
  ggtitle("Method", i) +
  coord_sf(crs = 4326) +
  scale_fill_viridis(option = "D", direction = 1,
                     limits = c(0, max(b_preds_rao_raster2$value)),
                     na.value = NA,
                     breaks = seq(0, 3,by= .5),
                     guide=guide_colorbar(title="Rao diversity", 
                                          title.position = "top",
                                          title.hjust = 0.5,
                                          direction="horizontal",
                                          label.position = "bottom",
                                          label.hjust = 0.5,
                                          barheight=unit(10,"pt"),
                                          barwidth=unit(200,"pt"),
                                          ticks.colour = "white",
                                          ticks.linewidth = 1,
                                          frame.colour = "white"
                     )
  ) +
  labs(x="Latitude",y="Longitude") +
  xlim(c(89.65, 91)) +
  ylim(c(23.7, 25)) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    plot.tag = element_text(face="bold",size=16)
  )  

  print(map_rao)
  
  plot_list[[i]] = map_rao
} 

method_plot <- plot_grid(plotlist = plot_list, ncol = 2)
method_plot

#######################################################
# Compare method efficiency. 
efficiency_list <- list()
methods = list(method1 = method1, method2 = method2, method3 = method3, method4 = method4)

for(i in seq_along(methods)){
  
  method_df = methods[[i]]
  compare_strategy = left_join(measles_path1, method_df, by = "block_r")
  
  # Measles strategy 
  measles_motivated = compare_strategy %>% 
  filter(pathogen == "measles") %>%
  arrange(-fraction) %>% # Arrange from highest prevalence block to lowest 
  mutate(total_fraction = sum(fraction)) %>%
  mutate(cum = cumsum(fraction)) %>%
  mutate(target = cum/total_fraction) %>%
  mutate(block_label = seq(1, block_n, 1))
  
  rao_measles_motivated = compare_strategy %>% 
  filter(pathogen == "measles") %>%
  arrange(-rao) %>%
  mutate(total_fraction = sum(fraction)) %>%
  mutate(cum = cumsum(fraction)) %>%
  mutate(target = cum/total_fraction) %>%
  mutate(block_label = seq(1, block_n, 1))
  
  measles = ggplot(data = measles_motivated, aes(x = block_label/block_n, y = target)) +
  geom_point(aes(col = "Measles targeted"), cex = 2) +
  geom_point(data = rao_measles_motivated, aes(x = block_label/block_n, y = target, col = "Rao targeted"), cex = 2) + 
  theme_bw() +
  xlab("Percent blocks targeted") +
  ylab("Percent vaccinated") +
  scale_color_manual(values = c("Measles targeted" = "slategray2", "Rao targeted" = "slategray4")) +
  guides(color =guide_legend(title="Block prioritization strategy")) +
  geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
  ggtitle("Measles")+
  theme(legend.position = "bottom")
  
  # Ascaris strategy
  ascaris_motivated = compare_strategy %>% 
  filter(pathogen == "al") %>%
  arrange(-fraction) %>%
  mutate(total_fraction = sum(fraction)) %>%
  mutate(cum = cumsum(fraction)) %>%
  mutate(target = cum/total_fraction) %>%
  mutate(block_label = seq(1, block_n, 1))
  
  rao_ascaris_motivated = compare_strategy %>% 
  filter(pathogen == "al") %>%
  arrange(-rao) %>%
  mutate(total_fraction = sum(fraction)) %>%
  mutate(cum = cumsum(fraction)) %>%
  mutate(target = cum/total_fraction) %>%
  mutate(block_label = seq(1, block_n, 1))
  
  ascaris = ggplot(data = ascaris_motivated, aes(x = block_label/block_n, y = target)) +
  geom_point(aes(col = "Ascaris targeted"), cex = 2) +
  geom_point(data = rao_ascaris_motivated, aes(x = block_label/block_n, y = target, col = "Rao targeted"), cex = 2) + 
  theme_bw() +
  xlab("Percent blocks targeted") +
  ylab("Percent disease targeted") +
  scale_color_manual(values = c("Ascaris targeted" = "slategray2", "Rao targeted" = "slategray4")) +
  guides(color =guide_legend(title="Block prioritization strategy")) +
  geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
  ggtitle("Ascaris")+
  theme(legend.position = "bottom")
  
  # T. trichuris strategy
  trichurus_motivated = compare_strategy %>% 
  filter(pathogen == "tt") %>%
  arrange(-fraction) %>%
  mutate(total_fraction = sum(fraction)) %>%
  mutate(cum = cumsum(fraction)) %>%
  mutate(target = cum/total_fraction) %>%
  mutate(block_label = seq(1, block_n, 1))
  
  rao_trichurus_motivated = compare_strategy %>% 
  filter(pathogen == "tt") %>%
  arrange(-rao) %>%
  mutate(total_fraction = sum(fraction)) %>%
  mutate(cum = cumsum(fraction)) %>%
  mutate(target = cum/total_fraction) %>%
  mutate(block_label = seq(1, block_n, 1))
  
  trichurus = ggplot(data = trichurus_motivated, aes(x = block_label/block_n, y = target)) +
  geom_point(aes(col = "T. trichuris targeted"), cex = 2) +
  geom_point(data = rao_trichurus_motivated, aes(x = block_label/block_n, y = target, col = "Rao targeted"), cex = 2) + 
  theme_bw() +
  xlab("Percent blocks targeted") +
  ylab("Percent disease targeted") +
  scale_color_manual(values = c("T. trichuris targeted" = "slategray2", "Rao targeted" = "slategray4")) +
  guides(color =guide_legend(title="Block prioritization strategy")) +
  geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
  ggtitle("T. trichuris")+
  theme(legend.position = "bottom")
  
  # Hookworm strategy
  hookworm_motivated = compare_strategy %>% 
  filter(pathogen == "hw") %>%
  arrange(-fraction) %>%
  mutate(total_fraction = sum(fraction)) %>%
  mutate(cum = cumsum(fraction)) %>%
  mutate(target = cum/total_fraction) %>%
  mutate(block_label = seq(1, block_n, 1))
  
  rao_hookworm_motivated = compare_strategy %>% 
  filter(pathogen == "hw") %>%
  arrange(-rao) %>%
  mutate(total_fraction = sum(fraction)) %>%
  mutate(cum = cumsum(fraction)) %>%
  mutate(target = cum/total_fraction) %>%
  mutate(block_label = seq(1, block_n, 1))
  
  hookworm = ggplot(data = hookworm_motivated, aes(x = block_label/block_n, y = target)) +
  geom_point(aes(col = "Hookworm targeted"), cex = 2) +
  geom_point(data = rao_hookworm_motivated , aes(x = block_label/block_n, y = target, col = "Rao targeted"), cex = 2) + 
  theme_bw() +
  xlab("Percent blocks targeted") +
  ylab("Percent disease targeted") +
  scale_color_manual(values = c("Hookworm targeted" = "slategray2", "Rao targeted" = "slategray4")) +
  guides(color =guide_legend(title="Block prioritization strategy")) +
  geom_abline(slope=1, intercept = 0, lwd =1, lty = 2) +
  ggtitle("Hookworm")+
  theme(legend.position = "bottom")
  
  four_path_plot = plot_grid(measles, ascaris, trichurus, hookworm)
  efficiency_list[[i]] = four_path_plot 
}

# Plot efficiency of single-pathogen strategies vs rao strategies. 
method1_efficiency <- plot_grid(efficiency_list = efficiency_list[[1]], ncol = 2)
method1_efficiency 
method2_efficiency <- plot_grid(efficiency_list = efficiency_list[[2]], ncol = 2)
method2_efficiency
method3_efficiency <- plot_grid(efficiency_list = efficiency_list[[3]], ncol = 2)
method3_efficiency
method4_efficiency <- plot_grid(efficiency_list = efficiency_list[[4]], ncol = 2)
method4_efficiency


###############################################
# Compare distances between interventions. 
distance_list <- list()
methods = list(method1 = method1, method2 = method2, method3 = method3, method4 = method4)

for(m in seq_along(methods)){
  
  method_df = methods[[m]]
  
 ### loop 
 results <- data.frame(
  set_size = integer(),
  tsp_distance = numeric()
 )

sets = seq(10, 90, 10)
for(k in sets){
  
  coordinates = method_df %>% 
    mutate(lat = med_qgpslat, lon = med_qgpslong) %>%
    arrange(-rao)
  
  coordinates = coordinates[1:k,]
  
  haversine <- function(lat1, lon1, lat2, lon2) {
    R <- 6371  # Earth radius in kilometers
    delta_lat <- (lat2 - lat1) * pi / 180
    delta_lon <- (lon2 - lon1) * pi / 180
    a <- sin(delta_lat / 2)^2 +
      cos(lat1 * pi / 180) * cos(lat2 * pi / 180) * sin(delta_lon / 2)^2
    c <- 2 * atan2(sqrt(a), sqrt(1 - a))
    R * c
  }
  
  n <- nrow(coordinates)
  distance_matrix <- matrix(0, n, n)
  for (i in 1:n) {
    for (j in 1:n) {
      distance_matrix[i, j] <- haversine(
        coordinates$lat[i], coordinates$lon[i],
        coordinates$lat[j], coordinates$lon[j]
      )
    }
  }
  
  # Modify the distance matrix for Open TSP
  # Add a dummy node with distances of 0
  open_distance_matrix <- cbind(distance_matrix, 0)  # Add a column for dummy node
  open_distance_matrix <- rbind(open_distance_matrix, 0)  # Add a row for dummy node
  
  # Convert to an ATSP object
  open_tsp_problem <- ATSP(open_distance_matrix)
  
  # Solve the Open TSP
  solution <- solve_TSP(open_tsp_problem, method = "nearest_insertion")
  
  # Interpret the result, excluding the dummy node
  open_path <- as.integer(solution)
  open_path <- open_path[open_path <= n]  # Exclude the dummy node
  
  tsp_distance <- sum(
    sapply(1:(length(open_path) - 1), function(i) {
      distance_matrix[open_path[i], open_path[i + 1]]
    })
  )
  
  # Append to results
  results <- rbind(results, data.frame(
    set_size = k,
    tsp_distance = tsp_distance
  ))
}
   distance_list[[m]] = results %>%
     mutate(method = m)
}
 
distance_final <- do.call(rbind, distance_list)

ggplot(data = distance_final, aes(x = set_size, y= tsp_distance, col = as.character(method))) +
  geom_line(lwd = 1.7) +
  xlim(c(10, 90)) +
  ylab('Shortest possible distance traveled (km)') +
  xlab('Ranked blocks targeted') +theme_bw() +
  guides(color =guide_legend(title="Block prioritization strategy"))  +
  theme(
    legend.position = "bottom") 
