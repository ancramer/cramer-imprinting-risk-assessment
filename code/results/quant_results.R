#### load in packages ##########################################################
library(tidyverse)
library(here)

##### load in data #############################################################
county_risk <- read.csv(here("data", "processed-data", "map_data_numbers.csv"))

# load county-level vulnerability data
map_data <- read.csv(here("data", 
                          "processed-data", 
                          "map_data_numbers.csv"))

# fix fips to 5-character strings
map_data <- map_data %>%
  mutate(fips = str_pad(as.character(fips), width = 5, pad = "0"))


# load county population totals
county_pop_totals <- read.csv(here("data", "processed-data", "county_pop_totals.csv")) %>%
  mutate(fips = sprintf("%05d", as.integer(county_fips.x))) %>%
  select(fips, county_total)


# join population to vulnerability data
map_data_pop <- map_data %>%
  left_join(county_pop_totals, by = "fips") %>%
  rename(county_pop = county_total)

# calculate weighted average percent vulnerable, group by state
# create state fips column from first 2 digists of county fips
map_data_pop <- map_data_pop %>%
  mutate(state_fips = substr(fips, 1, 2))

#### find risk for a specific county ###########################################
county_risk |> 
  filter(fips == "12119") |> 
  glimpse()

# find number of counties that are at a risk of 0.30 or greater
county_risk |> 
  filter(risk_severe_H5 > 0.35) |> 
  nrow()/3222

county_risk |> 
  filter(risk_severe_H7 > 0.35) |> 
  nrow()/3222

# highest-risk counties (Group 1)
top_group1_counties <- map_data_pop %>%
  select(fips, county_pop, risk_unprot_H5) %>%
  arrange(desc(risk_unprot_H5)) %>%
  slice_head(n = 10)

top_group1_counties

# lowest-risk counties (Group 1)
bottom_group1_counties <- map_data_pop %>%
  select(fips, county_pop, risk_unprot_H5) %>%
  arrange(risk_unprot_H5) %>%
  slice_head(n = 10)

bottom_group1_counties

# highest-risk counties (Group 2)
top_group2_counties <- map_data_pop %>%
  select(fips, county_pop, risk_unprot_H7) %>%
  arrange(desc(risk_unprot_H7)) %>%
  slice_head(n = 10)

top_group2_counties

# lowest-risk counties (Group 2)
bottom_group2_counties <- map_data_pop %>%
  select(fips, county_pop, risk_unprot_H7) %>%
  arrange(risk_unprot_H7) %>%
  slice_head(n = 20)

bottom_group2_counties
names(map_data_pop)


#### Vulnerability maps results ################################################

#### calculate weighted average percent vulnerable, group by state
# create state fips column from first 2 digists of county fips
map_data_pop <- map_data_pop %>%
  mutate(state_fips = substr(fips, 1, 2))

state_weighted_vul <- map_data_pop %>%
  group_by(state_fips) %>%
  summarise(
    group1_weighted = sum(risk_unprot_H5 * county_pop, na.rm = TRUE) / sum(county_pop, na.rm = TRUE),
    group2_weighted = sum(risk_unprot_H7 * county_pop, na.rm = TRUE) / sum(county_pop, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    group1_weighted = group1_weighted,
    group2_weighted = group2_weighted
  )

state_lookup <- data.frame(
  state_fips = c("01","02","04","05","06","08","09","10","11","12","13","15","16","17","18","19",
                 "20","21","22","23","24","25","26","27","28","29","30","31","32","33","34",
                 "35","36","37","38","39","40","41","42","44","45","46","47","48","49","50",
                 "51","53","54","55","56"),
  state_abbr = c("AL","AK","AZ","AR","CA","CO","CT","DE","DC","FL","GA","HI","ID","IL","IN","IA",
                 "KS","KY","LA","ME","MD","MA","MI","MN","MS","MO","MT","NE","NV","NH","NJ","NM",
                 "NY","NC","ND","OH","OK","OR","PA","RI","SC","SD","TN","TX","UT","VT","VA","WA",
                 "WV","WI","WY")
)

state_weighted_vul <- state_weighted_vul %>%
  left_join(state_lookup, by = "state_fips") %>%
  select(state_abbr, everything())

# sort states by Group 1 weighted vulnerability (high to low)
state_sorted_group1 <- state_weighted_vul %>%
  arrange(desc(group1_weighted))

state_sorted_group1

# sort states by Group 2 weighted vulnerability (high to low)
state_sorted_group2 <- state_weighted_vul %>%
  arrange(desc(group2_weighted))

state_sorted_group2


# national avg, weighted by pop
national_weighted_vul <- map_data_pop %>%
  mutate(state_fips = substr(fips, 1, 2)) %>%

  # Exclude Puerto Rico; retain DC as part of the national population
  filter(state_fips != "72") %>%

  summarise(
    group1_national = weighted.mean(
      risk_unprot_H5,
      w = county_pop,
      na.rm = TRUE
    ),
    group2_national = weighted.mean(
      risk_unprot_H7,
      w = county_pop,
      na.rm = TRUE
    )
  )

national_weighted_vul

#### Severe risk maps results ##################################################
# Add county and state names
county_names <- usmap::us_map(regions = "counties") %>%
  sf::st_drop_geometry() %>%
  transmute(
    fips = str_pad(as.character(fips), width = 5, pad = "0"),
    county = county,
    state = abbr
  ) %>%
  distinct(fips, .keep_all = TRUE)

# Find the highest- and lowest-risk counties for severe Group 1 disease
group1_extremes <- map_data_pop %>%
  left_join(county_names, by = "fips") %>%
  filter(!is.na(risk_severe_H5)) %>%
  slice_min(risk_severe_H5, n = 1, with_ties = FALSE) %>%
  bind_rows(
    map_data_pop %>%
      left_join(county_names, by = "fips") %>%
      filter(!is.na(risk_severe_H5)) %>%
      slice_max(risk_severe_H5, n = 1, with_ties = FALSE)
  ) %>%
  arrange(desc(risk_severe_H5)) %>%
  select(county, state, fips, risk_severe_H5) %>%
  mutate(percent = risk_severe_H5 * 100)

group1_extremes

# at the national level
national_severe_risk <- map_data_pop %>%
  summarise(
    group1 = weighted.mean(
      risk_severe_H5,
      w = county_pop,
      na.rm = TRUE
    ),
    group2 = weighted.mean(
      risk_severe_H7,
      w = county_pop,
      na.rm = TRUE
    )
  ) %>%
  pivot_longer(
    everything(),
    names_to = "group",
    values_to = "proportion"
  ) %>%
  mutate(
    group = recode(
      group,
      group1 = "Group 1",
      group2 = "Group 2"
    ),
    percent = proportion * 100
  )

national_severe_risk

# find counties
county_risk_difference <- map_data_pop %>%
  left_join(county_names, by = "fips") %>%
  filter(
    !is.na(risk_severe_H5),
    !is.na(risk_severe_H7)
  ) %>%
  mutate(
    # Absolute difference in risk
    risk_difference = risk_severe_H7 - risk_severe_H5,
    
    # Absolute difference expressed in percentage points
    risk_difference_pp = risk_difference * 100,
    
    # Relative percent increase from Group 1 to Group 2
    relative_increase_percent =
      (risk_severe_H7 - risk_severe_H5) /
      risk_severe_H5 * 100
  )

# percent of counties higher for group 2 risk
county_comparison_summary <- county_risk_difference %>%
  summarise(
    counties_compared = n(),
    
    counties_higher_group2 =
      sum(risk_severe_H7 > risk_severe_H5),
    
    percent_higher_group2 =
      mean(risk_severe_H7 > risk_severe_H5) * 100,
    
    counties_higher_group1 =
      sum(risk_severe_H5 > risk_severe_H7),
    
    counties_equal =
      sum(risk_severe_H5 == risk_severe_H7)
  )

county_comparison_summary

# average county level diff between groups
risk_difference_test <- t.test(
  county_risk_difference$risk_difference_pp,
  conf.level = 0.95
)

county_difference_summary <- tibble(
  mean_increase_pp =
    mean(county_risk_difference$risk_difference_pp),
  
  lower_95_ci =
    risk_difference_test$conf.int[1],
  
  upper_95_ci =
    risk_difference_test$conf.int[2],
  
  median_increase_pp =
    median(county_risk_difference$risk_difference_pp),
  
  minimum_difference_pp =
    min(county_risk_difference$risk_difference_pp),
  
  maximum_difference_pp =
    max(county_risk_difference$risk_difference_pp)
)

county_difference_summary

county_difference_summary %>%
  select(
    mean_increase_pp,
    lower_95_ci,
    upper_95_ci,
    median_increase_pp,
    minimum_difference_pp,
    maximum_difference_pp
  ) %>%
  print(width = Inf)

# which counties are group 1 higher risk
county_risk_difference %>%
  filter(risk_difference_pp <= 0) %>%
  arrange(risk_difference_pp) %>%
  select(
    county,
    state,
    risk_severe_H5,
    risk_severe_H7,
    risk_difference_pp
  )


# areas where there's more difference
state_difference_summary <- county_risk_difference %>%
  group_by(state) %>%
  summarise(
    counties = n(),
    
    mean_group1_risk =
      mean(risk_severe_H5) * 100,
    
    mean_group2_risk =
      mean(risk_severe_H7) * 100,
    
    mean_difference_pp =
      mean(risk_difference_pp),
    
    median_difference_pp =
      median(risk_difference_pp),
    
    percent_counties_higher_group2 =
      mean(risk_severe_H7 > risk_severe_H5) * 100,
    
    .groups = "drop"
  ) %>%
  arrange(desc(mean_difference_pp))

state_difference_summary

state_difference_summary %>%
  slice_head(n = 10) %>%
  print(width = Inf)

risk_difference_extremes %>%
  print(n = 20, width = Inf)


#### Median age results ########################################################

# read in data (this is the same as in figs_for_supp.R)
here()
age2 <- read.csv(here("data", "processed-data", "ACSST5Y2023.S0101-Data.csv"))
names(age2)

# take off first row
age2 <- age2[-1, ]

# clean and prepare median age
age2_median <- age2 %>%
  select(GEO_ID, NAME, median_age = S0101_C01_032E) %>%
  mutate(
    median_age = as.numeric(median_age),
    fips = stringr::str_pad(substr(GEO_ID, 10, 14), width = 5, pad = "0")
  )
names(age2_median)

# get properly formatted county data
us_counties <- us_map(regions="counties") # county shapefiles for plotting
us_counties

# join median age to counties
plot_data <- left_join(us_counties, age2_median, by = "fips")

# sort data to find youngest and oldest median counties
# youngest counties
plot_data %>%
  filter(!is.na(median_age)) %>%
  arrange(median_age) %>%
  slice(1:10) %>%
  select(NAME, abbr, median_age)

# oldest counties
plot_data %>%
  filter(!is.na(median_age)) %>%
  arrange(desc(median_age)) %>%
  slice(1:10) %>%
  select(NAME, abbr, median_age)

# calcualted oldest and youngest states
state_median_age <- plot_data %>%
  filter(!is.na(median_age)) %>%
  group_by(abbr) %>%
  summarise(
    state_median_age = median(median_age),
    .groups = "drop"
  )

# pull youngest state
youngest_state <- state_median_age %>%
  slice_min(state_median_age, n = 1)

youngest_state

# pull oldest state
oldest_state <- state_median_age %>%
  slice_max(state_median_age, n = 1)

oldest_state

utah_maine_age_summary <- plot_data %>%
  filter(
    abbr %in% c("UT", "ME"),
    !is.na(median_age)
  ) %>%
  group_by(abbr) %>%
  summarise(
    median_county_age = median(median_age),
    youngest_county = NAME[which.min(median_age)],
    youngest_age = min(median_age),
    oldest_county = NAME[which.max(median_age)],
    oldest_age = max(median_age),
    .groups = "drop"
  )

utah_maine_age_summary

county_age_results <- age2[-1, ] %>%
  transmute(
    county = NAME,
    fips = str_sub(GEO_ID, -5),
    median_age = as.numeric(S0101_C01_032E),
    plus_minus = as.numeric(S0101_C01_032M)
  )

county_age_results %>%
  filter(
    county %in% c(
      "Madison County, Idaho",
      "Loving County, Texas"
    )
  )

#### Comorbidity results #######################################################

# Load county-level risk and median-age data
age_comorb_risksev <- read.csv(
  here(
    "data",
    "processed-data",
    "age_comorb_risksev.csv"
  )
) |>
  mutate(
    fips = stringr::str_pad(
      as.character(fips),
      width = 5,
      pad = "0"
    ),
    median_age = as.numeric(median_age),
    risk_comorb = as.numeric(risk_comorb)
  )

# Load county populations
county_pop_totals <- read.csv(
  here(
    "data",
    "processed-data",
    "county_pop_totals.csv"
  )
) |>
  transmute(
    fips = stringr::str_pad(
      as.character(county_fips.x),
      width = 5,
      pad = "0"
    ),
    county_pop = as.numeric(county_total)
  )

# Get county and state names
county_names <- usmap::us_map(regions = "counties") |>
  sf::st_drop_geometry() |>
  transmute(
    fips = stringr::str_pad(
      as.character(fips),
      width = 5,
      pad = "0"
    ),
    county = county,
    state = abbr
  ) |>
  distinct(fips, .keep_all = TRUE)

# Combine county risk, population, and names
comorbidity_data <- age_comorb_risksev |>
  left_join(county_pop_totals, by = "fips") |>
  left_join(county_names, by = "fips") |>
  mutate(
    county_label = paste0(county, ", ", state),
    state_fips = substr(fips, 1, 2)
  )

national_comorbidity <- comorbidity_data |>
  # Exclude Puerto Rico; retain DC in the national estimate
  filter(state_fips != "72") |>
  filter(
    !is.na(risk_comorb),
    !is.na(county_pop)
  ) |>
  summarise(
    population_with_comorbidity =
      sum(risk_comorb * county_pop),
    
    represented_population =
      sum(county_pop),
    
    national_proportion =
      population_with_comorbidity /
      represented_population,
    
    national_percent =
      100 * national_proportion
  )

national_comorbidity

comorbidity_extremes <- comorbidity_data |>
  filter(!is.na(risk_comorb)) |>
  arrange(risk_comorb) |>
  slice(c(1, n())) |>
  mutate(
    position = c("Lowest", "Highest"),
    comorbidity_percent = round(100 * risk_comorb, 1)
  ) |>
  select(
    position,
    county_label,
    fips,
    risk_comorb,
    comorbidity_percent,
    median_age
  )

comorbidity_extremes

same_age_comparisons <- comorbidity_data |>
  filter(
    !is.na(median_age),
    !is.na(risk_comorb),
    !is.na(county_label)
  ) |>
  mutate(
    median_age_rounded = round(median_age, 1)
  ) |>
  group_by(median_age_rounded) |>
  filter(n() >= 2) |>
  summarise(
    low_county = county_label[which.min(risk_comorb)],
    low_fips = fips[which.min(risk_comorb)],
    low_comorbidity = min(risk_comorb),
    
    high_county = county_label[which.max(risk_comorb)],
    high_fips = fips[which.max(risk_comorb)],
    high_comorbidity = max(risk_comorb),
    
    comorbidity_difference =
      high_comorbidity - low_comorbidity,
    
    counties_at_this_age = n(),
    .groups = "drop"
  ) |>
  arrange(desc(comorbidity_difference))

same_age_comparisons

best_same_age_example <- same_age_comparisons |> # first is an alaska bourough so use second
  slice(2) |>
  mutate(
    low_percent = round(100 * low_comorbidity, 1),
    high_percent = round(100 * high_comorbidity, 1),
    difference_percentage_points =
      round(100 * comorbidity_difference, 1)
  )

best_same_age_example

# Load county-level, age-specific risk-factor data
county_avg_both2 <- read_csv(
  here(
    "data",
    "processed-data",
    "county_avg_both2.csv"
  ),
  show_col_types = FALSE
)

age_results <- county_avg_both2 |>
  transmute(
    # Your available source column covers ages 0.5–4
    risk_2_4 = as.numeric(avg_0.5_4),
    
    # Mean of the four five-year age groups within each county
    risk_45_64 = rowMeans(
      pick(
        avg_45_49,
        avg_50_54,
        avg_55_59,
        avg_60_64
      ),
      na.rm = TRUE
    )
  ) |>
  pivot_longer(
    everything(),
    names_to = "age_group",
    values_to = "risk"
  ) |>
  filter(is.finite(risk)) |>
  group_by(age_group) |>
  summarise(
    n_counties = n(),
    mean = mean(risk),
    standard_error = sd(risk) / sqrt(n_counties),
    ci95_lower = mean -
      qt(0.975, df = n_counties - 1) * standard_error,
    ci95_upper = mean +
      qt(0.975, df = n_counties - 1) * standard_error,
    .groups = "drop"
  ) |>
  mutate(
    mean_percent = round(100 * mean, 1),
    ci95_lower_percent = round(100 * ci95_lower, 1),
    ci95_upper_percent = round(100 * ci95_upper, 1)
  ) |>
  select(
    age_group,
    n_counties,
    mean_percent,
    ci95_lower_percent,
    ci95_upper_percent
  )

age_results
