# Metabolomics - Plant-based burger
Victoria Vargas
2025-08-21

# Load libraries

``` r
library(tidyverse) #for everything
library(factoextra) #visualizing PCA results
library(readxl) #read data
library(writexl) #export data
library(glue) #for easy pasting
library(plotly) # quick interactive plots
library(proxyC) # more efficient large matrices
library(data.table) #easy transposing
library(janitor) #for cleaning names and checking duplicates
library(notame) #for collapsing ions coming from the same metabolite
library(doParallel) #for parallelizing notame specifically
library(patchwork) # for making multi-panel plots
library(rstatix) #for additional univariate functionalit
library(igraph) #graphs
library(IMIFA) #pareto
library(fpc) #clustering
library(ggdendro) #dendrogram
library (showtext) #fonts
library(extrafont) #fonts
library(pheatmap)# heatmap 
library(agricolae) 
library(showtext)
library(multcompView)
library(ggpubr)
library(Matrix) 
```

# Read in data

Positive mode.

``` r
# Read in metabolomics data
metab <- read_xlsx(path = "feature_list_pos_filtered.xlsx", trim_ws = TRUE) 

# Adjust sample names
colnames(metab) <- colnames(metab) %>%
  str_replace("^GR", "G") %>%
  str_replace("^raw", "Raw")

# Read in meta data
metadata <- read_xlsx(path = "metadata_pos.xlsx", trim_ws = TRUE) %>%
  mutate(
    sample_name = str_replace(sample_name, "^GR", "G"),
    sample_name = str_replace(sample_name, "^raw", "Raw"),
    treatment = if_else(treatment == "GR", "G", treatment)
  )
```

# Wrangle sample names

Make metab sample columns all numeric.

``` r
metab <- metab %>%
  mutate((across(.cols = 5:ncol(.), .fns = as.numeric)))
```

Here, the samples are in columns and the features are in rows. We are
going to transpose the data so that samples are in rows and features are
in columns, and we will also import the metadata about the samples.

``` r
metab_t <- metab %>%
  select(-row_ID, -mz, -rt) %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "mz_rt")

# make the first row the column names
colnames(metab_t) <- metab_t[1,]

# then remove the first row and rename the column that should be called sample_name
metab_t <- metab_t[-1,] %>%
  rename(sample_name = mz_rt) %>%
  mutate((across(.cols = 2:ncol(.), .fns = as.numeric)))
```

Add in the metadata and make a new column that will indicate whether a
sample is a “sample” or a “QC”.

``` r
metab_plus <- left_join(metab_t, metadata, by = "sample_name") %>% # keeps only those samples in metab_t
  mutate(sample_or_qc = if_else(str_detect(sample_name, "QC"), true = "QC", false = "Sample")) %>%
  dplyr::select(sample_name, treatment, run_order, sample_or_qc, everything())  
```

Go from wide to long data.

``` r
metab_plus_long <- metab_plus %>%
  pivot_longer(cols = -c(sample_name, treatment, run_order, sample_or_qc),  # remove metadata
               names_to = "mz_rt",
               values_to = "rel_abund") 
```

Also add separate columns for mz and rt, and making both numeric.

``` r
metab_plus_long <- metab_plus_long %>%
  separate_wider_delim(cols = mz_rt,
                       delim = "_",
                       names = c("mz", "rt"),
                       cols_remove = FALSE) %>%
  mutate(across(.cols = 5:6, .fns = as.numeric))  %>% # convert mz and rt to numeric
  drop_na(mz, rt) # removing mz and rt values that are NA; 
```

# Data summaries

What mass range do I have?

``` r
range(metab_plus_long$mz)
```

    [1]  56.0494 943.5313

What retention time range do I have?

``` r
range(metab_plus_long$rt)
```

    [1] 0.3128 7.9718

How many samples are in each of my meta-data groups?

``` r
# make wide data to make some calculations easier
metab_wide_meta <- metab_plus_long %>%
  dplyr::select(-mz, -rt) %>%
  pivot_wider(names_from = mz_rt,
              values_from = rel_abund)

# by sample vs QC
metab_wide_meta %>%
  count(sample_or_qc)
```

    # A tibble: 2 × 2
      sample_or_qc     n
      <chr>        <int>
    1 QC               8
    2 Sample          20

What does my data coverage across mz and rt look like?

``` r
metab_plus_long %>%
  group_by(mz_rt) %>% # so we only have one point per feature
  ggplot(aes(x = rt, y = mz)) +
  geom_point() +
  theme_minimal() +
  labs(x = "Retention time (min)",
       y = "Mass to charge ratio (m/z)",
       title = "m/z by retention time plot (all features)",
       subtitle = "C18 reversed phase, positive ionization mode")
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-11-1.png)

Distribution of masses

``` r
metab_plus_long %>%
  group_by(mz_rt) %>%
  ggplot(aes(x = mz)) +
  geom_histogram(bins = 100) +
  theme_minimal() +
  labs(x = "m/z",
       y = "Number of features",
       title = "Distribution of features by mass")
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-12-1.png)

Distribution of retention times

``` r
metab_plus_long %>%
  group_by(mz_rt) %>%
  ggplot(aes(x = rt)) +
  geom_density() +
  theme_minimal() +
  labs(x = "Retention time",
       y = "Number of features",
       title = "Distribution of features by retention time")
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-13-1.png)

# Missing data

## Surveying missingness

How many missing values are there for each feature?

``` r
# all data including QCs
# how many missing values are there for each feature (row)
na_by_feature <- rowSums(is.na(metab)) %>%
  as.data.frame() %>%
  rename(missing_values = 1)


na_by_feature %>%
  ggplot(aes(x = missing_values)) +
  geom_histogram(bins = 67) + # since 67 samples
  theme_minimal() + 
  labs(title = "Number of missing values for each feature",
       x = "Number of missing values",
       y = "How many features have that \nmany missing values")
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-14-1.png)

How many features have no missing values?

``` r
na_by_feature %>%
  count(missing_values == 0)
```

      missing_values == 0    n
    1               FALSE   55
    2                TRUE 4345

How many missing values are there for each sample?

``` r
# all data including QCs
# how many missing values are there for each feature (row)
na_by_sample <- colSums(is.na(metab)) %>%
  as.data.frame() %>%
  rename(missing_values = 1) %>%
  rownames_to_column(var = "feature") %>%
  filter(!feature %in% c("mz_rt", "rt", "mz", "row_ID"))

na_by_sample %>%
  ggplot(aes(x = missing_values)) +
  geom_histogram(bins = 100) + # there are 4670 features
  theme_minimal() + 
  labs(title = "Number of missing values for each sample",
       x = "Number of missing values",
       y = "How many samples have that \nmany missing values")
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-16-1.png)

Which features have a lot of missing values?

``` r
contains_NAs_feature <- metab_plus_long %>%
  group_by(mz_rt) %>%
  count(is.na(rel_abund)) %>%
  filter(`is.na(rel_abund)` == TRUE) %>% 
  arrange(desc(n))

head(contains_NAs_feature)
```

    # A tibble: 6 × 3
    # Groups:   mz_rt [6]
      mz_rt           `is.na(rel_abund)`     n
      <chr>           <lgl>              <int>
    1 394.6907_6.2363 TRUE                  17
    2 372.2455_2.2664 TRUE                  16
    3 508.3846_7.4489 TRUE                  16
    4 396.8009_3.168  TRUE                  14
    5 552.4106_7.3775 TRUE                  14
    6 226.7313_4.3189 TRUE                  13

Which samples have a lot of missing values?

``` r
contains_NAs_sample <- metab_plus_long %>%
  group_by(sample_name) %>%
  count(is.na(rel_abund)) %>%
  filter(`is.na(rel_abund)` == TRUE) %>%
  arrange(desc(n))

head(contains_NAs_sample)
```

    # A tibble: 6 × 3
    # Groups:   sample_name [6]
      sample_name `is.na(rel_abund)`     n
      <chr>       <lgl>              <int>
    1 G4          TRUE                  17
    2 Raw1        TRUE                  16
    3 O3          TRUE                  15
    4 Raw4        TRUE                  15
    5 MW1         TRUE                  14
    6 MW2         TRUE                  12

Are there any missing values in the QCs? (There shouldn’t be)

``` r
metab_QC <- metab %>%
  dplyr::select(contains("QC"))

na_by_sample <- colSums(is.na(metab_QC)) %>%
  as.data.frame() %>%
  rename(missing_values = 1) %>%
  rownames_to_column(var = "feature") %>%
  filter(!feature == "mz_rt")

sum(na_by_sample$missing_values) # nope
```

    [1] 0

## Imputing missing values

This is an optional step but some downstream analyses don’t handle
messiness well. Here we are imputing missing data with half the lowest
value observed for that feature.

``` r
# grab only the feature data and leave metadata
metab_wide_meta_imputed <- metab_wide_meta %>%
  dplyr::select(-c(1:4)) # the metadata columns

metab_wide_meta_imputed[] <- lapply(metab_wide_meta_imputed,
                                 function(x) ifelse(is.na(x), min(x, na.rm = TRUE)/2, x))

metab_wide_meta_imputed_notame <- metab_wide_meta_imputed

# bind back the metadata
metab_wide_meta_imputed <- bind_cols(metab_wide_meta[,1:4], metab_wide_meta_imputed)
```

For notame later:

``` r
metab_wide_meta_imputed_notame <- bind_cols(metab_wide_meta[,1], metab_wide_meta_imputed_notame) 


data_notame <- as.data.frame(metab_wide_meta_imputed_notame) %>%
  rename("mz_rt" = sample_name) 
```

Did imputing work?

``` r
# count missing values
metab_wide_meta_imputed %>%
  dplyr::select(-c(1:4)) %>% # where the metadata is
  is.na() %>%
  sum()
```

    [1] 0

Create long imputed dataset.

``` r
metab_long_meta_imputed <- metab_wide_meta_imputed %>%
  pivot_longer(cols = 5:ncol(.),
               names_to = "mz_rt",
               values_to = "rel_abund")

head(metab_long_meta_imputed)
```

    # A tibble: 6 × 6
      sample_name treatment run_order sample_or_qc mz_rt          rel_abund
      <chr>       <chr>         <dbl> <chr>        <chr>              <dbl>
    1 AF3         AF               16 Sample       56.0494_0.5168     18299
    2 AF3         AF               16 Sample       58.0651_2.2725     31740
    3 AF3         AF               16 Sample       60.0808_2.3702    775934
    4 AF3         AF               16 Sample       62.06_6.6238       81665
    5 AF3         AF               16 Sample       62.06_5.8676       33104
    6 AF3         AF               16 Sample       62.0601_5.6648     43939

Let’s also make separate mz and rt columns.

``` r
metab_long_meta_imputed <- metab_long_meta_imputed %>%
  separate_wider_delim(cols = mz_rt,
                       delim = "_",
                       names = c("mz", "rt"),
                       cols_remove = FALSE)

metab_long_meta_imputed$mz <- as.numeric(metab_long_meta_imputed$mz)
metab_long_meta_imputed$rt <- as.numeric(metab_long_meta_imputed$rt)
```

# Feature clustering with `notame`

We want to cluster features that likely come from the same metabolite
together, and we can do this using the package `notame`. You can learn
more
[here](http://127.0.0.1:24885/library/notame/doc/feature_clustering.html).

Let’s make a m/z by retention time plot again before we start.

``` r
(before_notame <- metab_long_meta_imputed %>%
  group_by(mz_rt) %>% # so we only have one point per feature
  ggplot(aes(x = rt, y = mz)) +
  geom_point(alpha = 0.02) +
  theme_minimal() +
  labs(x = "Retention time (min)",
       y = "Mass to charge ratio (m/z)",
       title = "m/z by retention time plot before notame",
       subtitle = "Pos Mode"))
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-25-1.png)

## Wrangling data

Transpose the wide data for notame and wrangle to the right format.
Below is info from the documentation:

- Data should be a data frame containing the abundances of features in
  each sample, one row per sample, each feature in a separate column
- Features should be a data frame containing information about the
  features, namely feature name (should be the same as the column name
  in data), mass and retention time

``` r
# change to results to numeric
data_notame <- data_notame %>%
  mutate(across(-mz_rt, as.numeric))

tibble(data_notame)
```

    # A tibble: 28 × 4,401
       mz_rt `56.0494_0.5168` `58.0651_2.2725` `60.0808_2.3702` `62.06_6.6238`
       <chr>            <dbl>            <dbl>            <dbl>          <dbl>
     1 AF3              18299            31740           775934          81665
     2 AF4              15820            32051           803778          79774
     3 MW3              18452            34640           881112          98761
     4 MW2              16471            33806           835268         101733
     5 AF2              14471            32424           783678          74624
     6 AF1              15407            29614           762181          78405
     7 MW1              16867            34073           832036          94903
     8 G2               18342            34032           860214          91421
     9 MW4              17372            32875           821825          94333
    10 G3               17020            33134           822088          93939
    # ℹ 18 more rows
    # ℹ 4,396 more variables: `62.06_5.8676` <dbl>, `62.0601_5.6648` <dbl>,
    #   `67.0542_4.2574` <dbl>, `67.0542_5.9933` <dbl>, `68.997_0.65` <dbl>,
    #   `70.0651_2.142` <dbl>, `72.0808_2.0207` <dbl>, `72.0808_0.4402` <dbl>,
    #   `72.0808_2.2372` <dbl>, `73.0107_5.0853` <dbl>, `73.0107_2.273` <dbl>,
    #   `73.0107_4.9299` <dbl>, `73.0107_3.9734` <dbl>, `73.0107_4.6103` <dbl>,
    #   `73.0107_2.1136` <dbl>, `73.0107_4.2603` <dbl>, `73.0107_4.7101` <dbl>, …

Create df with features.

``` r
features <- metab_long_meta_imputed %>%
  dplyr::select(mz_rt, mz, rt) %>%
  mutate(across(c(mz, rt), as.numeric)) %>%
  as.data.frame() %>%
  distinct()

glimpse(features)
```

    Rows: 4,400
    Columns: 3
    $ mz_rt <chr> "56.0494_0.5168", "58.0651_2.2725", "60.0808_2.3702", "62.06_6.6…
    $ mz    <dbl> 56.0494, 58.0651, 60.0808, 62.0600, 62.0600, 62.0601, 67.0542, 6…
    $ rt    <dbl> 0.5168, 2.2725, 2.3702, 6.6238, 5.8676, 5.6648, 4.2574, 5.9933, …

``` r
class(features)
```

    [1] "data.frame"

## Find connections

Set `cache = TRUE` for this chunk since its a bit slow especially if you
have a lot of features (this step took ~10 min).

``` r
connection <- find_connections(data = data_notame,
                               features = features,
                               corr_thresh = 0.90,
                               rt_window = 1/60,
                               name_col = "mz_rt",
                               mz_col = "mz",
                               rt_col = "rt")
```

    Warning: executing %dopar% sequentially: no parallel backend registered

    [1] 100
    [1] 200
    [1] 300
    [1] 400
    [1] 500
    [1] 600
    [1] 700
    [1] 800
    [1] 900
    [1] 1000
    [1] 1100
    [1] 1200
    [1] 1300
    [1] 1400
    [1] 1500
    [1] 1600
    [1] 1700
    [1] 1800
    [1] 1900
    [1] 2000
    [1] 2100
    [1] 2200
    [1] 2300
    [1] 2400
    [1] 2500
    [1] 2600
    [1] 2700
    [1] 2800
    [1] 2900
    [1] 3000
    [1] 3100
    [1] 3200
    [1] 3300
    [1] 3400
    [1] 3500
    [1] 3600
    [1] 3700
    [1] 3800
    [1] 3900
    [1] 4000
    [1] 4100
    [1] 4200
    [1] 4300

``` r
head(connection)
```

                   x               y       cor rt_diff  mz_diff
    1 56.0494_0.5168  133.032_0.5092 0.9097762 -0.0076  76.9826
    2   62.06_6.6238 307.2639_6.6194 0.9067518 -0.0044 245.2039
    3   62.06_6.6238 324.2893_6.6178 0.9464478 -0.0060 262.2293
    4   62.06_5.8676 436.2816_5.8647 0.9617531 -0.0029 374.2216
    5   62.06_5.8676 454.2922_5.8637 0.9567535 -0.0039 392.2322
    6 62.0601_5.6648 460.2814_5.6629 0.9100181 -0.0019 398.2213

## Clustering

Now that we have found all of the features that are connected based on
the parameters we have set, we now need to find clusters.

``` r
clusters <- find_clusters(connections = connection, 
                          d_thresh = 0.8)
```

    243 components found

    Component 100 / 243 
    Component 200 / 243 
    145 components found

    Component 100 / 145 
    18 components found

Assign a cluster ID to each feature to keep, and the feature that is
picked is the one with the highest median peak intensity across the
samples.

``` r
# assign a cluster ID to all features
# clusters are named after feature with highest median peak height
features_clustered <- assign_cluster_id(data_notame, 
                                        clusters, 
                                        features, 
                                        name_col = "mz_rt")
```

Pull data out from the clusters and see how many features we
removed/have now.

``` r
# lets see how many features are removed when we only keep one feature per cluster
pulled <- pull_clusters(data_notame, features_clustered, name_col = "mz_rt")

cluster_data <- pulled$cdata
cluster_features <- pulled$cfeatures

# how many features did we originally have after filtering?
nrow(metab)
```

    [1] 4400

``` r
# how many features got removed during clustering?
nrow(metab) - nrow(cluster_features)
```

    [1] 571

``` r
# what percentage of the original features were removed?
((nrow(metab) - nrow(cluster_features))/nrow(metab)) * 100
```

    [1] 12.97727

Reduce our dataset to include only our new clusters. `cluster_data`
contains only the retained clusters, while `cluster_features` tells you
also which features are a part of each cluster.

``` r
# combined metadata_plus with cluster_features
cluster_data <- cluster_data %>%
  rename(sample_name = mz_rt) # since this column is actually sample name

metab_imputed_clustered_wide <- left_join(metab_wide_meta_imputed[,1:4], cluster_data,
                                          by = "sample_name") 

dim(metab_imputed_clustered_wide) 
```

    [1]   28 3833

``` r
# make a long/tidy df
metab_imputed_clustered_long <- metab_imputed_clustered_wide %>%
  pivot_longer(cols = 5:ncol(.),
               names_to = "mz_rt",
               values_to = "rel_abund") %>%
  separate_wider_delim(cols = mz_rt, # make separate columns for mz and rt too
                       delim = "_",
                       names = c("mz", "rt"),
                       cols_remove = FALSE) %>%
  mutate(across(.cols = c("mz", "rt"), .fns = as.numeric)) # make mz and rt numeric
```

Let’s look at a m/z by retention time plot again after clustering.

``` r
(after_notame <- metab_imputed_clustered_long %>%
  group_by(mz_rt) %>% # so we only have one point per feature
  ggplot(aes(x = rt, y = mz)) +
  geom_point(alpha = 0.02) +
  theme_minimal() +
  labs(x = "Retention time (min)",
       y = "Mass to charge ratio (m/z)",
       title = "m/z by retention time plot after notame",
       subtitle = "Pos Mode"))
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-34-1.png)

``` r
before_notame / after_notame
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-35-1.png)

# Final feature table

``` r
metab_imputed_clustered_wide_t <- 
  metab_imputed_clustered_wide %>%
  select(-treatment, -run_order, -sample_or_qc) %>%
  pivot_longer(
    cols = -sample_name,
    names_to = "mz_rt",
    values_to = "intensity"
  ) %>%
  pivot_wider(
    names_from = sample_name,
    values_from = intensity
  ) %>%
  # Create mz and rt columns from mz_rt, keeping mz_rt
  mutate(
    mz = as.numeric(sub("_.*", "", mz_rt)),
    rt = as.numeric(sub(".*_", "", mz_rt))
  ) %>%
  # Reorder so that mz_rt, mz, and rt come first
  relocate(mz_rt, mz, rt, .before = everything())

# Fixed columns that should come first
fixed_columns <- c("mz_rt", "mz", "rt")

# Prefixes of sample groups in the desired order
group_prefix_order <- c("Raw", "AF", "G", "O", "MW", "QC")

# Find and order the columns by prefix
group_columns <- unlist(lapply(group_prefix_order, function(prefix) {
  grep(paste0("^", prefix), names(metab_imputed_clustered_wide_t), value = TRUE)
}))

# Combine fixed columns with ordered sample columns
new_column_order <- c(fixed_columns, group_columns)

# Reorder the data frame columns
metab_imputed_clustered_wide_t <- metab_imputed_clustered_wide_t[, new_column_order]
```

``` r
# Export final feature table
write_xlsx(metab_imputed_clustered_wide_t,
  "final_feature_list_pos.xlsx")
```

# Assessing data quality

## Untransformed data

``` r
# Make run_order numeric
metab_imputed_clustered_long$run_order <- as.numeric(metab_imputed_clustered_long$run_order)

# Make treatment and sample_or_qc a factor (i.e., categorical)
metab_imputed_clustered_long$treatment <- as.factor(metab_imputed_clustered_long$treatment)
metab_imputed_clustered_long$sample_or_qc <- as.factor(metab_imputed_clustered_long$sample_or_qc)

# Did it work?
tibble(metab_imputed_clustered_long)
```

    # A tibble: 107,212 × 8
       sample_name treatment run_order sample_or_qc    mz    rt mz_rt      rel_abund
       <chr>       <fct>         <dbl> <fct>        <dbl> <dbl> <chr>          <dbl>
     1 AF3         AF               16 Sample        56.0 0.517 56.0494_0…     18299
     2 AF3         AF               16 Sample        58.1 2.27  58.0651_2…     31740
     3 AF3         AF               16 Sample        60.1 2.37  60.0808_2…    775934
     4 AF3         AF               16 Sample        62.1 5.87  62.06_5.8…     33104
     5 AF3         AF               16 Sample        62.1 5.66  62.0601_5…     43939
     6 AF3         AF               16 Sample        67.1 5.99  67.0542_5…     15102
     7 AF3         AF               16 Sample        70.1 2.14  70.0651_2…     24196
     8 AF3         AF               16 Sample        72.1 2.02  72.0808_2…     55333
     9 AF3         AF               16 Sample        72.1 0.440 72.0808_0…    142807
    10 AF3         AF               16 Sample        72.1 2.24  72.0808_2…     73741
    # ℹ 107,202 more rows

## Log2 Transformed data

We will log2 transform our data.

``` r
metab_imputed_clustered_long_log2 <- metab_imputed_clustered_long %>%
  mutate(rel_abund = log2(rel_abund))
```

And then plot.

``` r
# Treatment colors
my_colors <- c(
  "Raw" = "#F8766D",
  "AF"  = "#B79F00",
  "G"   = "#00BA38",
  "O"   = "#00B6EB",
  "MW"  = "#A58AFF",
  "QC"  = "#F564E3"
)
```

``` r
(plot_S1A <- metab_imputed_clustered_long_log2 %>%
  mutate(
    treatment = factor(treatment, levels = c("Raw", "AF", "G", "O", "MW", "QC")),
    sample_name = fct_reorder(sample_name, as.numeric(treatment))
  ) %>%
  ggplot(aes(x = sample_name, y = rel_abund, fill = treatment)) +
  geom_boxplot(alpha = 0.6) +
  scale_fill_manual(values = my_colors) +
  theme_minimal() +
  theme(
    text = element_text(family = "serif"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title.x = element_text(size = 14, margin = margin(t = 10)),
    axis.title.y = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 12),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    legend.position = "right") +
    
  labs(
    title = "LC-MS (+) Feature Abundances by Sample",
    x = "Sample",
    y = expression(Log[2]~"(relative abundance)"),
    fill = "Treatment"
  ))
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-41-1.png)

We can also look at this data by run order to see if we have any overall
run order effects visible.

``` r
(plot_S1B <- metab_imputed_clustered_long_log2 %>%
  mutate(
    sample_name = fct_reorder(sample_name, run_order),
    treatment = factor(treatment, levels = c("Raw", "AF", "G", "O", "MW", "QC"))
  ) %>%
  ggplot(aes(x = sample_name , y = rel_abund, fill = treatment)) +
  geom_boxplot(alpha = 0.6) +
  scale_fill_manual(values = my_colors) +
  theme_minimal(base_family = "serif") +
  theme_minimal() +
   theme(
    text = element_text(family = "serif"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title.x = element_text(size = 14, margin = margin(t = 10)),
    axis.title.y = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 12),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    legend.position = "right") +
  labs(
    x = "Sample",
    y = expression(Log[2]~"(relative abundance)"),
    fill = "Treatment"
  ))
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-42-1.png)

``` r
(plot_S1 <- plot_S1A / plot_S1B +
  plot_annotation(tag_levels = 'a', tag_prefix = "(", tag_suffix = ")"))
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-43-1.png)

# PCAs all data

## With QCs

``` r
metab_wide_meta_imputed_log2 <- metab_imputed_clustered_long_log2 %>%
  select(-mz, -rt) %>%
  pivot_wider(names_from = "mz_rt",
              values_from = "rel_abund")

pca_qc <- prcomp(metab_wide_meta_imputed_log2[,-c(1:4)], # remove metadata
                 scale = FALSE, # we did our own scaling
                 center = TRUE) # true is the default
```

Look at how much variance is explained by each PC.

``` r
importance_qc <- summary(pca_qc)$importance %>%
  as.data.frame()

head(importance_qc)
```

                                PC1      PC2      PC3      PC4      PC5      PC6
    Standard deviation     13.48579 8.722902 6.060069 5.300169 4.386249 4.105242
    Proportion of Variance  0.36487 0.152650 0.073680 0.056360 0.038600 0.033810
    Cumulative Proportion   0.36487 0.517520 0.591200 0.647560 0.686160 0.719970
                                PC7      PC8      PC9     PC10     PC11     PC12
    Standard deviation     3.868295 3.507599 3.295083 3.186237 3.019479 2.952772
    Proportion of Variance 0.030020 0.024680 0.021780 0.020370 0.018290 0.017490
    Cumulative Proportion  0.749990 0.774670 0.796460 0.816820 0.835120 0.852610
                               PC13    PC14     PC15     PC16     PC17    PC18
    Standard deviation     2.890188 2.80136 2.633954 2.526141 2.469526 2.37011
    Proportion of Variance 0.016760 0.01574 0.013920 0.012800 0.012240 0.01127
    Cumulative Proportion  0.869370 0.88511 0.899030 0.911830 0.924070 0.93534
                               PC19     PC20     PC21     PC22     PC23     PC24
    Standard deviation     2.278374 2.166987 2.099115 1.962969 1.768601 1.685911
    Proportion of Variance 0.010410 0.009420 0.008840 0.007730 0.006280 0.005700
    Cumulative Proportion  0.945750 0.955170 0.964010 0.971740 0.978020 0.983720
                               PC25     PC26     PC27         PC28
    Standard deviation     1.673558 1.648838 1.610864 3.609408e-14
    Proportion of Variance 0.005620 0.005450 0.005210 0.000000e+00
    Cumulative Proportion  0.989340 0.994790 1.000000 1.000000e+00

Generate a scree plot.

``` r
fviz_eig(pca_qc)
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-46-1.png)

Make a scores plot but prettier.

``` r
# create a df of pca_qc$x
scores_raw_qc <- as.data.frame(pca_qc$x)

# bind meta-data
scores_qc <- bind_cols(metab_wide_meta_imputed_log2[,1:4], # first 5 columns
                       scores_raw_qc)
```

Plot.

``` r
# create objects indicating percent variance explained by PC1 and PC2
PC1_percent_qc <- round((importance_qc[2,1])*100, # index 2nd row, 1st column, times 100
                         1) # round to 1 decimal
PC2_percent_qc <- round((importance_qc[2,2])*100, 1) 

(scores_qc_plot <- scores_qc %>%
  filter(sample_name != "QC5") %>%  # remove a amostra QC5 (está um pouco fora)
  mutate(
    treatment = factor(treatment, levels = c("Raw", "AF", "G", "O", "MW", "QC"))) %>%
  ggplot(aes(x = PC1, y = PC2, fill = treatment, 
             text = paste(sample_name))) +
  geom_hline(yintercept = 0, linetype = "dashed", size = 0.3) +  
  geom_vline(xintercept = 0, linetype = "dashed", size = 0.3) +  
  geom_point(shape = 21, size = 2.5) +
  scale_fill_manual(values = my_colors) +  # Cores fixas aplicadas aqui
  labs(x = glue("PC1: {PC1_percent_qc}%"), 
       y = glue("PC2: {PC2_percent_qc}%"), 
       title = "",
       fill = "Treatment") +  
  theme_bw() +
 theme(
  text = element_text(family = "serif", size = 10),
  plot.title = element_text(hjust = 0.5),
  panel.grid = element_blank(),
  panel.background = element_blank(),
  axis.title = element_text(size = 12),
  axis.text = element_text(size = 10),
  axis.title.x = element_text(margin = margin(t = 10)),
  legend.text = element_text(size = 10),
  legend.position = "right",
  legend.spacing.y = unit(0.5, "cm"), 
  legend.key.height = unit(0.5, "cm"), 
  legend.margin = margin(t = 0, r = 5, b = 0, l = 0),  
  plot.margin = margin(t = 0, r = 2, b = 2, l = 2)) 
)
```

    Warning: Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
    ℹ Please use `linewidth` instead.

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-48-1.png)

## Without QCs

``` r
metab_wide_meta_imputed_log2_noqc <- metab_wide_meta_imputed_log2 %>%
  filter(sample_or_qc == "Sample")


pca_noqc <- prcomp(metab_wide_meta_imputed_log2_noqc[,-c(1:4)], 
                 scale = FALSE, 
                 center = TRUE) 
```

Look at how much variance is explained by each PC.

``` r
importance_noqc <- summary(pca_noqc)$importance %>%
  as.data.frame()

head(importance_noqc)
```

                                PC1      PC2      PC3      PC4      PC5      PC6
    Standard deviation     16.07043 9.686642 7.129585 5.221413 4.804413 4.608358
    Proportion of Variance  0.41712 0.151550 0.082100 0.044030 0.037280 0.034300
    Cumulative Proportion   0.41712 0.568660 0.650760 0.694790 0.732070 0.766370
                                PC7     PC8      PC9     PC10     PC11     PC12
    Standard deviation     4.214729 3.94355 3.812447 3.734685 3.506766 3.435721
    Proportion of Variance 0.028690 0.02512 0.023480 0.022530 0.019860 0.019070
    Cumulative Proportion  0.795070 0.82018 0.843660 0.866190 0.886050 0.905110
                               PC13     PC14     PC15     PC16    PC17     PC18
    Standard deviation     3.341066 3.099105 3.006235 2.831924 2.80813 2.652015
    Proportion of Variance 0.018030 0.015510 0.014600 0.012950 0.01274 0.011360
    Cumulative Proportion  0.923140 0.938650 0.953250 0.966200 0.97894 0.990300
                               PC19         PC20
    Standard deviation     2.450859 3.625004e-14
    Proportion of Variance 0.009700 0.000000e+00
    Cumulative Proportion  1.000000 1.000000e+00

Generate a scree plot.

``` r
fviz_eig(pca_noqc)
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-51-1.png)

Scores plot

``` r
# create a df of pca_qc$x
scores_raw_noqc <- as.data.frame(pca_noqc$x)

# bind meta-data
scores_noqc <- bind_cols(metab_wide_meta_imputed_log2_noqc[,1:4], # metadata
                         scores_raw_noqc)

scores_noqc$treatment <- factor(scores_noqc$treatment, 
                               levels = c("Raw", "AF", "G", "O", "MW")) 
```

Plot

``` r
# Create objects indicating percent variance explained by PC1 and PC2
PC1_percent_noqc <- round((importance_noqc[2,1])*100, # index 2nd row, 1st column, times 100
                         1) # round to 1 decimal
PC2_percent_noqc <- round((importance_noqc[2,2])*100, 1) 

# plot
(scores_noqc_plot <- scores_noqc %>%
  mutate(treatment = factor(treatment, levels = c("Raw", "AF", "G", "O", "MW"))) %>%
  ggplot(aes(x = PC1, y = PC2, fill = treatment, 
             text = paste(sample_name))) +
  geom_hline(yintercept = 0, linetype = "dashed", size = 0.3) +  
  geom_vline(xintercept = 0, linetype = "dashed", size = 0.3) +  
  geom_point(shape = 21, size = 2.5) +
  scale_fill_manual(values = my_colors) +  
  theme_bw() +
  labs(x = glue("PC1: {PC1_percent_noqc}%"), 
       y = glue("PC2: {PC2_percent_noqc}%"), 
       title = "",
       fill = "Treatment") +  
  theme(
  text = element_text(family = "serif", size = 10),
  plot.title = element_text(hjust = 0.5),
  panel.grid = element_blank(),
  panel.background = element_blank(),
  axis.title = element_text(size = 12),
  axis.text = element_text(size = 10),
  axis.title.x = element_text(margin = margin(t = 10)),
  legend.text = element_text(size = 10),
  legend.position = "right",
  legend.spacing.y = unit(0.5, "cm"), 
  legend.key.height = unit(0.5, "cm"), 
  legend.margin = margin(t = 0, r = 5, b = 0, l = 0),  
  plot.margin = margin(t = 0, r = 2, b = 2, l = 2)) 
)  
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-53-1.png)

## Without Raw sample

``` r
metab_wide_meta_imputed_log2_noraw <- metab_wide_meta_imputed_log2 %>%
  filter(treatment %in% c("AF", "G", "MW", "O"))


pca_noraw <- prcomp(metab_wide_meta_imputed_log2_noraw[,-c(1:4)], # remove metadata
                 scale = FALSE, 
                 center = TRUE) 
```

``` r
importance_noraw <- summary(pca_noraw)$importance %>%
  as.data.frame()

head(importance_noraw)
```

                                PC1      PC2      PC3      PC4      PC5      PC6
    Standard deviation     10.93918 8.101401 6.068942 5.425479 5.191091 4.754778
    Proportion of Variance  0.27686 0.151850 0.085210 0.068100 0.062350 0.052310
    Cumulative Proportion   0.27686 0.428700 0.513920 0.582020 0.644370 0.696670
                                PC7     PC8     PC9     PC10     PC11     PC12
    Standard deviation     4.442831 4.31267 4.07033 3.930498 3.819835 3.727024
    Proportion of Variance 0.045670 0.04303 0.03833 0.035740 0.033760 0.032140
    Cumulative Proportion  0.742340 0.78537 0.82370 0.859440 0.893200 0.925340
                               PC13     PC14     PC15         PC16
    Standard deviation     3.382167 3.320487 3.131662 3.666298e-14
    Proportion of Variance 0.026470 0.025510 0.022690 0.000000e+00
    Cumulative Proportion  0.951800 0.977310 1.000000 1.000000e+00

``` r
fviz_eig(pca_noraw)
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-56-1.png)

``` r
# create a df of pca_qc$x
scores_raw_noraw <- as.data.frame(pca_noraw$x)

# bind meta-data
scores_noraw <- bind_cols(metab_wide_meta_imputed_log2_noraw[,1:4], # metadata
                         scores_raw_noraw)

scores_noraw$treatment <- factor(scores_noraw$treatment, 
                               levels = c("AF", "G", "O", "MW")) 
```

Plot

``` r
# Create objects indicating percent variance explained by PC1 and PC2
PC1_percent_noraw <- round((importance_noraw[2,1])*100, # index 2nd row, 1st column, times 100
                         1) # round to 1 decimal
PC2_percent_noraw <- round((importance_noraw[2,2])*100, 1) 


(scores_noraw_plot <- scores_noraw %>%
  mutate(treatment = factor(treatment, levels = c("AF", "G", "O", "MW"))) %>%
 ggplot(aes(x = PC1, y = PC2, fill = treatment, 
             text = paste(sample_name))) +
  geom_hline(yintercept = 0, linetype = "dashed", size = 0.3) +  
  geom_vline(xintercept = 0, linetype = "dashed", size = 0.3) +  
  geom_point(shape = 21, size = 2.5) +
  scale_fill_manual(values = my_colors) +  
  theme_bw() +
  labs(x = glue("PC1: {PC1_percent_noraw}%"), 
       y = glue("PC2: {PC2_percent_noraw}%"), 
       title = "",
       fill = "Treatment") +  
    theme(
  text = element_text(family = "serif", size = 10),
  plot.title = element_text(hjust = 0.5),
  panel.grid = element_blank(),
  panel.background = element_blank(),
  axis.title = element_text(size = 12),
  axis.text = element_text(size = 10),
  axis.title.x = element_text(margin = margin(t = 10)),
  legend.text = element_text(size = 10),
  legend.position = "right",
  legend.spacing.y = unit(0.5, "cm"), 
  legend.key.height = unit(0.5, "cm"), 
  legend.margin = margin(t = 0, r = 5, b = 0, l = 0),  
  plot.margin = margin(t = 0, r = 2, b = 2, l = 2)) 
)  
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-58-1.png)

# Heatmaps

## All Features

``` r
#Ajust data for heatmap
for_heatmap <- metab_wide_meta_imputed_log2_noqc %>%
              select(-run_order,-sample_or_qc) 
  
for_heatmap1 <-for_heatmap %>%
              column_to_rownames(var = "sample_name")

# Make the heatmap
pheatmap(for_heatmap1[,-1],
          scale = "column", 
          cluster_rows = TRUE,
          show_colnames = FALSE,
          legend_breaks = c(-3, 0, 3),
          legend_labels = c("Low Intensity", "Medium Intensity", "High Intensity"),
          clustering_distance_rows = "euclidean",
          clustering_distance_cols = "euclidean",
          clustering_method = "ward.D2",
          main = "Heatmap - all features")
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-59-1.png)

## Sig Features

``` r
# Create long data
heatmap_long <- for_heatmap %>%
  pivot_longer(cols = `56.0494_0.5168`:ncol(.),
               names_to = "mz_rt",
               values_to = "intensity")

# Run anovas
for_anova <- heatmap_long %>%
  group_by(mz_rt) %>% # conduct analysis for each mz_rt
  anova_test(intensity ~ treatment, # anova by treatment
             detailed = TRUE) %>% # give a more detailed output
  adjust_pvalue(method = "fdr") %>% # fdr multiple testing correction 
  as.data.frame() # convert to data frame

# Make a df with only the significant chemical shifts
anova_sig <- for_anova %>%
  filter(p.adj <= 0.05)

# How many significantly features?
nrow(anova_sig)
```

    [1] 2298

``` r
# Filter df to only include the chemical shifts that are sig diff
# Then format to make a heatmap
heatmap_sig <- heatmap_long %>%
  filter(mz_rt %in% anova_sig$mz_rt) %>%
  pivot_wider(names_from = mz_rt,
              values_from = intensity) %>%
  column_to_rownames(var = "sample_name")


# Make the heatmap
plot_heatmap_sig <- pheatmap(heatmap_sig[,-1],
          scale = "column", 
          cluster_rows = TRUE,
          show_colnames = FALSE,
          legend_breaks = c(-3, 0, 3),
          legend_labels = c("Low Intensity", "Medium Intensity", "High Intensity"),
          clustering_distance_rows = "euclidean",
          clustering_distance_cols = "euclidean",
          clustering_method = "ward.D2")
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-61-1.png)

# Volcano Plots

## Function

``` r
volcano <- function(data, treatment1, treatment2, p_threshold = 0.05, fc_threshold = 1.0) {
  
  # Identify features with zero variance
  zero_variance <- data %>%
    filter(treatment %in% c(treatment1, treatment2)) %>%
    select(sample_name, treatment, mz_rt, rel_abund) %>%
    group_by(mz_rt) %>%
    summarize(stdev = sd(rel_abund), mean = mean(rel_abund), .groups = "drop") %>%
    filter(stdev == 0)
  
  features_to_remove <- zero_variance$mz_rt
  
  # t-test for each feature
  t_tests <- data %>%
    filter(treatment %in% c(treatment1, treatment2)) %>%
    filter(!mz_rt %in% features_to_remove) %>%
    select(sample_name, treatment, mz_rt, rel_abund) %>%
    group_by(mz_rt) %>%
    t_test(rel_abund ~ treatment,
           paired = FALSE,
           detailed = TRUE,
           p.adjust.method = "bonferroni") %>%
    add_significance()
  
  # Calculate log2 fold change
  fc <- data %>%
    filter(treatment %in% c(treatment1, treatment2)) %>%
    group_by(treatment, mz_rt) %>%
    summarize(mean = mean(rel_abund), .groups = "drop") %>%
    pivot_wider(names_from = treatment, values_from = mean) %>%
    mutate(log2_FC = .data[[treatment1]] - .data[[treatment2]])
  
  # Join with p-values and calculate -log10(p)
  results <- right_join(fc, t_tests, by = "mz_rt") %>%
    mutate(neglog10p = -log10(p))
  
  # Significant features for each treatment
  higher_treatment1 <- results %>%
    filter(neglog10p >= -log10(p_threshold) & log2_FC >= fc_threshold)
  
  higher_treatment2 <- results %>%
    filter(neglog10p >= -log10(p_threshold) & log2_FC <= -fc_threshold)
  
  return(list(
    full_results = results,
    higher_treatment1 = higher_treatment1,
    higher_treatment2 = higher_treatment2
  ))
}
```

## Raw x Grill

``` r
volcano_Raw_G <- volcano(
  data = metab_imputed_clustered_long_log2,
  treatment1 = "Raw",
  treatment2 = "G"
)
```

``` r
(Raw_G_volcano <- ggplot(volcano_Raw_G$full_results, 
                      aes(x = log2_FC, y = neglog10p, text = mz_rt)) +
  geom_point(size = 1.5) +
  
  geom_point(data = volcano_Raw_G$higher_treatment1,
             aes(x = log2_FC, y = neglog10p),
             color = "tomato3", size = 1.5) +
  
  geom_point(data = volcano_Raw_G$higher_treatment2,
             aes(x = log2_FC, y = neglog10p),
             color = "royalblue4", size = 1.5) +
  
  geom_hline(yintercept = 1.3, linetype = "dashed") +
  geom_vline(xintercept = -1, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  
  scale_x_continuous(breaks = c(-5, 0, 5), limits = c(-6.5, 6.5)) +
  scale_y_continuous(breaks = c(0, 5, 10), limits = c(0, 10.5)) +
  
  annotate("text", x = -6.5, y = 10.1,
  label = paste(nrow(volcano_Raw_G$higher_treatment2), "features higher in G"),
  hjust = 0, size = 2.5, family = "serif") +
  
  annotate("text", x = 1.5, y = 10.1,
  label = paste(nrow(volcano_Raw_G$higher_treatment1), "features higher in Raw"),
  hjust = 0, size = 2.5, family = "serif") +
  
  labs(
    x = expression(Log[2]~"(fold change)"),
    y = expression(-Log[10]~"(p-value)"),
    title = "Raw vs G"
  ) +
  
  # Theme
  theme_minimal() +
  theme(
    text = element_text(family = "serif"),
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.title = element_text(size = 8),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 11, face = "bold")
  ))
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-64-1.png)

## Raw x Air Fryer

``` r
volcano_Raw_AF <- volcano(
  data = metab_imputed_clustered_long_log2,
  treatment1 = "Raw",
  treatment2 = "AF"
)
```

``` r
(Raw_AF_volcano <- ggplot(volcano_Raw_AF$full_results, 
                      aes(x = log2_FC, y = neglog10p, text = mz_rt)) +
  geom_point(size = 1.5) +
  
  geom_point(data = volcano_Raw_AF$higher_treatment1,
             aes(x = log2_FC, y = neglog10p),
             color = "tomato3", size = 1.5) +
  
  geom_point(data = volcano_Raw_AF$higher_treatment2,
             aes(x = log2_FC, y = neglog10p),
             color = "royalblue4", size = 1.5) +
  
  geom_hline(yintercept = 1.3, linetype = "dashed") +
  geom_vline(xintercept = -1, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  
  scale_x_continuous(breaks = c(-5, 0, 5), limits = c(-6.5, 6.5)) +
  scale_y_continuous(breaks = c(0, 5, 10), limits = c(0, 10.5)) +
  
  annotate("text", x = -6.5, y = 10.1,
  label = paste(nrow(volcano_Raw_AF$higher_treatment2), "features higher in AF"),
  hjust = 0, size = 2.5, family = "serif") +
  
  annotate("text", x = 1.5, y = 10.1,
  label = paste(nrow(volcano_Raw_AF$higher_treatment1), "features higher in Raw"),
  hjust = 0, size = 2.5, family = "serif") +
  
  labs(
    x = expression(Log[2]~"(fold change)"),
    y = expression(-Log[10]~"(p-value)"),
    title = "Raw vs AF"
  ) +
  
  # Theme
  theme_minimal() +
  theme(
    text = element_text(family = "serif"),
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.title = element_text(size = 8),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 11, face = "bold")
  ))
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-66-1.png)

## Raw x Oven

``` r
volcano_Raw_O <- volcano(
  data = metab_imputed_clustered_long_log2,
  treatment1 = "Raw",
  treatment2 = "O"
)
```

``` r
(Raw_O_volcano <- ggplot(volcano_Raw_O$full_results, 
                      aes(x = log2_FC, y = neglog10p, text = mz_rt)) +
  # All features
  geom_point(color = "black", size = 1.5) +
  
  # Features higher in Raw
  geom_point(data = volcano_Raw_O$higher_treatment1,
             aes(x = log2_FC, y = neglog10p),
             color = "tomato3", size = 1.5) +
  
  # Features higher in O
  geom_point(data = volcano_Raw_O$higher_treatment2,
             aes(x = log2_FC, y = neglog10p),
             color = "royalblue4", size = 1.5) +
  
  # Threshold lines
  geom_hline(yintercept = 1.3, linetype = "dashed") +
  geom_vline(xintercept = -1, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  
  # Axes scales
  scale_x_continuous(breaks = c(-5, 0, 5), limits = c(-6.5, 6.5)) +
  scale_y_continuous(breaks = c(0, 5, 10), limits = c(0, 10.5)) +
  
  # Annotations
  annotate("text", x = -6.5, y = 10.1,
  label = paste(nrow(volcano_Raw_O$higher_treatment2), "features higher in O"),
  hjust = 0, size = 2.5, family = "serif") +
  
  annotate("text", x = 1.5, y = 10.1,
  label = paste(nrow(volcano_Raw_O$higher_treatment1), "features higher in Raw"),
  hjust = 0, size = 2.5, family = "serif") +
  
  # Labels and title
  labs(
    x = expression(Log[2]~"(fold change)"),
    y = expression(-Log[10]~"(p-value)"),
    title = "Raw vs O"
  ) +
  
 # Theme
  theme_minimal() +
  theme(
    text = element_text(family = "serif"),
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.title = element_text(size = 8),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 11, face = "bold")
  ))
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-68-1.png)

## Raw x Microwave

``` r
volcano_Raw_MW <- volcano(
  data = metab_imputed_clustered_long_log2,
  treatment1 = "Raw",
  treatment2 = "MW"
)
```

``` r
(Raw_MW_volcano <- ggplot(volcano_Raw_MW$full_results, 
                      aes(x = log2_FC, y = neglog10p, text = mz_rt)) +
  # All features
  geom_point(size = 1.5) +
  
  # Features higher in Raw
  geom_point(data = volcano_Raw_MW$higher_treatment1,
             aes(x = log2_FC, y = neglog10p),
             color = "tomato3", size = 1.5) +
  
  # Features higher in MW
  geom_point(data = volcano_Raw_MW$higher_treatment2,
             aes(x = log2_FC, y = neglog10p),
             color = "royalblue4", size = 1.5) +
  
  # Threshold lines
  geom_hline(yintercept = 1.3, linetype = "dashed") +
  geom_vline(xintercept = -1, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  
  # Axes scales
  scale_x_continuous(breaks = c(-5, 0, 5), limits = c(-6.5, 6.5)) +
  scale_y_continuous(breaks = c(0, 5, 10), limits = c(0, 10.5)) +
  
  # Annotations
  annotate("text", x = -6.5, y = 10.1,
  label = paste(nrow(volcano_Raw_MW$higher_treatment2), "features higher in MW"),
  hjust = 0, size = 2.5, family = "serif") +
  
  annotate("text", x = 1.5, y = 10.1,
  label = paste(nrow(volcano_Raw_MW$higher_treatment1), "features higher in Raw"),
  hjust = 0, size = 2.5, family = "serif") +
  
  # Labels and title
  labs(
    x = expression(Log[2]~"(fold change)"),
    y = expression(-Log[10]~"(p-value)"),
    title = "Raw vs MW"
  ) +
  
  # Theme
  theme_minimal() +
  theme(
    text = element_text(family = "serif"),
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.title = element_text(size = 8),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 11, face = "bold")
  ))
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-70-1.png)

``` r
Fig_4 <- (Raw_AF_volcano | Raw_G_volcano) /
                    (Raw_O_volcano  | Raw_MW_volcano) +
  plot_annotation(tag_levels = 'a', tag_prefix = "(", tag_suffix = ")")

Fig_4
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-71-1.png)

# Boxplots

``` r
box_plot <- function(feature_of_interest) {

  # Filter data for the target mz_rt and remove QC samples
  df_plot <- metab_imputed_clustered_long_log2 %>%
    filter(
      mz_rt %in% feature_of_interest,
      treatment != "QC"
    ) %>%
    mutate(
      treatment = factor(treatment, levels = c("Raw", "AF", "G", "O", "MW"))
    )
  
  # Run ANOVA and Tukey via agricolae::HSD.test
  aov_model <- aov(rel_abund ~ treatment, data = df_plot)
  tukey_groups <- HSD.test(aov_model, "treatment", group = TRUE)$groups
  
  # Prepare letters dataframe
  letters_df <- tukey_groups %>%
    rownames_to_column("treatment") %>%
    rename(letter = groups) %>%
    mutate(treatment = factor(treatment, levels = c("Raw", "AF", "G", "O", "MW"))) %>%
    arrange(treatment)
  
  # Define Y position to place letters (max value + margin)
  letter_position <- df_plot %>%
    group_by(treatment) %>%
    summarise(pos = max(rel_abund, na.rm = TRUE) + 0.05)
  
  letters_df <- left_join(letters_df, letter_position, by = "treatment")
  
  # Boxplot with significance letters
  ggplot(df_plot, aes(x = treatment, y = rel_abund, fill = treatment)) +
    geom_boxplot(color = "black") +
    scale_fill_manual(values = my_colors) +
    geom_text(data = letters_df, aes(x = treatment, y = pos, label = letter),
              inherit.aes = FALSE, size = 5, family = "serif") +
    labs(
      x = "Treatment",
      y = expression(Log[2]~"(relative abundance)"),
      title = glue("{feature_of_interest}")
    ) +
    theme_classic() +
    theme(
      text = element_text(family = "serif"),
      axis.title.x = element_text(size = 13, margin = margin(t = 10)),
      axis.title.y = element_text(size = 13),
      axis.text = element_text(size = 10),
      strip.text = element_text(size = 13, face = "bold"),
      strip.background = element_blank(),
      panel.spacing.x = unit(0.5, "lines"),
      panel.spacing.y = unit(1.2, "lines"),
      legend.position = "none"
    )
}
```

``` r
box_plot("355.2837_5.6235")
```

![](metabolomics_pos_files/figure-commonmark/unnamed-chunk-73-1.png)

# Export data

``` r
# Fig_1_A: PCA without QCs
  ggsave(filename="Fig_1A.png",
         plot = scores_noqc_plot,
         width = 15,
         height = 10,
         dpi = 600,
         units = "cm") 
  
# Fig_2_A: PCA without raw
  ggsave(filename="Fig_2A.png",
         plot = scores_noraw_plot,
         width = 15,
         height = 10,
         dpi = 600,
         units = "cm")  
  
# Fig_3: Heatmap
  ggsave(filename="Fig_3.png",
         plot = plot_heatmap_sig,
         width = 17,
         height = 19,
         dpi = 600,
         units = "cm")
  
# Fig_4: Volcanos
  ggsave(filename="Fig_4.png",
         plot = Fig_4,
         width = 19,
         height = 12,
         dpi = 600,
         units = "cm")
  
# Fig_S1: Log2 metabolomics by treatment and run order
  ggsave(filename="Fig_S1.png",
         plot = plot_S1,
         width = 16,
         height = 20,
         dpi = 600,
         units = "cm")
  
# Fig_S3_A: PCA with QCs
  ggsave(filename="Fig_S3A.png",
         plot = scores_qc_plot,
         width = 15,
         height = 10,
         dpi = 600,
         units = "cm")
```
