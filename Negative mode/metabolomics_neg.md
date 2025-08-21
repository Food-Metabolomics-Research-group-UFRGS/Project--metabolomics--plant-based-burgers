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
library(plotly) #quick interactive plots
library(proxyC) #more efficient large matrices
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
library(pheatmap) #heatmap 
library(agricolae) 
library(showtext)
library(multcompView)
library(ggpubr)
library(Matrix) 
```

# Read in data

Negative mode.

``` r
# Read in metabolomics data
metab <- read_xlsx(path = "feature_list_neg_filtered.xlsx", trim_ws = TRUE) 

# Adjust sample names
colnames(metab) <- colnames(metab) %>%
  str_replace("^GR", "G") %>%
  str_replace("^raw", "Raw")

# Read in meta data
metadata <- read_xlsx(path = "metadata_neg.xlsx", trim_ws = TRUE) %>%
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

    [1]  128.0356 1004.2272

What retention time range do I have?

``` r
range(metab_plus_long$rt)
```

    [1] 0.3079 7.7876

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
       subtitle = "C18 reversed phase, negative ionization mode")
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-11-1.png)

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

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-12-1.png)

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

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-13-1.png)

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

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-14-1.png)

How many features have no missing values?

``` r
na_by_feature %>%
  count(missing_values == 0)
```

      missing_values == 0   n
    1               FALSE  15
    2                TRUE 976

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

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-16-1.png)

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
      mz_rt            `is.na(rel_abund)`     n
      <chr>            <lgl>              <int>
    1 327.0378_3.5085  TRUE                   9
    2 588.1515_3.5222  TRUE                   5
    3 677.1507_3.532   TRUE                   2
    4 779.1575_0.3166  TRUE                   2
    5 1003.8214_1.8996 TRUE                   1
    6 259.0616_3.5051  TRUE                   1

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
    1 MW2         TRUE                  10
    2 AF1         TRUE                   3
    3 O1          TRUE                   3
    4 AF2         TRUE                   2
    5 G2          TRUE                   2
    6 MW1         TRUE                   2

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
      sample_name treatment run_order sample_or_qc mz_rt           rel_abund
      <chr>       <chr>         <dbl> <chr>        <chr>               <dbl>
    1 AF2         AF               21 Sample       128.0356_2.3133      8268
    2 AF2         AF               21 Sample       128.0357_2.2583      8939
    3 AF2         AF               21 Sample       128.0358_0.7174     19941
    4 AF2         AF               21 Sample       133.0146_0.3516     72920
    5 AF2         AF               21 Sample       134.0181_0.3726      3898
    6 AF2         AF               21 Sample       137.0248_2.3058      9671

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
       subtitle = "Neg Mode"))
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-25-1.png)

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

    # A tibble: 28 × 992
       mz_rt `128.0356_2.3133` `128.0357_2.2583` `128.0358_0.7174` `133.0146_0.3516`
       <chr>             <dbl>             <dbl>             <dbl>             <dbl>
     1 AF2                8268              8939             19941             72920
     2 AF3                7826              9085             20230            125362
     3 G4                 8707              8893             17506            104231
     4 AF4                8020              8965             20891             84684
     5 MW4                8206             10121             22578            109919
     6 MW3                7825              9718             21707            104397
     7 G1                 6833              8757             20871             92643
     8 G2                 8572              9927             19227            116379
     9 G3                 8323              7804             20866            109304
    10 MW2                8535             10080             23083            122241
    # ℹ 18 more rows
    # ℹ 987 more variables: `134.0181_0.3726` <dbl>, `137.0248_2.3058` <dbl>,
    #   `142.0665_2.3479` <dbl>, `153.0194_3.5114` <dbl>, `153.0195_2.0753` <dbl>,
    #   `153.0195_2.757` <dbl>, `164.0718_1.9603` <dbl>, `171.0776_2.1556` <dbl>,
    #   `171.0776_2.238` <dbl>, `175.0612_2.35` <dbl>, `179.0352_2.5076` <dbl>,
    #   `180.0667_0.8831` <dbl>, `184.9409_2.671` <dbl>, `184.9952_0.8017` <dbl>,
    #   `185.9943_0.7159` <dbl>, `186.0563_2.3481` <dbl>, …

Create df with features.

``` r
features <- metab_long_meta_imputed %>%
  dplyr::select(mz_rt, mz, rt) %>%
  mutate(across(c(mz, rt), as.numeric)) %>%
  as.data.frame() %>%
  distinct()

glimpse(features)
```

    Rows: 991
    Columns: 3
    $ mz_rt <chr> "128.0356_2.3133", "128.0357_2.2583", "128.0358_0.7174", "133.01…
    $ mz    <dbl> 128.0356, 128.0357, 128.0358, 133.0146, 134.0181, 137.0248, 142.…
    $ rt    <dbl> 2.3133, 2.2583, 0.7174, 0.3516, 0.3726, 2.3058, 2.3479, 3.5114, …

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

``` r
head(connection)
```

                    x               y       cor rt_diff  mz_diff
    1 153.0194_3.5114 259.0616_3.5051 0.9978693 -0.0063 106.0422
    2 153.0194_3.5114 327.0378_3.5085 0.9874378 -0.0029 174.0184
    3 153.0194_3.5114 588.1515_3.5222 0.9898399  0.0108 435.1321
    4 241.0826_2.0166 287.0888_2.0186 0.9265387  0.0020  46.0062
    5 259.0616_3.5051 327.0378_3.5085 0.9794013  0.0034  67.9762
    6 278.0542_2.0117 362.0508_2.0007 0.9837628 -0.0110  83.9966

## Clustering

Now that we have found all of the features that are connected based on
the parameters we have set, we now need to find clusters.

``` r
clusters <- find_clusters(connections = connection, 
                          d_thresh = 0.8)
```

    38 components found

    19 components found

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

    [1] 991

``` r
# how many features got removed during clustering?
nrow(metab) - nrow(cluster_features)
```

    [1] 82

``` r
# what percentage of the original features were removed?
((nrow(metab) - nrow(cluster_features))/nrow(metab)) * 100
```

    [1] 8.27447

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

    [1]  28 913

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
       subtitle = "Neg Mode"))
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-34-1.png)

``` r
before_notame / after_notame
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-35-1.png)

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
  "final_feature_list_neg.xlsx")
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

    # A tibble: 25,452 × 8
       sample_name treatment run_order sample_or_qc    mz    rt mz_rt      rel_abund
       <chr>       <fct>         <dbl> <fct>        <dbl> <dbl> <chr>          <dbl>
     1 AF2         AF               21 Sample        128. 2.31  128.0356_…      8268
     2 AF2         AF               21 Sample        128. 2.26  128.0357_…      8939
     3 AF2         AF               21 Sample        128. 0.717 128.0358_…     19941
     4 AF2         AF               21 Sample        133. 0.352 133.0146_…     72920
     5 AF2         AF               21 Sample        134. 0.373 134.0181_…      3898
     6 AF2         AF               21 Sample        137. 2.31  137.0248_…      9671
     7 AF2         AF               21 Sample        142. 2.35  142.0665_…     10031
     8 AF2         AF               21 Sample        153. 3.51  153.0194_…       466
     9 AF2         AF               21 Sample        153. 2.08  153.0195_…     10583
    10 AF2         AF               21 Sample        153. 2.76  153.0195_…     11178
    # ℹ 25,442 more rows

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
(plot_S2A <- metab_imputed_clustered_long_log2 %>%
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
    title = "LC-MS (-) Feature Abundances by Sample",
    x = "Sample",
    y = expression(Log[2]~"(relative abundance)"),
    fill = "Treatment"
  ))
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-41-1.png)

We can also look at this data by run order to see if we have any overall
run order effects visible.

``` r
(plot_S2B <- metab_imputed_clustered_long_log2 %>%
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

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-42-1.png)

``` r
(plot_S2 <- plot_S2A / plot_S2B +
  plot_annotation(tag_levels = 'a', tag_prefix = "(", tag_suffix = ")"))
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-43-1.png)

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
    Standard deviation     6.914916 3.204862 3.032741 2.739125 2.143602 2.012862
    Proportion of Variance 0.425090 0.091310 0.081770 0.066700 0.040850 0.036020
    Cumulative Proportion  0.425090 0.516410 0.598170 0.664870 0.705730 0.741740
                                PC7      PC8      PC9     PC10    PC11     PC12
    Standard deviation     1.907786 1.585486 1.495769 1.384415 1.36254 1.321968
    Proportion of Variance 0.032360 0.022350 0.019890 0.017040 0.01650 0.015540
    Cumulative Proportion  0.774100 0.796450 0.816340 0.833380 0.84988 0.865420
                               PC13     PC14     PC15     PC16     PC17     PC18
    Standard deviation     1.267892 1.209098 1.181033 1.149047 1.092654 1.071174
    Proportion of Variance 0.014290 0.013000 0.012400 0.011740 0.010610 0.010200
    Cumulative Proportion  0.879710 0.892710 0.905110 0.916850 0.927460 0.937660
                               PC19    PC20      PC21      PC22      PC23      PC24
    Standard deviation     1.036856 1.01807 0.9479863 0.8700973 0.8590433 0.8421545
    Proportion of Variance 0.009560 0.00921 0.0079900 0.0067300 0.0065600 0.0063100
    Cumulative Proportion  0.947220 0.95643 0.9644200 0.9711500 0.9777100 0.9840200
                                PC25     PC26    PC27         PC28
    Standard deviation     0.8154859 0.776096 0.72824 1.617656e-14
    Proportion of Variance 0.0059100 0.005350 0.00471 0.000000e+00
    Cumulative Proportion  0.9899300 0.995290 1.00000 1.000000e+00

Generate a scree plot.

``` r
fviz_eig(pca_qc)
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-46-1.png)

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

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-48-1.png)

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
    Standard deviation     8.198074 3.733266 3.551556 2.858168 2.526158 2.387308
    Proportion of Variance 0.474250 0.098350 0.089010 0.057640 0.045030 0.040220
    Cumulative Proportion  0.474250 0.572600 0.661600 0.719250 0.764280 0.804500
                                PC7      PC8     PC9    PC10     PC11     PC12
    Standard deviation     1.880426 1.728342 1.61739 1.60154 1.514945 1.501193
    Proportion of Variance 0.024950 0.021080 0.01846 0.01810 0.016190 0.015900
    Cumulative Proportion  0.829450 0.850530 0.86898 0.88708 0.903280 0.919180
                               PC13     PC14     PC15     PC16     PC17     PC18
    Standard deviation     1.446618 1.403205 1.352941 1.257848 1.231999 1.203384
    Proportion of Variance 0.014770 0.013890 0.012920 0.011160 0.010710 0.010220
    Cumulative Proportion  0.933950 0.947840 0.960760 0.971920 0.982630 0.992850
                               PC19         PC20
    Standard deviation     1.006474 1.660929e-14
    Proportion of Variance 0.007150 0.000000e+00
    Cumulative Proportion  1.000000 1.000000e+00

Generate a scree plot.

``` r
fviz_eig(pca_noqc)
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-51-1.png)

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

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-53-1.png)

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

                                PC1      PC2     PC3     PC4      PC5      PC6
    Standard deviation     4.262119 4.035604 3.20206 2.91867 2.695974 2.123837
    Proportion of Variance 0.202000 0.181100 0.11401 0.09473 0.080820 0.050160
    Cumulative Proportion  0.202000 0.383100 0.49712 0.59184 0.672670 0.722820
                                PC7      PC8      PC9     PC10     PC11     PC12
    Standard deviation     2.007491 1.809952 1.795962 1.687244 1.668378 1.605318
    Proportion of Variance 0.044810 0.036430 0.035870 0.031660 0.030950 0.028660
    Cumulative Proportion  0.767640 0.804070 0.839930 0.871590 0.902540 0.931200
                              PC13     PC14     PC15         PC16
    Standard deviation     1.51802 1.410932 1.375534 1.722195e-14
    Proportion of Variance 0.02562 0.022140 0.021040 0.000000e+00
    Cumulative Proportion  0.95682 0.978960 1.000000 1.000000e+00

``` r
fviz_eig(pca_noraw)
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-56-1.png)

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

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-58-1.png)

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

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-59-1.png)

## Sig Features

``` r
# Create long data
heatmap_long <- for_heatmap %>%
  pivot_longer(cols = `128.0356_2.3133`:ncol(.),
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

    [1] 439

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
          legend_breaks = c(-2.5, 0, 2.5),
          legend_labels = c("Low Intensity", "Medium Intensity", "High Intensity"),
          clustering_distance_rows = "euclidean",
          clustering_distance_cols = "euclidean",
          clustering_method = "ward.D2",
          main = "Heatmap - sig features")
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-61-1.png)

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
  geom_point(size = 2.5) +
  
  geom_point(data = volcano_Raw_G$higher_treatment1,
             aes(x = log2_FC, y = neglog10p),
             color = "tomato3", size = 2.5) +
  
  geom_point(data = volcano_Raw_G$higher_treatment2,
             aes(x = log2_FC, y = neglog10p),
             color = "royalblue4", size = 2.5) +
  
  geom_hline(yintercept = 1.3, linetype = "dashed") +
  geom_vline(xintercept = -1, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  
  scale_x_continuous(breaks = c(-5, 0, 5), limits = c(-8, 8)) +
  scale_y_continuous(breaks = c(0, 5, 10), limits = c(0, 9)) +
  
  annotate("text", x = -6.8, y = 8,
  label = paste(nrow(volcano_Raw_G$higher_treatment2), "features higher in G"),
  hjust = 0, size = 4, family = "serif") +
  
  annotate("text", x = 2.2, y = 8,
  label = paste(nrow(volcano_Raw_G$higher_treatment1), "features higher in Raw"),
  hjust = 0, size = 4, family = "serif") +
  
  labs(
    x = expression(Log[2]~"(fold change)"),
    y = expression(-Log[10]~"(p-value)"),
    title = "Raw vs G"
  ) +
  
  theme_minimal() +
  theme(
    text = element_text(family = "serif"),
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.title = element_text(size = 12),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text = element_text(size = 10),
    plot.title = element_text(size = 14, face = "bold")
  ))
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-64-1.png)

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
  # All features
  geom_point(size = 2.5) +
  
  # Features higher in Raw
  geom_point(data = volcano_Raw_AF$higher_treatment1,
             aes(x = log2_FC, y = neglog10p),
             color = "tomato3", size = 2.5) +
  
  # Features higher in AF
  geom_point(data = volcano_Raw_AF$higher_treatment2,
             aes(x = log2_FC, y = neglog10p),
             color = "royalblue4", size = 2.5) +
  
  # Threshold lines
  geom_hline(yintercept = 1.3, linetype = "dashed") +
  geom_vline(xintercept = -1, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  
  # Axes scales
  scale_x_continuous(breaks = c(-5, 0, 5), limits = c(-8, 8)) +
  scale_y_continuous(breaks = c(0, 5, 10), limits = c(0, 9)) +
  
  # Annotations
  annotate("text", x = -6.8, y = 8,
  label = paste(nrow(volcano_Raw_AF$higher_treatment2), "features higher in AF"),
  hjust = 0, size = 4, family = "serif") +
  
  annotate("text", x = 2.2, y = 8,
  label = paste(nrow(volcano_Raw_AF$higher_treatment1), "features higher in Raw"),
  hjust = 0, size = 4, family = "serif") +
  
  # Labels and title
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
    axis.title = element_text(size = 12),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text = element_text(size = 10),
    plot.title = element_text(size = 14, face = "bold")
  ))
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-66-1.png)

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
  geom_point(size = 2.5) +
  
  # Features higher in Raw
  geom_point(data = volcano_Raw_O$higher_treatment1,
             aes(x = log2_FC, y = neglog10p),
             color = "tomato3", size = 2.5) +
  
  # Features higher in O
  geom_point(data = volcano_Raw_O$higher_treatment2,
             aes(x = log2_FC, y = neglog10p),
             color = "royalblue4", size = 2.5) +
  
  # Threshold lines
  geom_hline(yintercept = 1.3, linetype = "dashed") +
  geom_vline(xintercept = -1, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  
  # Axes scales
  scale_x_continuous(breaks = c(-5, 0, 5), limits = c(-8, 8)) +
  scale_y_continuous(breaks = c(0, 5, 10), limits = c(0, 9)) +
  
  # Annotations
  annotate("text", x = -6.8, y = 8,
  label = paste(nrow(volcano_Raw_O$higher_treatment2), "features higher in O"),
  hjust = 0, size = 4, family = "serif") +
  
  annotate("text", x = 2.2, y = 8,
  label = paste(nrow(volcano_Raw_O$higher_treatment1), "features higher in Raw"),
  hjust = 0, size = 4, family = "serif") +
  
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
    axis.title = element_text(size = 12),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text = element_text(size = 10),
    plot.title = element_text(size = 14, face = "bold")
  ))
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-68-1.png)

## Raw x MW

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
  geom_point(size = 2.5) +
  
  # Features higher in Raw
  geom_point(data = volcano_Raw_MW$higher_treatment1,
             aes(x = log2_FC, y = neglog10p),
             color = "tomato3", size = 2.5) +
  
  # Features higher in MW
  geom_point(data = volcano_Raw_MW$higher_treatment2,
             aes(x = log2_FC, y = neglog10p),
             color = "royalblue4", size = 2.5) +
  
  # Threshold lines
  geom_hline(yintercept = 1.3, linetype = "dashed") +
  geom_vline(xintercept = -1, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  
  # Axes scales
  scale_x_continuous(breaks = c(-5, 0, 5), limits = c(-8, 8)) +
  scale_y_continuous(breaks = c(0, 5, 10), limits = c(0, 9)) +
  
  # Annotations
  annotate("text", x = -6.8, y = 8,
  label = paste(nrow(volcano_Raw_MW$higher_treatment2), "features higher in MW"),
  hjust = 0, size = 4, family = "serif") +
  
  annotate("text", x = 2.2, y = 8,
  label = paste(nrow(volcano_Raw_MW$higher_treatment1), "features higher in Raw"),
  hjust = 0, size = 4, family = "serif") +
  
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
    axis.title = element_text(size = 12),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text = element_text(size = 10),
    plot.title = element_text(size = 14, face = "bold")
  ))
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-70-1.png)

``` r
Volcanos <- (Raw_AF_volcano | Raw_G_volcano) /
                    (Raw_O_volcano  | Raw_MW_volcano) +
  plot_annotation(tag_levels = 'a', tag_prefix = "(", tag_suffix = ")")

Volcanos
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-71-1.png)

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
    summarise(pos = max(rel_abund, na.rm = TRUE) + 0.1)
  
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
box_plot("433.2356_6.9356")
```

![](metabolomics_neg_files/figure-commonmark/unnamed-chunk-73-1.png)

# Export data

``` r
# Fig_1_B: PCA without QCs
  ggsave(filename="Fig_1B.png",
         plot = scores_noqc_plot,
         width = 15,
         height = 10,
         dpi = 600,
         units = "cm")
  
# Fig_2_B: PCA without raw
  ggsave(filename="Fig_2B.png",
         plot = scores_noraw_plot,
         width = 15,
         height = 10,
         dpi = 600,
         units = "cm")
  
# Fig_S2: Log2 metabolomics by treatment and run order
  ggsave(filename="Fig_S2.png",
         plot = plot_S2,
         width = 16,
         height = 20,
         dpi = 600,
         units = "cm")
  
# Fig_S3_B: PCA with QCs
  ggsave(filename="Fig_S3B.png",
         plot = scores_qc_plot,
         width = 15,
         height = 10,
         dpi = 600,
         units = "cm")  
```
