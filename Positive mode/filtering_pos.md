# Filtering - Plant-based burger
Victoria Vargas
2025-08-21

# Loading libraries

``` r
library(tidyverse) #for everything
library(janitor) #if you want to clean_names()
library(readxl) #read data
library(writexl) #export data
```

    Warning: package 'writexl' was built under R version 4.5.1

# Read in data

First we want to read in our raw data. The code here is to read in data
deconvoluted from MZmine.

``` r
data_mzmine <- read_xlsx(path = "feature_list_pos.xlsx",
                      col_names = TRUE, # has headers
                      na = "0") # read in 0s to be NAs.

data_mzmine <- data_mzmine[, colSums(is.na(data_mzmine)) < nrow(data_mzmine)]

# How many features do we have?
dim(data_mzmine)
```

    [1] 6858   33

``` r
colnames(data_mzmine)
```

     [1] "row ID"                                 
     [2] "row m/z"                                
     [3] "row retention time"                     
     [4] "AF3 pos_1-20_01_16966.mzML Peak height" 
     [5] "AF4 pos_1-32_01_16978.mzML Peak height" 
     [6] "MW3 pos_1-22_01_16968.mzML Peak height" 
     [7] "MW2 pos_1-11_01_16957.mzML Peak height" 
     [8] "AF2 pos_1-25_01_16971.mzML Peak height" 
     [9] "AF1 pos_1-13_01_16959.mzML Peak height" 
    [10] "MW1 pos_1-29_01_16975.mzML Peak height" 
    [11] "GR2 pos_1-10_01_16956.mzML Peak height" 
    [12] "MW4 pos_1-16_01_16962.mzML Peak height" 
    [13] "GR3 pos_1-17_01_16963.mzML Peak height" 
    [14] "GR1 pos_1-8_01_16953.mzML Peak height"  
    [15] "GR4 pos_1-24_01_16970.mzML Peak height" 
    [16] "PB2_1-3_01_16981.mzML Peak height"      
    [17] "PB1 _1-3_01_16944.mzML Peak height"     
    [18] "QC4 pos_1-15_01_16961.mzML Peak height" 
    [19] "O1 pos_1-14_01_16960.mzML Peak height"  
    [20] "QC5 pos_1-21_01_16967.mzML Peak height" 
    [21] "QC1 pos_1-4_01_16948.mzML Peak height"  
    [22] "QC3 pos_1-4_01_16955.mzML Peak height"  
    [23] "QC7 pos_1-33_01_16979.mzML Peak height" 
    [24] "O3 pos_1-5_01_16950.mzML Peak height"   
    [25] "O2 pos_1-19_01_16965.mzML Peak height"  
    [26] "QC6 pos_1-27_01_16973.mzML Peak height" 
    [27] "QC8 pos_1-33_01_16980.mzML Peak height" 
    [28] "QC2 pos_1-4_01_16949.mzML Peak height"  
    [29] "O4 pos_1-7_01_16952.mzML Peak height"   
    [30] "raw1 pos_1-30_01_16976.mzML Peak height"
    [31] "raw2 pos_1-28_01_16974.mzML Peak height"
    [32] "raw4 pos_1-12_01_16958.mzML Peak height"
    [33] "raw3 pos_1-23_01_16969.mzML Peak height"

Note there is no metadata included in this file. Just m/z, retention
time, and a column for each sample, where values are peak heights. We
are using peak height instead of peak area because it is less dependent
on bad peak shape which you get sometimes with Metabolomics.

``` r
data_mzmine <- data_mzmine %>% 
  mutate((across(.cols = 1:ncol(.), .fns = as.numeric)))  #some numbers were not numeric appearing as NAs.
```

# RT filter

Here, we are filtering to only include features that elute between
0.5-8.0 min of the 11 min run.

``` r
data_mzmine_RT <- data_mzmine %>%
  filter(between(`row retention time`, 0.3, 8.0))

# Did it work?
range(data_mzmine_RT$`row retention time`)
```

    [1] 0.3108704 7.9833584

``` r
# How many features do we have now?
dim(data_mzmine_RT)
```

    [1] 6858   33

``` r
colnames(data_mzmine_RT)
```

     [1] "row ID"                                 
     [2] "row m/z"                                
     [3] "row retention time"                     
     [4] "AF3 pos_1-20_01_16966.mzML Peak height" 
     [5] "AF4 pos_1-32_01_16978.mzML Peak height" 
     [6] "MW3 pos_1-22_01_16968.mzML Peak height" 
     [7] "MW2 pos_1-11_01_16957.mzML Peak height" 
     [8] "AF2 pos_1-25_01_16971.mzML Peak height" 
     [9] "AF1 pos_1-13_01_16959.mzML Peak height" 
    [10] "MW1 pos_1-29_01_16975.mzML Peak height" 
    [11] "GR2 pos_1-10_01_16956.mzML Peak height" 
    [12] "MW4 pos_1-16_01_16962.mzML Peak height" 
    [13] "GR3 pos_1-17_01_16963.mzML Peak height" 
    [14] "GR1 pos_1-8_01_16953.mzML Peak height"  
    [15] "GR4 pos_1-24_01_16970.mzML Peak height" 
    [16] "PB2_1-3_01_16981.mzML Peak height"      
    [17] "PB1 _1-3_01_16944.mzML Peak height"     
    [18] "QC4 pos_1-15_01_16961.mzML Peak height" 
    [19] "O1 pos_1-14_01_16960.mzML Peak height"  
    [20] "QC5 pos_1-21_01_16967.mzML Peak height" 
    [21] "QC1 pos_1-4_01_16948.mzML Peak height"  
    [22] "QC3 pos_1-4_01_16955.mzML Peak height"  
    [23] "QC7 pos_1-33_01_16979.mzML Peak height" 
    [24] "O3 pos_1-5_01_16950.mzML Peak height"   
    [25] "O2 pos_1-19_01_16965.mzML Peak height"  
    [26] "QC6 pos_1-27_01_16973.mzML Peak height" 
    [27] "QC8 pos_1-33_01_16980.mzML Peak height" 
    [28] "QC2 pos_1-4_01_16949.mzML Peak height"  
    [29] "O4 pos_1-7_01_16952.mzML Peak height"   
    [30] "raw1 pos_1-30_01_16976.mzML Peak height"
    [31] "raw2 pos_1-28_01_16974.mzML Peak height"
    [32] "raw4 pos_1-12_01_16958.mzML Peak height"
    [33] "raw3 pos_1-23_01_16969.mzML Peak height"

# Cleaning up data

## Create mz_rt

This creates a unique identifier for each feature using its
mass-to-charge ratio (m/z) and retention time (RT).

``` r
MZ_RT <- data_mzmine_RT %>%
  mutate(mz = round(data_mzmine_RT$`row m/z`, digits = 4), # decrease number of decimals for m/z & rt
         rt = round(data_mzmine_RT$`row retention time`, digits = 4),
         .before = 1,
         .keep = "unused") %>%
  unite(mz_rt, c(mz, rt), remove = TRUE) %>% # Combine m/z & rt with _ in between
  rename(mz = `row m/z`,
         rt = `row retention time`,
         row_ID = `row ID`) %>% # rename to be more R friendly
  select(row_ID, everything()) # reorder and move row_ID to front

MZ_RT[1:8, 1:8]
```

    # A tibble: 8 × 8
      row_ID mz_rt            mz    rt AF3 pos_1-20_01_1696…¹ AF4 pos_1-32_01_1697…²
       <dbl> <chr>         <dbl> <dbl>                  <dbl>                  <dbl>
    1    818 56.0494_0.51…  56.0 0.517                  18299                  15820
    2  23445 57.0699_6.42…  57.1 6.42                   57415                  52725
    3  26615 57.0699_7.36…  57.1 7.36                   26035                  25408
    4   5207 58.0651_2.27…  58.1 2.27                   31740                  32051
    5  17794 60.0444_4.87…  60.0 4.88                   26394                  23333
    6  18652 60.0444_5.14…  60.0 5.15                   33627                  30163
    7  17132 60.0444_4.69…  60.0 4.69                   22507                  23826
    8   6019 60.0808_2.37…  60.1 2.37                  775934                 803778
    # ℹ abbreviated names: ¹​`AF3 pos_1-20_01_16966.mzML Peak height`,
    #   ²​`AF4 pos_1-32_01_16978.mzML Peak height`
    # ℹ 2 more variables: `MW3 pos_1-22_01_16968.mzML Peak height` <dbl>,
    #   `MW2 pos_1-11_01_16957.mzML Peak height` <dbl>

## Remove unwanted samples

Removing conditioning QCs and solvent blanks.

``` r
MZ_RT <- MZ_RT %>%
  select(-contains("Conditioning"), -contains("Solvent"))

colnames(MZ_RT)
```

     [1] "row_ID"                                 
     [2] "mz_rt"                                  
     [3] "mz"                                     
     [4] "rt"                                     
     [5] "AF3 pos_1-20_01_16966.mzML Peak height" 
     [6] "AF4 pos_1-32_01_16978.mzML Peak height" 
     [7] "MW3 pos_1-22_01_16968.mzML Peak height" 
     [8] "MW2 pos_1-11_01_16957.mzML Peak height" 
     [9] "AF2 pos_1-25_01_16971.mzML Peak height" 
    [10] "AF1 pos_1-13_01_16959.mzML Peak height" 
    [11] "MW1 pos_1-29_01_16975.mzML Peak height" 
    [12] "GR2 pos_1-10_01_16956.mzML Peak height" 
    [13] "MW4 pos_1-16_01_16962.mzML Peak height" 
    [14] "GR3 pos_1-17_01_16963.mzML Peak height" 
    [15] "GR1 pos_1-8_01_16953.mzML Peak height"  
    [16] "GR4 pos_1-24_01_16970.mzML Peak height" 
    [17] "PB2_1-3_01_16981.mzML Peak height"      
    [18] "PB1 _1-3_01_16944.mzML Peak height"     
    [19] "QC4 pos_1-15_01_16961.mzML Peak height" 
    [20] "O1 pos_1-14_01_16960.mzML Peak height"  
    [21] "QC5 pos_1-21_01_16967.mzML Peak height" 
    [22] "QC1 pos_1-4_01_16948.mzML Peak height"  
    [23] "QC3 pos_1-4_01_16955.mzML Peak height"  
    [24] "QC7 pos_1-33_01_16979.mzML Peak height" 
    [25] "O3 pos_1-5_01_16950.mzML Peak height"   
    [26] "O2 pos_1-19_01_16965.mzML Peak height"  
    [27] "QC6 pos_1-27_01_16973.mzML Peak height" 
    [28] "QC8 pos_1-33_01_16980.mzML Peak height" 
    [29] "QC2 pos_1-4_01_16949.mzML Peak height"  
    [30] "O4 pos_1-7_01_16952.mzML Peak height"   
    [31] "raw1 pos_1-30_01_16976.mzML Peak height"
    [32] "raw2 pos_1-28_01_16974.mzML Peak height"
    [33] "raw4 pos_1-12_01_16958.mzML Peak height"
    [34] "raw3 pos_1-23_01_16969.mzML Peak height"

Renaming processing blanks

``` r
MZ_RT <- MZ_RT %>% 
  rename(Process_Blank_1 = `PB1 _1-3_01_16944.mzML Peak height`) %>% 
  rename(Process_Blank_2 = `PB2_1-3_01_16981.mzML Peak height`)
```

## Clean up file names

``` r
# remove stuff from the end of file names, ".pos.mzML Peak height"
newcolumnnames <- gsub(".pos.*","", colnames(MZ_RT))
colnames(MZ_RT) <- newcolumnnames
```

What are our sample names?

``` r
colnames(MZ_RT)
```

     [1] "row_ID"          "mz_rt"           "mz"              "rt"             
     [5] "AF3"             "AF4"             "MW3"             "MW2"            
     [9] "AF2"             "AF1"             "MW1"             "GR2"            
    [13] "MW4"             "GR3"             "GR1"             "GR4"            
    [17] "Process_Blank_2" "Process_Blank_1" "QC4"             "O1"             
    [21] "QC5"             "QC1"             "QC3"             "QC7"            
    [25] "O3"              "O2"              "QC6"             "QC8"            
    [29] "QC2"             "O4"              "raw1"            "raw2"           
    [33] "raw4"            "raw3"           

# Start filtering

## Filter - Features that are present in 100% of QCs

Subset QCs and filter features to keep only those that are present in
100% of QCs.

``` r
# check dimensions of current df
dim(MZ_RT)
```

    [1] 6858   34

``` r
MZ_RT_QCs <- MZ_RT %>%
  select(mz_rt, contains("QC")) %>% # select QCs
  filter(rowSums(is.na(.)) <= 1) # remove rows that have 1 or more NAs
```

Check dimensions of MZ_RT_QCs

``` r
dim(MZ_RT_QCs)
```

    [1] 6824    9

How many features got removed with this filtering?

``` r
nrow(MZ_RT) - nrow(MZ_RT_QCs)
```

    [1] 34

## Filter - Features that have a CV of more than 30% in the QCs

Here we are removing features that have a CV of more than 30% in the
QCs. The rationale is that if a feature cannot be reproducible measured
in samples that are all the same, it should not be included in our
analysis.

### CV function

Since base R does not have a function to calculate coefficient of
variance, let’s write one.

``` r
cv <- function(x){
        (sd(x)/mean(x))
}
```

### Filtering

``` r
# calculate CV row-wise (1 means row-wise)
QC_CV <- apply(MZ_RT_QCs[, 2:ncol(MZ_RT_QCs)], 1, cv)


# bind the CV vector back to the QC df
MZ_RT_QCs_CV <- cbind(MZ_RT_QCs, QC_CV)

# filter for keeping features with QC_CV <= 0.30 (or 30%)
MZ_RT_QCs_CV_filt <- MZ_RT_QCs_CV %>%
  filter(QC_CV <= 0.30)
```

How many features did I remove with this CV filtering?

``` r
nrow(MZ_RT_QCs) - nrow(MZ_RT_QCs_CV_filt)
```

    [1] 533

### Merge back the rest of the data

MZ_RT_QCs_CV_filt only contains the QCs. We want to keep only the rows
that are present in this df, and then merge back all of the other
samples present in MZ_RT. We will do this by creating a vector that has
the mz_rt features we want to keep, and then using `filter()` and `%in%`
to keep only features that are a part of this list.

``` r
dim(MZ_RT_QCs_CV_filt)
```

    [1] 6291   10

``` r
dim(MZ_RT)
```

    [1] 6858   34

``` r
# make a character vector of the mz_rt features we want to keep
# i.e., the ones that passed our previous filtering steps

features_to_keep <- as.character(MZ_RT_QCs_CV_filt$mz_rt)
```

``` r
MZ_RT_filt <- MZ_RT %>%
  filter(mz_rt %in% features_to_keep)

dim(MZ_RT_filt)
```

    [1] 6291   34

You should have the same number of features in MZ_RT_QCs_CV_filt as you
do in your new filtered df MZ_RT_filt.

``` r
all.equal(nrow(MZ_RT_QCs_CV_filt), nrow(MZ_RT_filt))
```

    [1] TRUE

## Filter - Features that are in the process blanks

We want to remove features that are present in our process blanks as
they are not coming from compounds present in our samples.

Grab the name of the column/sample that is the process blank

``` r
grep("Process_Blank", colnames(MZ_RT_filt), value = TRUE)
```

    [1] "Process_Blank_2" "Process_Blank_1"

Calculate the average value across the QCs, then remove features that
are not at least 10x higher in the QCs than in the process blank. To do
this we will use
[`apply()`](https://www.rdocumentation.org/packages/base/versions/3.6.2/topics/apply).

`apply(X, MARGIN, FUN,...)` where X is your df, MARGIN is 1 for
row-wise, and 2 for col-wise, and FUN is your function

``` r
# pull avg peak height across QCs
avg_height_QC <- apply(MZ_RT_QCs_CV_filt[, 2:ncol(MZ_RT_QCs_CV_filt)], 1, mean)

# bind back to rest of data
MZ_RT_filt_QC_avg <- cbind(MZ_RT_filt, avg_height_QC)

# check dimensions
dim(MZ_RT_filt_QC_avg)
```

    [1] 6291   35

Pull the name of your process blank, and make a new column that
indicates how many fold higher your peak height is in your average QC vs
your process blank.

``` r
# Pull name of process blank 
grep("Process_Blank", colnames(MZ_RT_filt), value = TRUE)
```

    [1] "Process_Blank_2" "Process_Blank_1"

``` r
# Make a new column that has a value of how many fold higher peak height is in QCs as compared to PB
# then you can avg your PBs together and do the same thing
MZ_RT_filt_QC_avg$Process_Blank_1[is.na(MZ_RT_filt_QC_avg$Process_Blank_1)] <- 0
MZ_RT_filt_QC_avg$Process_Blank_2[is.na(MZ_RT_filt_QC_avg$Process_Blank_2)] <- 0


MZ_RT_filt_PB <- MZ_RT_filt_QC_avg %>% 
  mutate(avg_height_PB = (Process_Blank_1 + Process_Blank_2)/2) %>%
  mutate(fold_higher_in_QC = avg_height_QC/avg_height_PB) %>%
  select(row_ID, mz_rt, mz, rt, avg_height_QC, avg_height_PB, fold_higher_in_QC)

head(MZ_RT_filt_PB)
```

      row_ID          mz_rt       mz        rt avg_height_QC avg_height_PB
    1    818 56.0494_0.5168 56.04944 0.5168086      14894.24         170.0
    2  23445 57.0699_6.4204 57.06988 6.4203840      54737.89       54910.5
    3  26615 57.0699_7.3601 57.06988 7.3601040      16009.45       11111.5
    4   5207 58.0651_2.2725 58.06514 2.2725180      30198.56        1104.5
    5  17794 60.0444_4.8756 60.04438 4.8756330      23553.34        4079.0
    6  18652 60.0444_5.1487 60.04438 5.1486883      31415.89        4359.5
      fold_higher_in_QC
    1        87.6131563
    2         0.9968566
    3         1.4407999
    4        27.3413875
    5         5.7742924
    6         7.2063065

``` r
dim(MZ_RT_filt_PB)
```

    [1] 6291    7

We want to keep features that are at least 10x higher in QCs than
process blanks, and we also want to keep Infs, because an Inf indicates
that a feature absent in the process blanks (i.e., you get an Inf
because you’re trying to divide by zero).

``` r
# keep features that are present at least 10x higher in QCs vs PB
# or, keep NAs because those are absent in blank

PB_features_to_keep <- MZ_RT_filt_PB %>%
  filter(fold_higher_in_QC > 10 | is.infinite(fold_higher_in_QC)) 

dim(PB_features_to_keep)
```

    [1] 4400    7

How many features did we remove?

``` r
nrow(MZ_RT_filt_QC_avg) - nrow(PB_features_to_keep)
```

    [1] 1891

Bind back metadata.

``` r
MZ_RT_filt_PBremoved <- MZ_RT_filt_QC_avg %>%
  filter(mz_rt %in% PB_features_to_keep$mz_rt)
```

## Filter - Removing duplicates

Do we have any duplicate features?

``` r
get_dupes(MZ_RT_filt_PBremoved, mz_rt)
```

    No duplicate combinations found of: mz_rt

     [1] mz_rt           dupe_count      row_ID          mz             
     [5] rt              AF3             AF4             MW3            
     [9] MW2             AF2             AF1             MW1            
    [13] GR2             MW4             GR3             GR1            
    [17] GR4             Process_Blank_2 Process_Blank_1 QC4            
    [21] O1              QC5             QC1             QC3            
    [25] QC7             O3              O2              QC6            
    [29] QC8             QC2             O4              raw1           
    [33] raw2            raw4            raw3            avg_height_QC  
    <0 rows> (or 0-length row.names)

``` r
MZ_RT_filt_PBremoved_nodupes <- MZ_RT_filt_PBremoved %>%
  distinct(mz_rt, .keep_all = TRUE)

# how many duplicates did we remove?
nrow(MZ_RT_filt_PBremoved) - nrow(MZ_RT_filt_PBremoved_nodupes)
```

    [1] 0

``` r
# check for dupes again, should be none
get_dupes(MZ_RT_filt_PBremoved_nodupes, mz_rt)
```

    No duplicate combinations found of: mz_rt

     [1] mz_rt           dupe_count      row_ID          mz             
     [5] rt              AF3             AF4             MW3            
     [9] MW2             AF2             AF1             MW1            
    [13] GR2             MW4             GR3             GR1            
    [17] GR4             Process_Blank_2 Process_Blank_1 QC4            
    [21] O1              QC5             QC1             QC3            
    [25] QC7             O3              O2              QC6            
    [29] QC8             QC2             O4              raw1           
    [33] raw2            raw4            raw3            avg_height_QC  
    <0 rows> (or 0-length row.names)

``` r
dim(MZ_RT_filt_PBremoved_nodupes)
```

    [1] 4400   35

# Remove samples that we don’t need anymore.

``` r
MZ_RT_filt_PBremoved_nodupes_final <- MZ_RT_filt_PBremoved_nodupes %>%
  select(-Process_Blank_1, -Process_Blank_2, -avg_height_QC)

dim(MZ_RT_filt_PBremoved_nodupes_final)
```

    [1] 4400   32

``` r
colnames(MZ_RT_filt_PBremoved_nodupes_final)
```

     [1] "row_ID" "mz_rt"  "mz"     "rt"     "AF3"    "AF4"    "MW3"    "MW2"   
     [9] "AF2"    "AF1"    "MW1"    "GR2"    "MW4"    "GR3"    "GR1"    "GR4"   
    [17] "QC4"    "O1"     "QC5"    "QC1"    "QC3"    "QC7"    "O3"     "O2"    
    [25] "QC6"    "QC8"    "QC2"    "O4"     "raw1"   "raw2"   "raw4"   "raw3"  

# Save your file

Now you have a list of features present in your samples after filtering
for CV in QCs, and removing all the extraneous columns we added to help
us do this, along with removing any process blanks.

``` r
write_xlsx(MZ_RT_filt_PBremoved_nodupes_final,
          "feature_list_pos_filtered.xlsx")
```
