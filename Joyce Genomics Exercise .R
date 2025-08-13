################################################################################
# Setting up files/packages
################################################################################

# loading in all packages
library(tibble)
library(tidyverse)
library(dplyr)

# importing all bed files (CHANGE PATH IF REQUIRED)

WGS_Mutations <- as.data.frame(read.table("F:/Learning R/genomics-exercise-master/genomics-exercise-master/WGS_mutations.bed"))
Replication_Timing <- as.data.frame(read.table("F:/Learning R/genomics-exercise-master/genomics-exercise-master/Replication_timing.bed"))
GENCODE_Known_Canonical_TSS <- as.data.frame(read.table("F:/Learning R/genomics-exercise-master/genomics-exercise-master/GENCODE_known_canonical_TSS.bed"))

# converting dataframes into tibble files using as_tibble() 

Tbl_WGS_Mutations <- as_tibble(WGS_Mutations)  
Tbl_Replication_Timing <- as_tibble(Replication_Timing)
Tbl_GENCODE_Known_Canonical_TSS <- as_tibble(GENCODE_Known_Canonical_TSS)

# WGS_Mutations: list of somatic mutations from cancer sample
# mutation coordinates, reference, and mutant base (5th and 6th column)

# Replication_Timing: replication timings for all regions in human genome
# refers to whether a region in genome is replicated early or late (when cell 
# undergoes repliation), high = early, low = late 

# GENCODE_Known_Canonical_TSS: transcription start site of all coding genes

# Basic cleaning / reformatting:

# Removing  excess columns with no data V4 and V7

Tbl_WGS_Mutations <- Tbl_WGS_Mutations[,!(names(Tbl_WGS_Mutations) %in% c("V4", "V7", "V8"))]

# renaming columns in Tbl_WGS_Mutations file
Tbl_WGS_Mutations <- Tbl_WGS_Mutations %>%
  rename(
    Chromosome = V1,
    Start = V2,
    End = V3,
    Reference_Base = V5,
    Mutant_Base = V6
  )

# renaming the columns in Tbl_Replication_Timing

Tbl_Replication_Timing <- Tbl_Replication_Timing %>%
  rename(
    Chromosome = V1,
    Start = V2,
    End = V3,
    Replication_Time = V4
  )

# removing excess column in Tbl_GENCODE_Known_Canonical_TSS

Tbl_GENCODE_Known_Canonical_TSS <- Tbl_GENCODE_Known_Canonical_TSS[,!(names(Tbl_GENCODE_Known_Canonical_TSS) %in% "V5")]

# renaming the columns in Tbl_GENCODE_Known_Canonical_TSS

Tbl_GENCODE_Known_Canonical_TSS <- Tbl_GENCODE_Known_Canonical_TSS %>%
  rename(
    Chromosome = V1,
    Start = V2,
    End = V3,
    GENCODE_TSS = V4,
    Strand = V6
  )

  
################################################################################
# How many mutations are in the cancer genome? 
################################################################################



# can use nrow() to determine how many rows/entries there ar

dim(WGS_Mutations)
nrow(WGS_Mutations)
ncol(WGS_Mutations)

# 4631 
# Answer: there are 4631 mutations in cancer genome

# further work could be done to assess number of unique coordinates

num_unique_coords <- nrow(unique(Tbl_WGS_Mutations[,"Start"]))
num_unique_coords

#4631


################################################################################
# What is the median size (in base pairs) of regions in the 
# replication timing file?
################################################################################

# Region size is determined as end position - start position
# therefore, take the median of those sizes using median()
# Create new size of region column and add it to tbl

Tbl_Replication_Timing <- Tbl_Replication_Timing %>%
  mutate(Size_of_Region = End - Start) %>%
  relocate(Size_of_Region, .before = Replication_Time)

# use median() to determine median of Size of Region column

median(Tbl_Replication_Timing$Size_of_Region)

# 1000
# Answer the median size of regions in replication timing file is 1000
# however every region is 1000, weird.

################################################################################
# List the top 5 earliest replication region in the genome.
################################################################################

# Rearranged the file to descending order by replication time as the
# higher the replication time, the earlier the region is replicated
# slice_head() to show first 5 rows after sorting

Top_5_Replication_Time <- Tbl_Replication_Timing %>%
  arrange(desc(Replication_Time)) %>%
  slice_head (n = 5)
  
rm(Top_5_Replication_Time)

Top_5_Replication_Time

# Answers shown below:
# 1 chr10      80941499 80942499           1000             73.1628
# 2 chr10      80942499 80943499           1000             73.1627
# 3 chr10      80940499 80941499           1000             73.1621
# 4 chr10      80943499 80944499           1000             73.1618
# 5 chr10      80939499 80940499           1000             73.1607

################################################################################
# How many mutations are there in the 10,000 latest replicating regions?
################################################################################

# Goal 1 : Identify latest 10,000 replicating regions
# Goal 2 : Determine number of mutations linked 

# Create new table with 10,000 lowest replication time using arrange(asc)
# used select() to keep only columns we want

Latest_Regions <- Tbl_Replication_Timing %>%
  arrange(Replication_Time) %>%
  slice_head(n = 10000) %>% 
  select(Chromosome, Start, End, Replication_Time)

# Now we need to join information from WGS Mutations to determine 
# whether the mutations fall within the replicating regions

# This can be done with IRanges and Genomic Ranges Packages 
# BUT we will go with a tidyverse approach 

# Creating a combined dataframe, adding columns based on matching observations
# by filtering using row-wise conditions (y to x)
# inner_join() only keeps data from x (latest regions) if it has a matching key 
# (chromosome) from y (mutations)
# suffix = c("_mut", "_region")), this adds a suffix for columns that clash/duplicate
# name so it will append _Mut (for clashes from Mutations dataset) and _Region

Mutations_in_Latest_Regions <- Tbl_WGS_Mutations %>%
  inner_join(Latest_Regions, by = "Chromosome", suffix = c("_Mut", "_Region"), relationship = "many-to-many")

# We can then filter for the mutation ranges within the replicating 
# timing regions using filter()
# Start_Mut must be occur at the same position or after the Start_Region 
# AND (must be fulfilled simultaneously) 

Mutations_in_Latest_Regions <- Mutations_in_Latest_Regions %>%
  filter(Start_Mut >= Start_Region & End_Mut <= End_Region) %>%
  arrange(Replication_Time)

# We now have dataset showing all mutations within the 10,000 latest regions
# Using nrow() we can count number of mutations within

nrow(Mutations_in_Latest_Regions)

# 219 
# there are 219 mutations within the 10,000 latest replicating regions

################################################################################
# Is the mutation rate generally higher in the early or late
# replicating regions?
################################################################################

# Goal 1: Split dataset into Early and Late
# Goal 2: Identify overlapping mutations within regions 
# Goal 3: Using Early and Late label count number of mutations

# generate variable to split replication dataset, using median()

median_rep_time <- median(Tbl_Replication_Timing$Replication_Time)

# adding extra column of labels for "early" above/equal to median
# and "late" for below median value
# ifelse(test/condition, yes, no)

Tbl_Replication_Timing <- Tbl_Replication_Timing %>%
  mutate(Early_or_Late = ifelse(Replication_Time >= median_rep_time, "Early", "Late"))

# Add mutations dataset if it falls within the region of replication 

Mutations_per_Region <- Tbl_WGS_Mutations %>%
  inner_join(Tbl_Replication_Timing, by = "Chromosome", suffix = c("_Mut", "_Region"), relationship = "many-to-many") %>%
  filter (Start_Mut >= Start_Region & End_Mut <= End_Region) %>%
  group_by(Early_or_Late) %>%
  summarise(num_mutations = n())

Mutations_per_Region

# Early: 2582
# Late: 2049
# Answer: There are generally more mutations in the early replicating regions

# I don't have enough RAM so switched to pc over laptop

################################################################################
# What type of DNA repair defect is this cancer likely to have based on 
# the difference in mutation rate of the early and late replicating regions? 
################################################################################



################################################################################
# What cancer type do you think this sample is from?
################################################################################


################################################################################
#Using GENCODE_known_canonical_TSS.bed, write a script to generate
# a file containing all genes with bidirectional promoters
################################################################################

# Forward strand (Gene 1, with TSS same direction)
# Reverse strand (Gene 2, with TSS reverse direction, to left)
# Want to generate dataset of all genes that are at most 1kb 
# apart on opposing strands (positive + / negative -)

# Goal 1: Filter for potential gene pairs 
# Goal 2: Further separate genes by forward/reverse strand
# Goal 3: Find bidirectional pairs

# Separate out forward and reverse strands, create new datasets

forward_genes <- Tbl_GENCODE_Known_Canonical_TSS %>% 
  filter(Strand == "+") %>%
  rename(Forward_GENCODE_TSS = GENCODE_TSS)

reverse_genes <- Tbl_GENCODE_Known_Canonical_TSS %>% 
  filter(Strand == "-") %>%
  rename(Reverse_GENCODE_TSS = GENCODE_TSS)

# Identifying pairs through inner_join() conditions

Bidirectional_Promoters <- forward_genes %>%
  inner_join(reverse_genes,                   #combines for/rev genes by chromosome key
            by = "Chromosome",                #adds _for/rev to identical column name
            suffix = c("_forward","_reverse"), #allows multiple forwards to reverses
            relationship = "many-to-many") %>% #could have 3 same for-gene to same rev
  filter(                                      #difference is less than 1000
    abs(Start_forward - Start_reverse) <= 1000, #abs() absolute value (always positive)
    End_forward < Start_reverse | End_reverse < Start_forward
    ) %>%
  select(                            #For better readability,
    Chromosome,                      #only picking wanted columns
    Gene1 = Forward_GENCODE_TSS,
    Gene2 = Reverse_GENCODE_TSS
  )
  





