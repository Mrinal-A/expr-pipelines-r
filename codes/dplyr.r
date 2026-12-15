#https://datacarpentry.github.io/genomics-r-intro/05-dplyr.html
#setting new working directory
> getwd()
> setwd("/home/mahe/urmi/s3/r/dplyr")

#installing packages
install.packages("dplyr") ## installs dplyr package
install.packages("tidyr") ## installs tidyr package
install.packages("ggplot2") ## installs ggplot2 package
install.packages("readr") ## install readr package

#loading packages
library("dplyr")          ## loads in dplyr package to use
library("tidyr")          ## loads in tidyr package to use
library("ggplot2")          ## loads in ggplot2 package to use
library("readr")          ## load in readr package to use\

#downloading dataset and saving locally as variants.csv
download.file("https://raw.githubusercontent.com/datacarpentry/genomics-r-intro/main/episodes/data/combined_tidy_vcf.csv", destfile = "variants.csv")

# 2. Read that local file into the R variable 'variants'
variants <- read_csv("variants.csv")

#Selecting columns and filtering rows
select(variants, sample_id, REF, ALT, DP)

#Select all columns except certain ones, put a “-” in front of the variable to exclude it.
select(variants, -CHROM)

#ends_with() allows you to select columns that ends with specific letters.
select(variants, ends_with("B"))

#Give a clean overview of your data frame, showing the number of rows/columns, column types, and the first few entries.
glimpse(variants)

#Subsets rows based on specific conditions 
filter(variants, sample_id == "SRR2584863" & DP > 20)

#group_by() & summarize()
#Perform "split-apply-combine" operations, letting you calculate statistics by group. (group_by() and summarize())
# Calculate the average read depth (DP) and maximum quality (QUAL) for each sample_id
variants %>%
  group_by(sample_id) %>%
  summarize(
    mean_dp = mean(DP, na.rm = TRUE),
    max_qual = max(QUAL, na.rm = TRUE),
    count = n()
  )
  
#mutate()
#Add a new column or modifies an existing column based on a calculation.
# Create a new column 'QUAL_normalized' by dividing QUAL by 100
variants %>%
  mutate(QUAL_normalized = QUAL / 100) %>%
  select(sample_id, POS, QUAL, QUAL_normalized)
  
 #pivot_longer and pivot_wider : reshape data frames between wide and long formats.
##pivot_longer() makes wide data longer by collapsing multiple columns into name-value pairs.
##pivot_wider() makes long data wider by spreading rows out into multiple columns.

# Example 1: pivot_longer()
# Let's take a small subset of columns and make them long
subset_data <- variants %>% select(sample_id, POS, QUAL, DP)

long_variants <- subset_data %>%
  pivot_longer(
    cols = c(QUAL, DP), 
    names_to = "measurement_type", 
    values_to = "measurement_value"
  )

head(long_variants)

# Example 2: pivot_wider()
# Take the long data we just created and spread it back out to wide format
wide_variants <- long_variants %>%
  pivot_wider(
    names_from = measurement_type, 
    values_from = measurement_value
  )

head(wide_variants)

#Create a table that contains all the columns with the letter “i” and column “POS”, without columns “Indiv” and “FILTER”. 
new_table_filtered <- select(variants, contains("i"), POS, -Indiv, -FILTER)
new_table_filtered

#Choosing rows
filter(variants, sample_id == "SRR2584863")

#filter() will keep all the rows that match the conditions that are provided
# rows for which the reference genome has T or G
filter(variants, REF %in% c("T", "G"))

# rows that have TRUE in the column INDEL
filter(variants, INDEL)

# rows that don't have missing data in the IDV column
filter(variants, !is.na(IDV))

# rows with QUAL values greater than or equal to 100
filter(variants, QUAL >= 100)


#filter() allows you to combine multiple conditions. Separate them using a , as arguments to the function, they will be combined using the & (AND) logical operator. If you need to use the | (OR) logical operator, you can specify it explicitly:
#filter(variants, sample_id == "SRR2584863" & QUAL >= 100)
filter(variants, sample_id == "SRR2584863", QUAL >= 100)

# using `|` logical operator
filter(variants, sample_id == "SRR2584863", (MQ >= 50 | QUAL >= 100))

#Select all the mutations that occurred between the positions 1e6 (one million) and 2e6 (inclusive) that have a QUAL greater than 200, and exclude INDEL mutations. To flip logical values such as TRUE to a FALSE, we can use to negation symbol “!”
mutations <- filter (variants, POS >= 1e6, POS <= 2e6 , !INDEL, (QUAL > 200))
mutations

# Pipes in R look like %>%; allow you to select and filter; "then"
SRR2584863_variants <- variants %>%
  filter(sample_id == "SRR2584863") %>%
  select(REF, ALT, DP)
 SRR2584863_variants
  
 #Similar to head() and tail() functions, use tidyverse function slice()
 SRR2584863_variants %>% slice(1:6)
 
 #Challenge solution
pipe_variants <- variants %>%
	filter( sample_id == "SRR2584863", DP >= 10) %>%
	slice (5:11) %>%
	select (sample_id, DP, REF, ALT, POS)
pipe_variants 

#Q. exclude INDELS, pnly keep QUAl >= 200, DP >= 10, summarize table containing number ofvariants, mean DP, mean quality score and sample id, for each sample.
high_conf_snps <- variants %>%
	filter (!INDEL, QUAL >= 200, DP >= 10) %>%
group_by (sample_id) %>%
summarize (
	no_of_variants = n(),
	mean_DP = mean (DP),
	mean_QUAL = mean (QUAL)
)
	
high_conf_snps
