There can be several scenarios where users would prefer **NOT** to use annotations directly fetched from the main *blessy* wrapper, which can be done with the alternative blessy.usingCustomAnnotation() wrapper: 

1. Using user-provided annotations

To run *blessy* using annotations **NOT** from UCSC, user must ensure that their provided annotations are first read into BED12-like R data frames. The data frame must include the following columns:

**chrom**- Chromosome or scaffold name of the feature.

**chromStart** - Start coordinate on the chromosome or scaffold for the feature considered.

**chromEnd** - End coordinate on the chromosome or scaffold for the feature considered.

**blockCount** - Number of blocks (exon for transcripts, domain-block for domains) on the line of the BED-like data frame.

**blockSizes** - List of values separated by commas corresponding to the size of the blocks (the number of values must correspond to that of the 'blockCount').

**blockStarts** - List of values separated by commas corresponding to the starting coordinates of the blocks, coordinates calculated relative to those present in the chromStart column (the number of values must correspond to that of the 'blockCount').

**thickStart** - **(for transcript only)** Start coordinate of the coding sequence of the transcript.

**thickEnd** - **(for transcript only)** End coordinate of the coding sequence of the transcript.

**geneName** - **(for transcript only)** Identifier of the gene the transcript belongs to.

For GTF annotations, *blessy* offers the function **blessy.GTFtoBEDdf()** to convert a GTF file into the required BED-like format. For example, user can choose a given annotation track from gencodegenes.org/human and load it as below: 

```R
customTranscriptAnnotation <- blessy.GTFtoBEDdf("path/to/gencode.v47.basic.annotation.gtf", geneID = FALSE)
```

*blessy* can then use this annotation to define the DoCo class and aggregate the provided transcript count:

```R
blessy_outs_custom <- blessy.usingCustomAnnotation(customTranscriptAnnotation, DomainAnnotation, transcriptCount, coordinates = TRUE)
```
**customTranscriptAnnotation** - A BED-like data frame or a GRangesList representing transcript annotation with required columns/information. 

**customDomainAnnotation** - A BED-like data frame or a GRangesList representing domain annotation with required columns/information. 

**transcriptCount** - An R data frame containing RNA-Seq transcript count. The first column must be named 'TranscriptID' storing string values of transcript identifiers. Other columns are considered numeric count across different biological samples.

**coordinates** - A boolean value to decide if the coordinates of protein domains would be kept in the final DoCo string or not. Generally, setting this value to FALSE further deduplicates and reduces the number of DoCo values in a given dataset. Default is set to TRUE.

In this example, we worked with the Basic gene annotation GTF of the GENCODE human annotation Release 47. To acess the GTF, click [here](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.basic.annotation.gtf.gz).

```R
# Load library
library(longhaul)

# Load count
tx_count <- read.table("example_transcript_count.txt")

# Get domain annotation via blessy
domain_df <- blessy.getDomainTrack("hg38", "unipDomain")

# Load and convert the GTF transcript annotation
tx_df <- blessy.GTFtoDataFrame("gencode.v47.basic.annotation.gtf", geneID = T)

# Run blessy using custom annotation 
gtf_run <- blessy.usingCustomAnnotation(tx_df, domain_df, tx_count)
doco_count <- gtf_run$doco_count
doco_dict <- gtf_run$doco_dict

```

<br>

2. Using multiple tracks for transcript or domain annotations

Users can choose to retrieve multiple domain annotation tracks via blessy.getDomainTrack() (see [Functions and Use Cases](#functions-and-use-cases)), and integrate these domain tracks into one comprehensive domain annotation using simple R commands. Once the final annotation data frame is created, it can be use as an input to blessy.usingCustomAnnotation().

```R

# Load library
library(longhaul)
library(dplyr)

# Fetch domain tracks from the UCSC Genome Browser
unipDomain <- blessy.getDomainTrack("hg38", "unipDomain")
unipInterest <- blessy.getDomainTrack("hg38", "unipInterest")

# Combine the two data frames
combined_df <- bind_rows(unipDomain, unipInterest)

# Filter out rows containing "Disordered"
filtered_df <- combined_df %>% 
  filter(!grepl("Disordered", name)) 

# Sort 
domain_df <- filtered_df %>% 
  arrange(chrom, chromStart) 

# Load transcript count
tx_count <- read.table("example_transcript_count.txt")

# Fetch transcript annotation from the UCSC browser
tx_df <- blessy.getTranscriptTrack("hg38", "wgEncodeGencodeCompV44")

# Perform blessy using custom annotations
blessy_outs_custom <- blessy.usingCustomAnnotation(tx_df, domain_df, tx_count)

```

<br>

<hr style="border: 1px solid #000;">
