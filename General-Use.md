*blessy* performs two tasks: 

1. Create the DoCo class 

*blessy* takes in a transcript and a domain annotation, and map domains to each transcript they belong to based on genomic coordinates provided by the provided annotations. Next, irrelevant mappings are filtered. *blessy* then checks for the domain phasing and the gene of each transcript to categorize the transcripts into different DoCo groups. Finally, *blessy* summarizes the hierarchical order of gene, DoCo and transcript into a phasing dictionary. 

2. Aggregate transcript count to DoCo count

Once the information of the DoCo class is generated, *blessy* aggregate transcripts within a provided count into the DoCo-level count by matching the Transcript ID from the built dictionary and the given count. 

Based on these tasks, the wrapper function of *blessy* requires transcript and protein domain annotations to create the DoCo class. The default mode of *blessy* uses annotation identifiers of the UCSC Genome Browser, along with their assembly identifier. Additionally, an RNA-Seq transcript count must be provided for aggregating count at transcript-level to DoCo-level, once the information on DoCo class is generated. 

<br> 

```R
# Wrapper function for blessy
blessy_outs <- blessy(genomeAssembly, transcriptAnnotation, domainAnnotation, transcriptCount, unique_domain = FALSE, coordinates = TRUE)
```

**genomeAssembly** - A string specifying the UCSC assembly identifier used for the two transcriptAnnotation and domainAnnotation below. This string corresponds to the identifier which can be found at the end of the 'Assembly' option in the [UCSC Table Browser](https://genome.ucsc.edu/cgi-bin/hgTables), or the 'Database' seen in the 'Data format description' page of a specific track. (e.g., "hg38").

**transcriptAnnotation** - A string specifying the UCSC table identifier of a transcript track. This string corresponds to the 'Table' option in the [UCSC Table Browser](https://genome.ucsc.edu/cgi-bin/hgTables), or the 'Primary Table' seen in the 'Data format description' page of a specific track. (e.g., "wgEncodeGencodeBasicV44"). 

**domainAnnotation** - A string specifying the UCSC table identifier of a domain track. This string corresponds to the 'Table' option in the [UCSC Table Browser](https://genome.ucsc.edu/cgi-bin/hgTables), or the 'Primary Table' seen in the 'Data format description' page of a specific track. (e.g., "unipDomain").

**transcriptCount** - An R data frame containing RNA-Seq transcript count. The first column must be named 'TranscriptID' storing string values of transcript identifiers, and the IDs must be compatible with what found in transcriptAnnotation. Other columns are considered numeric count across different biological samples.

**unique_domain** - A logical value indicating whether to deduplicate domains by keeping only unique domain values per transcript. Setting this value to TRUE reduces the number of unique DoCo values in a given annotation. Default is set to FALSE. 

**coordinates** - A boolean value to decide if the coordinates of protein domains would be kept in the final DoCo string or not. Generally, setting this value to FALSE further deduplicates and reduces the number of unique DoCo values in a given annotation. Default is set to TRUE. 

**NOTE**: We highly recommend using the GENCODE or NCBI RefSeq tracks for transcript annotation and UniProt or Pfam tracks for domain annotation, as *blessy* is tailored around these annotations.

For demonstration, we included an example transcript count which can be found in */data*, and a runnable code example on how to perform differential Doco analysis below. 

Firstly, *blessy* is loaded via longhaul. For the transcript count, it must be loaded as an R data frame. The first column must be named 'TranscriptID', and the other columns must store numeric count across different samples. 

```R
# Load library
library(longhaul)

# Load transcript count
tx_count <- read.table("example_transcript_count.txt")

# Check for correct naming 
colnames(tx_count)[1] <- "TranscriptID"

head(tx_count, 5)

  TranscriptID ctrl1_sorted ctrl2_sorted ctrl3_sorted de1_sorted de2_sorted de3_sorted
1     BambuTx1     10.00000      7.07535      6.00000   10.51017    3.00000          4
2     BambuTx2      4.00000      0.00000      3.00000    4.25762    4.00000          4
3     BambuTx3      3.25000      0.00000      6.22631    5.64950    2.48888          0
4     BambuTx4      2.00000      3.00000     10.00000    7.00000    9.00000         10
5     BambuTx5      9.81388      3.93677      7.00000    3.44883   12.00000          6

```
In this example, we perform blessy using the The GENCODE Genes track for transcript annotation and the UniProt/SwissProt for domain annotation. *blessy* can simply be run as:

```R
# Perform blessy
blessy_outs <- blessy(genomeAssembly = "hg38", transcriptAnnotation = "wgEncodeGencodeCompV44", 
                      domainAnnotation = "unipDomain", transcriptCount = tx_count)

Pipeline completed. Returning results...
Warning messages:
...
5: In blessy.createDoCoCount(phasing_dict, transcriptCount) :
  Number of uncommon transcripts grouped: 363
```
Typically, a *blessy* run takes from 3 to 6 minutes depending on the size of the transcript count. As the DoCo count is generated from looking up the transcript IDs in the initial count using the phasing dictionary, there may be transcript not found in our dictionary. These uncommon transcript includes novel transcripts (denoted as 'BambuTx' in our example), or transcript not present in used annotation. *blessy* returns a warning on the total number of uncommon transcripts, and group them to the ';;;' DoCo. 
<br>

Once *blessy* finished, it returns a dictionary showing the hierarchical relationship between gene, DoCo and transcript, as well as the count data now at DoCo level. 

```R
# Get phasing dictionary and DoCo count 
phasing_dict <- blessy_outs$phasing_dict
doco_count <- blessy_outs$doco_count
```
The DoCo count can be used to perform a new analysis termed 'Differential DoCo Usage', or DDU for short. Like DTU, DDU helps discovering the domain phasings/combinations with the most drastic changes within a gene between two biological conditions. Here, we perform an example DDU analysis on the created DoCo count above.
 
```R
# Downstream analysis: Differential DoCo Usage

# Load library
library(edgeR)

# Filter uncommon/unassigned transcripts
doco_count <- doco_count[doco_count$DoCo != ";;;", ]

# Create a GeneID column 
doco_count$GeneID <- sub(".*;;;\\s*", "", doco_count$DoCo)
doco_count <- doco_count[, c("DoCo", "GeneID", setdiff(names(doco_count), c("DoCo", "GeneID")))]
doco_count <- doco_count[-1, ]

# Create DGEList object for differential analysis
genes <- data.frame(GeneID = doco_count$GeneID, DoCo=doco_count$DoCo)
counts <- doco_count[,3:8]
group <- c(rep(1:2, each=3))
y <- DGEList(counts=counts, group=group, genes=genes)

# Proceed normalization
keep <- filterByExpr(y, group=group)
table(keep)
y <- y[keep,,keep.lib.sizes=FALSE]
y <- normLibSizes(y)
y$samples

# Estimate dispersion
design <- model.matrix(~group)
y <- estimateDisp(y,design)

# Fit models
fit <- glmQLFit(y,design)
lrt <- glmQLFTest(fit)


# Perform Differential DoCo Usage
sp <- diffSpliceDGE(fit, geneid="GeneID", exonid ="DoCo")
DDU_top_DoCos <- topSpliceDGE(sp, test = 'exon', n = Inf)
DDU_top_genes <- topSpliceDGE(sp, test = 'gene', n = Inf)

# DDU result at DoCo level
head(DDU_top_DoCos)
      GeneID
15861  RPL27
15363    B2M
15364    B2M
22746 SQSTM1
23226 COL1A1
23227 COL1A1
                                                                                                                                                                                                    DoCo
15861                                                                                                                                                           KOW::chr17:42998768-43002675(+);;; RPL27
15363                           Immunoglobulin...::chr15:44715499-44715685(+),Ig-like C1-type::chr15:44715427-44715694(+),Ig-like::chr15:44715427-44715667(+),Ig-like::chr15:44711600-44715694(+);;; B2M
15364                                                               Immunoglobulin...::chr15:44715499-44715685(+),Ig-like C1-type::chr15:44715427-44715694(+),Ig-like::chr15:44715427-44715667(+);;; B2M
22746 UBA::chr5:179833781-179836572(+),ZZ-type::chr5:179824086-179824258(+),zinc finger::chr5:179823922-179824075(+),ZZ-type::chr5:179823922-179824075(+),ZZ-type::chr5:179823922-179824057(+);;; SQSTM1
23226                                                                                                           VWFC::chr17:50199762-50199939(-),Fibrillar coll...::chr17:50185504-50186769(-);;; COL1A1
23227                                                                                                                                                         VWFC::chr17:50199762-50199939(-);;; COL1A1

          logFC   exon.F      P.Value          FDR
15861  7.495314 298.2791 1.285091e-15 1.761860e-12
15363 -4.698908 237.7012 1.500290e-14 8.042396e-12
15364  4.513314 234.4811 1.759824e-14 8.042396e-12
22746  5.829288 269.7784 7.045348e-14 2.414793e-11
23226 -4.864328 218.7054 6.598336e-13 1.809264e-10
23227  5.092494 212.9908 8.602816e-13 1.965743e-10

# DDU result at gene level
head(DDU_top_genes)

      GeneID NExons   gene.F      P.Value          FDR
15364    B2M      3 236.4201 2.416614e-17 1.536966e-14
15861  RPL27      2 348.9054 1.994207e-16 6.341578e-14
22746 SQSTM1      2 428.2814 5.739265e-16 8.744643e-14
23227 COL1A1      2 431.6961 6.080076e-16 8.744643e-14
15041    DES      3 208.2958 6.874720e-16 8.744643e-14
22563 TUBA1A      2 401.8365 1.256326e-15 1.331706e-13


```
<hr style="border: 1px solid #000;">