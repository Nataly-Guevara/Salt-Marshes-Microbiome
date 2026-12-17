# Amplicon sequence processing and filtering

Demultiplexed paired-end FASTQ files returned by the Australian Genome Research Facility (AGRF) were processed separately for the 16S rRNA gene and ITS datasets using DADA2. Of the 105 environmental samples submitted for sequencing, 103 were retained for 16S rRNA gene analyses and 87 for ITS analyses. Libraries that did not satisfy AGRF quality-control requirements were not included among the returned FASTQ files. Read retention was monitored throughout sequence processing on a per-sample basis (Supplementary Tables S3a–b).

## 16S rRNA gene sequence processing

Primer sequences were removed from demultiplexed paired-end 16S rRNA gene reads using Cutadapt v5.0. The forward primer 341F (5′-CCTACGGGNGGCWGCAG-3′) was removed from forward reads and the reverse primer 805R (5′-GACTACHVGGGTATCTAATCC-3′) from reverse reads, using a minimum primer-overlap length of 3 bp.

Primer-trimmed reads were subsequently quality filtered using DADA2 filterAndTrim. Forward reads were truncated to 260 bp and reverse reads to 200 bp (truncLen = c(260, 200)). A maximum of two expected errors was permitted in both forward and reverse reads (maxEE = c(2, 2)), reads were truncated at the first quality score ≤2 (truncQ = 2), and PhiX reads were removed (rm.phix = TRUE). Filtered reads were written as compressed FASTQ files.

Filtered forward and reverse reads were dereplicated using derepFastq. Error models were learned independently for forward and reverse reads using learnErrors from a randomly selected subset of 20 samples. Denoising was then performed using the DADA2 sample-inference algorithm in six processing batches. The batch-specific denoised forward-read objects were combined into a single forward-read object, and the corresponding reverse-read objects were combined separately. The combined denoised reads were subsequently merged with their corresponding filtered paired-end reads using mergePairs. The merged reads were then represented in a full ASV table for subsequent filtering.

Before chimera removal, ASVs with a total abundance of fewer than three reads across the complete dataset were removed. Chimeric sequences were subsequently identified and removed de novo using removeBimeraDenovo with the consensus method. Taxonomy was assigned to the resulting filtered, chimera-free ASV table using the SILVA v138.1 reference training set. ASVs not assigned to Bacteria or Archaea were subsequently removed, together with ASVs classified as chloroplasts or mitochondria. The final analysis-ready 16S rRNA gene dataset comprised 103 biological samples and 32,530 ASVs.

## ITS sequence processing

Paired-end ITS reads were quality filtered using DADA2 filterAndTrim. Forward reads were truncated to 250 bp and reverse reads to 200 bp (truncLen = c(250, 200)). Reads containing ambiguous bases were discarded (maxN = 0), a maximum of two expected errors was permitted in both forward and reverse reads (maxEE = c(2, 2)), and reads were truncated at the first quality score ≤2 (truncQ = 2).

Error models were learned independently from the filtered forward and reverse reads using learnErrors. Reads were then dereplicated using derepFastq and denoised independently in each direction using the DADA2 sample-inference algorithm. Denoised forward and reverse reads were merged using mergePairs, and the resulting merged sequences were used to construct an ASV table. Chimeric sequences were identified and removed de novo using removeBimeraDenovo with the consensus method.

Taxonomy was assigned directly to the chimera-free ASV table using the UNITE fungal reference database (dynamic release, 19 February 2025; sh_general_release_dynamic_19.02.2025.fasta). ASVs not assigned to Fungi, including metazoan and other non-target sequences, were subsequently removed. The final analysis-ready ITS dataset comprised 87 biological samples and 11,176 ASVs.
