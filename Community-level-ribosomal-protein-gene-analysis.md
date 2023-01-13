This wiki encapsulates the pipeline used to analyse microbial community diversity and composition based on single-copy ribosomal protein genes. In order to follow the pipeline, you must download the community functional gene profile tables provided here __XXX___

# Extract ribosomal protein gene names from functional gene tables

# Extract ribosomal protein gene sequences

# Cluster ribosomal protein gene sequences

In order to make assessments on the number of genomes present in a sample and the phylogenetic composition of communities, the RBP gene sequences will be clustered based on previously published average nucleotide identity thresholds - OLM PAPER LINK.

## Estimate the number of genomes present in each sample

### Cluster RBP gene seqs

To increase the reliability of our genome count estimation, we will make use of four different ribosomal proteins that have been shown to be highly recoverable and exhibit good species-delineation ANI accuracy - RBP_L3, RBP_L4, RBP_L6, RBP_S8.

At this point you should have a directory structure that looks like this:

`RBP_protein_analysis/
     RP_L3/
          RBP_L3_all_nucleotide_seqs.fa
     RP_L4/
          RBP_L4_all_nucleotide_seqs.fa
     RP_L6/
          RBP_L6_all_nucleotide_seqs.fa
     RP_S8/
          RBP_S8_all_nucleotide_seqs.fa
     etc...`

The ribosomal protein gene nucleotide sequences will be clustered using mmseqs2 along with their predetermined ANI thresholds:

`mmseqs easy-cluster --cov-mode 1 --cluster-mode 2 --min-seq-id 0.98 --threads 6 RBP_L3/RBP_L3_all_nucleotide_seqs.fa RBP_L3/RBP_L3_all_nucleotide_seqs_clustered RBP_L3/tmp`

`mmseqs easy-cluster --cov-mode 1 --cluster-mode 2 --min-seq-id 0.98 --threads 6 RBP_L4/RBP_L4_all_nucleotide_seqs.fa RBP_L4/RBP_L4_all_nucleotide_seqs_clustered RBP_L4/tmp`

`mmseqs easy-cluster --cov-mode 1 --cluster-mode 2 --min-seq-id 0.975 --threads 6 RBP_L6/RBP_L6_all_nucleotide_seqs.fa RBP_L6/RBP_L6_all_nucleotide_seqs_clustered RBP_L6tmp`

`mmseqs easy-cluster --cov-mode 1 --cluster-mode 2 --min-seq-id 0.98.3 --threads 6 RBP_S8/RBP_S8_all_nucleotide_seqs.fa RBP_S8/RBP_S8_all_nucleotide_seqs_clustered RBP_S8/tmp`

The output of the above commands will be three files with the suffixes '_cluster.tsv' '_rep_seq.fasta' '_all_seq.fasta'.

Use the 'cluster.tsv' file to determine the number of species and their proportion of the RBP_L6 genes in each sample:


