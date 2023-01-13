This wiki encapsulates the pipeline used to analyse microbial community diversity and composition based on single-copy ribosomal protein genes. In order to follow the pipeline, you must download the community functional gene profile tables provided here __XXX___

## Extract ribosomal protein gene names from functional gene tables

## Extract ribosomal protein gene sequences

## Cluster ribosomal protein gene sequences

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

Using the 'cluster.tsv' file, we can now identify species representatives and determine their relative abundance in each sample:

#### Determine the number of genes per sample for each of the selected RBP genes 

The below command is for the RBP_L6 gene. Replace the input and output file names for the other three RBP genes.

`awk '{FS=OFS="\t"}{gsub("-read.*","",$2)}1' RP_L6_all_nucleotide_seqs_clustered_cluster.tsv | awk '{FS=OFS="\t"}{print $2,"1"}' | sort -k1,1 | awk '{FS=OFS="\t"}FNR==NR{a[$1]+=$2;}END{for (i in a) print i,a[i]}' > RBP_L6_num_genes_per_sample.txt`

When you have the four output files, they can be combined into a single table format. Then we will take the average value across the four RBP genes per samples as our 'number of microbial genomes'





## Estimate the number of genomes present in each sample

#### Define species names for the representative sequences and create a species name to original gene name file

`awk '{FS=OFS="\t"}{print $1,"1"}' RP_L6_all_nucleotide_seqs_clustered_cluster.tsv | awk '{FS=OFS="\t"}FNR==NR{a[$1]+=$2;}END{for (i in a) print i,a[i]}' | awk '{FS=OFS="\t"}{print "species_"i++,$1}' > RBP_L6_species_name_to_gene_name.txt`

#### Determine relative abundance

`awk '{FS=OFS="\t"}{gsub("-read.*","",$2)}1' RP_L6_all_nucleotide_seqs_clustered_cluster.tsv | awk '{FS=OFS="\t"}{print $1"&"$2,"1"}' | sort -k1,1 -k2,2 | awk '{FS=OFS="\t"}FNR==NR{a[$1]+=$2;}END{for (i in a) print i,a[i]}' | sed 's/&/\t/' > RBP_L6_species_count_raw_per_sample.tmp`

`awk '{FS=OFS="\t"}FNR==NR{a[$1]=$2;next}{if ($2 in a) print $1,$2,$3,a[$2]}' RBP_L6_num_genes_per_sample.txt RBP_L6_species_count_per_sample.tmp | awk '{FS=OFS="\t"}{print $1,$2,$3,($3/$4)*100}' > RBP_L6_species_count_per_sample_norm.tmp`

#### Combine abundance information with the species names for the final table output

`awk '{FS=OFS="\t"}FNR==NR{a[$2]=$1;next}{if ($1 in a) print a[$1],$1,$2,$3,$4}' FRAM_WSC20_RBP_L6_species_name_to_gene_name.txt FRAM_WSC20_RBP_L6_species_count_per_sample_norm.tmp > FRAM_WSC20_RBP_L6_species_reps_raw_and_norm_abund.txt`

