This wiki encapsulates the pipeline used to analyse microbial community diversity and composition based on single-copy ribosomal protein genes. 

In order to follow the pipeline, you need to have the functional gene profile tables (available here) and the prokaryotic gene sequence files (available here).

After downloading the files. You need to structure your directory as follows:


````
S8_SRF/
     S8_SRF_gene_table_complete_with_taxomnomy.txt
     S8_SRF_prokarya_genes.fa
     S8_SRF_prokarya_genes.faa
S8_BML/
     S8_BML_gene_table_complete_with_taxomnomy.txt
     S8_BML_prokarya_genes.fa
     S8_BML_prokarya_genes.faa
...
````

## Extract ribosomal protein gene names 

As the complete functional gene profiles have already been constructed, we can easily extract the names of genes identified as ribosomal proteins.

For this step, a simple bash script is provided under the [Scripts](https://github.com/tpriest0/FRAM_STRAIT_WSC_2020_data_analysis/tree/main/Scripts) folder of this directory - called 'Extract_RBP_seqs_from_gene_table.sh'

The script can be run as follows:

`for i in S8_SRF S8_BML S10_SRF S10_BML S25_SRF S25_BML S26_SRF S26_BML ; do bash Extract_RBP_seqs_from_gene_table.sh ${i} ; done`

## Extract ribosomal protein gene sequences

## Cluster ribosomal protein gene sequences

In order to make assessments on the number of genomes present in a sample and the phylogenetic composition of communities, the RBP gene sequences will be clustered based on previously published average nucleotide identity thresholds - OLM PAPER LINK. We will use four different RBP genes that were shown to have high recoverability and high species-delineation accuracy - RBP_L3, RBP_L4, RBP_L6, RBP_S8.

At this point you should have a directory structure that looks like this:

````
RBP_protein_analysis/
     RP_L3/
          RBP_L3_all_nucleotide_seqs.fa
     RP_L4/
          RBP_L4_all_nucleotide_seqs.fa
     RP_L6/
          RBP_L6_all_nucleotide_seqs.fa
     RP_S8/
          RBP_S8_all_nucleotide_seqs.fa
     etc...
````
The ribosomal protein gene nucleotide sequences will be clustered using mmseqs2 along with their predetermined ANI thresholds:

`mmseqs easy-cluster --cov-mode 1 --cluster-mode 2 --min-seq-id 0.98 --threads 6 RBP_L3/RBP_L3_all_nucleotide_seqs.fa RBP_L3/RBP_L3_all_nucleotide_seqs_clustered RBP_L3/tmp`

`mmseqs easy-cluster --cov-mode 1 --cluster-mode 2 --min-seq-id 0.98 --threads 6 RBP_L4/RBP_L4_all_nucleotide_seqs.fa RBP_L4/RBP_L4_all_nucleotide_seqs_clustered RBP_L4/tmp`

`mmseqs easy-cluster --cov-mode 1 --cluster-mode 2 --min-seq-id 0.975 --threads 6 RBP_L6/RBP_L6_all_nucleotide_seqs.fa RBP_L6/RBP_L6_all_nucleotide_seqs_clustered RBP_L6tmp`

`mmseqs easy-cluster --cov-mode 1 --cluster-mode 2 --min-seq-id 0.983 --threads 6 RBP_S8/RBP_S8_all_nucleotide_seqs.fa RBP_S8/RBP_S8_all_nucleotide_seqs_clustered RBP_S8/tmp`

The output of the above commands will be three files with the suffixes '_cluster.tsv' '_rep_seq.fasta' '_all_seq.fasta'.

## Estimate the number of genomes and species present in each sample

### Determine the number of genomes per sample from average number of RBP genes per sample

The below command is for the RBP_L6 gene. Replace the input and output file names for the other three RBP genes.

`for i in RBP*/*cluster.tsv ; do j=$( echo $i | sed 's/_all_nucleotide_seqs_clustered_cluster.tsv//' ) ; awk '{FS=OFS="\t"}{gsub("-read.*","",$2)}1' ${i} | awk '{FS=OFS="\t"}{print $2,"1"}' | sort -k1,1 | awk '{FS=OFS="\t"}FNR==NR{a[$1]+=$2;}END{for (i in a) print i,a[i]}' > ${j}_num_genomes_per_sample.txt ; done`

Combine the four tables into one and take the average across each sample = number of genomes per sample

`cat RBP*/*num_genomes_per_sample.txt | awk '{FS=OFS="\t"}FNR==NR{a[$1]+=$2;}END{for (i in a) print i,a[i]/4}' | sed '1i Sample\tNum_genomes' > FRAM_WSC20_num_genomes_per_sample.txt`

In addition to the number of genomes, we also want to estimate the number of species to gauge an idea on community complexity.

### Determine the number of species per sample

We can determine the number of species also from the 'cluster.tsv' file:

`for i in RBP*/*cluster.tsv ; do j=$( echo $i | sed 's/_all_nucleotide_seqs_clustered_cluster.tsv//' ) ; awk '{FS=OFS="\t"}{gsub("-read.*","",$2)}1' ${i} | sort -k2,2 -k1,1 | uniq | awk '{FS=OFS="\t"}{print $2,"1"}' | awk '{FS=OFS="\t"}FNR==NR{a[$1]+=$2;}END{for (i in a) print i,a[i]}' > ${i}_num_species_per_sample.txt ; done`

Combine the information from the four RBP genes and then combine with the number of genomes table to create a singular table output

`cat RBP*/*num_species_per_sample.txt | sort -k1,1 | awk '{FS=OFS="\t"}FNR==NR{a[$1]+=$2;}END{for (i in a) print i,a[i]/4}' | sed '1i Sample\tNum_species' > FRAM_WSC20_num_species_per_sample.txt`

`awk '{FS=OFS="\t"}FNR==NR{a[$1]=$2;next}{if ($1 in a) print $1,$2,a[$1]}' FRAM_WSC20_num_species_per_sample.txt FRAM_WSC20_num_genomes_per_sample.txt > FRAM_WSC20_num_genomes_and_species.txt`

## Community composition using RBP L6 species

In order to compare the composition of communities across samples, we will make use of the RBP L6 species identified above. 

Firstly, let's define new species names for the representative sequences and species name to gene name mapping file 

`awk '{FS=OFS="\t"}{print $1,"1"}' RBP_L6/RBP_L6_all_nucleotide_seqs_clustered_cluster.tsv | awk '{FS=OFS="\t"}FNR==NR{a[$1]+=$2;}END{for (i in a) print i,a[i]}' | awk '{FS=OFS="\t"}{print "species_"i++,$1}' > RBP_L6/RBP_L6_species_name_to_gene_name.txt`

### Generate relative abundance table for RBP L6 species with GTDB taxonomy

First we need to create a raw count table:

`awk '{FS=OFS="\t"}{gsub("-read.*","",$2)}1' RBP_L6/RBP_L6_all_nucleotide_seqs_clustered_cluster.tsv | awk '{FS=OFS="\t"}{print $1"&"$2,"1"}' | sort -k1,1 -k2,2 | awk '{FS=OFS="\t"}FNR==NR{a[$1]+=$2;}END{for (i in a) print i,a[i]}' | sed 's/&/\t/' > RBP_L6/RBP_L6_species_count_raw_per_sample.tmp`

Using the number of genomes estimated from the RBP_L6 gene (above), we can convert these values to relative abundance

`awk '{FS=OFS="\t"}FNR==NR{a[$1]=$2;next}{if ($2 in a) print $1,$2,$3,a[$2]}' RBP_L6/RBP_L6_num_genomes_per_sample.txt RBP_L6/RBP_L6_species_count_raw_per_sample.tmp | awk '{FS=OFS="\t"}{print $1,$2,$3,($3/$4)*100}' > RBP_L6/RBP_L6_species_count_per_sample_norm.tmp`

Combine this information with the assigned species name identifiers 

`awk '{FS=OFS="\t"}FNR==NR{a[$2]=$1;next}{if ($1 in a) print a[$1],$1,$2,$3,$4}' RBP_L6/RBP_L6_species_name_to_gene_name.txt RBP_L6/RBP_L6_species_count_per_sample_norm.tmp > FRAM_WSC20_RBP_L6_species_reps_raw_and_norm_abund.txt`

Combine this information with the GTDB taxonomy for each of the genes (based on the GTDB classification of original HiFi reads). For this, we will retrieve information from the "FRAM_WSC20_community_functional_gene_profile_with_taxonomy.txt". 

Although this process could be done in one step, due to the large size of the functional gene profile file, it is quicker to process it in smaller steps:

Step 1: Retrieve annotation information of RBP_L6 proteins from gene table

`awk '{FS=OFS="\t"}{print $2}' FRAM_WSC20_RBP_L6_species_reps_raw_and_norm_abund.txt | sed 's/%%%.*//' | grep -wFf - ../FRAM_WSC20_read_GTDB_taxonomy.txt > RBP_L6_species_taxonomy.tmp`

Step 2: Tidy up gene names in RBP L6 species abundance file to match original gene names

`sed -i 's/%%%RBP_L6//' FRAM_WSC20_RBP_L6_species_reps_raw_and_norm_abund.txt`

Step 3: Add GTDB taxonomy to the RBP L6 species abundance file

`awk '{FS=OFS="\t"}FNR==NR{a[$2]=$3;next}{if ($2 in a) print $1,$2,$3,$4,$5,a[$2]; else print $1,$2,$3,$4,$5,"Unassigned"}' RBP_L6_species_taxonomy.tmp FRAM_WSC20_RBP_L6_species_reps_raw_and_norm_abund.txt > FRAM_WSC20_RBP_L6_species_reps_raw_and_norm_abund_with_taxonomy.txt`

### Determine composition of community transcriptome using RBP L6 species

The Transcripts Per Million (TPM) of all genes in the four samples for which metatranscriptomes were generated have already been calculated (See XXXXXXXXXX). Therefore, we just need to extract the RBP L6 gene TPM values. 

Again, to speed up the process, we will do it in two steps:








