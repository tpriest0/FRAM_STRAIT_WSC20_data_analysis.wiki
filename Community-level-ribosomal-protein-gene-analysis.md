This wiki encapsulates the pipeline used to analyse microbial community diversity and composition based on single-copy ribosomal protein (SC-RBP) genes. 

The detailed pipeline provided here incorporates all of the steps and lines of code used to recreate our analysis presented in the manuscript. In order to follow the pipeline exactly, you must first download the metagenome-predicted gene sequence files and the associated gene functional and taxonomic annotation tables (information below).

### Downloading and setting up the data

The metagenome-derived gene sequences and associated annotation tables can be downloaded here - https://doi.org/10.17617/3.DZSEAN

There are two zipped files to downloaded:
'Metagenome_gene_annotation_tables.zip' - this file contains a single tab-delimited file for each metagenome, with one row per gene.

'Metagenome_gene_sequences.zip' - this file contains two multi fasta files per metagenome, which contain the amino acid and nucleotide sequences of genes predicted from the PacBio HiFi reads.

Once downloaded, unzip both of the directories:

`unzip Metagenome_gene_annotation_tables.zip`

`unzip Metagenome_gene_sequences.zip`

Then, decompress each of the files within the directories:

`for i in Metagenome_gene_annotation_tables/*.gz ; do gunzip ${i} ; done`

`for i in Metagenome_gene_sequences/*.gz ; do gunzip ${i} ; done`

### Step 1: Extract SC-RBP gene sequences from gene fasta files

To create SC-RBP gene fasta files, we will use the annotation tables to identify the genes and subsequently extract them from the gene fasta files along with some additional reformatting. 

We will use 16 SC-RBP genes that have previously been used in [evolutionary studies](https://www.nature.com/articles/nmicrobiol201648).

This step can be achieved in one command using a bash script provided under the [Scripts](https://github.com/tpriest0/FRAM_STRAIT_WSC_2020_data_analysis/tree/main/Scripts) folder of this repository - called 'Extract_RBP_seqs_from_gene_table.sh'

The script can be run as follows:

`for i in S8_SRF S8_BML S10_SRF S10_BML S25_SRF S25_BML S26_SRF S26_BML ; do bash Extract_RBP_seqs_from_gene_table.sh ${i} ; done`

The output from this script will be two, single multi-fasta files for each metagenome sample that contains SC-RBP gene sequences in amino acid and nucleotide format.

## Estimate the number of genomes and species present in each sample

To determine the number of genomes and species present in a sample, we will concentrate on four of the SC-RBP genes that have previously been shown to be highly recoverable and exhibit a high species-delineation accuracy with define average-nucleotide identity thresholds - [See paper here](https://doi.org/10.1128/mSystems.00731-19).

### Create single fasta file for each of the selected SC-RBP genes

Extract the selected SC-RBP genes from all metagenomes and place into a single file, within a sub-directory.
The four commands below can be copy and pasted to do this:

`mkdir Metagenome_gene_sequences/RBP_L3 && grep -A 1 'RBP_L3' Metagenome_gene_sequences/*genes_nucleotide_seqs.fa | sed 's/^.*fa-//' | sed 's/^.*fa://' | grep -v '^--' > Metagenome_gene_sequences/RBP_L3/RBP_L3_genes_all_nucleotide_seqs.fa`

`mkdir Metagenome_gene_sequences/RBP_L4 && grep -A 1 'RBP_L4' Metagenome_gene_sequences/*genes_nucleotide_seqs.fa | sed 's/^.*fa-//' | sed 's/^.*fa://' | grep -v '^--' > Metagenome_gene_sequences/RBP_L4/RBP_L4_genes_all_nucleotide_seqs.fa`

`mkdir Metagenome_gene_sequences/RBP_L6 && grep -A 1 'RBP_L6' Metagenome_gene_sequences/*genes_nucleotide_seqs.fa | sed 's/^.*fa-//' | sed 's/^.*fa://' | grep -v '^--' > Metagenome_gene_sequences/RBP_L6/RBP_L6_genes_all_nucleotide_seqs.fa`

`mkdir Metagenome_gene_sequences/RBP_S8 && grep -A 1 'RBP_S8' Metagenome_gene_sequences/*genes_nucleotide_seqs.fa | sed 's/^.*fa-//' | sed 's/^.*fa://' | grep -v '^--' > Metagenome_gene_sequences/RBP_S8/RBP_S8_genes_all_nucleotide_seqs.fa`

### Cluster the four SC-RBP genes into species-level clusters

For each of the selected SC-RBPs, the gene sequences in each metagenome sample will be clustered using previously determined species-level average nucleotide identity cut-off thresholds using MMSeqs2:

`mmseqs easy-cluster --cov-mode 1 --cluster-mode 2 --min-seq-id 0.98 --threads 6 Metagenome_gene_sequences/RBP_L3/RBP_L3_genes_all_nucleotide_seqs.fa Metagenome_gene_sequences/RBP_L3/RBP_L3_genes_clustered Metagenome_gene_sequences/RBP_L3/tmp`

`mmseqs easy-cluster --cov-mode 1 --cluster-mode 2 --min-seq-id 0.98 --threads 6 Metagenome_gene_sequences/RBP_L4/RBP_L4_genes_all_nucleotide_seqs.fa Metagenome_gene_sequences/RBP_L4/RBP_L4_genes_clustered Metagenome_gene_sequences/RBP_L4/tmp`

`mmseqs easy-cluster --cov-mode 1 --cluster-mode 2 --min-seq-id 0.975 --threads 6 Metagenome_gene_sequences/RBP_L6/RBP_L6_genes_all_nucleotide_seqs.fa Metagenome_gene_sequences/RBP_L6/RBP_L6_genes_clustered Metagenome_gene_sequences/RBP_L6/tmp`

`mmseqs easy-cluster --cov-mode 1 --cluster-mode 2 --min-seq-id 0.983 --threads 6 Metagenome_gene_sequences/RBP_S8/RBP_S8_genes_all_nucleotide_seqs.fa Metagenome_gene_sequences/RBP_S8/RBP_S8_genes_clustered Metagenome_gene_sequences/RBP_S8/tmp`

### Determine the number of genomes per sample from average number of RBP genes per sample

To determine the estimated number of genomes captured in each metagenome, we will take the average sequencing depth of the SC-RBP genes: 

`grep '>' Metagenome_gene_sequences/*nucleotide_seqs.fa | sed 's/.*:>//' | sed 's/-read.*%%%/\t/' | sort -k1,1 -k2,2 | uniq -c  | sed -E 's/^ *//; s/ /\t/' | awk '{FS=OFS="\t"}{a[$2]+=$1}END{for (i in a) print i,a[i]/16}' | sed '1i Sample_name\tNum_genomes' > FRAM_WSC20_MG_num_genomes.txt`

To determine the estimated number of species in each sample, we will take the average number of clusters determined from the four selected SC-RBP genes:

`cat Metagenome_gene_sequences/RBP_*/*cluster.tsv | awk '{FS=OFS="\t"}{gsub("-read.*","",$2)}1' | sort -k2,2 -k1,1 | uniq | awk '{FS=OFS="\t"}{print $2,"1"}' | awk '{FS=OFS="\t"}FNR==NR{a[$1]+=$2;}END{for (i in a) print i,a[i]/4}' | sed '1i Sample_name\tNum_species' > FRAM_WSC20_MG_num_species.txt`

## Community composition using RBP L6 species

In order to compare the composition of communities across samples, we will make use of the RBP L6 species identified above. 

Firstly, let's define new species names for the representative sequences and species name to gene name mapping file 

`awk '{FS=OFS="\t"}{print $1,"1"}' Metagenome_gene_sequences/RBP_L6/RBP_L6_genes_clustered_cluster.tsv | awk '{FS=OFS="\t"}FNR==NR{a[$1]+=$2;}END{for (i in a) print i,a[i]}' | awk '{FS=OFS="\t"}{print "species_"i++,$1}' | sed '1i SpeciesID\tGene_rep_name' > Metagenome_gene_sequences/RBP_L6/RBP_L6_speciesID_to_name.txt`

### Generate relative abundance table for RBP L6 species with GTDB taxonomy

First we need to create a raw count table:

`awk '{FS=OFS="\t"}{gsub("-read.*","",$2)}1' Metagenome_gene_sequences/RBP_L6/RBP_L6_genes_clustered_cluster.tsv | awk '{FS=OFS="\t"}{print $1"&"$2,"1"}' | sort -k1,1 -k2,2 | awk '{FS=OFS="\t"}FNR==NR{a[$1]+=$2;}END{for (i in a) print i,a[i]}' | sed 's/&/\t/' > Metagenome_gene_sequences/RBP_L6/RBP_L6_species_count_raw_per_sample.tmp`

Using the number of genomes estimated in each metagenome (above), we can convert these values to relative abundance

`awk '{FS=OFS="\t"}FNR==NR{a[$1]=$2;next}{if ($2 in a) print $1,$2,$3,a[$2]}' FRAM_WSC20_MG_num_genomes.txt Metagenome_gene_sequences/RBP_L6/RBP_L6_species_count_raw_per_sample.tmp | awk '{FS=OFS="\t"}{print $1,$2,$3,($3/$4)*100}' > Metagenome_gene_sequences/RBP_L6/RBP_L6_species_count_per_sample_norm.tmp`

Combine this information with the assigned speciesID 

`awk '{FS=OFS="\t"}FNR==NR{a[$2]=$1;next}{if ($1 in a) print a[$1],$2,$3,$4}' Metagenome_gene_sequences/RBP_L6/RBP_L6_speciesID_to_name.txt Metagenome_gene_sequences/RBP_L6/RBP_L6_species_count_per_sample_norm.tmp | sed '1i SpeciesID\tSample_name\tRaw_count\tNorm_count' > FRAM_WSC20_species_abund.txt`

Assign a GTDB taxonomy to each of the species. To do this, we will use the GTDB taxonomies assigned to the reads from which the representative genes derive. 

Firstly extract all of the relevant lines from the gene annotation tables

`awk '{FS=OFS="\t"}{print $2}' Metagenome_gene_sequences/RBP_L6/RBP_L6_speciesID_to_name.txt | sed 's/%%%.*//' | grep -wFf - Metagenome_gene_annotation_tables/*.txt | awk '{FS=OFS="\t"}{print $2,$18}' > temp.txt`

Then create a temporary file containing RBP L6 speciesID to gene name (effectively removing the RBP identifier from gene names)

`awk '{FS=OFS="\t"}{gsub("%%%.*","",$2)}1' Metagenome_gene_sequences/RBP_L6/RBP_L6_speciesID_to_name.txt > temp1.txt`

Add GTDB taxonomy to speciesID to create a species taxonomy table

`awk '{FS=OFS="\t"}FNR==NR{a[$1]=$2;next}{if ($2 in a) print $1,a[$2]}' temp.txt temp1.txt | sed '1i SpeciesID\tGTDB_taxonomy' > FRAM_WSC20_species_taxa.txt`

## End result

By following this pipeline, you should now have two output files that can be used to assess the composition of each metagenome:

1. FRAM_WSC20_species_abund.txt
2. FRAM_WSC20_species_taxa.txt





