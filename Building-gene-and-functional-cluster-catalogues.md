This wiki page will provide an overview of the main steps taking to taxonomically classify and functionally annotate the genetic content of the PacBio HiFi read metagenomes.

Throughout this wiki, wherever lines of code are presented, they aim to showcase the exact parameters that were used during our analysis. However, input and output files or output prefixes are indicated with placers, such as 'INPUTFILE.fa'. 

# Construction of non-redundant gene catalogue

To build a microbiome-scale, non-redundant gene catalogue we utilised the raw PacBio HiFi reads.

Open-reading frames were predicted using FragGeneScan with the following settings:

`run_FragGeneScan.pl -genome=INPUTFILE.fa -out=OUTPUTFILE_PREFIX -complete=1 -train=sanger_5 -threads=30`

The resulting ORFs from each of the 47 metagenomes were concatenated into a single file (denoted below as INPUT_ORFS.faa). The concatenated ORF file (in nucleotide format) was used as an input for cd-hit to group genes into clusters at a threshold of 95% nucleotide identity, using the following code:

`cd-hit -g 1 -aS 0.6 -d 0 -T 24 -M 300000 -c 0.95 -o cdhit_output/OUTPUT_PREFIX -i INPUT_ORFS.fa`

# Functional annotation of gene catalogue

The gene cluster representatives from the gene catalogue were functionally annotated against the eggnog database using the emapper.py script. To maximise computational speed of this step, the emapper.py was run in a two stage process with the following code:

`emapper.py -m diamond --no_annot --output OUTPUT_PREFIX --output_dir eggnog_output/ \
--data_dir eggnog_data_directory/ --cpu 25 -i GENE_CLUSTER_REPS.fa 
--query_cover 60 --pident 40`

`emapper.py -m no_search --dbmem --annotate_hits_table eggnog_output/OUTPUT_PREFIX.emapper.seed_orthologs \
--data_dir eggnog_data_directory/ --temp_dir emapper_tmp_dir --no_file_comments \
-o eggnog_output/OUTPUT_PREFIX-OG-annotations.txt --cpu 25`

# Generation of functional cluster catalogue

In addition to a gene cluster catalogue, we also generated a functional cluster catalogue. This was achieved by grouping the gene clusters based on agreeing functional annotations from eggnog. 

To achieve this, we first assigned a single functional annotation to each gene cluster based on the annotation of the matching eggnog seed ortholog. The function was assigned using the information the KEGG, CAZy and PFAM columns in the emapper annotation file. However, we set a priority, to ensure only a single functional annotation for each seed ortholog. Thus, functions were assigned firstly by an annotation to a KEGG orthologous group, followed by an annotation to a CAZy, followed by an annotation to a PFAM family, while those lacking any annotations were labelled as 'Unassigned'. The below code was used for this:

`awk 'BEGIN{FS=OFS="\t"}{print $1,$2,$12,$19,$21}' EMAPPER_ANNOTATIONS_FILE.txt | awk 'BEGIN{FS=OFS="\t"}{if ($3 ~ /ko/) print $1,$2,$3; else if ($4 !~ /^-/) print $1,$2,$4; else if ($5 !~ /^-/) print $1,$2,$5; else print $1,$2,"Unassigned"}' > gene_clust_to_eggnog_seed_to_function.txt`

Following this, we then identified all unique functional annotations and assigned them an alphanumeric identifier:

`cut -f3 gene_clust_to_eggnog_seed_to_function.txt | sort | uniq | awk 'BEGIN{FS=OFS="\t";x=1}{print "Func_"x++,$2}'`

And then we added these identifiers back into the previous table:

`awk 'BEGIN{FS=OFS="\t"}FNR==NR{a[$1]=$2;next}{if ($3 in a) print a[$1],$3,$2,$1}' > gene_clust_to_func_clust_to_function.txt`

The table generated through this process is provided here XXXXXXX.

The final step in this process is to build an abundance profile for the functional clusters. A raw counts file was constructed by summing the sequence counts of all the gene clusters within each function. However, these counts were further normalised by the estimated number of genomes in each metagenome before use in downstream analysis. See the below section for more details.

# Normalisation of gene cluster and functional cluster abundances

Prior to performing any downstream analysis, the abundance of gene and functional clusters need to be normalised to account for differences in sequencing depth. This was achieved by estimating the number of genomes in each metagenome and using this number as a denominator for normalisation, resulting in counts per genome.

To estimate the number of genomes within each metagenome, we used the mean depth of multiple single-copy ribosomal proteins.




# Read taxonomic profiling 

The gene cluster representatives were taxonomically classified against GTDB species-representatives. A custom pipeline was used for this, which employs a diamond blast search against a local GTDB species representatives protein sequence database followed by a last common ancestor algorithm.

### Constructing protein GTDB database

Step 1: Constructing the GTDB protein blast database
a) Download predicted gene, amino acid sequences of all GTDB species-representatives (release r202) from - https://data.ace.uq.edu.au/public/gtdb/data/releases/release202/202.0/genomic_files_reps/gtdb_proteins_aa_reps_r202.tar.gz

b) Uncompress the downloaded file (keeping the compressed original). This will result in two directories, one for protein sequences of archaea representatives and one for bacteria representatives. Reformat fasta headers in both directories:

`sed -i 's/ #.*//g' *.faa`

b) Cluster the gene sequences from within each genome at 97% identity to remove redundancy and shrink dataset size. Once complete for archaea and bacteria representatives, combine all gene sequences into single file.

`for i in *.faa; do cd-hit -g 1 -t 1 -T 15 -c 0.97 -i "$i" -o "$i"_97;done`

c) Download the metadata and taxonomy information for archaea and bacteria species representatives here - https://data.ace.uq.edu.au/public/gtdb/data/releases/release202/202.0/

Combine the files to have a single metadata and single taxonomy file.

d) Create NCBI style taxonomy structure for GTDB protein database. This was performed using scripts provided under Nick Youngblut's github repository (https://github.com/nick-youngblut/gtdb_to_taxdump).

The 'gtdb_to_taxdump.py' script can be fed both the single, combined metadata and single, combined taxonomy file to generate the nodes.dmp and nodes.dmp files. e.g. :

`gtdb_to_taxdump.py -o ./ -t species_reps_metadata.tsv taxonomy.tsv`

The 'gtdb_to_diamond.py' script should be given the download original tar file 'gtdb_proteins_aa_reps_r202.tar.gz' along with the generated nodes.dmp and names.dmp in order to create the prot2accession file e.g. :

`gtdb_to_diamond.py -o ./ protein_faa_reps.tar.gz names.dmp nodes.dmp`

Once these steps are complete, you can generate a diamond blastp database using the single, dereplicated protein sequence fasta file along with the nodes.dmp and names.dmp files, e.g. :

`diamond makedb --in gtdb_species_reps_protein_clustered97.faa --db gtdb_species_reps_protein_clustered97.db --taxonmap accession2taxid.tsv --taxonnodes nodes.dmp --taxonnames names.dmp --threads 12`

### Taxonomic classification script

Using the local GTDB protein database, a bash script was used to taxonomically classify gene cluster representatives.

Here is an overview of the steps performed in the script. There are several reformatting and other steps involved but these are the key ones:

1) Diamond blastp search against the GTDB database. Minimal parameters are specified here for speed purposes. Quality filtration will be performed on the blast output file: 

`diamond blastp --query GENE_CLUSTER_REPS.faa --db gtdb_species_reps_protein_clustered97.db --top 5 --fast --block-size 4 --threads 25 --outfmt 100 --out SAMPLE1_alignment.daa --taxonmap accession2taxid.tsv --taxonnodes nodes.dmp`

2) Filter blast output

The diamond blastp hits were filtered according to the following threshold: 
* \>60% identity threshold
* E-value = 1E-10
* \>40% query coverage

3) Use the Last Common Ancestor (LCA) algorithm from taxonkit (https://bioinf.shenwei.me/taxonkit/) to calculate the LCA for each gene. Example command:

`while read -r line; do taxonkit lca --data-dir /databases/gtdb_taxonomic_classification_DB \`
`-U -s "," -i 2 -j 10 ; done < SAMPLE1_GTDB_hits_refined_protein_taxid_list.txt > SAMPLE1_GTDB_hits_refined_protein_lowest_taxid.txt`

4) Concatenate the assigned LCA from each gene at the read level 

5) Calculate the LCA for the read based on the list of containing gene LCA's 

6) Convert LCA taxid for each contig into lineage and produce a 3-column tab-delimited file in the following format:
Column 1 = contig name, Column 2 = taxid of LCA, Column 3=Lineage of LCA. A script provided by taxonkit can be used to do this. Example command: 

`while read -r line; do taxonkit lineage --data-dir /databases/gtdb_taxonomic_classification_DB \
-i 2 -j 10 ; done < SAMPLE_GTDB_hits_refined_read_lowest_taxid.txt > SAMPLE_GTDB_read_taxonomy.txt`
