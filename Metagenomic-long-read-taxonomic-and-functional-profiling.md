# Read functional profiling

The metagenomic HiFi reads were functionally annotated using a custom bash script. The bash script effectively runs a number of different annotation steps in sequence and then combines the outputs into a tabular format. 

Outlined below are the steps that are taken within the bash script in terms of searching against databases. In addition, we have included the links to where the databases were derived from. To be clear with each of the commands shown, the database used is stated as 'databases/X', where X is replaced by the specific database in question. These values should be replaced by your location of the databases along with input and output file names where necessary.

The initial input used is the fasta formatted raw read file containing PacBio HiFi reads.

All annotation steps were performed using either diamond blast (v2.0.14) or HMMER (v3.3.2) unless otherwise stated.

### Step 1: Prediction of open read frames and initial gene annotation

Open reading frames were predicted using Fraggenescan (v1.31):

`run_FragGeneScan.pl -genome=FILENAME.fa -out=FILENAME_output -complete=1 -train=sanger_5 -thread=8`

### Step 2: Annotation of genes against UniProtKB database

Genes were annotated against the UniProtKB-SwissProt database using Diamond blastp.

The database was obtained from uniprot.org on 05.2022.

The fasta formatted database was converted to a diamond blast databases using `diamond makedb -in uniprot_sprot.faa -db uniprot_sprot.dmnd`

Searches were performed using the following command:

`diamond blastp -q SAMPLE1.faa -d databases/uniprot_sprot.dmnd -p 16 \
-b 5 -o SAMPLE1_uniprot_hits.out -k 1 --evalue 1e-10 --iterate --sensitive`

### Step 3: Annotation of genes against Pfam database

Genes were annotated against the Pfam database using hmmscan.

The Pfam family HMM profiles (Pfam-A.hmm) was obtained from http://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/

Searches were performed using the following command:

`hmmsearch --tblout SAMPLE1_pfam.out --domtblout SAMPLE1_pfam_domain.out --noali --cpu 10 --cut_ga databases/Pfam-A.hmm SAMPLE1.faa`

### Step 2: Annotation of carbohydrate-active enzymes

Carbohydrate-active enzymes (CAZymes) were annoted using a two-step process, including a hmmscan against the dbCAN database and diamond blastp search against the cazyDB database.

The dBCAN v10 and the CAZyDB (09242021 release) databases were downloaded from https://bcb.unl.edu/dbCAN2/download/

The dbCAN database was converted into a hmm profile database and queried against using HMMER with the following command:

`hmmscan --domtblout SAMPLE1.dbCAN.out.dm --cpu 1 -E 1e-5 databases/dbCAN-HMMdb-V10.txt SAMPLE1.faa > SAMPLE1.dbCAN.out`

The output domain hits were subsequently filtered by applying a "Minimum query coverage of 40%" threshold.

The genes that had a successful hit to the dbCAN database were then extracted and used for a search against the CAZyDB database. 

The CAZyDB database was converted into a diamond blast database and queried against using diamond blastp with the following command:

`diamond blastp -q SAMPLE1_hits_from_dbcan_search.faa -d databases/cazydb_2021_database.dmnd -p 20 -b 5 -o SAMPLE1_CAZyme_seqs_diamond.out --outfmt 6 -k 15 --evalue 1e-20 --query-cover 40 --id 30 --more-sensitive --quiet`

### Step 3: Annotation of TonB-dependent transports (TBDT's)

A single, local HMM profile database was made using all available TIGRFAM HMM profiles for TBDTs, which includes TIGR01352, TIGR01776, TIGR01778, TIGR01779, TIGR01782, TIGR01783, TIGR01785, TIGR01786, TIGR02796, TIGR02797, TIGR02803, TIGR02804, TIGR02805, TIGR04056, TIGR04057.

This database was then searched using the following command:

`hmmscan --domtblout SAMPLE1.TonB.out.dm --cpu 1 --cut_ga databases/TonB_TIGRFAMS.txt SAMPLE1.faa > SAMPLE1.TonB.out`

The output domain hits were subsequently filtered by a minimum query coverage of 40% and a minimum e-value threshold of 1E-5.

### Step 4: Annotation of sulfatases

The SulfAtlas datbase (v1.3) was downloaded from - http://application.sb-roscoff.fr/blast/blast_sulfatlas/download.html - and converted into diamond v2 blast database.

Gene sequences were queried against the database using the following command:

`diamond blastp -q SAMPLE1.faa -d databases/sulfatlas_v1.3.dmnd -p 20 -b 5 -o SAMPLE1.SulfAtlas_hits.out --outfmt 6 -k 1 --evalue 1e-5 --query-cover 50 --id 40 --sensitive --quiet`

### Step 5: Annotation of peptidases

The MEROPS datbase (v12.1) was downloaded from - https://www.ebi.ac.uk/merops/download_list.shtml (merops_scan version) - and converted into diamond v2 blast database.

Gene sequences were queried against the database using the following command:

`diamond blastp -q SAMPLE1.faa -d databases/merops_scan_12_1.dmnd -p 20 -b 5 -o SAMPLE1.MEROPS_hits.out --outfmt 6 -k 1 --evalue 1e-5 --query-cover 50 --id 40 --sensitive --quiet`

### Step 6: Annotation of transporter genes

Transporter genes were annotated based on their assignment to transporter gene families designated in the Transporter Classification Database (TCD). The hmm profile version of the TCD was downloaded from https://www.tcdb.org/download.php - called tcDoms.hmm

Gene sequences were queried against the database using the following command:

`hmmscan --domtblout SAMPLE1.transporters.out.dm --cpu 1 -E 1E-10 databases/tcDoms.hmm SAMPLE1.faa > SAMPLE1.transporters.out`

### Step 7: Annotation of genes using kofamscan and the KEGG database

The tool kofamscan (v1.3.0) was used to annotate genes against the HMM profile KEGG database. The HMM profile KEGG database was downloaded from - https://www.genome.jp/ftp/db/kofam/ - in November 2021.

Kofamscan was run using the following command:

`exec_annotation -o SAMPLE1_kofam_annotations.txt --profile databases/kofam/profiles/ -k databases/kofam/ko_list -E 0.01 --cpu=20 -f detail-tsv --report-unannotated SAMPLE1.faa`

# Read taxonomic profiling 

The PacBio HiFi reads were taxonomically classified against the GTDB species-representatives. A custom pipeline was used and employed diamond blast searching against a local GTDB species representatives protein sequence database.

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

Using the local GTDB protein database, a bash script was used to taxonomically classify HiFi reads.

Here is an overview of the steps performed in the script. There are several reformatting and other steps involved but these are the key ones:

1) Diamond blastp search against the GTDB database. Minimal parameters are specified here for speed purposes. Quality filtration will be performed on the blast output file: 

`diamond blastp --query SAMPLE1.faa --db gtdb_species_reps_protein_clustered97.db --top 5 --fast --block-size 4 --threads 25 --outfmt 100 --out SAMPLE1_alignment.daa --taxonmap accession2taxid.tsv --taxonnodes nodes.dmp`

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
