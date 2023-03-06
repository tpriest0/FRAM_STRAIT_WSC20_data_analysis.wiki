The eight PacBio HiFi read metagenomes were used to recover metagenome-assembled genomes following the below-described pipeline. 

# Metagenome assembly and binning pipeline

Each of the metagenomes was processed individually for assembly and binning. For many of the steps, files were run in parallel or sequentially using 'for loops' or GNU parallel. However, to ensure that the pipeline and steps are easy to follow, we have only included an example of how each command is run on a single metagenome.

### Assembly using MetaFlye

Metagenomic assembly was performed using [Metaflye](https://github.com/fenderglass/Flye) v2.9.1 (conda installation) with the following command:

`flye --pacbio-hifi SAMPLE1.fasta --keep-haplotypes --hifi-error 0.01 --meta -t 20 -o SAMPLE1_flye_output`

The assembly graphs were manually inspected using Bandage. 

Contigs smaller than 10 kbp were removed and the names of the contigs reformatted using a script from the [Anvi'o](https://anvio.org/) package v7.1 (conda installed). The following command was used:

`anvi-script-reformat-fasta SAMPLE1_flye_output/assembly.fasta -o SAMPLE1_flye_output/SAMPLE1_10kbp_contigs.fa -l 10000 --simplify-names`

The sample name was then added to the beginning of each contig (necessary for binning tool later on). Here, the letter 'Z' is being used as delimeter between sample name and contig name:

`for f in *output/*_contigs.fa; do sed -i "s/^>/>${f%.fa}Z/g" "${f}"; done`

The contig files were then concatenated into a single file that will be used throughout the rest of the binning pipeline:

`cat *output/*contigs,fa > complete_contigs.fa`

### Determining sequencing depth of contigs

To generate depth information for the binning programs, raw reads from all nine metagenomes were recruited to each of the filtered contig files using [Minimap2](https://github.com/lh3/minimap2) v2.24 with the following command:

`for i in SAMPLE1 SAMPLE2 SAMPLE3 SAMPLE4 SAMPLE5 SAMPLE6 SAMPLE7 SAMPLE8 ; do minimap2 -ax map-hifi --MD --sam-hit-only -t 10 SAMPLE1_flye_output/SAMPLE1_10kbp_contigs.fa ${i}.fasta > SAMPLE1_flye_output/SAMPLE1_10kbp_${i}_mapped.sam ; done`

For the following steps, you should be located in the directory containing the mapping output, sam files.

Mapped read files were converted from sam to bam format using samtools: 

`for i in *.sam ; do j=$( echo $i | sed 's/.sam//' ) ; samtools view -Sh -F 4 -b ${i} > ${j}.bam ; done`

Bamfiles were indexed and sorted using a script from Anvi'o (anvi-init-bam):

`for i in *.bam ; do j=$( echo $i | sed 's/.sam//' ) ; anvi-init-bam ${i} -o ${j}_sorted.bam -T 15 ; done`

Determining sequencing depth for contigs in each file using script from [Metabat2](https://bitbucket.org/berkeleylab/metabat/src/master/) : 

`jgi_summarize_bam_contig_depths --outputDepth contig_depth.txt *sorted.bam`

### Generation of metagenomic bins

Metagenomic binning was performed using [Metabat2](https://bitbucket.org/berkeleylab/metabat/src/master/) with default settings. 

`metabat2 -i SAMPLE1_10kbp_contigs.fa -a depth.txt -o binning/metabat -t 10`

### Quality filtering of metagenomic bins

The [CheckM](https://github.com/Ecogenomics/CheckM) (v1) tool was used to estimate the completeness and contamination of bins generated.

`checkm lineage_wf -x fa -t 15 binning/metabat/ binning/metabat/checkm_output`

`checkm qa binning/metabat/checkm_output/lineage.ms binning/metabat/checkm_output/ -o 2 -f metabat_bins_summary.txt`

Bins with >50% completeness and <10% contamination were selected for manual refinement.

### Manual refinement of bins

In order to manually refine bins using Anvi'o interactive interface, several steps need to be completed first.

Step 1) Create anvi'o contigs database:

`anvi-gen-contigs-database -f SAMPLE1_10kbp_contigs.fa -o SAMPLE1_10kbp_contigs.db -T 15`

Step 2) Predict open reading frames and identify single copy genes on contigs:

`anvi-run-hmms -c SAMPLE1_10kbp_contigs.db -T 15`

`anvi-run-scg-taxonomy -c SAMPLE1_10kbp_contigs.db -T 15`

Step 3) Generate profile databases from each of the sorted bam files:

`for i in *sorted.bam ; do j=$( echo $i | sed 's/_sorted.bam//' ) ; anvi-profile -i ${i} -c SAMPLE1_10kbp_contigs.db --output-dir ${j}_profile --sample-name ${j}_profile --num-threads 10 ; done`

Step 4) Merge profile databases

`anvi-merge *profile/PROFILE.db -c SAMPLE1_10kbp_contigs.db -o merged_profile`

Step 5) Load in binning outputs

A file indicating which contig belongs in each bin is needed to import binning information to the anvi'o database. The file is a two-column, tab-delimited file, column one = bin name and column two = contig name (this was generated using awk).

This information is then imported into the anvi'o database:

`anvi-import-collection -c SAMPLE1_10kbp_contigs.db -p merged_profile/PROFILE.db -C metabat --contigs-mode binning/metabat/contigs_to_bin.txt`

Step 6) Bins were manually refined using Anvi'o interactive interface

Step 7) Filtering and dereplicating MAGs

After manual refinement, only those metagenome-assembled genomes (MAGs) that maintained a completeness value >50% and contamination <10% were kept. 

The remaining MAGs were then dereplicated at a 99% average nucleotide identity threshold, resulting in population representatives, using the [dRep](https://github.com/MrOlm/drep) tool (v3.2.2):

`dRep dereplicate drep_output -g refined_mags/*.fa -comp 50 -con 10 -nc 0.50 -pa 0.85 -sa 0.99 -p 15`



