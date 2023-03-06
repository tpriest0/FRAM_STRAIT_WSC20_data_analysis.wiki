This wiki page provides a brief insight into obtaining the necessary data files, replicating the statistical analysis and reproducing the figures presented in our manuscript.

### Obtaining data files

All of the key data files that are required in order to replicate the statistical analysis and reproduce all of the figures presented in our manuscript are provided under the [Data_files](https://github.com/tpriest0/FRAM_STRAIT_WSC20_data_analysis/tree/main/Data_files) section of this repository.

This directory consists of a set of csv/txt files along with a sub-directory called ctd_profiles. The complete Data_files directory should be downloaded.

After downloading, the only other step that needs to be taken, is to unzip the files provided in the ctd_profiles sub-directory - these were compressed due to the large size of some of the files. 

Once this is complete, then set the Data_files directory as your working directory in the R script and you are good to go.

### Replicating statistical analysis and reproducing figures

Once you have obtained the data files, you can download the R scripts provided in order to replicate our analysis and reproduce the figures. There are two R scripts provided under the [Scripts](https://github.com/tpriest0/FRAM_STRAIT_WSC20_data_analysis/tree/main/Scripts) section of this repository:

1. FRAM_WSC20_statistics_and_main_figures.R
2. FRAM_WSC20_statistics_and_supplementary_figures.R

All of the input files required to run these scripts are provided under the [Data_files](https://github.com/tpriest0/FRAM_STRAIT_WSC20_data_analysis/tree/main/Data_files) section.

The only modification that needs to be made to the script, is defining the working directory - which should be set to where you downloaded the data files.

The R scripts will generate all of the figures presented in the manuscript except for Figure 1, which is a bathymetric map generated in QGIS (although the CTD profile generation is included in the scripts), and Figure 6, which is a phylogenetic tree produced in iToL. In most cases, the script will output the exact figure presented, but in some cases, modifications of the colours and legend were made post-R (using Inkscape). However the post R modifications was restricted only to colours, legend labels or sample labels.