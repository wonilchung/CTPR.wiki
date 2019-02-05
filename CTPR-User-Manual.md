Version 1.1,  Wonil Chung, January 29, 2019

# 1. Overview

The CTPR (Cross-Trait / Cross-eThnic Penalized Regression) software was originally developed for multi-trait polygenic risk prediction in large cohorts and is subsequently being extended for multi-ethnic polygenic risk prediction. It utilizes multiple secondary traits (or ethnicities) based on individual-level genotypes and/or summary statistics from large-scale GWAS studies to improve prediction accuracy. Based on penalized least squares methods, we propose a novel cross trait penalty function with the Lasso and the minimax concave penalty (MCP) to incorporate the shared genetic effects across multiple traits (or ethnicities) and implement it for large-sample GWAS data. Our approach extracts information from the secondary traits (or ethnicities) that is beneficial for predicting the primary trait (or ethnicity) but tunes down information that is not. Our novel implementation of a distributed memory parallel computing algorithm makes it feasible to apply our methods to biobank-scale GWAS data. We compared our multi-trait methods with other existing methods such as MTGBLUP (multi-trait genomic best linear unbiased prediction method), wMT-SBLUP (weighted multi-trait summary statistic best linear unbiased prediction method), MTAG (multi-trait analysis of GWAS) and showed that our approach outperforms them in predictive performance.

### Citations
The CTPR algorithm is described in the following reference:

Wonil Chung, Jun Chen, Constance Turman, Sara Lindstrom, Zhaozhong Zhu, Po-Ru Loh, Peter Kraft and Liming Liang (2019), Efficient cross-trait penalized regression increases prediction accuracy in large cohorts using secondary phenotypes, Nature Communications, 10, 569. [Link](https://www.nature.com/articles/s41467-019-08535-0)

Wonil Chung and Liming Liang, (2019), Improving the polygenic risk prediction by incorporating LD information from multi-ethnic Biobank data, In preparation.

### Questions and Requests
If you have any questions on CTPR software, please email to Wonil Chung (wchung@hsph.harvard.edu).

# 2. Installing and compiling CTPR
You can download the latest version of the CTPR software at: https://github.com/wonilchung/CTPR.

## 2.1. Change log
Version 1.2 (expected in February, 2019): 
- Will support MACH dosage file format (e.g. test.mldose, test.mlinfo).
- Will add options for data management to specify a list of individuals to be included or excluded and a list of SNPs to be included or exclude in the analysis.

Version 1.1 (January 29, 2019):
- Modified file type for genotype data from double to float to decrease the memory size in half.
- Added various options for data management.

Version 1.0 (March 3, 2017): 
- Initial release of CTPR.

## 2.2. Installation
The CTPR_vX.X.tar.gz download package contains a standalone (i.e., statically linked) 64-bit Linux executable, CTPR, which we have tested on several Linux systems. If you wish to compile your own version of the CTPR software from the source code, you will need to ensure that compiler requirements and library dependencies are fulfilled, and you will need to make appropriate modifications to the Makefile (MakefileSpp for a single node version or MakfileMpi for MPI version). We explain how to install required packages and compile CTPR software on linux system below.
### [CentOS]
(1) Install R and RcppArmadillo package
`wget http://mirror.las.iastate.edu/CRAN/src/base/R-3/R-3.4.4.tar.gz`
`tar xvfz R-3.4.4.tar.gz`
`install.packages('RcppArmadillo')`
(2) Install openmpi
`wget https://download.open-mpi.org/release/open-mpi/v2.0/openmpi-2.0.4.tar.gz`
`tar -xvf openmpi-2.0.4.tar.gz`
(3) Compile CTPR
`make -f MakefileMpi`
`make -f MakefileSpp`
### [Debian Linux]
(1) Install R and RcppArmadillo package
`sudo apt-get update`
`sudo apt-get install r-base-core`
`sudo apt-get install r-base`
`install.packages('RcppArmadillo')`
(2) Install openmpi
`apt-cache policy openmpi-bin`
`apt-cache policy openmpi-doc`
`apt-cache policy libopenmpi-dev`
`apt-cache policy libibnetdisc-dev`
`wget https://download.open-mpi.org/release/open-mpi/v2.0/openmpi-2.0.4.tar.gz`
`sudo apt-get install libibnetdisc-dev`
`tar -xvf openmpi-2.0.4.tar.gz`
(3) Compile CTPR
`make -f MakefileMpi`
`make -f MakefileSpp`

## 2.3. Running CTPR
To run the ctpr executable, simply invoke ./ctpr or ./ctprmpi the Linux command line (within the CTPR install directory). The example/ subdirectory contains example data and code, so you can learn how to execute CTPR software. To obtain information on license of CTPR, run: ./ctpr –l or ./ctprmpi –l. To obtain full list of CTPR options, run: ./ctpr –h or ./ctprmpi –h.