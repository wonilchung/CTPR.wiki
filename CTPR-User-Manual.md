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

    wget http://mirror.las.iastate.edu/CRAN/src/base/R-3/R-3.4.4.tar.gz
    tar xvfz R-3.4.4.tar.gz
    install.packages('RcppArmadillo')

(2) Install openmpi

    wget https://download.open-mpi.org/release/open-mpi/v2.0/openmpi-2.0.4.tar.gz
    tar -xvf openmpi-2.0.4.tar.gz

(3) Compile CTPR

    make -f MakefileMpi
    make -f MakefileSpp

### [Debian Linux]
(1) Install R and RcppArmadillo package

    sudo apt-get update
    sudo apt-get install r-base-core
    sudo apt-get install r-base
    install.packages('RcppArmadillo')

(2) Install openmpi

    apt-cache policy openmpi-bin
    apt-cache policy openmpi-doc
    apt-cache policy libopenmpi-dev
    apt-cache policy libibnetdisc-dev
    wget https://download.open-mpi.org/release/open-mpi/v2.0/openmpi-2.0.4.tar.gz
    sudo apt-get install libibnetdisc-dev
    tar -xvf openmpi-2.0.4.tar.gz

(3) Compile CTPR

    make -f MakefileMpi
    make -f MakefileSpp

## 2.3. Running CTPR
To run the ctpr executable, simply invoke ./ctpr or ./ctprmpi the Linux command line (within the CTPR install directory). The example/ subdirectory contains example data and code, so you can learn how to execute CTPR software. To obtain information on license of CTPR, run: ./ctpr –l or ./ctprmpi –l. To obtain full list of CTPR options, run: ./ctpr –h or ./ctprmpi –h.

# 3. Computing Requirements
Basically, CTPR can run on any computing system including PC and Mac but with large-scale biobank-based GWAS data, we recommend using Linux-based high performance computing cluster. For distributed high performance computing, clusters utilize job schedulers such as LSF (Load Sharing Facility) and SLURM (Simple Linux Utility for Resource Management) to start, execute and monitor jobs on a set of allocated computing nodes. We will explain how to execute CTPR on cluster computer using SLURM.

## 3.1. Operating system
We have only compiled and tested CTPR on Linux computing environments including CenOS and Debian Linux. However, the source code is available and thus you can compile CTPR for a different OS.

## 3.2. Memory
For typical data sets, CTPR utilizes approximately N*M*4 bytes of memory, where N is the number of individuals and M is the number of SNPs. More precisely:

N = # of individuals in dosage file (MACH output format; mldose) that satisfy all of the conditions:
- listed in any --keep file
- not listed in any --remove file

M = # of SNPs in information file (MACH output format; mlinfo) that satisfy all of the conditions:
- listed in any --include file 
- not listed in any --exclude file

## 3.3 Running time
To assess the computational feasibility of CTPR for biobank-based GWAS data, we tested with N=437K individuals and P=1M SNPs from UK Biobank, which required ~1.7TB of memory with float data type (i.e. 437K*1M*4B=~1.7TB)4. The CTPR ran on 40 cores (Intel Xeon CPU 2.1 GHz) with 48GB of memory for each core, total of ~1.9TB of memory, for up to 7 days to complete the analyses with 40 core-groups (exact solution). The running time of CTPR depends linearly not only on the sample size (N) and the number of SNPs (P) but also on the number of core-group (q), which represents O(NPq). With 10 core-groups (approximate solution), the running time of CTPR dropped to ~1.75 days and it still generated almost the same predictive performance as exact solution due to good convergence. Even when sample size increases, the running time is able to remain similar because larger sample size increases likelihood of convergence and therefore less number of core-groups are needed. When you use Slurm scheduler, you can specify as

    sbatch -n 40 --mem-per-cpu=48G -p mpi -t 5-00:00:00 --wrap="mpirun -np 40 ./ctprmpi --ng 40 …”
    sbatch -n 40 --mem-per-cpu=48G -p mpi -t 5-00:00:00 --wrap="mpirun -np 40 ./ctprmpi --ng 10 …"

# 4. Input File Format
CTPR requires three input files containing genotype, phenotype and summary data. Genotype files can be in dosage (.dose or .mldose) formats and phenotype and summary files can be in the text (txt) file.

