## Introduction

This tutorial will walk through a simple example of estimating local heritability using `HEELS` from the command line. It is meant to provide a basic introduction to the main functionality of `HEELS`, which is variance component and heritability estimation. We explain how to solve for low-dimensional representation of the empirical LD in the [LD decomposition tutorial](https://github.com/huilisabrina/HEELS/wiki/Tutorial-2:-Low-dimensional-representation-of-the-empirical-LD). Before you begin, it would be helpful take a look at the `HEELS`'s available options by navigating to its directory and entering the following in the command line:

```
python run_HEELS.py -h
```

### Getting Started

You should have already downloaded the `HEELS` repository. For simplicity, all commands are executed from the directory including both the `HEELS` folder and the input summary statistics, but this is not at all necessary. You can clone the repository with the following command:

```
git clone https://github.com/huilisabrina/HEELS.git
```

### Input Data Format

HEELS uses summary-level statistics, _i.e._, the marginal association statistics and the empirical LD matrix, to produce precise estimates of heritability by iteratively solving the REML score equation.

* The GWAS summary statistics may need to be cleaned or pre-processed before it can be read by `HEELS`. The required columns in the summary statistics are: rsID of the SNP (`Predictor`), sample size (`n`) and standardized effect size (`Z`). Optional columns include the major and minor alelle, base pair position and p-values. We have provided a sample summary statistics file that has already been formatted here `./data/ukb_332k_simul_pheno.txt`. The first 10 lines of this file looks like the following

```
CHR	BP	Predictor	A1	A2	n	Z	pval
22	16870425	rs131533	T	C	330725	-0.20782536997480855	0.8353653227106264
22	16952830	rs79754891	C	G	332045	-5.724885190642664	1.035037127643595e-08
22	17054795	rs73159809	A	G	331832	1.748782629428378	0.08032860053140876
22	17056415	rs5747940	T	C	330469	-1.5566048149439478	0.11956433993370652
22	17057597	rs62228720	A	G	331377	-2.912316149333097	0.0035875932374189105
22	17070109	rs13053626	G	A	330753	2.6805633124403005	0.0073498359438981175
22	17079911	rs111636940	G	A	331848	-4.455021110194208	8.388494036190424e-06
22	17080190	rs5746677	G	C	331132	-9.517114473934543	1.7805436757647694e-21
22	17091201	rs7285553	A	C	331337	-9.011956783920429	2.0241209986838363e-19

```

* The software takes in the empirical LD matrix stored in the `.npy` or `.npz` format in NumPy. To align the summary statistics with the LD matrix, `HEELS` requires a separate whitespace-delimited file to annotation the SNPs included in the LD computation. Currently, we simply use the `.bim` file to identify overlaps between the SNPs with LD information and the SNPs present in the summary statistics. Other file formats are also allowed as long as the CHR, BP and SNP columns are present. 

Below, we demonstrate the use of `HEELS` with a set of simulated GWAS summary statistics based on the genotypic data of unrelated White-British individuals in the UK Biobank (N=332,340). We adopted an infinitesimal model to generate the phenotypes, and assumed that all markers contribute to the genetic variance equally. The total heritability is set to 0.25. 

(**Note:** Currently, our LD matrices are too large to be uploaded to the github repository, _i.e._, the file `./data/ukb_332k_chr22_LD.npz` is not available now. We plan to release the test datasets on Zenodo. In the meantime, please email me at hui_li@g.harvard.edu if you need it for testing or analyses.)

## Heritability estimation using `HEELS`

### Running `HEELS`

We apply HEELS by calling `run_HEELS.py` in the command line, and a relatively minimal set of options are included in the following:

```
python run_HEELS.py \
    --output_fp ./demo/output/test_h2 \
    --sumstats_fp ./data/ukb_332k_simul_pheno.txt \
    --ld_fp ./data/ukb_332k_chr22_LD.npz \
    --ld_snp_fp ./data/ukb_332k_chr22_maf01_geno1.bim \
    --init_values 0.1,0.9 \
    --N 332340 \
    --calc_var \
    --stream-stdout
```

You may need to install the package dependencies before being able to run `HEELS`. See [our home page](https://github.com/huilisabrina/HEELS) for more help on setting up the `conda` environment. 

Below are the descriptions of each of the flags we specified above. 

* `--sumstats` is the file path to the GWAS summary statistics, and should be given a whitespace-delimited text file.
* `--ld_fp` is the file path to the in-sample LD matrix, stored in `.npy` or `.npz` NumPy format.
* `--ld_snp_fp` is the file path to the information of the SNPs included in the LD matrix, accompanying the `--ld_fp` flag. 
* `--init_values` specifies the initial values of the genetic variance and the environmental variance.
* `--N` specifies the sample size of the GWAS sample (and the LD sample, since we use the empirical LD).
* `--calc_var`: if specified, HEELS will compute and report the standard error of the variance component and heritability estimates. 
* `--output_fp`: It is highly recommended to also set `--output_fp` to direct the output to the desired directory, especially if you are running a large number of estimations. This flag should be given a string in the form of `[DIR]/[TAG]`, where `[DIR]` is the output directory and `[TAG]` is the prefix attached to all files written by `HEELS`. The prefix used in the demo is `test_h2`.  
* `--stream_stdout` allows the log of the analysis to be streamed to the console during runtime (off by default).

### `HEELS` output

Letting `[TAG]` denote the prefix of the filepath specified in the `--output_fp` option above, `run_HEELS.py` should have produced four files in your current directory:

* `[TAG].log` timestamps the different steps taken by `run_HEELS.py`. It will also record the errors in case the program does not run successfully. 
* `[TAG].txt` stores the estimated variance components.
* `[TAG]_se.txt` stores the estimated standard errors of the variance components as well as heritability (with the delta method applied).

#### Results files
If HEELS runs successfully, you will see a new file in the specified output directory `[TAG].txt`, which contains the estimates of the variance components. One can use the estimates of genetic variance ($\sigma_g^2$) and residual variance ($\sigma_e^2$) to back out SNP-heritability as $\sigma_g^2 / (\sigma_g^2 + \sigma_e^2)$. The first column corresponds to an index value (specified by `--pheno_index`) which is useful for simulation studies. 

If the `--calc_var` flag is specified, HEELS will also compute the standard error of the estimates and save them in the `[TAG]_se.txt` file. We report both the analytical standard errors on the variance component estimators and the standard error on the heritability estimator. 

#### Log file
The header of the log file lists all the flags passed to `run_HEELS.py`: 

```
<><><<>><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><>
<>
<> HEELS: Heritability Estimator with high Efficiency using LD and Summary Statistics 
<> Version: 0.0.1
<> (C) 2022 Hui Li, Rahul Mazumder and Xihong Lin
<> Harvard University Department of Biostatistics
<> MIT Sloan School of Management, Operations Research Center and Center for Statistics and Data Science
<> MIT License Copyright (c) 2023 Hui Li
<><><<>><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><>
<> Note:  It is recommended to run your own QC on the input before using this program. 
<> Software-related correspondence: hui_li@g.harvard.edu 
<><><<>><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><>


Calling ./run_HEELS.py \
--output-fp ./demo/output/test_h2 \
--sumstats-fp ./data/ukb_332k_simul_pheno.txt \
--ld-snp-fp ./data/ukb_332k_chr22_maf01_geno1 \
--ld-fp ./data/ukb_332k_chr22_LD.npz \
--N 332340 \
--calc-var  \
--init-values 0.1,0.9 \
--stream-stdout

```

After the header, you will see lines reporting the data processing steps such as parsing input, aligning sumstats with LD matrix, etc. It would be good to check that the number of SNPs overlapped between the sumstats and the LD is right in the ballpark. 

```
2023/01/26 05:17:02 PM Beginning HEELS analysis...
2023/01/26 05:17:02 PM Parsing the full LD matrix from file
2023/01/26 05:17:05 PM Dropped 0 SNP due to invalid LD information
2023/01/26 05:17:06 PM LD parsing is complete.
2023/01/26 05:17:06 PM Number of markers: 8298.
2023/01/26 05:17:06 PM <><><<>><><><><><><><><><><><><><><><><><><><><><><><><><><><><>

2023/01/26 05:17:06 PM No low-dimensional LD decomposition is conducted.
2023/01/26 05:17:06 PM <><><<>><><><><><><><><><><><><><><><><><><><><><><><><><><><><>

2023/01/26 05:17:06 PM Parsing summary statistics from file
2023/01/26 05:17:06 PM Number of SNPs in sumstats: 8298
2023/01/26 05:17:06 PM Aligning sumstats with LD info and selecting overlapped markers only
2023/01/26 05:17:06 PM Number of SNPs in the LD: 8298
2023/01/26 05:17:06 PM Number of SNPs overlapped between sumstats and LD 8298
2023/01/26 05:17:06 PM <><><<>><><><><><><><><><><><><><><><><><><><><><><><><><><><><>

```
If the input files are read in correctly, HEELS will move on to run the iterative procedure and solve for the REML estimators of the variance components. The log file will record for each iteration the current estimates of the parameters and the changes since the last iteration. 

```
2023/01/26 05:06:39 PM Current sigma_g: 0.2500300436076035 

2023/01/26 05:06:39 PM Current sigma_e: 0.7499699563923965 

2023/01/26 05:06:39 PM Difference in sigma_g: 0.016693624244742217 

2023/01/26 05:06:39 PM Difference in sigma_e: -0.0166936242447423
``` 

By default, we set the stopping criterion of the iterative procedure to be either 1) the change of log-L is less than 1e-4 or 2) the number of iteration exceeds 100. We found empirically that this leads to sufficiently precise estimates, and that almost in all experiments the algorithm converges before reaching 100 iterations. 


