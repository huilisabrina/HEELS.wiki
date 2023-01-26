## Introduction

This introductory tutorial will walk through a demo example of estimating local heritability using the `HEELS` from the command line. It is meant to provide a basic introduction to the main functionality of `HEELS`, but is not intended to be comprehensive. It would be helpful take a look at the `HEELS`'s available options by navigating to its directory and entering:

```
python run_HEELS.py -h
```

in the command line before beginning.

### Getting Started

You should have already downloaded the `HEELS` repository. For simplicity, all commands are executed from the directory including both the `HEELS` folder and the input summary statistics, but this is not at all necessary. You can clone the repository with the command:

```	
git clone https://github.com/huilisabrina/HEELS.git
```

### Input Data Format

HEELS uses summary-level statistics, including marginal association statistics and the LD matrix, to estimate heritability by iteratively solving the REML score equation. 

* The GWAS summary statistics may need to be cleaned or pre-processed before it can be read by `HEELS`. The required columns in the summary statistics are: rsID of the SNP (`Predictor`), sample size (`n`) and standardized effect size (`Z`). The sample file are already formatted and provided in `./data/ukb_332k_simul_pheno.txt`. Below is an example of what the summary statistics looks like:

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


* The software takes in the empirical LD matrix stored in the `.npz` format. To align the summary statistics with the LD information, `HEELS` requires a separate whitespace-delimited file to annotation the SNPs included in the LD computation. Currently, we use the `.bim` file to identify overlaps between the SNPs with LD information and the SNPs present in the summary statistics. Other file formats are also allowed, as long as the following columns are present: CHR, BP and SNP. (**Note:** The LD files are too large to be uploaded to the github repository, so `./data/ukb_332k_chr22_LD.npz` is available now. We are trying to figure out the best way to share the LD matrices. Please email me at hui_li@g.harvard.edu if you need it for testing or analyses.)

We demonstrate the use of `HEELS` with the simulated GWAS summary statistics based on the genotypic data of unrelated White-British individuals in the UK Biobank (N=332,340). We adopted an infinitesimal model to generate the phenotypes, and assumed that all markers contribute to the genetic variance equally. The total heritability is set to 0.25. 

## Heritability estimation using `HEELS`

We apply HEELS by simply calling the `run_HEELS.py` script via python, with the following options:

```
python run_HEELS.py \
    --output_fp ./demo/output/test_h2 \
    --sumstats_fp ./data/ukb_332k_simul_pheno.txt \
    --ld_fp ./data/ukb_332k_chr22_LD.npz \
    --ld_snp_fp ./data/ukb_332k_chr22_maf01_geno1 \
    --constrain_sigma \
    --init_values 0.1,0.9 \
    --N 332340 \
    --calc_var \
    --stream-stdout
```

Below are the descriptions of each of the flags we specified above. 

and specify `--ld_fp` to be the file path to the in-sample LD matrix. `--ld_snp_fp` is used to identify the overlapped SNPs between GWAS summary statistics and LD. It is highly recommended to also set `--output_fp`. `--stream_stdout` allows the log of the analysis to be streamed to the console during runtime (off by default).

* `--sumstats` is the file path to the GWAS summary statistics, and should be given a whitespace-delimited list of GWAS summary statistics. 
* `--ld_fp` is the file path to the in-sample LD matrix, stored in `.npz` format. 
* `--ld_snp_fp` is the file path to the information of the SNPs included in the LD matrix, accompanying the `--ld_fp` flag. 
* `--constrain_sigma` leads to rescaling the variance components to sum up to 1 after each iteration. This has minimal impact on the estimates in practice, especially when the effect sizes are provided in standardized unit (i.e., Z-scores).
* `--init_values` specifies the initial values of the genetic variance and the environmental variance.
* `--N` specifies the sample size of the GWAS sample (and the LD sample). 
* `--calc_var`: if specified, HEELS will compute and report the standard error of the estimates. 
* `--output_fp` should be given a string in the form of `[DIR]/[TAG]`, where `[DIR]` is the output directory and `[TAG]` is the prefix attached to all files written by `HEELS`. The prefix used in the demo is `test_h2`.  


### `HEELS` output

Letting `[TAG]` and `[DIR]` denote the components of the `--out` option above, running `HEELS` should have produced four files in your current directory:

* `[TAG].log` timestamps the different steps taken by `run_HEELS.py`. Will also record the errors in case the program does not run successfully. 
* `[TAG].txt` stores the estimated variance components.
* `[TAG]_se.txt` stores the estimated standard errors of the variance components as well as heritability (with the delta method applied).
* `[TAG]_ll.txt` stores the likelihood paths across iterations. The first values are always initialized to `[-100, -50]`. 
