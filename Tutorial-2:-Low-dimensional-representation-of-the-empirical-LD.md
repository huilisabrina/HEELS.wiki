In this tutorial, we will illustrate with examples how to use the HEELS functions to approximate the empirical LD matrix ("LD") using a "Banded + LR" structure. The motivation behind our proposed "Banded + LR" structure is twofold. On one hand, because the correlations between two genetic markers are typically induced by physical proximity, the vast majority of the non-zero elements of LD matrix lie on the central band. On the other hand, we want to retain the in-sample correlation structure outside of the central band as oftentimes there are appreciable non-zero off-central-band elements in finite samples. 

## Options for the low-dimensional representation

We adopt an optimization approach to solve for the best low-dimensional representation of the LD, minimizing $||\mathbf{R} - \tilde{\mathbf{R}}||_F^2$, where $\tilde{\mathbf{R}}$ is the approximating matrix, which can take on different forms depending on the strategies. 


| Name of the strategy |                           Form of the approximation                          | Property of the approximation | Estimation procedure                                                                                                                                                                                                                                                                                               |
|----------------------|:----------------------------------------------------------------------------:|-------------------------------|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| Band_only            |                        $\mathbf{R} \odot \mathbf{1}_b$                       | PSD is not guaranteed         | Band $\mathbf{R}$ to obtain $\mathbf{R}_b$                                                                                                                                                                                                                                                                           |
| LR_only              |                 $\mathbf{U}_r \Lambda_r \mathbf{U}_r^{\top}$                 | PSD as long as $r << p$       | Approximate $\mathbf{R}$ via the truncated SVD: $\mathbf{R} \approx \mathbf{U_r} \Lambda_r \mathbf{U_r}^{\top}$                                                                                                                                                                                                      |
| joint                |              $\mathbf{L_b L_b^{\top}} + \mathbf{L_r L_r^{\top}}$             | PSD is guaranteed             | Solve the optimization problem to obtain $\mathbf{L_b}, \mathbf{L_r} = \arg \underset{\mathbf{L_b}, \mathbf{L_r}}{min}\|\|\mathbf{R} - \mathbf{L_b} \mathbf{L_b}^{\top} - \mathbf{L_r} \mathbf{L_r}^{\top}\|\|_F^2$                                                                                                  |
| seq_band_lr          | $\mathbf{R} \odot \mathbf{1}_b + \mathbf{U_r} \Lambda_r \mathbf{U_r^{\top}}$ | PSD is not guaranteed         | 1. Band $\mathbf{R}$ to obtain $\mathbf{R}_b$; <br> 2. Approximate the residual via the truncated SVD: $\mathbf{R} - \mathbf{R}_b \approx \mathbf{U_r} \Lambda_r \mathbf{U_r}^{\top}$                                                                                                                                |
| PSD_band_lr          |    $\mathbf{L_b L_b^{\top}} + \mathbf{U_r} \Lambda_r \mathbf{U_r^{\top}}$    | PSD as long as $r << p$       | 1. Solve the optimization problem to obtain $\mathbf{L_b} = \arg \underset{\mathbf{L_b}}{min} \|\|\mathbf{R}_b - \mathbf{L_b}\mathbf{L_b}^{\top}\|\|_F^2$ <br> 2. Approximate the residual via the truncated SVD: $\mathbf{R} - \mathbf{L}_b \mathbf{L}_b^{\top} \approx \mathbf{U_r} \Lambda_r \mathbf{U_r}^{\top}$ |



******Note******: In our paper, we also discuss discussed approximating the LD using a spiked covariance matrix (see Table 2 of our paper). However, based on the simulation results, we determined that approximations based on spiked covariance models do not work well. Hence, we only include the "Banded + LR" structures in the tutorial here. Functions related to the spiked covariance approximation of the LD ___are ___available in our package however, but they will not be as constantly maintained. If you'd like to use those options, feel free to use them in the package or contact me at hui_li@g.harvard.edu.

## Running the decomposition
We will still call the main script `run_HEELS.py` in the command line to compute the low-dimensional representation of LD. A simple example with a relatively minimal set of options looks like the following, which is included in the sample script `lowdim_decomp.sh`. 

```
approx_method=seq_band_lr
python run_HEELS.py \
    --output_fp ./demo/input/ukb_30k_chr22_${approx_method} \
    --ld_fp ./data/ukb_30k_chr22_LD.npz \
    --N 30000 \
    --tol 1e-4 \
    --LD_approx_B 500 \
    --LD_approx_R 300 \
    --LD_approx_mode "manual" \
    --LD_approx_method ${approx_method} \
    --not_run_heels \
    --stream-stdout
```
Below are the descriptions of the flags specific to LD decomposition. We explain the rest of the options in the [basic tutorial](https://github.com/huilisabrina/HEELS/wiki/Tutorial-1:-Heritability-estimation) for running HEELS.
* --LD_approx_method: This flag should be used to specify the strategy we want to use for decomposing the LD matrix. Here we've chosen the `seq_band_lr` strategy as an example, but any of the strategies listed in the table above can be specified alternatively. The choice of the strategy can affect both the performance of the heritability estimator and the runtime (both of the decomposition and of heritability estimation). Based on the simulation results, we recommend using the `PSD_band_lr` strategy as the default, as it is least sensitive to changes in hyperparameter values, significantly reduces the runtime of HEELS estimation, and produces heritability estimates that are minimally biased. Please refer to our paper for more details. 

* --LD_approx_mode: The value for this flag can be either `manual` or `auto`. If it is set to `manual`, HEELS will perform a one-time LD decomposition using the pre-specified values of bandwidth (b) and number of low-rank factors (r); if it is set to `auto`, HEELS will tune the hyperparameters via cross-validation (CV), using the specified CV metric and find the optimal decomposition. Note that the hyperparameter selection procedure can be quite internsive computationally, although we have employed various techniques to speed up LD decomposition nd the tuning procedure (please see our preprint for more details).

* --LD_approx_B: When the approximation mode is `manual`, this flag specifies the bandwidth of the banded matrix used to approximate the LD. When the approximation mode is `auto`, the value input to this flag serves as the starting value of b for hyperparameter tuning. 

* --LD_approx_R: When the approximation mode is `manual`, this flag specifies the number of factors used in the low-rank component of the approximation. When the approximation mode is `auto`, the value input to this flag serves as the starting value of r for hyperparameter tuning. 

* --not_run_heels: This flag, when specified, stops the program as soon as LD composition has been performed and the approximation has been saved. In general, when LD approximation is desired, we recommend decomposing the LD and estimating the heritability in two separate steps. 

### Results files
If the decomposition runs successfully, the output directory will contain two files. Letting `[TAG]` denote the prefix of the filepath specified in the `--output_fp` option above. Running LD decomposition via `run_HEELS.py` should have produced two files in your current directory:

* `[TAG].log` timestamps the different steps taken by `run_HEELS.py`. It will also record the errors in case the program does not run successfully. 
* `[TAG]_LRdecomp.npz` stores the LD approximation as a dictionary object. The banded component is stored in the lower diagonal ordered form and the low-rank component is stored with its eigenvalues and eigenvectors. 

If the hyperparameters have been tuned via cross-validation, two additional files will be produced:

* `[TAG]_LRdecomp.opt_b` saves the optimized bandiwdth. 
* `[TAG]_LRdecomp.opt_r` saves the optimized number of low-rank factors.

## HEELS heritability estimation using the LD approximation
Once the LD matrix has been approximated or decomposed as described above, we can take advantage of the Banded + LR structure of the approximation to improve the computational efficiency of HEELS heritability estimation. For example, using the LD approximated from the command above, we can run the following:

```
python run_HEELS.py \
    --output_fp ./demo/output/test_h2_${approx_method} \
    --sumstats_fp ./data/ukb_30k_simul_pheno.txt \
    --ld_fp ./data/ukb_30k_chr22_LD.npz \
    --ld_snp_fp ./data/ukb_30k_chr22_maf01_geno1.bim \
    --init_values 0.1,0.9 \
    --N 30000 \
    --tol 1e-4 \
    --LD_approx_mode manual \
    --LD_approx_method ${approx_method} \
    --LD_approx_path ./demo/input/ukb_30k_chr22_${approx_method}_LRdecomp \
    --calc_var \
    --stream-stdout
```

Note that we have specified the filepath of the LD approximation via the `--LD_approx_path` flag. The Banded + LR structure significantly reduces the computational cost of running HEELS. Such an improvement of the computational efficiency pertains to our application of the Woodbury formula to the low-rank matrices, which helps circumvent the need of direct matrix inversions in the HEELS estimation. PLease see our paper for more details.

## Hyperparameter tuning algorithm
We provide two options of metric to use for cross-validation: bias or mean squared error of the heritability estimates. 
