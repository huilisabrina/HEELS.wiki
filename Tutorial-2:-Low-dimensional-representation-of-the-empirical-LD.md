In this tutorial, we will illustrate with examples how to use the HEELS functions to approximate the empirical LD matrix ("LD") using a "Banded + LR" structure. The motivation behind our proposed "Banded + LR" structure is twofold. On one hand, because the correlations between two genetic markers are typically induced by physical proximity, the vast majority of the non-zero elements of LD matrix lie on the central band. On the other hand, we want to retain the in-sample correlation structure outside of the central band as oftentimes there are appreciable non-zero off-central-band elements in finite samples. We adopt an optimization approach to solve for the best low-dimensional representation of the LD, minimizing $||\mathbf{R} - \tilde{\mathbf{R}}||_F^2$, where $\tilde{\mathbf{R}}$ is the approximating matrix, which can take on different forms depending on the strategies. 


| Name of the strategy |                           Form of the approximation                          | Property of the approximation | Estimation procedure                                                                                                                                                                                                                                                                                               |
|----------------------|:----------------------------------------------------------------------------:|-------------------------------|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| Band_only            |                        $\mathbf{R} \odot \mathbf{1}_b$                       | PSD is not guaranteed         | Band $\mathbf{R}$ to obtain $\mathbf{R}_b$                                                                                                                                                                                                                                                                           |
| LR_only              |                 $\mathbf{U}_r \Lambda_r \mathbf{U}_r^{\top}$                 | PSD as long as $r << p$       | Approximate $\mathbf{R}$ via the truncated SVD: $\mathbf{R} \approx \mathbf{U_r} \Lambda_r \mathbf{U_r}^{\top}$                                                                                                                                                                                                      |
| joint                |              $\mathbf{L_b L_b^{\top}} + \mathbf{L_r L_r^{\top}}$             | PSD is guaranteed             | Solve the optimization problem to obtain $\mathbf{L_b}, \mathbf{L_r} = \arg \underset{\mathbf{L_b}, \mathbf{L_r}}{min}\|\|\mathbf{R} - \mathbf{L_b} \mathbf{L_b}^{\top} - \mathbf{L_r} \mathbf{L_r}^{\top}\|\|_F^2$                                                                                                  |
| seq_band_lr          | $\mathbf{R} \odot \mathbf{1}_b + \mathbf{U_r} \Lambda_r \mathbf{U_r^{\top}}$ | PSD is not guaranteed         | 1. Band $\mathbf{R}$ to obtain $\mathbf{R}_b$; <br> 2. Approximate the residual via the truncated SVD: $\mathbf{R} - \mathbf{R}_b \approx \mathbf{U_r} \Lambda_r \mathbf{U_r}^{\top}$                                                                                                                                |
| PSD_band_lr          |    $\mathbf{L_b L_b^{\top}} + \mathbf{U_r} \Lambda_r \mathbf{U_r^{\top}}$    | PSD as long as $r << p$       | 1. Solve the optimization problem to obtain $\mathbf{L_b} = \arg \underset{\mathbf{L_b}}{min} \|\|\mathbf{R}_b - \mathbf{L_b}\mathbf{L_b}^{\top}\|\|_F^2$ <br> 2. Approximate the residual via the truncated SVD: $\mathbf{R} - \mathbf{L}_b \mathbf{L}_b^{\top} \approx \mathbf{U_r} \Lambda_r \mathbf{U_r}^{\top}$ |



******Note******: In our paper, we also discuss discussed approximating the LD using a spiked covariance matrix (see Table 2 of our paper). However, based on the simulation results, we determined that approximations based on spiked covariance models do not work well. Hence, we only include the "Banded + LR" structures in the tutorial here. Functions related to the spiked covariance approximation of the LD ___are ___available in our package however, but they will not be as constantly maintained. If you'd like to use those options, feel free to use them in the package or contact me at hui_li@g.harvard.edu.

## Running the decomposition
We will still call the main script `run_HEELS.py` in the command line to compute the low-dimensional representation of LD. A simple example with a relatively minimal set of options looks like the following:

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
Below are the descriptions of each of the flags we specified above.
* --LD_approx_method: This flag should be used to specify the strategy we want to use for decomposing the LD matrix. Here we've chosen the `seq_band_lr` strategy, but any of the strategies listed in the table above can be specified. The choice of the strategy can affect the performance of the heritability estimates and runtime of the algorithm. Based on the simulation results, we recommend using the `PSD_band_lr` strategy, as it is least sensitive to changes in hyperparameter values, significantly reduces the runtime of HEELS estimation, and produces heritability estimates that are minimally biased. Please refer to our paper for more details. 
* --LD_approx_mode: The value for this flag can be either `manual` or `auto`. 


## Options for the low-dimensional representation

## Hyperparameter tuning algorithm

## Running HEELS with the low-dimensional approximations of LD 

Other things to note in this tutorial:
* Provide advice on memory and computational cost for doing the decomposition. 
* Explain the output files and key estimates from the decomposition.
* Highlight the computational efficiency of running HEELS with the low-dimensional representations
