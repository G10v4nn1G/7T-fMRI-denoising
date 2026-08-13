# 7T fMRI Denoising Pipeline

Code used in the study:

**"Comparison of denoising techniques in ultra-high field fMRI data and their effect on different brain tissues"**  
Giovanni Giulietti, Maria Guidi, Harald E. Möller, David G. Norris, and Federico Giove  
LIFE – IRCCS Santa Lucia Foundation, Rome, Italy

---

## Overview

This repository contains the scripts used to preprocess and denoise high-resolution 7T resting-state fMRI data (0.8 × 0.8 × 1.5 mm³, TR = 994 ms, 3D-EPI). The pipeline evaluates three physiological denoising strategies applied after NORDIC thermal denoising:

| Label | Pipeline |
|-------|----------|
| **N**    | NORDIC thermal denoising only |
| **MrN**  | N → realignment → GLM (motion regressors) |
| **RMrN** | N → realignment → GLM (motion + RETROICOR) |
| **C5MrN**| N → realignment → GLM (motion + aCompCor 5+5) |

Quality metrics computed: tSNR and DVARS in GM, WM and CSF.  
Spatial distribution of noise regressors assessed via voxel-wise t-statistic maps (FSL randomise).

---

## Data

Dataset: 7 healthy subjects, resting-state 7T fMRI, 3 sessions × 540 volumes each.  
Acquisition: Siemens MAGNETOM 7T, 3D-EPI, slab over left primary motor cortex (M1 hand-knob).  
Physiological signals: BIOPAC (cardiac, respiratory, fMRI trigger at 1 kHz) and Siemens scanner (~50 Hz).

**Data are not included in this repository** (subject to data-sharing agreement).

---

## Pipeline steps

The scripts must be run in the following order:

### Step 1 — Physiological signal alignment
**`BIOPAC_SIEMENS_cardio_resp.m`**  
Reads BIOPAC and Siemens physiological traces, temporally aligns them using cross-correlation, and saves the best-quality cardiac and respiratory signals for each subject/session.

**`create_cardio_and_resp_TXT.m`**  
Extracts cardiac and respiratory signals from the aligned `.mat` files and saves them as plain-text files for input to TAPAS-PhysIO.

### Step 2 — RETROICOR regressors
Run **SPM12 TAPAS-PhysIO** batch interactively in MATLAB for each subject/session, using the `cardio_*.txt` and `resp_*.txt` files from Step 1 and the motion parameters from Step 3. Output: `physio_regressors.mat` (RETROICOR regressors + motion regressors).

> Note: TAPAS-PhysIO is run after Step 3 (realignment) because motion parameters are needed as input.  
> Steps 2 and 3 are therefore run iteratively.

### Step 3 — Thermal denoising (NORDIC)
**`NORDIC_to_ORIGepi.m`**  
Applies NORDIC thermal denoising (`NIFTI_NORDIC`) to the original (not realigned) fMRI data, separately for each of the three sessions. This is the first preprocessing step, as recommended by Vizioli et al. (2021).

### Step 4 — Motion realignment
**`CSH_merge_realign_NORDICfirst.csh`**  
Merges the three NORDIC-denoised sessions, realigns all volumes to the 265th volume of session 1 using FSL mcflirt (spline interpolation), and splits the result back into three session files.

### Step 5 — GLM denoising (aCompCor)
**`denoise_epi_GLM_aCompCor55_NORDICfirst.m`**  
Computes the C5MrN pipeline: GLM with 12 motion regressors + 10 aCompCor 5+5 regressors (5 from CSF, 5 from WM). aCompCor regressors are extracted orthogonally to motion regressors. Saves denoised fMRI, noise estimate, and GLM statistics.

### Step 6 — GLM denoising (motion and RETROICOR)
**`denoise_epi_GLM_motionRETROICOR_NORDICfirst.m`**  
Computes both MrN (motion only) and RMrN (motion + RETROICOR) pipelines in a single run.

### Step 7 — Quality metrics (tSNR and DVARS)
**`CSH_compute_tSNR_DVARS.csh`**  
Computes tSNR maps and DVARS time series for all fMRI datasets (raw, NORDIC, realigned, all GLM-denoised variants) within GM, WM, CSF and whole-brain masks.

### Step 8 — Voxel-wise statistics
**`CSH_create_FSL_design_matrices.csh`**  
Converts MATLAB design matrix text files to FSL `.mat` format.

**`CSH_FSL_randomise.csh`**  
Runs FSL randomise (permutation testing) to compute spatial t-statistic maps of noise regressor effects.

---

## Key function

**`GLMfit_GG_function.m`**  
Core MATLAB function implementing voxel-wise GLM fitting using `glmfit`/`glmval`. Returns denoised fMRI, noise estimate, and GLM statistics (beta, p-value, t-statistic) for each regressor. Used by both GLM denoising scripts.

---

## Dependencies

| Tool | Version tested | Purpose |
|------|---------------|---------|
| MATLAB | R2021b | All `.m` scripts |
| SPM12 | r7771 | NIfTI I/O, TAPAS-PhysIO |
| CAT12 | r2000 | T1 segmentation (GM, WM, CSF masks) |
| TAPAS-PhysIO | r8069 | RETROICOR regressors |
| NORDIC (`NIFTI_NORDIC`) | GitHub 2023-03 | Thermal denoising ([SteenMoeller/NORDIC_Raw](https://github.com/SteenMoeller/NORDIC_Raw)) |
| FSL | 6.0.4 | Realignment (mcflirt), statistics (randomise), NIfTI utilities |
| AFNI | 20.0.10 | tSNR, DVARS, INT16 conversion |
| C-shell (csh) | — | `.csh` scripts |

NORDIC is not included in this repository. Download it from:  
https://github.com/SteenMoeller/NORDIC_Raw

The `fmri_compcor.m` function (used for aCompCor extraction) is part of the fMRI denoising toolbox by Mascali et al. (2020).

---

## Directory structure expected

Each script expects a data directory with one subdirectory per subject:

```
/path/to/data/NORDIC_first/
    subj-1/
        *restingstate*first*.nii.gz    (original epi, session 1)
        *restingstate*second*.nii.gz   (original epi, session 2)
        *restingstate*third*.nii.gz    (original epi, session 3)
    subj-2/
        ...

/path/to/data/tissue_masks/
    subj-1/
        GM_mask_thr<X>.nii.gz
        WM_mask_thr099.nii.gz
        CSF_mask_manually_edited.nii.gz
        brainmask_2_epi1_265mo_vol_no_extreme_slice.nii.gz
    ...

/path/to/data/NORDIC_first/PARAM_RIALL_plus_RETROICOR/
    subj-1_1/
        physio_regressors.mat    (TAPAS-PhysIO output, session 1)
    subj-1_2/
        physio_regressors.mat    (session 2)
    ...
```

Adjust the path variables at the top of each script to match your local setup.

---

## Output naming convention

| File | Description |
|------|-------------|
| `N_epiX.nii.gz` | NORDIC-denoised fMRI, session X (540 vols), X=1,2,3 |
| `rN_epi.nii.gz` | N_epi after realignment |
| `GLM_meanPlusRes_C5MrN_epi.nii.gz` | C5MrN denoised fMRI |
| `GLM_meanPlusRes_RMrN_epi.nii.gz` | RMrN denoised fMRI |
| `GLM_meanPlusRes_MrN_epi.nii.gz` | MrN denoised fMRI |
| `GLM_dataFit_*_epi.nii.gz` | Noise estimate (GLM fit) |
| `GLM_beta/p/t_*_epi.nii.gz` | GLM statistics (4D: one volume per regressor) |
| `tsnr_*.nii.gz` | tSNR map (3D) |
| `*_GMdvars.txt` etc. | DVARS time series per tissue |
| `tSNR_DVARS__BRAIN_GM_WM_CSF.csv` | Summary table |

---

## Notes on tissue masks

CSF masks from CAT12 segmentation were manually edited in FSLeyes to remove border voxels that were poorly coregistered to the fMRI space, particularly near the brain edge and the interhemispheric fissure. WM and GM masks were used without manual editing (threshold 0.99 and subject-specific thresholds, respectively).

All tissue masks are coregistered to the 265th volume of session 1 (epi1) and are used for all three sessions, since all sessions are realigned to this reference volume.

---

## Copyright

Scripts authored by Giovanni Giulietti are released under the MIT License (see `LICENSE`).  
External functions and toolboxes retain their original licenses.

