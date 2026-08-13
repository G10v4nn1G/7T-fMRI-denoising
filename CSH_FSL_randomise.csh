#! /bin/csh -f
#
# This script runs FSL randomise to compute voxel-wise t-statistic maps
# for the GLM noise regressors (motion, aCompCor, RETROICOR) on the
# thermally denoised and realigned fMRI data (rN_epi).
#
# Each fMRI volume (533 per session) is treated as a "subject" in a
# single-group design. This allows permutation testing of regressor
# t-contrasts without assuming Gaussian distribution of residuals, which
# is appropriate for non-smoothed high-resolution (0.8x0.8x1.5 mm^3) data.
#
# Contrast files (design_randomise_M.con, _C5M.con, _RM.con) must be
# prepared separately and placed in the utils directory. Each contrast
# file defines one t-contrast per regressor of interest (e.g. motion,
# CSF aCompCor, WM aCompCor, cardiac RETROICOR, respiratory RETROICOR).
#
# Key FSL randomise options used:
#   -T           : TFCE (Threshold-Free Cluster Enhancement)
#   -x           : output raw t-statistic maps
#   -R           : output raw p-value maps (uncorrected)
#   --uncorrp    : output uncorrected p-values
#   -n 1000      : number of permutations
#   -D           : demean (subtract column means from design matrix)
#   -V           : verbose output
#
# NOTE: t-statistic maps from randomise with uncorrected p-values are
# numerically identical to those computed by SPM with the same design
# matrix, confirming that results do not depend on the statistical
# framework (parametric vs. non-parametric) when data are approximately
# Gaussian.
#
# Required tools: FSL (randomise)
#
# Output per subject/session (in subject directory):
#   randomise_M_epi?_tstat?.nii.gz    -- t-statistic maps (motion)
#   randomise_C5M_epi?_tstat?.nii.gz  -- t-statistic maps (aCompCor)
#   randomise_RM_epi?_tstat?.nii.gz   -- t-statistic maps (RETROICOR)
#   randomise_*_tfce_corrp_tstat?.nii.gz -- TFCE-corrected p-value maps
#
# giovanni.giulietti@gmail.com [Oct 2023]
#

set inputDir = /path/to/data/NORDIC_first
set utilsDir = /path/to/scripts/utils

cd ${inputDir}

foreach subjDir (subj-1 subj-2 subj-3 subj-4 subj-5 subj-6 subj-7)

    cd ${subjDir}

    foreach ses (1 2 3)

        echo
        echo -------------------------------------------------
        echo Randomise M  -- ${subjDir} session epi${ses}
        echo -------------------------------------------------
        randomise -i rN_epi${ses}.nii.gz \
                  -o randomise_M_epi${ses} \
                  -d GLM_regr_x_FSL_MrN_epi${ses}.mat \
                  -t ${utilsDir}/design_randomise_M.con \
                  -m brainmask_2_epi1_265mo_vol_no_extreme_slice.nii.gz \
                  -T -x -R --uncorrp -n 1000 -D -V

        echo
        echo -------------------------------------------------
        echo Randomise C5M -- ${subjDir} session epi${ses}
        echo -------------------------------------------------
        randomise -i rN_epi${ses}.nii.gz \
                  -o randomise_C5M_epi${ses} \
                  -d GLM_regr_x_FSL_C5MrN_epi${ses}.mat \
                  -t ${utilsDir}/design_randomise_C5M.con \
                  -m brainmask_2_epi1_265mo_vol_no_extreme_slice.nii.gz \
                  -T -x -R --uncorrp -n 1000 -D -V

        echo
        echo -------------------------------------------------
        echo Randomise RM -- ${subjDir} session epi${ses}
        echo -------------------------------------------------
        randomise -i rN_epi${ses}.nii.gz \
                  -o randomise_RM_epi${ses} \
                  -d GLM_regr_x_FSL_RMrN_epi${ses}.mat \
                  -t ${utilsDir}/design_randomise_RM.con \
                  -m brainmask_2_epi1_265mo_vol_no_extreme_slice.nii.gz \
                  -T -x -R --uncorrp -n 1000 -D -V

    end # ses

    cd ..

end # subjDir

echo
echo Done.
echo
