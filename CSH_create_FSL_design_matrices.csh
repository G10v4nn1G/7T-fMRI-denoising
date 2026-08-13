#! /bin/csh -f
#
# This script converts the GLM design matrices saved as plain-text files by
# the MATLAB denoising scripts into FSL-compatible .mat format (required by
# FSL randomise for voxel-wise permutation testing of regressor t-contrasts).
#
# The FSL .mat format requires a header block followed by the matrix data:
#   /NumWaves  <number of regressors>
#   /NumPoints <number of time points>
#   /PPheights <one value per regressor>
#   /Matrix
#   <regressor matrix, one row per time point>
#
# Input files (produced by MATLAB denoising scripts, per subject/session):
#   GLM_regr_x_SPM_MrN_epi?.txt   -- motion-only design matrix (13 cols: no constant)
#   GLM_regr_x_SPM_C5MrN_epi?.txt -- aCompCor design matrix (23 cols)
#   GLM_regr_x_SPM_RMrN_epi?.txt  -- RETROICOR design matrix (27 cols)
#
# Note: the constant regressor is not included in the .txt files because SPM
# adds it automatically. For FSL, it can be added manually if needed.
#
# Output files (per subject/session):
#   GLM_regr_x_FSL_MrN_epi?.mat
#   GLM_regr_x_FSL_C5MrN_epi?.mat
#   GLM_regr_x_FSL_RMrN_epi?.mat
#
# giovanni.giulietti@gmail.com [Sep 2023]
#

set inputDir = /path/to/data/NORDIC_first

cd ${inputDir}

foreach subjDir (subj-1 subj-2 subj-3 subj-4 subj-5 subj-6 subj-7)

    echo Processing ${subjDir}
    cd ${subjDir}

    # Header for M (motion only): 13 regressors (trend + 12 RP), 533 time points
    touch M.head
    echo "/NumWaves 13"  > M.head
    echo "/NumPoints 533" >> M.head
    echo "/PPheights 1 1 1 1 1 1 1 1 1 1 1 1 1" >> M.head
    echo "/Matrix" >> M.head

    # Header for C5M (aCompCor): 23 regressors (trend + 12 RP + 10 aCompCor)
    touch C5M.head
    echo "/NumWaves 23"  > C5M.head
    echo "/NumPoints 533" >> C5M.head
    echo "/PPheights 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1" >> C5M.head
    echo "/Matrix" >> C5M.head

    # Header for RM (RETROICOR): 27 regressors (trend + 12 RP + 14 RETROICOR)
    touch RM.head
    echo "/NumWaves 27"  > RM.head
    echo "/NumPoints 533" >> RM.head
    echo "/PPheights 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1" >> RM.head
    echo "/Matrix" >> RM.head

    foreach ses (1 2 3)
        cp M.head   GLM_regr_x_FSL_MrN_epi${ses}.mat
        cat GLM_regr_x_SPM_MrN_epi${ses}.txt   >> GLM_regr_x_FSL_MrN_epi${ses}.mat

        cp C5M.head GLM_regr_x_FSL_C5MrN_epi${ses}.mat
        cat GLM_regr_x_SPM_C5MrN_epi${ses}.txt >> GLM_regr_x_FSL_C5MrN_epi${ses}.mat

        cp RM.head  GLM_regr_x_FSL_RMrN_epi${ses}.mat
        cat GLM_regr_x_SPM_RMrN_epi${ses}.txt  >> GLM_regr_x_FSL_RMrN_epi${ses}.mat
    end

    rm M.head C5M.head RM.head
    cd ..

end

echo
echo Done.
echo
