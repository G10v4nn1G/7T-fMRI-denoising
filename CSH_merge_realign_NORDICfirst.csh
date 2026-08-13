#! /bin/csh -f
#
# This script takes the three thermally denoised fMRI sessions (N_epi1, N_epi2, N_epi3)
# produced by NORDIC_to_ORIGepi.m for each subject, trims each session to 533 volumes
# (matching the length of the physiological recordings), corrects the TR in the NIfTI header,
# merges the three sessions into a single 4D volume (1599 volumes), and realigns all volumes
# to the 265th volume of the first session using FSL mcflirt with spline interpolation.
#
# The 265th volume is chosen as the realignment reference because it is the mid-point of
# the first session (533 volumes) and was visually verified to be artifact-free across subjects.
#
# After realignment the merged volume is split back into three session files (rN_epi1,
# rN_epi2, rN_epi3) and three motion parameter text files are saved (one per session),
# which are later used as regressors in the GLM denoising step.
#
# NOTE: For two subjects (subj-6 and subj-7) mcflirt produced poor realignment when applied
# to NORDIC-denoised data. For those subjects the realignment parameters were computed on the
# original (non-denoised) fMRI data and applied to the NORDIC data using FSL applyxfm4D
# (see log_analisi.txt for details).
#
# Required tools: FSL (fslroi, fslmerge, fslmaths, mcflirt), AFNI (3drefit)
#
# Output per subject (in subject directory):
#   N_epi1.nii.gz, N_epi2.nii.gz, N_epi3.nii.gz    -- trimmed NORDIC fMRI (533 vols each)
#   rN_epi1.nii.gz, rN_epi2.nii.gz, rN_epi3.nii.gz  -- realigned NORDIC fMRI (533 vols each)
#   param_riall_N_epi1.txt, ..._epi2.txt, ..._epi3.txt -- motion parameters (6 DOF, 533 rows)
#   rN_epi_spline.par, rN_epi_spline.mat/              -- full mcflirt output
#
# giovanni.giulietti@gmail.com [Jun 2023, updated Jul 2023]
#

# Root directory containing one subdirectory per subject
set dataDir = /path/to/data/NORDIC_first

cd ${dataDir}

foreach direct (subj-*)

    echo
    echo -------------------------
    echo Processing ${direct}
    echo -------------------------
    echo

    cd $direct

    # Trim each session to 533 volumes and fix TR in NIfTI header
    foreach epi (int_N_epi*.ni*)
        set nameepi = `echo $epi | cut -d '.' -f 1`
        fslroi $nameepi ${nameepi}_533 0 533
        echo Fixing TR to 0.994 s ............................
        3drefit -TR 0.994 ${nameepi}_533.ni*
        rm $epi
    end

    fslmerge -t N_epi int_N_epi1_533 int_N_epi2_533 int_N_epi3_533

    mv int_N_epi1_533 N_epi1
    mv int_N_epi2_533 N_epi2
    mv int_N_epi3_533 N_epi3

    # Realign all 1599 volumes to the 265th volume of session 1 (index 264, zero-based)
    # -spline_final: spline interpolation (may produce a few negative voxels, thresholded below)
    # -mats: save individual affine transformation matrices (needed for applyxfm4D fallback)
    mcflirt -in N_epi -stats -mats -plots -report -spline_final -refvol 264 -o rN_epi_spline

    rm N_epi.ni*
    rm rN_epi_spline.ni*

    # Threshold negative voxels introduced by spline interpolation
    fslmaths rN_epi_spline -thr 0 rN_epi

    # Split realigned volume back into three sessions
    echo Splitting rN_epi into rN_epi1, rN_epi2, rN_epi3 ............................
    fslroi rN_epi rN_epi1 0 533
    fslroi rN_epi rN_epi2 533 533
    fslroi rN_epi rN_epi3 1066 533

    rm rN_epi.ni*

    # Extract per-session motion parameters from the merged .par file
    more rN_epi_spline.par | head -533 > param_riall_N_epi1.txt
    more rN_epi_spline.par | head -1066 | tail -533 > param_riall_N_epi2.txt
    more rN_epi_spline.par | tail -533 > param_riall_N_epi3.txt

    cd ${dataDir}

end

echo
echo Done.
echo
