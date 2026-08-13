#! /bin/csh -f
#
# This script computes tSNR and DVARS for a set of 4D fMRI NIfTI volumes
# at successive preprocessing stages, and summarises the results in a CSV file.
#
# For each subject and each fMRI dataset (raw, NORDIC-denoised, realigned,
# GLM-denoised variants), the script computes:
#   - tSNR map (3D, temporal mean / temporal std) using AFNI 3dTstat
#   - mean and std of tSNR within GM, WM, CSF and whole-brain masks
#   - DVARS time series (1D, 533 time points) using AFNI 3dTto1D
#   - mean and std of DVARS within the same four tissue masks
#
# Dataset labels used in this pipeline:
#   epi       : raw fMRI (original, not realigned)
#   N_epi     : thermal-denoised fMRI (NORDIC, before realignment)
#   rN_epi    : N_epi after motion realignment (reference pipeline step)
#   MrN_epi   : rN_epi GLM-denoised with motion regressors (M)
#   RMrN_epi  : rN_epi GLM-denoised with motion + RETROICOR (R+M)
#   C5MrN_epi : rN_epi GLM-denoised with motion + aCompCor 5+5 (C5+M)
#
# Tissue masks (binary, coregistered to the 265th volume of epi1):
#   brainmask_2_epi1_265mo_vol_no_extreme_slice.nii.gz : whole-brain mask
#   GM_2_epi1_265mo_vol_mask.nii.gz                    : grey matter
#   WM_2_epi1_265mo_vol_mask.nii.gz                    : white matter
#   CSF_2_epi1_265mo_vol_mask.nii.gz                   : CSF (manually edited)
#
# All three fMRI sessions (epi1, epi2, epi3) are coregistered to the 265th
# volume of epi1, so the same tissue masks are used for all sessions.
#
# Required tools: FSL (fslstats), AFNI (3dTstat, 3dTto1D, 1d_tool.py)
#
# Output:
#   One tSNR NIfTI map per fMRI dataset per subject
#   One DVARS text file per fMRI dataset per tissue per subject
#   tSNR_DVARS__BRAIN_GM_WM_CSF.csv -- summary table (appended across runs)
#
# giovanni.giulietti@gmail.com [Oct 2023]
#

# =========================================================================
# CONFIGURATION
# =========================================================================

# Directory containing one subdirectory per subject with fMRI data
set dirInput = /path/to/data/fMRI_denoised

# Directory for output files (tSNR maps, DVARS text files, CSV)
set dirOutput = /path/to/results/tSNR_DVARS

# Directory containing tissue masks (same structure as dirInput)
set dirTissueMask = /path/to/data/tissue_masks

# Subject IDs to process (exclude subjects with excessive motion)
set subj_list = 'subj-1 subj-2 subj-3 subj-4 subj-5 subj-6 subj-7'

# Glob pattern for fMRI NIfTI files to process within each subject directory
# Matches: epi?.nii.gz, N_epi?.nii.gz, rN_epi?.nii.gz, GLM_meanPlusRes_*_epi?.nii.gz
set searchString = "*epi?.n*"

# Output CSV filename
set nome_file_csv = 'tSNR_DVARS__BRAIN_GM_WM_CSF.csv'

# =========================================================================
# INITIALISE OUTPUT CSV
# =========================================================================
cd ${dirOutput}

if (! -e ${nome_file_csv}) then
    touch ${nome_file_csv}
    set flag_intestazione_csv = 1
else
    set flag_intestazione_csv = 0
endif

set count = 0

# =========================================================================
# MAIN LOOP OVER SUBJECTS
# =========================================================================
cd ${dirInput}

foreach subjID (${subj_list})

    echo
    echo -----------------------------------------------------------------------
    echo Processing ${subjID}
    echo -----------------------------------------------------------------------
    echo

    if (! -d ${dirOutput}/${subjID}) mkdir ${dirOutput}/${subjID}
    cd ${dirInput}/${subjID}

    # Number of non-zero voxels in each tissue mask
    set BRAINvxl = `fslstats ${dirTissueMask}/${subjID}/brainmask_2_epi1_265mo_vol_no_extreme_slice.nii.gz -V | awk '{print $1}'`
    set CSFvxl   = `fslstats ${dirTissueMask}/${subjID}/CSF_2_epi1_265mo_vol_mask.nii.gz -V | awk '{print $1}'`
    set WMvxl    = `fslstats ${dirTissueMask}/${subjID}/WM_2_epi1_265mo_vol_mask.nii.gz  -V | awk '{print $1}'`
    set GMvxl    = `fslstats ${dirTissueMask}/${subjID}/GM_2_epi1_265mo_vol_mask.nii.gz  -V | awk '{print $1}'`

    # List fMRI files, sorted by filename length then alphabetically
    # so that shorter names (raw epi) come before longer names (denoised)
    set niiFiles = `find . -type f -name "$searchString" -print0 | xargs -0 ls -1 | awk '{print length, $0}' | sort -n -k1,1 -k2 | awk '{$1=""; print $0}'`

    foreach filetemp (${niiFiles})

        set count = `expr $count + 1`
        set file     = `basename $filetemp`
        set filename = `echo $file | cut -d '.' -f 1`

        echo
        echo Processing ${file} ...

        # -----------------------------------------------------------------
        # tSNR
        # -----------------------------------------------------------------
        3dTstat -tsnr -prefix ${dirOutput}/${subjID}/tsnr_${file} ${file}

        set valuesBRAIN_tSNR = `3dmaskave -sigma -mask ${dirTissueMask}/${subjID}/brainmask_2_epi1_265mo_vol_no_extreme_slice.nii.gz ${dirOutput}/${subjID}/tsnr_${file} | tail -1`
        set valuesCSF_tSNR   = `3dmaskave -sigma -mask ${dirTissueMask}/${subjID}/CSF_2_epi1_265mo_vol_mask.nii.gz                  ${dirOutput}/${subjID}/tsnr_${file} | tail -1`
        set valuesWM_tSNR    = `3dmaskave -sigma -mask ${dirTissueMask}/${subjID}/WM_2_epi1_265mo_vol_mask.nii.gz                   ${dirOutput}/${subjID}/tsnr_${file} | tail -1`
        set valuesGM_tSNR    = `3dmaskave -sigma -mask ${dirTissueMask}/${subjID}/GM_2_epi1_265mo_vol_mask.nii.gz                   ${dirOutput}/${subjID}/tsnr_${file} | tail -1`

        set meanBRAIN_tSNR = ${valuesBRAIN_tSNR[1]}
        set meanCSF_tSNR   = ${valuesCSF_tSNR[1]}
        set meanWM_tSNR    = ${valuesWM_tSNR[1]}
        set meanGM_tSNR    = ${valuesGM_tSNR[1]}

        # -----------------------------------------------------------------
        # DVARS
        # -----------------------------------------------------------------
        3dTto1D -input ${file} -mask ${dirTissueMask}/${subjID}/brainmask_2_epi1_265mo_vol_no_extreme_slice.nii.gz -method dvars -prefix ${dirOutput}/${subjID}/${filename}_BRAINdvars.txt
        3dTto1D -input ${file} -mask ${dirTissueMask}/${subjID}/CSF_2_epi1_265mo_vol_mask.nii.gz                  -method dvars -prefix ${dirOutput}/${subjID}/${filename}_CSFdvars.txt
        3dTto1D -input ${file} -mask ${dirTissueMask}/${subjID}/WM_2_epi1_265mo_vol_mask.nii.gz                   -method dvars -prefix ${dirOutput}/${subjID}/${filename}_WMdvars.txt
        3dTto1D -input ${file} -mask ${dirTissueMask}/${subjID}/GM_2_epi1_265mo_vol_mask.nii.gz                   -method dvars -prefix ${dirOutput}/${subjID}/${filename}_GMdvars.txt

        # 1d_tool.py -show_mmms returns: min mean max std (positions 9,12,15,18 in output)
        set valuesBRAIN_DVARS = `1d_tool.py -show_mmms -infile ${dirOutput}/${subjID}/${filename}_BRAINdvars.txt`
        set valuesCSF_DVARS   = `1d_tool.py -show_mmms -infile ${dirOutput}/${subjID}/${filename}_CSFdvars.txt`
        set valuesWM_DVARS    = `1d_tool.py -show_mmms -infile ${dirOutput}/${subjID}/${filename}_WMdvars.txt`
        set valuesGM_DVARS    = `1d_tool.py -show_mmms -infile ${dirOutput}/${subjID}/${filename}_GMdvars.txt`

        set meanBRAIN_DVARS = `echo ${valuesBRAIN_DVARS[12]} | awk '{print substr($0, 1, length($0) - 1)}'`
        set meanCSF_DVARS   = `echo ${valuesCSF_DVARS[12]}   | awk '{print substr($0, 1, length($0) - 1)}'`
        set meanWM_DVARS    = `echo ${valuesWM_DVARS[12]}    | awk '{print substr($0, 1, length($0) - 1)}'`
        set meanGM_DVARS    = `echo ${valuesGM_DVARS[12]}    | awk '{print substr($0, 1, length($0) - 1)}'`

        # -----------------------------------------------------------------
        # WRITE CSV HEADER (first file only, if CSV was newly created)
        # -----------------------------------------------------------------
        if ($count == 1 && ${flag_intestazione_csv} == 1) then
            printf %s "subj,file,#BRAINvxl,#WMvxl,#GMvxl,#CSFvxl,meanBRAIN_tSNR,meanWM_tSNR,meanGM_tSNR,meanCSF_tSNR,meanBRAIN_DVARS,meanWM_DVARS,meanGM_DVARS,meanCSF_DVARS" > ${dirOutput}/${nome_file_csv}
            echo "" >> ${dirOutput}/${nome_file_csv}
        endif

        # -----------------------------------------------------------------
        # APPEND DATA ROW TO CSV
        # -----------------------------------------------------------------
        echo " ${subjID},${filename},${BRAINvxl},${WMvxl},${GMvxl},${CSFvxl},${meanBRAIN_tSNR},${meanWM_tSNR},${meanGM_tSNR},${meanCSF_tSNR},${meanBRAIN_DVARS},${meanWM_DVARS},${meanGM_DVARS},${meanCSF_DVARS}" >> ${dirOutput}/${nome_file_csv}

    end # file

    cd ${dirInput}

end # subjID

echo
echo Done.
echo
