# Prepare a TOPUP pair using Synb0-DISCO's smoothed acquired b0 and synthetic b0.
prepare_synb0_pair() (
    set -o pipefail
    local dwi=$1 t1=$2 image=$3 work=$4 threads=$5 b0_threshold=$6
    local inputs="$work/inputs" outputs="$work/outputs" runtime b0_index

    if [[ ! -r "$image" || ! -f "$image" ]]; then
        Error "Cannot read the Synb0-DISCO image specified with -dwi_synb0: $image"
        return 1
    fi
    if [[ ! -r "$t1" || ! -r "$FS_LICENSE" ]]; then
        Error "Synb0-DISCO requires the nativepro T1w image and a readable FreeSurfer license (-fs_licence)"
        return 1
    fi
    if command -v apptainer >/dev/null; then
        runtime=apptainer
    elif command -v singularity >/dev/null; then
        runtime=singularity
    else
        Error "Synb0-DISCO requires Apptainer or Singularity on the PATH used to run micapipe"
        return 1
    fi

    mkdir -p "$inputs" "$outputs" || return 1
    if ! mrinfo "$dwi" -export_pe_table "$work/dwi_pe.txt" ||
       ! awk '
          NF == 0 || /^#/ { next }
          NF != 4 || $1*$1 + $2*$2 + $3*$3 != 1 ||
          $4 !~ /^[0-9.]+([eE][-+]?[0-9]+)?$/ || $4 <= 0 { invalid = 1; exit }
          !seen++ { x = $1; y = $2; z = $3; time = $4 }
          $1 != x || $2 != y || $3 != z || $4 != time { invalid = 1; exit }
          END {
              if (invalid || !seen) exit 1
              print x, y, z, time
              print x, y, z, 0
          }
       ' "$work/dwi_pe.txt" > "$work/synb0_pe.txt"; then
        Error "Synb0-DISCO requires one phase-encoding direction and a common positive TotalReadoutTime across the main DWI volumes"
        return 1
    fi

    # Eddy uses the first acquired b0 as its reference. Synthesize from that
    # same volume so the smoothed TOPUP reference stays aligned with eddy.
    if ! b0_index=$(mrinfo "$dwi" -property dw_scheme |
                    awk -F, -v threshold="$b0_threshold" '
                        NF == 4 && $4 + 0 <= threshold && !found++ { print NR - 1 }
                    ') || [[ -z "$b0_index" ]] ||
       ! mrconvert "$dwi" "$inputs/b0.nii.gz" -coord 3 "$b0_index" -axes 0,1,2; then
        Error "Could not extract the first acquired b0 for Synb0-DISCO"
        return 1
    fi
    cp "$t1" "$inputs/T1.nii.gz" || return 1

    Info "Running Synb0-DISCO synthesis with $runtime"
    if ! "$runtime" run --cleanenv --pwd /OUTPUTS \
         --env "OMP_NUM_THREADS=$threads,ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=$threads" \
         --bind "$inputs:/INPUTS:ro" --bind "$outputs:/OUTPUTS" \
         --bind "$FS_LICENSE:/extra/freesurfer/license.txt:ro" "$image" --notopup ||
       [[ ! -s "$outputs/b0_d_smooth.nii.gz" || ! -s "$outputs/b0_u.nii.gz" ]]; then
        Error "Synb0-DISCO did not produce both TOPUP input images"
        return 1
    fi

    # Use MRtrix image axes here. dwifslpreproc converts the table to FSL axes
    # when it writes the TOPUP inputs, preserving the synthetic zero readout.
    mrcat "$outputs/b0_d_smooth.nii.gz" "$outputs/b0_u.nii.gz" -axis 3 - |
        mrconvert - "$work/b0_pair.mif" -import_pe_table "$work/synb0_pe.txt"
)
