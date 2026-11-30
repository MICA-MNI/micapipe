#!/usr/bin/env bash
# Run with bash tests/test_dwi_synb0.sh. No imaging tools or container required.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../functions/dwi_synb0.sh"

test_root=$(mktemp -d)
trap 'rm -rf -- "$test_root"' EXIT
test_root=$(cd "$test_root" && pwd -P)
image="$test_root/Synb0 image.sif"
t1="$test_root/T1w.nii.gz"
FS_LICENSE="$test_root/FreeSurfer license.txt"
touch "$image" "$t1" "$FS_LICENSE"

Info() { :; }
Error() { printf '%s\n' "$*" >&2; }
mrinfo() {
    case "$2" in
        -export_pe_table) printf '%s\n' "$pe_table" > "$3" ;;
        -property) printf '%s\n' "$gradients" ;;
        *) return 1 ;;
    esac
}
mrconvert() {
    if [[ "$1" == dwi.mif ]]; then
        [[ "$3 $4 $5 $6" == '-coord 3 1 -axes' && "$7" == '0,1,2' ]] || return 1
    else
        cat >/dev/null
        [[ "$3" == -import_pe_table ]] || return 1
        diff -u <(printf '0 -1 0 0.062\n0 -1 0 0\n') "$4" || return 1
    fi
    printf 'image\n' > "$2"
}
mrcat() {
    [[ -s "$1" && -s "$2" && "$3 $4 $5" == '-axis 3 -' ]]
}
apptainer() {
    local output_dir=
    printf '%s\n' "$@" > "$test_root/container_args"
    while (( $# )); do
        if [[ "$1" == --bind && "$2" == *:/OUTPUTS ]]; then
            output_dir=${2%:/OUTPUTS}
        fi
        shift
    done
    [[ -d "$output_dir" ]] || return 1
    printf 'image\n' > "$output_dir/b0_d_smooth.nii.gz"
    if [[ "$missing_output" == no ]]; then
        printf 'image\n' > "$output_dir/b0_u.nii.gz"
    fi
}

pe_table=$'0 -1 0 0.062\n0 -1 0 0.062\n0 -1 0 0.062'
gradients=$'1,0,0,1000\n0,0,0,61\n0,0,0,0'
missing_output=no
prepare_synb0_pair dwi.mif "$t1" "$image" "$test_root/success" 2 61
test -s "$test_root/success/b0_pair.mif"
grep -Fxq -- --notopup "$test_root/container_args"
grep -Fxq -- "$image" "$test_root/container_args"
grep -Fxq -- "$FS_LICENSE:/extra/freesurfer/license.txt:ro" "$test_root/container_args"

missing_output=yes
if prepare_synb0_pair dwi.mif "$t1" "$image" "$test_root/missing" 2 61; then
    Error 'Synb0-DISCO should fail when the synthetic b0 is missing'
    exit 1
fi
test ! -e "$test_root/missing/b0_pair.mif"
rm -- "$test_root/container_args"

pe_table=$'0 -1 0 0.062\n0 1 0 0.062\n0 -1 0 0.062'
if prepare_synb0_pair dwi.mif "$t1" "$image" "$test_root/mixed" 2 61; then
    Error 'Synb0-DISCO should reject mixed phase-encoding directions'
    exit 1
fi
test ! -e "$test_root/container_args"

printf 'Synb0-DISCO staging checks passed.\n'
