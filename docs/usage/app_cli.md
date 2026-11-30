# Command line interface

```{argparse}
:ref: micapipe.run.get_parser
:prog: micapipe
```

## Diffusion distortion correction with Synb0-DISCO

Use `-dwi_synb0 <image.sif>` with the micapipe shell CLI to opt into
[Synb0-DISCO](https://github.com/MASILab/Synb0-DISCO) when no reverse
phase-encoding images are selected. A measured reverse phase-encoding input
takes precedence. Without either input, `-proc_dwi` runs eddy without
susceptibility distortion correction.

Run micapipe in a Linux environment with its imaging tools and Apptainer or
Singularity on `PATH`. Pull the Synb0-DISCO v3.1 image separately and supply
the usual FreeSurfer license. The micapipe images do not bundle the Synb0-DISCO
image or the runtime needed to launch it.

```bash
apptainer pull synb0-disco-v3.1.sif docker://leonyichencai/synb0-disco:v3.1

micapipe -sub SUB -ses SES -bids BIDS -out OUT -fs_licence /path/to/license.txt \
    -proc_dwi -dwi_main /path/to/main_dwi.nii.gz -dwi_synb0 ./synb0-disco-v3.1.sif
```

Complete structural processing including `-post_structural` first. Synb0-DISCO
uses the nativepro T1w and the first acquired b=0 volume. The main DWI needs
valid BIDS `PhaseEncodingDirection` and `TotalReadoutTime` metadata with one
direction and a common positive readout time across all volumes. The synthetic
b0 is used only for TOPUP with a readout time of zero. Eddy processes the
acquired DWI volumes and the DWI preprocessing JSON records the correction
method as `Synb0-DISCO`.

To disable reverse phase-encoding discovery explicitly, add `-dwi_rpe FALSE`.
To keep the synthesis intermediates for inspection, add `-nocleanup`.
