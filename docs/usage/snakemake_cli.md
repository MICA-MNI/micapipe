# Snakemake Command line interface

```{argparse}
:module: snakebids.snakemake_compat
:func: get_argument_parser
:prog: snakemake
```

For [Synb0-DISCO](app_cli.md#diffusion-distortion-correction-with-synb0-disco),
set `parameters.proc_dwi.dwi_synb0` to the SIF path in the SnakeBIDS YAML.
Run the shell CLI directly on the host from the workflow by setting
`container.mode` to `original` and making micapipe and Apptainer or Singularity
available on `PATH`.
