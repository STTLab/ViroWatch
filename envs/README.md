# Environment Definitions

This directory contains Conda/Micromamba environment specifications used by the pipeline. Each YAML file defines a dedicated software environment for a specific workflow stage, helping isolate dependencies and improve reproducibility.

| File              | Purpose                                                 |
| ----------------- | ------------------------------------------------------- |
| `assemblers.yaml` | Assembly and consensus-generation tools                 |
| `blast.yaml`      | Sequence similarity search and BLAST utilities          |
| `medaka.yaml`     | Medaka-based polishing and consensus calling            |
| `qc_tools.yaml`   | Quality-control and reporting tools                     |
| `sierrapy.yaml`   | SierraPy and related HIV drug-resistance analysis tools |
| `variants.yaml`   | Variant-calling and variant-processing tools            |

These environments may be created manually with Micromamba/Conda or automatically by the workflow engine during pipeline execution.

```shell
micromamba env create --file assemblers.yaml
micromamba env create --file blast.yaml
...
```
