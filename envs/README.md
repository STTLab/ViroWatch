# Environment Definitions

This directory contains Conda/Micromamba environment specifications used by the pipeline. Each YAML file defines a dedicated software environment for a specific workflow stage, helping isolate dependencies and improve reproducibility.

| File              | Purpose                                                 |
| ----------------- | ------------------------------------------------------- |
| `assemblers.yaml` | Assembly and consensus-generation tools                 |
| `blast.yaml`      | Sequence similarity search and BLAST utilities          |
| `fragment_join.yaml` | Contig pick, MetaFlye fallback and F1/F2 join (python, pysam, biopython, minimap2, samtools, seqkit) |
| `kraken2.yaml`    | Optional taxonomic read QC (`--kraken2_db`)             |
| `medaka.yaml`     | Medaka-based polishing and consensus calling            |
| `qc_tools.yaml`   | Quality-control and reporting tools                     |
| `report.yaml`     | Run report (Python + BLAST)                             |
| `sierrapy.yaml`   | SierraPy and related HIV drug-resistance analysis tools |
| `variants.yaml`   | Variant annotation tools (bcftools, SnpEff, htslib)     |

These environments may be created manually with Micromamba/Conda or automatically by the workflow engine during pipeline execution.

```shell
micromamba env create --file assemblers.yaml
micromamba env create --file blast.yaml
...
```
