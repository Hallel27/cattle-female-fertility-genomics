# Integrative Systems-Genomic Assessment of Seven Preselected Candidate Genes for Female Fertility Traits in Dairy Cattle

This repository contains computational scripts and supporting documentation for the integrative systems-genomic assessment of seven preselected candidate genes associated with female fertility traits in dairy cattle.

## Research scope

The study investigated three female fertility traits:

- Age at first calving (AFC)
- Calving interval (CI)
- Days open (DO)

Seven candidate genes were assessed:

- GDF9
- BMP15
- FSHR
- LHCGR
- AMH
- ESR1
- IGF1

The computational workflow covered five evidence domains:

1. Direct fertility genetic evidence
2. Functional variant evidence
3. Functional and pathway evidence
4. Gene expression evidence
5. Protein interaction network evidence

Evidence was characterised and integrated across domains. The study did not calculate a composite prioritisation score or impose a predetermined final ranking of the candidate genes.

## Repository contents

- `scripts/` — Python and R scripts used for data processing, genomic characterisation, functional annotation, expression analysis, network analysis, quality control and evidence integration.
- `documentation/` — supporting information on the study's data sources.
- `requirements.txt` — Python package dependencies.
- `R_requirements.txt` — R package dependencies.
- `LICENSE` — repository licence.

## Reference resources and computational environment

The study used the ARS-UCD2.0 cattle reference assembly, Ensembl Release 116 and Variant Effect Predictor (VEP) version 116.

The computational environment and software versions documented in the dissertation include:

- Python 3.8.10
- pandas 2.0.3
- R 3.6.3
- edgeR 3.28.1
- limma 3.42.2
- igraph 1.2.11
- STRING version 12.0

These are the versions reported for the study and should not be interpreted as a guarantee that every script will run without environment-specific configuration.

## Running the workflows

The analysis scripts are provided in the `scripts/` directory.

Before running an individual script:

1. Inspect the script to identify its required input files and dependencies.
2. Obtain the relevant public datasets and supplementary files from their original sources.
3. Configure the input and output paths required by the script.
4. Install the relevant software packages.
5. Follow the dependencies between workflow steps where intermediate files are required.

Some workflows depend on previously generated files, external databases or additional software. The scripts should therefore be considered in the context of their associated workflow requirements.

## Data availability

This repository provides computational scripts and supporting documentation. It does not contain all original public datasets, supplementary files or intermediate analysis outputs.

The principal data resources are described in [documentation/data_sources.md](documentation/data_sources.md). Original datasets should be obtained from their respective repositories and publications, subject to their access and citation requirements.

## Reproducibility

The repository is intended to support transparency, inspection and reuse of the computational workflows. Reproduction of individual analyses may require the original input datasets, appropriate software versions, configured file paths and intermediate workflow outputs.

## Citation

A permanent archival DOI will be added following the Zenodo release. Please cite the repository using its DOI when available.

## Licence

See the `LICENSE` file for the applicable terms of use.
