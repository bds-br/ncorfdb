
<p align="center">
  <img src="https://ncorfdb.zaphod-dev.rfi.ac.uk/assets/images/logos/logo%20ncORFdb.png"
       alt="ncORFdb Logo"
       width="50%">
</p>

# ncORFdb: A Central Database and Benchmarking Framework for Human Non-canonical ORFs

<p align="center">
  <img src="ncorfdb_graphical_abstract.jpeg"
       alt="ncORFdb Graphical Abstract"
       width="100%">
</p>

<p align="center">
  <strong>Centralizing, harmonizing, and benchmarking the human non-canonical ORF landscape.</strong>
</p>

<p align="center">
  <a href="https://ncorfdb.rfi.ac.uk/">
    <img src="https://img.shields.io/badge/Database-ncORFdb-blue?style=for-the-badge" alt="Database">
  </a>
  <img src="https://img.shields.io/badge/Records-2.37M-green?style=for-the-badge" alt="Records">
  <img src="https://img.shields.io/badge/Unique%20ncORFs-1.72M-orange?style=for-the-badge" alt="Unique ncORFs">
  <img src="https://img.shields.io/badge/Data%20Sources-9-purple?style=for-the-badge" alt="Data Sources">
</p>

<p align="center">
  <a href="https://ncorfdb.rfi.ac.uk/"  target="_blank"><strong>🌐 Explore ncORFdb</strong></a>
</p>

---

## Overview

**ncORFdb** is an open-source central database and benchmarking framework for human non-canonical open reading frames (ncORFs).

The discovery of widespread translation beyond canonical protein-coding sequences has revealed an expanded coding potential of the human transcriptome. However, the interpretation of these findings remains challenging due to fragmented annotations, heterogeneous evidence standards, and limited comparability among computational prediction tools.

ncORFdb addresses these challenges by integrating data from multiple public databases and studies into a unified, harmonized, and provenance-preserving resource.

The platform provides a centralized environment to explore, search, filter, visualize, and download human ncORF annotations, while enabling systematic evaluation of computational prediction tools against complementary datasets and experimentally supported evidence.

**Website:** https://ncorfdb.rfi.ac.uk/

## Key Features

- **Centralized data integration:** Integration of human ncORF records from nine public databases and studies.
- **Standardized annotation:** Harmonized metadata covering genomic coordinates, nucleotide and amino acid sequences, ORF biotypes, evidence categories, and tissue or cell context.
- **Preserved data provenance:** Retention of original source-specific identifiers and annotations, ensuring traceability and reproducibility.
- **Evidence-aware classification:** Organization of evidence into computational prediction, ribosome profiling, mass spectrometry-based peptide detection, and literature curation, which was initially fragmented and unstructured in the literature.
- **Interactive exploration:** Search, browse, filter, and visualize ncORF records through the web interface.
- **Standardized data access:** Download ncORF records in standardized formats for downstream analyses.
- **Computational benchmarking:** Systematic evaluation and comparison of state-of-the-art ncORF prediction tools.

## Data Integration and Harmonization

ncORFdb integrates data from nine public sources, applying a standardized curation and harmonization workflow.

Rather than simply merging existing annotations, ncORFdb preserves source-specific information while providing a common metadata structure that enables cross-resource comparisons and evidence interpretation.

The harmonized records include:

- Nucleotide and amino acid sequences.
- ORF biotype and transcript context.
- Evidence category and supporting information.
- Tissue and cell context, when available.
- Original database identifiers and source annotations.

## Benchmarking Framework

ncORFdb incorporates a benchmarking framework to assess the performance and generalizability of seven state-of-the-art computational ncORF prediction tools.

Two complementary experiments were established:

**Experiment I — Cross-tool evaluation**

Comparative assessment of prediction tools using their original published test datasets, examining predictive performance, positive and negative classifications, and consistency across different datasets and evaluation pipelines.

**Experiment II — Experimental evidence-based evaluation**

Assessment of the ability of prediction tools to recover experimentally supported ncORFs curated in the community-driven TransCODE human catalog.

Together, these experiments provide complementary perspectives on predictive performance, generalizability, and the limitations of current ncORF prediction approaches.

## Script from this GitHub

This repository contains the scripts used to generate datasets, run experiments, process results, and create figures.

### Experiment configuration files

The `experiment*.json` files are the experiment configuration files:

- `experiment_metadata_v1.json`: Configures the experiment responsible for creating and analyzing ncORFdb metadata.
- `experiment_chothani_v1.json`: Configures Experiment II, which evaluates the tools using experimental evidence from the TransCODE/Chothani catalog.
- `experiment_combined_tools_v1.json`: Configures Experiment I, which evaluates and compares tools using the published dataset of each tool.

Each JSON file specifies the datasets used, the tools executed, and the processing and graph-generation scripts associated with the experiment.

### Script structure

- `1.run_experiment.py`: Starts an experiment from a JSON configuration file.
- `2.run_process_experiment.py`: Processes the results generated by the tools.
- `3.run_create_negative.py`: Creates the negative datasets that were not used in the evaluation but served as tests.
- `4.plots_chothanni.py`, `5.plots_metadata.py`, `6.plots_upset_metadata.py`, `6.plots_upset_metadata_complete.py`, `7.plots_cross_tools.py`, `8.upset_metadata.py`, and `9.metadata_figure.py`: Generate the experiment graphs and figures.
- `datasets/`: Contains the scripts and data associated with the datasets used in the experiments. The original files used by each study must be copied into the corresponding dataset folder, following the structure of `Kore(2025)/dataset/`. For example, the original files used by the Kore (2025) study must be placed in `datasets/Kore(2025)/dataset/`. The required data can also be downloaded from https://doi.org/10.5281/zenodo.25463439.
- `tools/`: Contains the installation and execution scripts for the ncORF prediction tools.
- `util/`: Contains auxiliary functions for processing, converting, and filtering results.
- `result/`: Stores the results, processed files, and graphs produced by each experiment.
- `requirements.txt`: Lists the Python dependencies required by the project's general scripts.

### Installation and preparation

Install the project's general requirements from the repository's main directory:

```bash
pip install -r requirements.txt
```

Inside the `tools` folder, each tool must be installed in a subdirectory with the same name as the tool. For example, the `MiPepId` tool should be located at `tools/MiPepId/MiPepId/`. Some tools include a Python installer script that automatically downloads and extracts the required files.

For each tool, also create a Conda environment with the same name as the tool and install all of the tool's specific requirements:

```bash
conda create --name MiPepId python=3.11
conda activate MiPepId
# Install the tool-specific dependencies here
```

Repeat this procedure for every tool used in the experiment, replacing `MiPepId` with the corresponding tool name.

### Running an experiment

To run ncORFdb with a configuration file, use:

```bash
python 1.run_experiment.py -i experiment_metadata_v1.json
```

To run the experiment in the background and save the logs in an output file:

```bash
nohup python 1.run_experiment.py -i experiment_metadata_v1.json > output.log 2>&1 &
```

The JSON filename can be changed to run another experiment, for example `experiment_chothani_v1.json` or `experiment_combined_tools_v1.json`.

The results of each experiment are stored in a separate subfolder inside `result/`, using the name specified in the `experiment_name` field of the configuration file.

## Access and Data Availability

The ncORFdb platform is freely accessible:

**https://ncorfdb.rfi.ac.uk/**

Users can explore the database, search and filter records, visualize annotations, and download available datasets.

This GitHub repository provides the associated resources, documentation, and materials for reproducible research.

Also, all data are redundantly available in ZENODO: https://doi.org/10.5281/zenodo.25463439


## Contact & Submit

We welcome enquiries, feedback, collaborations, and contributions from the research community. Whether you would like to submit new data to the resource, suggest updates, report an issue, or discuss potential collaborations, please use the contact information provided below.

**Biological Data Science Lab**

Alexandre R. Paschoal
Group Leader / Associate Professor

paschoal@utfpr.edu.br

Rosalind Franklin Institute, Harwell Science and Innovation Campus, Didcot, OX11 0QS, UK.

Department of Computer Science (DACOM), Federal Technological University of Paraná (UTFPR), Campus Cornélio Procópio, 86300-013, Paraná, Brazil.



## Citation

If you use ncORFdb in your research, please cite the associated publication:

*ncORFdb: A central database and benchmarking framework for human non-canonical ORFs.* - Manuscript in preparation.

[Add publication DOI and citation details here.]

## Keywords

ncORFs · non-canonical ORFs · small ORFs · microproteins · dark proteome · translons · non-coding RNAs · proteogenomics · bioinformatics · computational benchmarking

---

<p align="center">
  <strong>ncORFdb</strong><br>
  Bringing structure, evidence, and reproducibility to human ncORF research.
</p>
