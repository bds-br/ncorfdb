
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

This repository contains the complete Python pipeline used to create the ncORFdb metadata, run the computational ncORF prediction experiments, process benchmark results, and generate the tables and figures associated with the ncORFdb publication.

The scripts integrate data from nine public sources, harmonize source-specific annotations into a common structure, preserve provenance, and produce the inputs and outputs used in the publication's analyses.

**Website:** https://ncorfdb.rfi.ac.uk/

The ncORFdb web platform is maintained in a separate GitHub repository. This repository focuses on the reproducible data-processing and benchmarking pipeline, including metadata creation, experiment execution, result processing, and figure generation.

The main processing workflow is:

1. Copy or download the original source files into `datasets/`.
2. Generate the harmonized ncORFdb metadata.
3. Run the prediction tools configured in an experiment JSON file.
4. Process the tool results and calculate benchmark metrics.
5. Generate the tables, graphs, and figures stored in `result/`.

## Key Features

- **Source dataset processing:** Scripts convert each source dataset into a harmonized metadata structure.
- **Metadata generation:** Python workflows create the metadata, sequences, annotations, and supporting fields used by downstream analyses.
- **Preserved data provenance:** Source-specific identifiers and annotations are retained so that generated records remain traceable.
- **Evidence-aware metadata:** The scripts organize evidence into standardized categories, including computational predictions, Ribo-seq, mass spectrometry, HLA immunopeptidomics, literature curation, and database annotation.
- **Metadata exports:** Processing workflows generate files used for tables and visualizations and for publication of the complete database data.
- **Computational benchmarking:** Experiment scripts evaluate and compare ncORF prediction tools.
- **Figure generation:** Dedicated plotting scripts generate the graphs and figures included in the publication.

## Data Integration and Harmonization

ncORFdb integrates data from nine public sources, applying a standardized curation and harmonization workflow.

Rather than simply merging existing annotations, the processing scripts preserve source-specific information and create a common metadata structure that enables cross-resource comparisons and evidence interpretation.

The harmonized records include:

- Nucleotide and amino acid sequences.
- ORF biotype and transcript context.
- Evidence category and supporting information.
- Tissue and cell context, when available.
- Original database identifiers and source annotations.

## Benchmarking and Figure Generation

ncORFdb incorporates a benchmarking framework to assess the performance and generalizability of seven state-of-the-art computational ncORF prediction tools.

Two complementary experiments were established:

**Experiment I — Cross-tool evaluation**

Comparative assessment of prediction tools using their original published test datasets, examining predictive performance, positive and negative classifications, and consistency across different datasets and evaluation pipelines.

**Experiment II — Experimental evidence-based evaluation**

Assessment of the ability of prediction tools to recover experimentally supported ncORFs curated in the community-driven TransCODE human catalog.

Together, these experiments provide complementary perspectives on predictive performance, generalizability, and the limitations of current ncORF prediction approaches.

## Repository Structure and Scripts

This repository contains the scripts used to generate datasets, run experiments, process results, and create figures.

### Experiment configuration files

The `experiment*.json` files are the experiment configuration files:

- `experiment_metadata_v1.json`: Configures the experiment responsible for creating and analyzing ncORFdb metadata.
- `experiment_chothani_v1.json`: Configures Experiment II, which evaluates the tools using experimental evidence from the TransCODE/Chothani catalog.
- `experiment_combined_tools_v1.json`: Configures Experiment I, which evaluates and compares tools using the published dataset of each tool.

Each JSON file specifies the datasets used, the tools executed, and the processing and graph-generation scripts associated with the experiment.

The main configuration fields are:

- `experiment_name`: Defines the experiment name and the corresponding subfolder in `result/`.
- `datasets`: Lists the source datasets to be processed.
- `tools`: Lists the prediction tools and commands to execute.
- `create_negative_dataset`: Defines whether negative datasets should be created for the experiment.
- `execs`: Defines additional processing and plotting steps after the prediction tools run.

### Script structure

- `1.run_experiment.py`: Starts an experiment from a JSON configuration file.
- `2.run_process_experiment.py`: Processes the results generated by the tools.
- `3.run_create_negative.py`: Creates the negative datasets that were not used in the evaluation but served as tests.
- `4.plots_chothanni.py`, `5.plots_metadata.py`, `6.plots_upset_metadata.py`, `6.plots_upset_metadata_complete.py`, `7.plots_cross_tools.py`, `8.upset_metadata.py`, and `9.metadata_figure.py`: Generate the experiment graphs and figures.
- `datasets/`: Contains the scripts and data associated with the datasets used in the experiments. The original files used by each study must be copied into the corresponding dataset folder, following the structure of `Kore(2025)/dataset/`. For example, the original files used by the Kore (2025) study must be placed in `datasets/Kore(2025)/dataset/`. The required data can also be downloaded from https://doi.org/10.5281/zenodo.25463439.
- `tools/`: Contains the installation and execution scripts for the ncORF prediction tools.
- `util/`: Contains auxiliary functions for processing, converting, and filtering results.
- `result/`: Stores tables, processed result files, benchmark metrics, and graphs produced by each experiment.
- `requirements.txt`: Lists the Python dependencies required by the project's general scripts.

### Installation and preparation

The general pipeline requires Python and Conda. Individual prediction tools may require additional Python versions or scientific dependencies, as specified by their installer or documentation.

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

Running the complete pipeline may require external source files, downloaded tool implementations, and separate Conda environments. The original datasets and generated publication data are also available from Zenodo: https://doi.org/10.5281/zenodo.25463439

## Access and Data Availability

The published ncORFdb web platform is available separately at:

**https://ncorfdb.rfi.ac.uk/**

That website and its source code are maintained in a separate GitHub repository. This repository provides the Python scripts used to generate and analyze the underlying metadata and benchmark results.

This GitHub repository provides the associated resources, documentation, and materials for reproducible research.

All datasets are also archived on Zenodo: https://doi.org/10.5281/zenodo.25463439


## Contact & Submit

We welcome inquiries, feedback, collaborations, and contributions from the research community. Whether you would like to submit new data to the resource, suggest updates, report an issue, or discuss potential collaborations, please use the contact information provided below.

**Biological Data Science Lab**

Alexandre R. Paschoal
Group Leader / Associate Professor

paschoal@utfpr.edu.br

Rosalind Franklin Institute, Harwell Science and Innovation Campus, Didcot, OX11 0QS, UK.

Department of Computer Science (DACOM), Federal Technological University of Paraná (UTFPR), Campus Cornélio Procópio, 86300-013, Paraná, Brazil.



## Citation

If you use ncORFdb in your research, please cite the associated publication:

*ncORFdb: A central database and benchmarking framework for human non-canonical ORFs.* - Manuscript in preparation.

## Keywords

ncORFs · non-canonical ORFs · small ORFs · microproteins · dark proteome · translons · non-coding RNAs · proteogenomics · bioinformatics · computational benchmarking

---

<p align="center">
  <strong>ncORFdb</strong><br>
  Bringing structure, evidence, and reproducibility to human ncORF research.
</p>
