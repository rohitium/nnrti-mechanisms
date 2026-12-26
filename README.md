# Molecular Simulation of Doravirine Resistance in HIV-1 Reverse Transcriptase

**Rohit Satija, Kaiming Tao, and Robert W. Shafer**

Division of Infectious Diseases, School of Medicine, Stanford University

Accepted for publication in the *Journal of Chemical Information and Modeling*. [DOI 10.1021/acs.jcim.6c03086](https://doi.org/10.1021/acs.jcim.6c03086)

This repository contains the molecular simulation code and analysis data for a study of doravirine susceptibility in wild-type HIV-1 reverse transcriptase and 18 resistance-associated genotypes. The study compares calculated binding energetics with experimental susceptibility and examines changes in ligand contacts and protein conformation.

## Read the paper and explore the data

| Resource | What you can find |
|---|---|
| [Manuscript](revisions/round2/Manuscript-Clean.docx) and [Supporting Information (PDF)](revisions/round2/Supporting-Information-Clean.pdf) | Methods, results and supplementary figures |
| [Supplementary tables](revisions/round2/) | Seven Excel workbooks with experimental measurements, simulation results and sensitivity analyses |
| [Experimental susceptibility data](data/DRM-susceptibilities.csv.xlsx) | Phenotypic measurements used for comparison with the simulations |
| [Analysis results](results/analysis/) | Numerical outputs grouped by analysis, including binding energies and structural measurements |
| [Figure and table guide](paper/ARTIFACTS.md) | Inputs and commands for individual figures and tables |

![Graphical abstract](paper/sources/TOC-Graphic.png)

## Run the analysis workflow

From the repository root, install the environment and run the figure and table workflow.

```bash
conda env create -f environment.yml
conda activate nnrti-prep
export PYTHONNOUSERSITE=1
python -m pip install --no-deps -e .
./workflows/05_manuscript_artifacts.sh
```

Open `paper/generated/paper/README.md` to compare exported figures and tables with the versions regenerated from the analysis data. The [reproduction guide](REPRODUCE.md) describes workflow coverage, software requirements and how to work with raw trajectories.

The [repository guide](docs/REPOSITORY.md) describes the code, data and output directories. Raw trajectories and large simulation intermediates are stored separately from Git. See the [simulation data guide](docs/methods/md-run-data.md) for file formats and validation.
