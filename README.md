# Plant Stress Research

A research project on how machine learning models generalize across plants, imaging sessions and experimental conditions in hyperspectral plant stress recognition.

The project started with a simple question: can a model trained on one plant species recognize stress in another?

The experiments led to a broader question: when a model achieves high classification accuracy, is it actually learning plant stress, or is it learning patterns associated with the experimental setup?

## Overview

This project studies the reliability of plant stress classification using public hyperspectral and plant phenotyping datasets.

Instead of focusing only on improving accuracy, it compares different evaluation protocols and investigates what the models are learning.

The analysis includes:

- Plant, session, genotype and species generalization
- Hyperspectral, physiological and molecular measurements
- Pre-treatment negative controls
- Acquisition and calibration dependencies
- Ranking and calibration under distribution shift

**6 datasets analyzed · 89 datasets screened · 133 search queries · 70 passing tests**

## Main findings

| Dataset | Evaluation | Balanced accuracy |
|---|---|---:|
| Potato-NW | Plant-grouped | 0.843 |
| Potato-NW | Unseen session | 0.476 |
| Potato-CV | Plant-grouped | 0.579 |
| Potato-CV | Unseen session | 0.569 |
| Maize | Plant-grouped | 0.859 |
| Maize | Unseen week | 0.810 |
| Maize | Unseen genotype | 0.777 |
| Sugar beet | Plant-grouped, stress window | 0.855 |

The performance loss associated with a new imaging session varies considerably between datasets. The large drop observed in Potato-NW did not replicate in Potato-CV.

![Evaluation across datasets](outputs/figures/consolidation/figC1_protocol_ladder.png)

### Does the model actually learn stress?

In the sugar beet dataset, the future treatment groups could already be distinguished before irrigation was stopped.

| Pre-treatment input | Plant-grouped | Bed-row-grouped |
|---|---:|---:|
| Plant spectra | 0.749 | 0.672 |
| Calibration reference only | 0.846 | 0.808 |
| Uncorrected values, reference-independent mask | 0.755 | 0.761 |
| Background pixels | 0.639 | 0.627 |
| Canopy size | 0.540 | 0.534 |

Holding out entire bed rows removes shared calibration references between training and test observations. The pre-treatment separation becomes smaller for the main spectral pipeline but does not disappear.

This shows why high plant-independent accuracy alone is not sufficient evidence of biological stress recognition.

The treatment and bed are confounded in this experiment, so the exact source of the separation cannot be identified. The bed-row analysis was added after the shared references were found; it is a post-review sensitivity analysis, not part of the prospective plan.

![Sugar beet pre-treatment negative controls](outputs/figures/readme/sugarbeet_pretreatment.png)

## Datasets

| Dataset | Measurements | Research focus |
|---|---|---|
| Sowthistle and mallow | Hyperspectral | Temporal and cross-species transfer |
| Potato-NW | Hyperspectral, physiology | Plant and session generalization |
| Potato-CV | Hyperspectral | Independent experiment replication |
| Lettuce | Hyperspectral, RNA-seq, metabolomics | Multi-omics and biological validity |
| Maize | Hyperspectral, physiology | Temporal and genotype generalization |
| Sugar beet | Hyperspectral | Negative controls and acquisition-aware evaluation |

All datasets come from public research sources. Raw datasets are not redistributed in this repository.

See [dataset information](data/README.md) and [dataset search](docs/extension/DATASET_SEARCH.md) for sources, access instructions and experimental details.

## Evaluation framework

The evaluation is organized around four questions:

| Category | Question |
|---|---|
| Evaluation validity | Does the test boundary match the generalization claim? |
| Biological validity | Does the predicted label represent the biological stress being studied? |
| Representation validity | Do the measured features preserve useful information across conditions? |
| Deployment validity | Does the model remain reliable under realistic deployment conditions? |

![Evaluation framework](outputs/figures/consolidation/figC5_framework.png)

The framework combines established evaluation practices and applies them to longitudinal plant stress classification. It is not presented as a new predictive algorithm.

Full methodology: [Evaluation framework](docs/extension/EVALUATION_FRAMEWORK.md).

## Repository structure

```text
plant-stress/
├── configs/          # experiment configuration
├── data/             # dataset information and setup
├── docs/             # methodology and experiment reports
├── outputs/
│   ├── figures/      # generated research figures
│   └── tables/       # metrics and evaluation results
├── scripts/          # reproducible experiment stages
├── src/
│   └── plant_stress/ # data, features, models and evaluation
├── tests/            # correctness and leakage checks
├── pyproject.toml
└── README.md
```

## Setup

Python 3.12 or newer is required.

```bash
git clone https://github.com/duyguabbasoglu/plant-stress.git
cd plant-stress

python3.12 -m venv .venv
source .venv/bin/activate

python -m pip install -r requirements.txt
python -m pip install -e .
```

Dataset preparation and experiment commands are documented in [Reproducibility](docs/REPRODUCIBILITY.md).

Some experiments require large downloads. Check the dataset instructions before running them.

## Results and documentation

The saved tables and figures can be inspected without training the models again.

| Resource | Description |
|---|---|
| [Results](outputs/tables/) | Saved performance metrics and predictions |
| [Figures](outputs/figures/) | Generated research figures |
| [Methodology](docs/METHODOLOGY.md) | Original experimental design |
| [Extended experiments](docs/extension/) | Physiology, omics and additional validation |
| [Analysis plans](docs/preregistration/) | Internally frozen analysis plans |
| [Reproducibility](docs/REPRODUCIBILITY.md) | Instructions for reproducing the experiments |

## Tests

```bash
python -m pytest -q
```

The full local test suite contains 70 passing tests. Some data-dependent tests may be skipped on a fresh clone before the datasets are prepared.

The tests include checks for split independence, training-only preprocessing, biological grouping and shared acquisition references.

## Research status

The research is ongoing at Bilkent University.

The current contribution is an empirical study and diagnostic evaluation framework for hyperspectral plant stress classifiers.

Negative results and failed replications are retained throughout the repository.

The main limitations are the small number of independent experimental domains, incomplete metadata in some public datasets, and the treatment-bed confounding in the sugar beet experiment.

**Duygu Abbasoğlu**
