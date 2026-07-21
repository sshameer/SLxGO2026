# SLxGO: Synthetic Lethality Prediction Algorithm

SLxGO is a computational framework for predicting **synthetic lethal (SL) gene interactions**. This repository contains the source code, datasets, and analysis pipelines accompanying our manuscript.

🌐 **SLxGO Web Server:** *[https://databases.iisertvm.ac.in/sligo/]*

📄 **Manuscript:** *[Add bioRxiv / journal link here]*

---

## Funding

This work was supported by:

- DBT Wellcome Trust
- Anusandhan National Research Foundation (ANRF)
- Indian Institute of Science Education and Research (IISER) Thiruvananthapuram

---

## Corresponding Authors

- **Dr. Sanu Shameer**
  - https://sites.google.com/view/simbiosys

- **Dr. Kamalakannan Vijayan**
  - https://kamalakannanvijaya.wixsite.com/laboratory-of-parasi

- **Dr. Saptarshi Bej**
  - https://sites.google.com/view/idealabai/home

All authors are affiliated with **Indian Institute of Science Education and Research (IISER) Thiruvananthapuram, India**.

---

## Contact

For questions regarding the repository, web server, or manuscript, please contact:

| Name | Email |
|------|-------|
| Pravin B | pravin2525@iisertvm.ac.in |
| Dr. Kamalakannan Vijayan | kamalakannan.vijayan@iisertvm.ac.in |
| Dr. Sanu Shameer | sshameer@iisertvm.ac.in |
| Dr. Saptarshi Bej | sbej7042@iisertvm.ac.in |

---

## Repository Overview

The **Directional_pipeline** directory contains the primary workflow used in this study, including:

- Benchmarking experiments
- Comparison with SLant
- Cell-line embedding generation
- General synthetic lethality prediction
- Cell-line-specific synthetic lethality prediction

Additional directories correspond to specific components described in the manuscript:

- **BioBERT** – Literature-based feature generation and text mining of GO terms
- **Neural_network** – Neural network model for synthetic network feature generation
- **SHAP_reports** – Model explainability and feature interpretation analyses

Unless otherwise specified, each directory contains the scripts and resources required to reproduce the corresponding analyses presented in the manuscript.

---

## Data Availability

Most datasets required to reproduce the analyses are included in this repository.

Additional datasets that exceed GitHub's file size limitations are available through **Zenodo**.

**Zenodo:** *[Add Zenodo link]*

---

## Software Requirements

Unless otherwise specified within individual scripts, the following software versions were used:

| Package | Version |
|---------|---------|
| Python | 3.11 |
| NumPy | 1.26.2 |
| SciPy | 1.11.4 |
| pandas | 2.1.1 |
| scikit-learn | 1.3.0 |
| joblib | 1.2.0 |
| PyTorch | 2.5.1 |

---

## Reproducibility

To reproduce the analyses:

1. Clone this repository.
2. Install the required dependencies listed above.
3. Download any additional datasets from Zenodo (if applicable).
4. Follow the instructions provided within the relevant project directories.
