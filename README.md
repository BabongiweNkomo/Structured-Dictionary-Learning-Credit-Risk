
# Structured Dictionary Learning for Credit Risk Modelling

**Actuarial Science Honours Research | North-West University | 2026**

**Author:** Babongiwe Nkomo

## Research Overview

This research investigates the application of structured dictionary learning to credit rating migration matrices, implementing the methodology proposed by Allouche et al. (2024).

The study explores an alternative to conventional credit migration modelling through constrained numerical optimisation and autoregressive regularisation.

## Research Objectives

- Implement Algorithms 1 and 2 proposed by Allouche et al. (2024).
- Evaluate structured dictionary learning for credit rating migration matrices.
- Compare reconstruction accuracy against a Gaussian copula benchmark.
- Investigate numerical stability and optimisation performance.

## Methodology

- Structured dictionary learning
- Constrained numerical optimisation
- Autoregressive regularisation
- Gaussian copula modelling
- Hyperparameter sensitivity analysis
- Numerical verification against a Python implementation

## Key Findings

The research considered 192 credit rating migration matrices covering 2004–2019.

| Model | Training RMSE |
|---|---:|
| Structured dictionary learning | 0.0254 |
| Gaussian copula | 0.0527 |

The structured dictionary learning model achieved approximately 51.8% lower training reconstruction RMSE relative to the Gaussian copula benchmark.

This comparison measures reconstruction accuracy and does not establish superior out-of-sample forecasting performance.

## Repository Contents

| File | Description |
|---|---|
| Algorithm1.sas | Algorithm 1 implementation |
| Algorithm2.sas | Algorithm 2 implementation |
| GaussianCopula.sas | Benchmark model implementation |
| Research_Report.docx | Honours research report |
| SAS_output_Merged.pdf | Computational results and diagnostics |

## Technologies

- SAS
- SAS/IML
- Python (numerical verification)

## Research Limitations

- Nine of the 63 planned hyperparameter configurations were completed.
- Numerical optimisation and convergence limitations are discussed in the research report.
- Reproduction requires the appropriate dataset, SAS/IML environment and local directory configuration.

## Academic Integrity

This repository preserves the academic methodology, computational logic and findings of the original 2026 Honours submission.

Personal identifiers have been redacted for privacy.

The underlying methodology is attributed to Allouche et al. (2024).

## Author

Babongiwe Nkomo

Actuarial Science Honours Graduate  
North-West University

[LinkedIn](https://www.linkedin.com/in/babongiwe-nkomo-9ab1b428b/)
