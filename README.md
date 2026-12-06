# Cage Environmental Data Analysis

## Overview

This repository contains R scripts for the statistical analysis of environmental parameters and their relationships with biological diversity in cage culture systems. The workflow integrates exploratory data analysis, correlation analysis, Generalized Additive Modelling (GAM), Principal Component Analysis (PCA), and hierarchical and non-hierarchical cluster analysis.

The analyses are designed to examine environmental variability and identify the major environmental factors associated with changes in biological diversity across cage culture and reference sites, including comparisons across different culture periods.

## Objectives

- Examine correlations among environmental and water-quality variables.
- Assess the relationships between environmental parameters and species diversity using GAM.
- Identify major environmental gradients influencing the study system through PCA.
- Evaluate similarities and differences between cage culture and reference sites.
- Classify sampling observations and environmental conditions using cluster analysis.

## Analytical Workflow

### 1. Data Preparation and Exploratory Analysis

The dataset is imported into R and examined using descriptive statistics, data structure assessment and boxplots.

### 2. Correlation Analysis

Correlation analysis is performed to assess relationships among environmental variables. Correlation matrices and pairwise plots are generated to visualise the strength and direction of relationships.

### 3. Generalized Additive Models (GAM)

GAMs are fitted using the `mgcv` package to investigate potentially nonlinear relationships between environmental parameters and species diversity indices.

The workflow includes:
- Individual GAM models for environmental variables.
- Multiple GAM models incorporating combinations of environmental predictors.
- Model comparison using Akaike Information Criterion (AIC) and Bayesian Information Criterion (BIC).
- Diagnostic evaluation of the selected model.
- Partial effect and three-dimensional response visualisation.

### 4. Principal Component Analysis (PCA)

PCA is conducted using the `FactoMineR` and `factoextra` packages to identify the major environmental gradients and assess variation among sampling observations.

Separate PCA analyses are performed for:
- All sampling observations.
- Before culture.
- During culture.
- After culture.

The outputs include scree plots, variable contribution plots, PCA variable plots and biplots. These analyses help visualise environmental patterns and differences between cage culture and reference sites.

### 5. Cluster Analysis

Cluster analysis is used to evaluate similarities among sampling observations based on environmental characteristics.

The methods include:
- Hierarchical clustering using single, complete and average linkage.
- Bray-Curtis dissimilarity-based clustering.
- K-means clustering.
- Optimal cluster number assessment using the Elbow method, Silhouette method, Gap statistic and NbClust.
- Dendrograms, circular dendrograms, cluster stability visualisation and heatmaps.

## Environmental Variables

The script includes the following environmental parameters:

| Category | Variables |
|---|---|
| Physical and chemical | Temperature, Salinity, pH, Dissolved Oxygen (DO) |
| Productivity | Gross Primary Productivity (GPP), Net Primary Productivity (NPP) |
| Water quality | Total Suspended Solids (TSS), Ammonia, Phosphate, Nitrate |
| Biological | Chlorophyll, Shannon Diversity Index (SDI), Shannon Diversity |

## Sampling Design

The analysis considers two sampling categories:

- **Cage:** Sampling observations from cage culture sites.
- **Reference:** Sampling observations from reference sites.

Comparisons are also made across three culture periods: before culture, during culture and after culture.

## R Packages Required

The following R packages are used in the analysis:

```r
install.packages(c(
  "mgcv",
  "dplyr",
  "ggplot2",
  "GGally",
  "ggcorrplot",
  "factoextra",
  "FactoMineR",
  "cowplot",
  "dendextend",
  "vegan",
  "cluster",
  "NbClust",
  "circlize",
  "gplots",
  "colorspace",
  "clustree"
))
```

## Input Data

The primary input dataset is:

`cage_envi_data.csv`

Place the CSV file in the working directory before running the analysis. Ensure that the dataset contains the environmental variables, diversity indices, sampling site information and culture-period information required by the script.

## How to Run

1. Install R and RStudio.
2. Clone or download this repository.
3. Place `cage_envi_data.csv` in the project working directory.
4. Install the required R packages.
5. Open the R script in RStudio.
6. Update the file path or working directory as required.
7. Execute the script section by section to perform the analyses and generate graphical outputs.

## Outputs

The script generates analytical summaries and graphical outputs, including:

- Environmental correlation matrices and pairwise plots.
- GAM response and diagnostic plots.
- PCA scree plots, variable contribution plots and biplots.
- Hierarchical clustering dendrograms.
- Circular dendrograms and heatmaps.
- Cluster evaluation plots using different statistical approaches.

## Software

- **R:** Statistical computing and graphics.
- **RStudio:** Integrated development environment.
- **Statistical methods:** GAM, PCA, correlation analysis and cluster analysis.

## Author

**Dr. Abdul Azeez P.**  
Scientist  
ICAR-Central Marine Fisheries Research Institute (ICAR-CMFRI)  
Field Laboratory, Kavaratti, Lakshadweep, India

## Citation

If you use this code or adapt the analytical workflow in your research, please acknowledge the repository and cite the relevant research publication, where applicable.

## License

Please contact the repository author for permission to reuse or redistribute the code.
