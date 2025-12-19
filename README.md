# Machine Learning–Assisted Quantification of Cellulose III Using Infrared Spectroscopy

This repository provides the data analysis scripts used in the study:

**“Machine Learning–Assisted Quantification of Cellulose III Using Infrared Spectroscopy”**,  
submitted to *Cellulose*.

The study presents a chemometrics and machine-learning framework for the **non-destructive quantification of cellulose III content** based on infrared (IR) spectral data. Multiple regression models were developed and evaluated using consistent validation strategies to ensure robustness, transparency, and reproducibility.

---

## Repository Structure

- **ir_data/**
  - Input IR spectral dataset and reference CrI values.

- **plsr_random_split_80_20_repeated.R**
  - PLSR modeling with repeated 80/20 random splits (50 seeds).
  - Internal 3-fold CV for latent variable optimization.

- **rf_random_split_80_20_repeated.R**
  - Random Forest regression with repeated 80/20 random splits.
  - Test-set-based performance evaluation.

- **rf_feature_importance.R**
  - Feature importance analysis (IncNodePurity) for the selected RF model.

- **rf_sample_level_LOSO.R**
  - Sample-level leave-one-sample-out validation
  - Used to evaluate replicate leakage and model robustness.

- **mlp_random_split_80_20_repeated.R**
  - Multilayer perceptron (ANN) modeling with repeated random splits.
  - Internal 3-fold cross-validation for hyperparameter tuning.

### Description of files

- **ir_data/**
  - Contains the IR spectral dataset used in this study.
  - `Summary.xlsx` includes:
    - Target variable: cellulose III crystallinity index (CrI)
    - Predictor variables: IR spectral intensities

- **plsr_random_split_80_20_repeated.R**
  - Partial Least Squares Regression (PLSR)
  - Repeated random splitting (80% training / 20% test, 50 repetitions)
  - Internal 3-fold cross-validation for latent variable optimization

- **rf_random_split_80_20_repeated.R**
  - Random Forest (RF) regression
  - Repeated random splitting (80% training / 20% test, 50 repetitions)
  - Independent test-set-based performance evaluation

- **rf_feature_importance.R**
  - Feature importance analysis for the best-performing RF model
  - Importance metric: IncNodePurity
  - Used for spectral interpretation only (not for model selection)

- **rf_sample_level_LOSO.R**
  - Sample-level leave-one-sample-out (LOSO) validation
  - All replicates from the same physical sample are excluded simultaneously
  - Used to assess potential replicate leakage and model robustness

- **mlp_random_split_80_20_repeated.R**
  - Multilayer Perceptron (MLP, ANN2)
  - Repeated random splitting (80% training / 20% test, 50 repetitions)
  - Internal 3-fold cross-validation for hyperparameter tuning

---

## Modeling Strategy

### Preprocessing
- L2 vector normalization
- Savitzky–Golay second derivative (polynomial order = 3, window size = 21)
- Identical preprocessing applied across all models

### Models Implemented
- Partial Least Squares Regression (PLSR)
- Random Forest (RF)
- Multilayer Perceptron (MLP / ANN)

### Validation Strategy
- **Primary evaluation**  
  Repeated random splitting (80% training / 20% test, 50 random seeds)

- **Internal model tuning**
  - PLSR: 3-fold cross-validation for latent variable selection
  - MLP: 3-fold cross-validation for hyperparameter optimization

- **Robustness check**
  - Sample-level LOSO validation for the final RF model

### Performance Metrics
- Coefficient of determination (R²)
- Root mean squared error (RMSE)
- Mean relative error (MRE; numerically stabilized)

---

## Notes on Interpretation

- Reported test-set metrics represent **independent prediction performance**.
- Internal cross-validation was used **only for model tuning**, not for performance reporting.
- Feature importance results are provided for interpretative purposes and should not be interpreted as direct physical causation.
- The LOSO analysis serves as a supplementary robustness check and does not replace the main validation strategy.

---

## Associated Manuscript

The scripts in this repository support the results reported in the manuscript submitted to *Cellulose*.  
All analyses were conducted in **R**, and the repository is provided to ensure transparency and reproducibility.

---

## Citation

If you use this code or data, please cite the associated manuscript once published.

---

## Contact

For questions related to the code or methodology, please contact the corresponding author.
- hyjikim@kookmin.ac.kr
- paperlyj@gmail.com
