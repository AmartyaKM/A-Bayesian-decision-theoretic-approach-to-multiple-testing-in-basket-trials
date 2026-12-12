# R Code and Data

This repository contains the R code and data accompanying the paper:

**[A Bayesian Decision-Theoretic Approach to Multiple Testing in Basket Trials](https://academic.oup.com/biometrics/article/82/2/ujag093/8691902?login=false)**

by Amartya Kumar Maulik and Tianjian Zhou, published in *Biometrics*.

### Files

- **`vemurafenib_imatinib.R`**: R code to reproduce the vemurafenib and imatinib case studies presented in the paper.
- **`dietary.R`**: R code to reproduce the dietary intervention case study.
- **`simulation.R`**: R code to reproduce the five-basket simulation study with realized sample sizes. For illustration and faster execution, the script runs only Scenario 5 with 20 simulation replicates by default. The scenario and number of replicates can be modified as desired.
- **`exercise_diet_pulse.rds`**: Data used in the dietary intervention case study, obtained from the [RandBasketTrials GitHub repository](https://github.com/oondijo/RandBasketTrials).

### Running the Code

To reproduce the analyses, clone or download this repository and open the corresponding R script in RStudio. Execute the code sequentially, line by line, to reproduce the case studies and simulation results.



