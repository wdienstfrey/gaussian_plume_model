# gaussian_plume_model
Gaussian Plume Model
 - MATLAB codes that create model smoke stack plumes based off a Gaussian Dispersion Model
 - Analyze optimal location to aim a differential absorption lidar (DIAL) beam for passive greenhouse gas monitoring
 - Retroactively analyze DIAL observations


### NOTES BEFORE RUNNING:
 - several Gaussian Plume model functions are used in Weibull Speed Analysis
 - model is mainly based off of an atmospheric plume model described here: https://www.sciencedirect.com/science/article/pii/B0122274105000363
 - for more information on the scientific study see the attached paper: https://doi.org/10.3390/rs15174283
 - helpful next steps could found by looking at these links:
    - Improved Gaussian Dispersion Model (Inverse Calculations for Source Strength): https://www.sciencedirect.com/science/article/pii/S0950423021002837
    - Atmospheric Modeling Chapters Elsevier: https://www.sciencedirect.com/topics/physics-and-astronomy/net-radiation

  
### TABEL OF CONTENTS:
#### GAUSSIAN PLUME MODEL
  Functions:
   - angle_avg: creates running average of angles
   - stability_class_conc: determines Turner stability class
   - dispersionCoeffs: determines Pasquill-Gifford dispersion coefficients from Turner stability class
   - plumerise: determines height of plume
   - DIALpath: creates coordinates of an artificial DIAL path
   - GaussianConcPoint: calculates gas concentration at a point
   - GaussianConcCube: calculates gas concentration on a cube

  Analysis/Plotting Routines:
   - Concmaps_Runningcode: makes concentration maps
   - GasCloudMovie: makes an artificial cloud of gas to describe smoke plume on a given day
   - Model_DIALmap: makes a hypothetical DIAL map for given situation

#### WEIBULL SPEED ANALYSIS
  Functions 
   - weib1: evaluates first moment of Weibull distribution
   - weib2: evaluates second moment of Weibull distribution
   - weib2_pcnt: evaluates second moment of Weibull distribution as a percentage of mean speed
 
 #### Analysis/Plotting Routines
   - WeibullFit: makes figures that describe live speed data
   - ArbMeanSpeedWeibAnalysis: creates arbitrary wind speed sets to perform Monte Carlo analysis
