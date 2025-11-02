Gaussian Plume Model
Will Dienstfrey [Summer of 2022 NIST SURF project]
 - MATLAB codes that create model smoke stack plumes based off a Gaussian Dispersion Model
 - Analyze optimal location to aim DIAL greenhouse gas LIDAR monitoring system
 - Retroactively analyze usefulness DIAL observations


TABEL OF CONTENTS:

 Functions:
  - angle_avg: creates running average of angles
  - stability_class_conc: determines Turner stability class
  - dispersionCoeffs: determines Pasquill/Gifford dispersion coefficients from Turner stability class
  - plumerise: determines height of plume
  - DIALpath: creates coordinates of an artificial DIAL path
  - GaussianConcPoint: calculates gas concentration at a point
  - GaussianConcCube: calculates gas concentration on a cube

 Analysis/Plotting Routines:
  - Concmaps_Runningcode
  - GasCloudMovie
  - Model_DIALmap


FUNCTIONS:

1. angle_avg [avg_vector,std_vector] = angle_avg(angle_vector,spacer)
 Inputs
	- angle_vector: a vector of angles (deg) 
	- spacer: an integer to subdivide vector into equal length pieces in time
 Returns
	- avg_vector: average of direction spaced over given time subinterval
	- std_vector: standard deviation of direction spaced over given time subinterval
 Notes
	- Helpful for running average of wind direction

2. stability_class_conc [stability_class,nri] = stability_class_conc(speed,time)
 Inputs
	- speed: (m/s) wind speed value or vector
	- time: (MATLAB datetime) time value or vector of the same length
 Returns 
	- stability_class: Turner stability class value 
	- nri: (nri) net radiation index for given time
 Notes
	- Use stability_class in dispersionCoeffs call

3. dispersionCoeffs [sigma_y,sigma_z] = dispersionCoeffs(x,stability)
 Inputs 
	- x: (m) value or vector aligned with wind flow direction 
	- stability: stability class from stability_class_conc
 Returns 
	- sigma_y: (m) Gaussian dispersion coefficient in y direction
	- sigma_z: (m) Gaussian dispersion coefficient in z direction
 Notes
	- Used directly in Gaussian dispersion model equation

4. plumerise [h,x_f] = plumerise(x,u,stability)
 Inputs 
	- x: (m) value or vector aligned in wind flow direction
	- u: (m/s) windspeed value or vector
	- stability: stability class value or vector from stability_class_conc 
 Returns 
	- h: (m) height of plume at given x 
	- x_f: (m) distance in x to the point of final height value
 Notes
	- Used directly in Gaussian dispersion model equation

5. DIALpath [xx,yy,zz] = DIALpath(x0,y0,z0,r,theta,phi)
 Inputs 
	- x0: (m) initial x value in DIAL frame
	- y0: (m) initial y value in DIAL frame
	- z0: (m) initial z value in DIAL frame
	- r: (m) vector of distances away from DIAL system
	- theta: (deg) angle from North of DIAL path
	- phi: (deg) angle above horizontal of DIAL path
 Returns 
	- xx: (m) x coords of DIAL path in DIAL frame
	- yy: (m) y coords of DIAL path in DIAL frame
	- zz: (m) z coords of DIAL path in DIAL frame
 Notes
	- Used to determine concentration plume that DIAL would hypothetically observe

 6. GaussianConcPoint [Conc] = GaussianConcPoint(x,y,z,h0,u,stability)
 Inputs 
	- x: (m) x value in plume frame
	- y: (m) y value in plume frame
	- z: (m) z value in plume frame
	- h0: (m) height of smoke stack
	- u: (m/s) wind speed
	- stability: stability class from stability_class_conc
 Returns 
	- Conc: (ppm) concentration of CO2 at given point

 Notes
	- Used in Model_DIALmap to create a hypothetical DIAL CO2 concentration map on a day of interest

7. GaussianConcCube [Concs] = GaussianConcCube(x,y,z,h0,u,stability)
 Inputs 
	- x: (m) x vector in plume frame
	- y: (m) y vector in plume frame
	- z: (m) z vector in plume frame
	- h0: (m) height of smoke stack
	- u: (m/s) wind speed
	- stability: stability class from stability_class_conc
 Returns 
	- Concs: (ppm) concentration vector of CO2 at given point

 Notes
	- Used in Concmaps_Runningcode to create concentration maps and optimal DIAL location map


ANALYSIS/PLOTTING ROUTINES:
1. Concmaps_Runningcode
 Functions Used:
  - angle_avg: creates running average of angles
  - stability_class_conc: determines Turner stability class
  - dispersionCoeffs: determines Pasquill/Gifford dispersion coefficients from Turner stability class
  - plumerise: determines height of plume
  - DIALpath: creates coordinates of an artificial DIAL path
  - GaussianConcCube: calculates gas concentration on a cube
 Notes
  - This code as is creates a movie of the smoke stack plume for a given day 2/15 from VAISALA data, it can be adapted 
    to give a snapshot of the plume for a given time interval
  - This code will be incorporated into the live VAISALA plume analysis system by David Plusquellic

2. GasCloudMovie
 Functions Used:
  - stability_class_conc: determines Turner stability class
  - dispersionCoeffs: determines Pasquill/Gifford dispersion coefficients from Turner stability class
  - plumerise: determines height of plume
  - DIALpath: creates coordinates of an artificial DIAL path
 Notes
  - This code as is creates a movie of a hypothetical smoke plume given real VAISALA data
  - It is helpful to retroactively analyze whether the DIAL beam was hitting the plume on a given day
  - Also useful in presentations to describe the problem DIAL and my summer work is attempting to address

1. Model_DIALmap
 Functions Used:
  - angle_avg: creates running average of angles
  - stability_class_conc: determines Turner stability class
  - dispersionCoeffs: determines Pasquill/Gifford dispersion coefficients from Turner stability class
  - plumerise: determines height of plume
  - DIALpath: creates coordinates of an artificial DIAL path
  - GaussianConcPoint: calculates gas concentration on a cube
 Notes
  - This code creates a hypothetical DIAL CO2 concentration map given a VAISALA file and a DIAL position
  - It is helpful to retroactively see how well we aimed the DIAL beam on a given day
  - Also useful in presentations to describe the problem DIAL and my summer work is attempting to address






