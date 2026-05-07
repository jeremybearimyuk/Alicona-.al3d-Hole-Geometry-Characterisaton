# Alicona Automated Hole Geometry Characterisaton
This MATLAB script was written as part of a MEng Masters Project at the University of Birmingham. 
Importing of .al3d data and some processing is handled by Alicona file format reader (al3D) which can be found at https://uk.mathworks.com/matlabcentral/fileexchange/37018-alicona-file-format-reader-al3d [Accessed 2026-05-01]

This script takes .al3d depth data and finds holes in the surface. It then attempts to characterise the depth and diameter of each hole. Holes were ablated using a laser on battery electrodes. This is the only application that has been tested. 
There are a selection of graphs that can be toggled on or off for diagnostics. 
Values k_high and k_low are tuned to remove large and small holes, respectively. 
Hole diameter (target/expected) is set, this is used as a reference for the above parameters. 
