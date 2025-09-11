# msc-project-source-code-files-24-25-hadisakho
msc-project-source-code-files-24-25-hadisakho created by GitHub Classroom

Install all packages before loading them with library(). 

##### 
Mind that HyperSBM is not a CRAN package. You should install it using the devtools function. 
Intructions are given in the BRUSA and MATIAS github - LB1304 (paper cited in references)

Make sure you have gfortran (included in gcc) installed on your computer. 
Verify if fortran is installed by pasting "gfortran --version"
If not, verify if gcc is installed by pasting "gcc --version" in your console.
If gcc is not installed, paste "brew install gcc" in your console. If it is, delete and re-install or download gfortran from the web.
If brew is not installed then I don't know.

After that you can install and load devtools (CRAN package) and run the following line

devtools::install_github("LB1304/HyperSBM")
#####

Run all functions before going with the pipelines(RUN section).
If you don't want the figures saved in your computer, add "#" before every "quartz"
