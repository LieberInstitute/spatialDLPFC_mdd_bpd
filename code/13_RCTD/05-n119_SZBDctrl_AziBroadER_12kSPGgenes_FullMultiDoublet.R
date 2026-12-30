
setwd("/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/") ## as main-code and revision-processed data portions are currently split one level up from main

library(data.table)
library(HDF5Array)
library(DelayedArray)
library(SpatialExperiment)
library(SingleCellExperiment)
library(SummarizedExperiment)
library(qs2)

if (!("spacexr" %in% installed.packages()[,1])){
    devtools::install_github("dmcable/spacexr")
}
library(spacexr)


library(parallel)
library(parallelly)
library(BiocParallel)


### spacexr install messages:
# Using GitHub PAT from the git credential store.
# Downloading GitHub repo dmcable/spacexr@HEAD
# These packages have more recent versions available.
# It is recommended to update all of them.
# Which would you like to update?
# 
#  1: All                                       
#  2: CRAN packages only                        
#  3: None                                      
#  4: xfun         (0.60     -> 0.64    ) [CRAN]
#  5: sass         (0.4.10   -> 0.5.0   ) [CRAN]
#  6: jsonlite     (2.0.0    -> 2.1.0   ) [CRAN]
#  7: vctrs        (0.7.3    -> 0.7.4   ) [CRAN]
#  8: maps         (3.4.3    -> 3.4.4   ) [CRAN]
#  9: bit64        (4.8.4    -> 4.8.6   ) [CRAN]
# 10: pbapply      (1.7-4    -> 1.7-5   ) [CRAN]
# 11: RcppArmad... (15.4.2-1 -> 15.8.1-1) [CRAN]
# 12: RcppParallel (6.2.1    -> 6.2.2   ) [CRAN]
# 13: tinytex      (0.60     -> 0.62    ) [CRAN]
# 14: knitr        (1.51     -> 1.53    ) [CRAN]
# 15: colorspace   (2.1-3    -> 2.1-4   ) [CRAN]
# 16: S7           (0.2.2    -> 1.0.1   ) [CRAN]
# 17: fields       (17.3     -> 18.0    ) [CRAN]
# 18: rmarkdown    (2.31     -> 2.33    ) [CRAN]
# 19: ggplot2      (4.0.3    -> 4.0.5   ) [CRAN]
# 
# Enter one or more numbers, or an empty line to skip updates: [empty line]
# Installing 4 packages: mapproj, locfdr, CompQuadForm, pals
# Installing packages into ‘/users/bmulvey/R/4.5.x’
# (as ‘lib’ is unspecified)
# trying URL 'https://cran.rstudio.com/src/contrib/mapproj_1.2.12.tar.gz'
# trying URL 'https://cran.rstudio.com/src/contrib/locfdr_1.1-8.tar.gz'
# trying URL 'https://cran.rstudio.com/src/contrib/CompQuadForm_1.4.4.tar.gz'
# trying URL 'https://cran.rstudio.com/src/contrib/pals_1.10.tar.gz'
# * installing *source* package ‘mapproj’ ...
# ** this is package ‘mapproj’ version ‘1.2.12’
# ** package ‘mapproj’ successfully unpacked and MD5 sums checked
# ** using staged installation
# ** libs
# using C compiler: ‘x86_64-conda-linux-gnu-gcc (conda-forge gcc 13.3.0-2) 13.3.0’
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c aitoff.c -o aitoff.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c albers.c -o albers.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c azequalarea.c -o azequalarea.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c azequidist.c -o azequidist.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c bicentric.c -o bicentric.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c bonne.c -o bonne.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c ccubrt.c -o ccubrt.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c complex.c -o complex.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c conic.c -o conic.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c cubrt.c -o cubrt.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c cuts.c -o cuts.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c cylequalarea.c -o cylequalarea.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c cylindrical.c -o cylindrical.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c eisenlohr.c -o eisenlohr.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c elco2.c -o elco2.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c elliptic.c -o elliptic.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c fisheye.c -o fisheye.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c gall.c -o gall.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c gilbert.c -o gilbert.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c guyou.c -o guyou.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c harrison.c -o harrison.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c hex.c -o hex.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c homing.c -o homing.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c init.c -o init.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c lagrange.c -o lagrange.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c lambert.c -o lambert.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c laue.c -o laue.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c lune.c -o lune.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c mapproject.c -o mapproject.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c mercator.c -o mercator.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c mollweide.c -o mollweide.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c newyorker.c -o newyorker.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c orthographic.c -o orthographic.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c perspective.c -o perspective.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c polyconic.c -o polyconic.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c rectangular.c -o rectangular.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c simpleconic.c -o simpleconic.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c sinusoidal.c -o sinusoidal.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c tetra.c -o tetra.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c trapezoidal.c -o trapezoidal.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c twocirc.c -o twocirc.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c zcoord.c -o zcoord.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -shared -L/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/lib -Wl,-O2 -Wl,--sort-common -Wl,--as-needed -Wl,-z,relro -Wl,-z,now -Wl,--disable-new-dtags -Wl,--gc-sections -Wl,--allow-shlib-undefined -Wl,-rpath,/jhpce/shared/community/core/conda_R/4.5.x/lib -Wl,-rpath-link,/jhpce/shared/community/core/conda_R/4.5.x/lib -L/jhpce/shared/community/core/conda_R/4.5.x/lib -o mapproj.so aitoff.o albers.o azequalarea.o azequidist.o bicentric.o bonne.o ccubrt.o complex.o conic.o cubrt.o cuts.o cylequalarea.o cylindrical.o eisenlohr.o elco2.o elliptic.o fisheye.o gall.o gilbert.o guyou.o harrison.o hex.o homing.o init.o lagrange.o lambert.o laue.o lune.o mapproject.o mercator.o mollweide.o newyorker.o orthographic.o perspective.o polyconic.o rectangular.o simpleconic.o sinusoidal.o tetra.o trapezoidal.o twocirc.o zcoord.o -L/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/lib -lR
# installing to /users/bmulvey/R/4.5.x/00LOCK-mapproj/00new/mapproj/libs
# ** R
# ** byte-compile and prepare package for lazy loading
# ** help
# *** installing help indices
# ** building package indices
# ** testing if installed package can be loaded from temporary location
# ** checking absolute paths in shared objects and dynamic libraries
# ** testing if installed package can be loaded from final location
# ** testing if installed package keeps a record of temporary installation path
# * DONE (mapproj)
# * installing *source* package ‘locfdr’ ...
# ** this is package ‘locfdr’ version ‘1.1-8’
# ** package ‘locfdr’ successfully unpacked and MD5 sums checked
# ** using staged installation
# ** R
# ** data
# ** inst
# ** byte-compile and prepare package for lazy loading
# ** help
# *** installing help indices
# ** building package indices
# ** installing vignettes
# ** testing if installed package can be loaded from temporary location
# ** testing if installed package can be loaded from final location
# ** testing if installed package keeps a record of temporary installation path
# * DONE (locfdr)
# * installing *source* package ‘CompQuadForm’ ...
# ** this is package ‘CompQuadForm’ version ‘1.4.4’
# ** package ‘CompQuadForm’ successfully unpacked and MD5 sums checked
# ** using staged installation
# ** libs
# using C compiler: ‘x86_64-conda-linux-gnu-gcc (conda-forge gcc 13.3.0-2) 13.3.0’
# using C++ compiler: ‘x86_64-conda-linux-gnu-g++ (conda-forge gcc 13.3.0-2) 13.3.0’
# x86_64-conda-linux-gnu-g++ -std=gnu++17 -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fpic  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -fvisibility-inlines-hidden -fmessage-length=0 -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include   -c imhof.cpp -o imhof.o
# x86_64-conda-linux-gnu-g++ -std=gnu++17 -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fpic  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -fvisibility-inlines-hidden -fmessage-length=0 -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include   -c qfc.cpp -o qfc.o
# x86_64-conda-linux-gnu-gcc -std=gnu2x -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fPIC  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include  -c registerDynamicSymbol.c -o registerDynamicSymbol.o
# x86_64-conda-linux-gnu-g++ -std=gnu++17 -I"/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/include" -DNDEBUG   -DNDEBUG -D_FORTIFY_SOURCE=2 -O2 -isystem /jhpce/shared/community/core/conda_R/4.5.x/include    -fpic  -m128bit-long-double -m64 -m80387 -malign-stringops -mavx -mcrc32 -mcx16 -mfancy-math-387 -mfp-ret-in-387 -mfxsr -mglibc -mhard-float -mieee-fp -mlong-double-80 -mlzcnt -mmmx -mmwait -mpclmul -mpopcnt -mpush-args -mred-zone -msahf -msse -msse2 -msse3 -msse4 -msse4.1 -msse4.2 -mssse3 -mstv -mtls-direct-seg-refs -mvzeroupper -mxsave -fvisibility-inlines-hidden -fmessage-length=0 -ftree-vectorize -fPIC -fstack-protector-strong -fno-plt -O2 -ffunction-sections -pipe -isystem /jhpce/shared/community/core/conda_R/4.5.x/include   -c ruben.cpp -o ruben.o
# x86_64-conda-linux-gnu-g++ -std=gnu++17 -shared -L/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/lib -Wl,-O2 -Wl,--sort-common -Wl,--as-needed -Wl,-z,relro -Wl,-z,now -Wl,--disable-new-dtags -Wl,--gc-sections -Wl,--allow-shlib-undefined -Wl,-rpath,/jhpce/shared/community/core/conda_R/4.5.x/lib -Wl,-rpath-link,/jhpce/shared/community/core/conda_R/4.5.x/lib -L/jhpce/shared/community/core/conda_R/4.5.x/lib -o CompQuadForm.so imhof.o qfc.o registerDynamicSymbol.o ruben.o -L/jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/lib -lR
# installing to /users/bmulvey/R/4.5.x/00LOCK-CompQuadForm/00new/CompQuadForm/libs
# ** R
# ** inst
# ** byte-compile and prepare package for lazy loading
# ** help
# *** installing help indices
# ** building package indices
# ** testing if installed package can be loaded from temporary location
# ** checking absolute paths in shared objects and dynamic libraries
# ** testing if installed package can be loaded from final location
# ** testing if installed package keeps a record of temporary installation path
# * DONE (CompQuadForm)
# * installing *source* package ‘pals’ ...
# ** this is package ‘pals’ version ‘1.10’
# ** package ‘pals’ successfully unpacked and MD5 sums checked
# ** using staged installation
# ** R
# ** data
# ** inst
# ** byte-compile and prepare package for lazy loading
# ** help
# *** installing help indices
# *** copying figures
# ** building package indices
# ** installing vignettes
# ** testing if installed package can be loaded from temporary location
# ** testing if installed package can be loaded from final location
# ** testing if installed package keeps a record of temporary installation path
# * DONE (pals)
# 
# The downloaded source packages are in
# 	‘/tmp/RtmpVXadXv/downloaded_packages’
# ── R CMD build ─────────────────────────────────────────────────────────────────
#    checking for file ‘/tmp/RtmpVXadXv/remotes382e256a8c7b/dmcable-spacexr-6be490✔  checking for file ‘/tmp/RtmpVXadXv/remotes382e256a8c7b/dmcable-spacexr-6be4901/DESCRIPTION’
# ─  preparing ‘spacexr’:
# ✔  checking DESCRIPTION meta-information ...
# ─  checking for LF line-endings in source and make files and shell scripts
# ─  checking for empty or unneeded directories
#    Omitted ‘LazyData’ from DESCRIPTION
# ─  building ‘spacexr_2.2.1.tar.gz’
#    Warning: invalid uid value replaced by that for user 'nobody'
#    
# Installing package into ‘/users/bmulvey/R/4.5.x’
# (as ‘lib’ is unspecified)
# * installing *source* package ‘spacexr’ ...
# ** this is package ‘spacexr’ version ‘2.2.1’
# ** using staged installation
# ** R
# ** inst
# ** byte-compile and prepare package for lazy loading
# ** help
# *** installing help indices
# ** building package indices
# ** installing vignettes
# ** testing if installed package can be loaded from temporary location
# ** testing if installed package can be loaded from final location
# ** testing if installed package keeps a record of temporary installation path
# * DONE (spacexr)


## load SPE (we need untransformed counts) and subset to the 12k
## genes used elsewhere ("MBv.filtered_genes") in a rowdata csv

spg <- loadHDF5SummarizedExperiment("MBv_revision_rebuild/processed-data/Stage02_QC-annotation/",prefix="spe_n119_postQC_norm_")

tmprd <- fread("MBv_revision_rebuild/processed-data/Stage02_QC-annotation/rowData_GRCh38.csv")
tmprd <- tmprd[MBv.filtered_genes==TRUE]
stopifnot(all(tmprd$gene_id %in% rownames(spg)))

## we need to use symbols to match the SZBD reference
## we can only retain genes with unique symbols though
dropg <- tmprd[,.N,by="gene_name"][N>1,gene_name]
tmprd <- tmprd[!(gene_name %in% dropg)]
keepg <- tmprd$gene_id
spg <- spg[keepg,]

## now can switch rownames to symbols
rownames(spg) <- rowData(spg)$gene_name

### fix spatialcoords to have rownames matching colnames
rownames(spatialCoords(spg)) <- colnames(spg)

### drop logcounts, not needed
logcounts(spg) <- NULL
### clean up
rm(dropg,keepg,tmprd)


####### prep single nuc reference, already subsetted
szbdcon <- qs_read("MBv_revision_rebuild/processed-data/13_RCTD/01-SZBDcontrol_subsampled_to_SCE.qs2")

## we will want the azimuth_broad labels, which we should make 
## cleaner to avoid possible issues with whitespace and slashes
szbdcon$azimuth_broad <- as.character(szbdcon$azimuth_broad)
szbdcon$azimuth_broad <- gsub(szbdcon$azimuth_broad,pattern=" |/",replacement="_")

### THIS SCRIPT/RUN (#03) only: Collapse all 4 inhibitory types into one inhib label
szbdcon$azimuth_broad <- gsub(szbdcon$azimuth_broad,pattern="CGE_CNR1|CGE_LAMP5|MGE_SST|MGE_PV",replacement="Inhibitory")

## restore to factor
szbdcon$azimuth_broad <- as.factor(szbdcon$azimuth_broad)

## subset to genes that are in the spg (==11740)
keepg <- rownames(szbdcon)[rownames(szbdcon) %in% rownames(spg)]
szbdcon <- szbdcon[keepg,]

## clean up
rm(keepg)
gc()


# going by the bioc RCTD vignette; iterate per spatial sample. 

setDTthreads(1,restore_after_fork=FALSE) # prevent resource overcommitting while running RCTD steps


# convert snseq ref to an RCTD Reference class
# max per label at 25k, which we already subsampled down to 
# for the one label more abundant than that (L23)
cts <- szbdcon$azimuth_broad
names(cts) <- colnames(counts(szbdcon))
refszbd <- spacexr::Reference(counts=counts(szbdcon),cell_types=cts,n_max_cells=25000)

## per the RCTD docs, if we're just doing one replicate per unit of analysis, we should iterate over the samples individually.

setDTthreads(1,restore_after_fork=FALSE) # prevent resource overcommitting while running RCTD steps

# run rctd per visium sample

samps <- unique (spg$sample_id)

rctdsampres <- lapply(X=samps,FUN=function(s){
    setDTthreads(1,restore_after_fork=FALSE) # make certain of preventing resource overcommitting while running RCTD steps by also embedding this in apply steps
    ## make an RCTD spatialrna class object for input
    mbvcoord <- as.data.frame(spatialCoords(spg[,spg$sample_id==s]))
    colnames(mbvcoord) <- c("x","y")
    mbvsxr <- spacexr::SpatialRNA(coords=mbvcoord,counts = counts(spg[,spg$sample_id==s]))

    # include low count spots, because they are frequent; do not penalize for treating spots as multitype ("double_threshold") because they pretty obviously are; counts_min is default and shown for posterity
    rctd_data <- create.RCTD(spatialRNA = mbvsxr,
                         reference = refszbd,
                         max_cores = 22,
                         UMI_max = Inf,
                         UMI_min=50,
                         MAX_MULTI_TYPES = 4,
                         DOUBLET_THRESHOLD = 0, # no penalty for doublets
                         counts_MIN = 10,
                         keep_reference = TRUE)

    # run RCTD multi allowing up to 4 types per spot + full
    mbv.rctd.dub <- run.RCTD(rctd_data,doublet_mode = "doublet")
    mbv.rctd.mult <- run.RCTD(rctd_data,doublet_mode="multi")

    # this time, just extract the results slots from the two runs and return them in a list.
    # do not need the "weights" slot from doublet results--this is the full weights which we also get in multi
    mbv.rctd.dub.res <- mbv.rctd.dub@results[c("results_df","weights_doublet","singlet_scores")]
    
    ## results structured differently for multi mode -__- 
    mbv.rctd.mult.res <- list()

    # extract the spotwise RCTD full + multi results and their corresponding spot IDs to a table; append to
    # result object to be returned
    multwts <- mbv.rctd.mult@results
    spotnames <- colnames(mbv.rctd.mult@spatialRNA@counts)

    
    setDTthreads(22,restore_after_fork=FALSE) # multithread for this part
    #tabulate spotwise results:
    multwtsout <- mapply(x=multwts,n=spotnames,SIMPLIFY=FALSE,function(x,n){
        setDTthreads(22,restore_after_fork=FALSE) # multithread for this part
        y <- as.data.table(t(x$all_weights))
        
        z <- copy(y)
        keepn <- names(z)[!(names(z) %in% names(x$sub_weights))]
        z <- z[,..keepn]
        set(z,j = c(1:ncol(z)),value=0)
        z <- as.data.table(cbind(z,t(x$sub_weights)))
        setnames(z,names(z),paste0(names(z),"_multi_weight"))
        
        z <- cbind(y,z)
        z$rn <- n
        z <- as.data.table(z)
        return(z)
    })
    # convert the spotwise tables (1 row by many columns) to one table with a row per spot
    multwtsout <- rbindlist(multwtsout,fill=T)
    ### fix the colnames for full weights to explicitly reflect
    fixnames <- names(multwtsout)[!(names(multwtsout) %in% c("rn",grep(names(multwtsout),pattern="multi_weight",value=T)))]
    
    setnames(multwtsout,fixnames,paste0(fixnames,"_full_weights"))
    
    ## if there's a "V1_multi_weight" column, 
    ## it's for spots that failed, set name to reflect
    setnames(multwtsout,"V1_multi_weight","spot_failed",skip_absent=T)
    
    ## add the weights table to the return object for multimode
    mbv.rctd.mult.res[["multi_and_full_wts"]] <- multwtsout

    ## also grab the multi mode "confidence" designations:
    setDTthreads(22,restore_after_fork=FALSE) # multithread for this part
    multconfs <- mapply(x=multwts,n=spotnames,SIMPLIFY=FALSE,function(x,n){
        setDTthreads(22,restore_after_fork=FALSE) # multithread for this part
        y <- as.data.table(t(x$conf_list))
        y$rn <- n
        z <- as.data.table(y)
        # reorder to have rn first
        nameord <- c("rn",names(z)[names(z)!="rn"])
        z <- z[,..nameord]
        return(z)
    })
    multconfs <- rbindlist(multconfs,fill=T)
    ## add the weights table to the return object for multimode
    mbv.rctd.mult.res[["multi_confidents"]] <- multconfs

    ## return the table for this sample
    retlist <- list(doublet=mbv.rctd.dub.res,mult_and_full=mbv.rctd.mult.res)
    return(retlist)
})
# make sure sample_id is passed to the corresponding sample's results (one sample = one list entry with a single data.table; we can rbindlist the samplewise results to make a single table to join into the SPE colData when we want to use the results.)
names(rctdsampres) <- samps

rm(refszbd)
gc(full=T)

## save RCTD weights
qs_save(rctdsampres,"MBv_revision_rebuild/processed-data/13_RCTD/05-n119_szbdAziBroadER_12kgenes_Full-Multi-Doublet_outs.qs2")

# repinf
sessionInfo()
sessioninfo::session_info()
