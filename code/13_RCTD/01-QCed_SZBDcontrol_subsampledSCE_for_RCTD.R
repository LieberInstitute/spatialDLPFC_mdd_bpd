
library(Seurat)
library(data.table)
library(SingleCellExperiment)
library(qs2)

## load SZBD seurat object for controls; will attach as seu_con
load("/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/MBv_revision_rebuild/processed-data/Stage02_QC-annotation/Seurat/seurat_SZBDMultiseq_qc-filtered_control.Rdata")

## RCTD will downsample abundant cell types, so get an idea of
## how many cells per azimuth broad label
 tmp <- as.data.table(seu_con@meta.data,keep.rownames=T)
 tmp[,.N,by="azimuth_broad]
 
#     azimuth_broad     N
#           <fctr> <int>
#  1:          L2/3 48716
#  2:            L5 23503
#  3:            L6 22524
#  4:            L4 13595
#  5:         Oligo 20253
#  6:        MGE PV 10672
#  7:     CGE LAMP5  5068
#  8:      CGE CNR1  9346
#  9:       MGE SST  7415
# 10:         Astro  6155
# 11:          Vasc   467
# 12:         Micro  1822

## so if we cap at 25k, we only will subsample L23.
## lets do that outside of RCTD
## so we have a reproducible subset of cells.

## first, convert to SCE, which we'll need it as anyhow:
seu_con <- as.SingleCellExperiment(seu_con)

## get all ids for other cell types
keepcell <- tmp[azimuth_broad!="L2/3",rn]

keep23 <- sample(tmp[azimuth_broad=="L2/3",rn],25000,replace=FALSE)
seu_con <- seu_con[,keepcell]

qs_save(seu_con,"/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/MBv_revision_rebuild/processed-data/01-SZBDcontrol_subsampled_to_SCE.qs2")

sessionInfo()
sessioninfo::session_info()

# R version 4.5.3 Patched (2026-03-11 r90451)
# Platform: x86_64-conda-linux-gnu
# Running under: Rocky Linux 9.4 (Blue Onyx)
# 
# Matrix products: default
# BLAS:   /jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/lib/libRblas.so
# LAPACK: /jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/lib/libRlapack.so;  LAPACK version 3.12.1
# 
# locale:
#  [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C
#  [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8
#  [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8
#  [7] LC_PAPER=en_US.UTF-8       LC_NAME=C
#  [9] LC_ADDRESS=C               LC_TELEPHONE=C
# [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C
# 
# time zone: US/Eastern
# tzcode source: system (glibc)
# 
# attached base packages:
# [1] stats4    stats     graphics  grDevices datasets  utils     methods
# [8] base
# 
# other attached packages:
#  [1] qs2_0.3.1                   SingleCellExperiment_1.32.0
#  [3] SummarizedExperiment_1.40.0 Biobase_2.70.0
#  [5] GenomicRanges_1.62.1        Seqinfo_1.0.0
#  [7] IRanges_2.44.0              S4Vectors_0.49.1-1
#  [9] BiocGenerics_0.56.0         generics_0.1.4
# [11] MatrixGenerics_1.22.0       matrixStats_1.5.0
# [13] data.table_1.18.6.1         Seurat_5.5.1
# [15] SeuratObject_5.4.0          sp_2.2-3
# 
# loaded via a namespace (and not attached):
#   [1] deldir_2.0-4           pbapply_1.7-4          gridExtra_2.3.1
#   [4] rlang_1.3.0            magrittr_2.0.5         RcppAnnoy_0.0.23
#   [7] otel_0.2.0             ggridges_0.5.7         compiler_4.5.3
#  [10] spatstat.geom_3.8-2    png_0.1-9              vctrs_0.7.3
#  [13] reshape2_1.4.5         stringr_1.6.0          pkgconfig_2.0.3
#  [16] fastmap_1.2.0          XVector_0.50.0         promises_1.5.0
#  [19] purrr_1.2.2            jsonlite_2.0.0         goftest_1.2-3
#  [22] later_1.4.8            DelayedArray_0.36.1    spatstat.utils_3.2-4
#  [25] irlba_2.3.7            parallel_4.5.3         cluster_2.1.8.2
#  [28] R6_2.6.1               ica_1.0-3              stringi_1.8.9
#  [31] RColorBrewer_1.1-3     spatstat.data_3.1-9    reticulate_1.46.0
#  [34] parallelly_1.48.0      spatstat.univar_3.2-0  lmtest_0.9-40
#  [37] scattermore_1.2        Rcpp_1.1.2             tensor_1.5.1
#  [40] future.apply_1.20.2    zoo_1.9-0              sctransform_0.4.3
#  [43] httpuv_1.6.17          Matrix_1.7-4           splines_4.5.3
#  [46] igraph_2.3.3           tidyselect_1.2.1       dichromat_2.0-1
#  [49] abind_1.4-8            stringfish_0.19.2      codetools_0.2-20
#  [52] spatstat.random_3.5-1  miniUI_0.1.2           spatstat.explore_3.8-2
#  [55] listenv_1.0.0          lattice_0.22-9         tibble_3.3.1
#  [58] plyr_1.8.9             shiny_1.14.0           S7_0.2.2
#  [61] ROCR_1.0-12            Rtsne_0.17             future_1.75.0
#  [64] fastDummies_1.7.6      survival_3.8-6         RcppParallel_6.2.1
#  [67] polyclip_1.10-7        fitdistrplus_1.2-6     pillar_1.11.1
#  [70] KernSmooth_2.23-26     plotly_4.12.1          RcppHNSW_0.7.0
#  [73] ggplot2_4.0.3          scales_1.4.0           globals_0.19.1
#  [76] xtable_1.8-8           glue_1.8.1             tools_4.5.3
#  [79] RSpectra_0.16-2        RANN_2.6.3             dotCall64_1.2
#  [82] cowplot_1.2.0          grid_4.5.3             tidyr_1.3.2
#  [85] nlme_3.1-168           patchwork_1.3.2        cli_3.6.6
#  [88] spatstat.sparse_3.2-0  spam_2.11-4            S4Arrays_1.10.1
#  [91] viridisLite_0.4.3      dplyr_1.2.1            uwot_0.2.4
#  [94] gtable_0.3.6           digest_0.6.39          progressr_1.0.0
#  [97] SparseArray_1.10.10    ggrepel_0.9.8          htmlwidgets_1.6.4
# [100] farver_2.1.2           htmltools_0.5.9        lifecycle_1.0.5
# [103] httr_1.4.8             mime_0.13              MASS_7.3-65
# ─ Session info ───────────────────────────────────────────────────────────────
#  setting  value
#  version  R version 4.5.3 Patched (2026-03-11 r90451)
#  os       Rocky Linux 9.4 (Blue Onyx)
#  system   x86_64, linux-gnu
#  ui       X11
#  language (EN)
#  collate  en_US.UTF-8
#  ctype    en_US.UTF-8
#  tz       US/Eastern
#  date     2026-12-24
#  pandoc   3.7.0.1 @ /jhpce/shared/community/core/conda_R/4.5.x/bin/pandoc
#  quarto   NA
# 
# ─ Packages ───────────────────────────────────────────────────────────────────
#  package              * version  date (UTC) lib source
#  abind                  1.4-8    2024-09-12 [2] CRAN (R 4.5.0)
#  Biobase              * 2.70.0   2025-10-29 [2] Bioconductor 3.22 (R 4.5.2)
#  BiocGenerics         * 0.56.0   2025-10-29 [2] Bioconductor 3.22 (R 4.5.2)
#  cli                    3.6.6    2026-04-09 [2] CRAN (R 4.5.3)
#  cluster                2.1.8.2  2026-02-05 [3] CRAN (R 4.5.3)
#  codetools              0.2-20   2024-03-31 [3] CRAN (R 4.5.3)
#  cowplot                1.2.0    2025-07-07 [2] CRAN (R 4.5.1)
#  data.table           * 1.18.6.1 2026-08-24 [2] CRAN (R 4.5.3)
#  DelayedArray           0.36.1   2026-03-31 [1] Bioconductor 3.22 (R 4.5.3)
#  deldir                 2.0-4    2024-02-28 [2] CRAN (R 4.5.0)
#  dichromat              2.0-1    2026-07-22 [2] CRAN (R 4.5.3)
#  digest                 0.6.39   2025-11-19 [2] CRAN (R 4.5.2)
#  dotCall64              1.2      2024-10-04 [2] CRAN (R 4.5.0)
#  dplyr                  1.2.1    2026-04-03 [2] CRAN (R 4.5.3)
#  farver                 2.1.2    2024-05-13 [2] CRAN (R 4.5.0)
#  fastDummies            1.7.6    2026-04-22 [2] CRAN (R 4.5.3)
#  fastmap                1.2.0    2024-05-15 [2] CRAN (R 4.5.0)
#  fitdistrplus           1.2-6    2026-01-24 [2] CRAN (R 4.5.2)
#  future                 1.75.0   2026-07-20 [2] CRAN (R 4.5.3)
#  future.apply           1.20.2   2026-02-20 [2] CRAN (R 4.5.2)
#  generics             * 0.1.4    2025-05-09 [2] CRAN (R 4.5.0)
#  GenomicRanges        * 1.62.1   2025-12-08 [2] Bioconductor 3.22 (R 4.5.2)
#  ggplot2                4.0.3    2026-04-22 [2] CRAN (R 4.5.3)
#  ggrepel                0.9.8    2026-03-17 [2] CRAN (R 4.5.3)
#  ggridges               0.5.7    2025-08-27 [2] CRAN (R 4.5.1)
#  globals                0.19.1   2026-03-13 [2] CRAN (R 4.5.3)
#  glue                   1.8.1    2026-04-17 [2] CRAN (R 4.5.3)
#  goftest                1.2-3    2021-10-07 [2] CRAN (R 4.5.0)
#  gridExtra              2.3.1    2026-06-25 [2] CRAN (R 4.5.3)
#  gtable                 0.3.6    2024-10-25 [2] CRAN (R 4.5.0)
#  htmltools              0.5.9    2025-12-04 [2] CRAN (R 4.5.2)
#  htmlwidgets            1.6.4    2023-12-06 [2] CRAN (R 4.5.0)
#  httpuv                 1.6.17   2026-03-18 [2] CRAN (R 4.5.3)
#  httr                   1.4.8    2026-02-13 [2] CRAN (R 4.5.2)
#  ica                    1.0-3    2022-07-08 [2] CRAN (R 4.5.0)
#  igraph                 2.3.3    2026-06-26 [2] CRAN (R 4.5.3)
#  IRanges              * 2.44.0   2025-10-29 [2] Bioconductor 3.22 (R 4.5.2)
#  irlba                  2.3.7    2026-01-30 [2] CRAN (R 4.5.2)
#  jsonlite               2.0.0    2025-03-27 [2] CRAN (R 4.5.0)
#  KernSmooth             2.23-26  2025-01-01 [3] CRAN (R 4.5.3)
#  later                  1.4.8    2026-03-05 [2] CRAN (R 4.5.3)
#  lattice                0.22-9   2026-02-09 [3] CRAN (R 4.5.3)
#  lifecycle              1.0.5    2026-01-08 [2] CRAN (R 4.5.2)
#  listenv                1.0.0    2026-06-22 [2] CRAN (R 4.5.3)
#  lmtest                 0.9-40   2022-03-21 [2] CRAN (R 4.5.0)
#  magrittr               2.0.5    2026-04-04 [2] CRAN (R 4.5.3)
#  MASS                   7.3-65   2025-02-28 [3] CRAN (R 4.5.3)
#  Matrix                 1.7-4    2025-08-28 [3] CRAN (R 4.5.3)
#  MatrixGenerics       * 1.22.0   2025-10-29 [2] Bioconductor 3.22 (R 4.5.2)
#  matrixStats          * 1.5.0    2025-01-07 [2] CRAN (R 4.5.0)
#  mime                   0.13     2025-03-17 [2] CRAN (R 4.5.0)
#  miniUI                 0.1.2    2025-04-17 [2] CRAN (R 4.5.0)
#  nlme                   3.1-168  2025-03-31 [3] CRAN (R 4.5.3)
#  otel                   0.2.0    2025-08-29 [2] CRAN (R 4.5.2)
#  parallelly             1.48.0   2026-06-29 [2] CRAN (R 4.5.3)
#  patchwork              1.3.2    2025-08-25 [2] CRAN (R 4.5.1)
#  pbapply                1.7-4    2025-07-20 [2] CRAN (R 4.5.1)
#  pillar                 1.11.1   2025-09-17 [2] CRAN (R 4.5.1)
#  pkgconfig              2.0.3    2019-09-22 [2] CRAN (R 4.5.0)
#  plotly                 4.12.1   2026-07-22 [2] CRAN (R 4.5.3)
#  plyr                   1.8.9    2023-10-02 [2] CRAN (R 4.5.0)
#  png                    0.1-9    2026-03-15 [2] CRAN (R 4.5.3)
#  polyclip               1.10-7   2024-07-23 [2] CRAN (R 4.5.0)
#  progressr              1.0.0    2026-07-04 [2] CRAN (R 4.5.3)
#  promises               1.5.0    2025-11-01 [2] CRAN (R 4.5.2)
#  purrr                  1.2.2    2026-04-10 [2] CRAN (R 4.5.3)
#  qs2                  * 0.3.1    2026-08-21 [1] CRAN (R 4.5.3)
#  R6                     2.6.1    2025-02-15 [2] CRAN (R 4.5.0)
#  RANN                   2.6.3    2026-08-24 [2] CRAN (R 4.5.3)
#  RColorBrewer           1.1-3    2022-04-03 [2] CRAN (R 4.5.0)
#  Rcpp                   1.1.2    2026-07-05 [2] CRAN (R 4.5.3)
#  RcppAnnoy              0.0.23   2026-01-12 [2] CRAN (R 4.5.2)
#  RcppHNSW               0.7.0    2026-05-26 [2] CRAN (R 4.5.3)
#  RcppParallel           6.2.1    2026-08-27 [2] CRAN (R 4.5.3)
#  reshape2               1.4.5    2025-11-12 [2] CRAN (R 4.5.2)
#  reticulate             1.46.0   2026-04-09 [2] CRAN (R 4.5.3)
#  rlang                  1.3.0    2026-07-05 [2] CRAN (R 4.5.3)
#  ROCR                   1.0-12   2026-01-23 [2] CRAN (R 4.5.2)
#  RSpectra               0.16-2   2024-07-18 [2] CRAN (R 4.5.0)
#  Rtsne                  0.17     2023-12-07 [2] CRAN (R 4.5.0)
#  S4Arrays               1.10.1   2025-12-01 [2] Bioconductor 3.22 (R 4.5.2)
#  S4Vectors            * 0.49.1-1 2026-04-05 [2] Bioconductor 3.23 (R 4.5.3)
#  S7                     0.2.2    2026-04-22 [2] CRAN (R 4.5.3)
#  scales                 1.4.0    2025-04-24 [2] CRAN (R 4.5.0)
#  scattermore            1.2      2023-06-12 [2] CRAN (R 4.5.0)
#  sctransform            0.4.3    2026-01-10 [2] CRAN (R 4.5.2)
#  Seqinfo              * 1.0.0    2025-10-29 [2] Bioconductor 3.22 (R 4.5.2)
#  sessioninfo            1.2.4    2026-06-04 [2] CRAN (R 4.5.3)
#  Seurat               * 5.5.1    2026-06-26 [2] CRAN (R 4.5.3)
#  SeuratObject         * 5.4.0    2026-04-11 [2] CRAN (R 4.5.3)
#  shiny                  1.14.0   2026-06-21 [2] CRAN (R 4.5.3)
#  SingleCellExperiment * 1.32.0   2025-10-29 [2] Bioconductor 3.22 (R 4.5.2)
#  sp                   * 2.2-3    2026-07-19 [2] CRAN (R 4.5.3)
#  spam                   2.11-4   2026-05-29 [2] CRAN (R 4.5.3)
#  SparseArray            1.10.10  2026-03-30 [2] Bioconductor 3.22 (R 4.5.3)
#  spatstat.data          3.1-9    2025-10-18 [2] CRAN (R 4.5.1)
#  spatstat.explore       3.8-2    2026-07-27 [2] CRAN (R 4.5.3)
#  spatstat.geom          3.8-2    2026-07-24 [2] CRAN (R 4.5.3)
#  spatstat.random        3.5-1    2026-07-27 [2] CRAN (R 4.5.3)
#  spatstat.sparse        3.2-0    2026-05-21 [2] CRAN (R 4.5.3)
#  spatstat.univar        3.2-0    2026-05-18 [2] CRAN (R 4.5.3)
#  spatstat.utils         3.2-4    2026-07-16 [2] CRAN (R 4.5.3)
#  stringfish             0.19.2   2026-08-04 [1] CRAN (R 4.5.3)
#  stringi                1.8.9    2026-08-04 [2] CRAN (R 4.5.3)
#  stringr                1.6.0    2025-11-04 [2] CRAN (R 4.5.2)
#  SummarizedExperiment * 1.40.0   2025-10-29 [2] Bioconductor 3.22 (R 4.5.2)
#  survival               3.8-6    2026-01-16 [3] CRAN (R 4.5.3)
#  tensor                 1.5.1    2025-06-17 [2] CRAN (R 4.5.1)
#  tibble                 3.3.1    2026-01-11 [2] CRAN (R 4.5.2)
#  tidyr                  1.3.2    2025-12-19 [2] CRAN (R 4.5.2)
#  tidyselect             1.2.1    2024-03-11 [2] CRAN (R 4.5.0)
#  uwot                   0.2.4    2025-11-10 [2] CRAN (R 4.5.2)
#  vctrs                  0.7.3    2026-04-11 [2] CRAN (R 4.5.3)
#  viridisLite            0.4.3    2026-02-04 [2] CRAN (R 4.5.2)
#  xtable                 1.8-8    2026-02-22 [2] CRAN (R 4.5.2)
#  XVector                0.50.0   2025-10-29 [2] Bioconductor 3.22 (R 4.5.2)
#  zoo                    1.9-0    2026-07-31 [2] CRAN (R 4.5.3)
# 
#  [1] /users/bmulvey/R/4.5.x
#  [2] /jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/site-library
#  [3] /jhpce/shared/community/core/conda_R/4.5.x/R/lib64/R/library
#  [4] /users/bmulvey/R/4.3
#  * ── Packages attached to the search path.
# 

