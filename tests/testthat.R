library(testthat)
library(emeansRcpp)
options(emeansRcpp.threads = 2L)   # CRAN: no more than 2 threads in checks
test_check("emeansRcpp")
