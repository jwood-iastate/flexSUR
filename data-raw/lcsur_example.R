# Creates data/lcsur_example.rda: a simulated panel for the examples of
# flexSUR. Run from the package root with the package loaded
# (devtools::load_all()).
lcsur_example <- sim_lcsur(
  n = 200, n_per_unit = 3, classes = 2, equations = 2,
  membership = c("(Intercept)" = 0.3, z = 1),
  rpar = list(Class1 = list(y1 = c(x1 = 0.4))),
  seed = 20261206)
attr(lcsur_example, "unit_coefs") <- NULL
attr(lcsur_example, "seed") <- NULL
save(lcsur_example, file = "data/lcsur_example.rda", compress = "xz",
     version = 2)
