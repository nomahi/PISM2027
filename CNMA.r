# 「多成分介入を分解するネットワークメタアナリシス：Component Network Meta-analysis」
#  野間久史（統計数理研究所）
#  2026年5月26日

#  netmeta packageによるComponent Network Meta-Analysisの事例解析を示したRプログラムです。

###

library(netmeta)
library(meta)
library(dplyr)


# A small helper for safely extracting elements from netmeta/netcomb objects.
get_first_existing <- function(x, names, default = NA) {
  for (nm in names) {
    if (!is.null(x[[nm]])) return(x[[nm]])
  }
  default
}



# ---- 1. Artificial two-arm trial dataset -----------------------------------
# Outcome: continuous improvement score.
# Effect measure: mean difference (MD), where positive values favour treat1.
# Components:
#   Education, Exercise, Nutrition, Telephone
# Comparator:
#   Usual care, treated below as an inactive component.

set.seed(20260526)

dat <- data.frame(
  studlab = paste0("Study", sprintf("%02d", 1:18)),
  treat1 = c(
    "Education", "Exercise", "Nutrition", "Telephone",
    "Education+Exercise", "Education+Nutrition", "Exercise+Nutrition",
    "Education+Telephone", "Exercise+Telephone", "Nutrition+Telephone",
    "Education+Exercise+Nutrition", "Education+Exercise+Telephone",
    "Education+Nutrition+Telephone", "Exercise+Nutrition+Telephone",
    "Education+Exercise", "Exercise+Nutrition", "Education", "Exercise"
  ),
  treat2 = c(
    "Usual", "Usual", "Usual", "Usual",
    "Usual", "Usual", "Usual",
    "Usual", "Usual", "Usual",
    "Usual", "Usual",
    "Usual", "Usual",
    "Education", "Exercise", "Nutrition", "Education"
  ),
  TE = c(
    0.20, 0.34, 0.24, 0.12,
    0.61, 0.47, 0.56,
    0.34, 0.43, 0.31,
    0.83, 0.73,
    0.60, 0.66,
    0.28, 0.23, 0.02, 0.11
  ),
  seTE = c(
    0.10, 0.12, 0.11, 0.13,
    0.15, 0.14, 0.16,
    0.13, 0.15, 0.15,
    0.18, 0.18,
    0.17, 0.19,
    0.13, 0.14, 0.15, 0.15
  )
)


# ---- 2. Standard NMA --------------------------------------------------------
# Each observed combination is treated as a separate treatment node.

nma <- netmeta(
  TE = TE,
  seTE = seTE,
  treat1 = treat1,
  treat2 = treat2,
  studlab = studlab,
  data = dat,
  sm = "MD",
  reference.group = "Usual",
  common = FALSE,
  random = TRUE,
  details.chkmultiarm = TRUE
)

netgraph(nma, plastic = FALSE, cex = 0.8, multiarm = TRUE)

forest(nma, reference.group = "Usual", sortvar = TE)

# Standard NMA heterogeneity summary.
standard_heterogeneity <- data.frame(
  model = "standard NMA",
  tau = get_first_existing(nma, c("tau")),
  tau2 = get_first_existing(nma, c("tau2")),
  I2 = get_first_existing(nma, c("I2")),
  Q = get_first_existing(nma, c("Q")),
  df = get_first_existing(nma, c("df.Q")),
  p_value = get_first_existing(nma, c("pval.Q"))
)

standard_heterogeneity



# ---- 3. Additive CNMA -------------------------------------------------------
# The additive model assumes that the effect of a combination is the sum of
# its component effects. Common components cancel out in pairwise comparisons.
# 'Usual' is specified as inactive; this is defensible only if usual care is
# not considered an active therapeutic component.

cnma_add <- netcomb(
  nma,
  inactive = "Usual",
  sep.comps = "+",
  common = FALSE,
  random = TRUE
)

summary(cnma_add)

forest(cnma_add)

# Extract component effects. Object names may differ slightly across netmeta
# versions; this block is deliberately defensive.
component_effects <- data.frame(
  component = get_first_existing(cnma_add, c("comps")),
  estimate = get_first_existing(cnma_add, c("Comp.random", "TE.comp.random", "TE.Comp.random")),
  se = get_first_existing(cnma_add, c("seComp.random", "seTE.comp.random", "seTE.Comp.random")),
  lower = get_first_existing(cnma_add, c("lower.Comp.random", "lower.comp.random")),
  upper = get_first_existing(cnma_add, c("upper.Comp.random", "upper.comp.random")),
  p_value = get_first_existing(cnma_add, c("pval.Comp.random", "pval.comp.random"))
)

component_effects



# Additive CNMA heterogeneity and additivity diagnostics.
cnma_add_heterogeneity <- data.frame(
  model = "additive CNMA",
  tau = get_first_existing(cnma_add, c("tau")),
  tau2 = get_first_existing(cnma_add, c("tau2")),
  I2 = get_first_existing(cnma_add, c("I2")),
  lower_I2 = get_first_existing(cnma_add, c("lower.I2")),
  upper_I2 = get_first_existing(cnma_add, c("upper.I2")),
  Q_additive = get_first_existing(cnma_add, c("Q.additive")),
  df_Q_additive = get_first_existing(cnma_add, c("df.Q.additive")),
  p_Q_additive = get_first_existing(cnma_add, c("pval.Q.additive")),
  Q_standard = get_first_existing(cnma_add, c("Q.standard")),
  df_Q_standard = get_first_existing(cnma_add, c("df.Q.standard")),
  p_Q_standard = get_first_existing(cnma_add, c("pval.Q.standard")),
  Q_diff = get_first_existing(cnma_add, c("Q.diff")),
  df_Q_diff = get_first_existing(cnma_add, c("df.Q.diff")),
  p_Q_diff = get_first_existing(cnma_add, c("pval.Q.diff"))
)

cnma_add_heterogeneity



# ---- 4. Interaction CNMA sensitivity analysis -------------------------------
# Example: allow an interaction between Education and Exercise. In a real review,
# this should be prespecified based on clinical, behavioural, biological, or
# implementation rationale, not selected solely by p-values.

C_int <- createC(
  cnma_add,
  comb.ia = c("Education+Exercise")
)

cnma_int <- netcomb(
  nma,
  inactive = "Usual",
  sep.comps = "+",
  C.matrix = C_int,
  common = FALSE,
  random = TRUE
)

summary(cnma_int)

forest(cnma_int)


cnma_int_diagnostics <- data.frame(
  model = "interaction CNMA: Education x Exercise",
  tau = get_first_existing(cnma_int, c("tau")),
  tau2 = get_first_existing(cnma_int, c("tau2")),
  I2 = get_first_existing(cnma_int, c("I2")),
  Q_additive_or_model = get_first_existing(cnma_int, c("Q.additive")),
  df_Q = get_first_existing(cnma_int, c("df.Q.additive")),
  p_Q = get_first_existing(cnma_int, c("pval.Q.additive")),
  Q_diff = get_first_existing(cnma_int, c("Q.diff")),
  df_Q_diff = get_first_existing(cnma_int, c("df.Q.diff")),
  p_Q_diff = get_first_existing(cnma_int, c("pval.Q.diff"))
)

cnma_int_diagnostics



# ---- 5. Predicted effects of arbitrary complex interventions ----------------
# These predictions are model-based and should be interpreted as conditional on
# additivity or the specified interaction structure.

complex_list <- c(
  "Education", "Exercise", "Nutrition", "Telephone",
  "Education+Exercise", "Education+Nutrition", "Exercise+Nutrition",
  "Education+Telephone", "Exercise+Telephone", "Nutrition+Telephone",
  "Education+Exercise+Nutrition", "Education+Exercise+Telephone",
  "Education+Nutrition+Telephone", "Exercise+Nutrition+Telephone",
  "Education+Exercise+Nutrition+Telephone"
)

complex_effects <- try(netcomplex(cnma_add, complex = complex_list), silent = TRUE)
complex_effects


comparison_example <- try(
  netcomparison(
    cnma_add,
    treat1 = "Education+Exercise",
    treat2 = "Exercise+Nutrition"
  ),
  silent = TRUE
)
comparison_example



# ---- 6. Inconsistency diagnostics for the standard NMA ----------------------
# These diagnostics apply to the standard treatment-node network. CNMA-specific
# local inconsistency diagnostics are less standardised; the usual practical
# approach is to combine standard NMA inconsistency checks with CNMA additivity
# and residual heterogeneity diagnostics.

netsplit_result <- try(netsplit(nma), silent = TRUE)
netsplit_result

try(netheat(nma), silent = TRUE)

design_decomp <- try(decomp.design(nma), silent = TRUE)
design_decomp



# ---- 7. Small-study effects / reporting bias diagnostics --------------------
# The comparison-adjusted funnel plot is a standard NMA diagnostic. It is not a
# direct test of component-specific publication bias.

funnel_order <- c(
  "Usual",
  "Education", "Exercise", "Nutrition", "Telephone",
  "Education+Exercise", "Education+Nutrition", "Exercise+Nutrition",
  "Education+Telephone", "Exercise+Telephone", "Nutrition+Telephone",
  "Education+Exercise+Nutrition", "Education+Exercise+Telephone",
  "Education+Nutrition+Telephone", "Exercise+Nutrition+Telephone"
)

try(
  funnel(
    nma,
    order = funnel_order,
    method.bias = c("Egger", "Begg", "Thompson")
  ),
  silent = TRUE
)



# ---- 8. Binary outcome note -------------------------------------------------
# For binary data, first create contrast-based effect sizes, for example log odds
# ratios or log risk ratios and their standard errors. One common route is:
#
# pairwise_data <- pairwise(
#   treat = treatment,
#   event = events,
#   n = total,
#   studlab = study,
#   data = arm_level_binary_data,
#   sm = "OR"
# )
#
# nma_binary <- netmeta(
#   TE = TE,
#   seTE = seTE,
#   treat1 = treat1,
#   treat2 = treat2,
#   studlab = studlab,
#   data = pairwise_data,
#   sm = "OR",
#   reference.group = "Usual",
#   common = FALSE,
#   random = TRUE
# )
#
# cnma_binary <- netcomb(nma_binary, inactive = "Usual", sep.comps = "+")
#
# Interpret component effects on the log scale internally, and back-transform
# when presenting odds ratios or risk ratios.


