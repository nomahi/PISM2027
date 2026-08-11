# 「メタアナリシスにおけるベイズ流の方法」
#  濱口雄太（旭化成株式会社），野間久史（統計数理研究所）
#  2026年5月26日

#  論文中の事例データの解析を再現するためのRプログラムです。

###

library("metafor")
library("R2OpenBUGS")
library("coda")

# あらかじめ、以下のページから、OpenBUGSをインストールしておく必要があります。
# https://www.mrc-bsu.cam.ac.uk/software/bugs-project


###

## 事例データセット：心筋梗塞後のマグネシウム静注に関するランダム化比較試験のメタアナリシス

rc <- c(2,7,14,1,3,11,9,4,8,118,12,2103,17,8,3,0,18,10,1,472,134,3)		# コントロール群のイベント数
rm <- c(1,2,4,1,1,6,1,2,10,90,5,2216,4,4,3,1,6,2,0,475,101,1)			# マグネシウム群のイベント数
nc <- c(36,93,74,46,23,81,53,25,148,1157,102,29039,98,122,38,30,181,50,75,3100,1488,91)		# コントロール群のサンプル数
nm <- c(40,92,56,48,25,81,50,21,150,1159,125,29011,96,130,40,31,169,50,75,3113,1691,89)		# マグネシウム群のサンプル数
N <- 22			# 試験数

##

study <- c(
  "Morton", "Smith", "Rasmussen", "Abraham", "Ceremuzynski",
  "Singh", "Shechter", "Shechter", "Feldstedt", "Woods",
  "Wu", "ISIS-4", "Shechter", "Thorgersen", "Bhargava",
  "Urek", "Raghu", "Gyamiaini", "Santoro", "MAGIC",
  "Zhu", "Nakashima"
)				# 著者名

year <- c(
  1984, 1986, 1986, 1987, 1989,
  1990, 1990, 1991, 1991, 1992,
  1992, 1995, 1995, 1995, 1995,
  1996, 1999, 2000, 2000, 2000,
  2002, 2004
)				# 公表年

##

madata <- data.frame(study, year, rm, nm, rc, nc)			# 頻度論流の解析のためのデータセット
bmadata <- list(rc=rc, rm=rm, nc=nc, nm=nm, N=N)			# ベイズ流の解析のためのデータセット

####
####

# metafor packageによる頻度論的解析

dat_es <- escalc(
  measure = "OR",
  ai = rm,
  bi = nm - rm,
  ci = rc,
  di = nc - rc,
  data = madata,
  add = 0.5,
  to = "only0"
)


## Common/fixed-effect model

fit_fe <- rma(
  yi = yi,
  vi = vi,
  data = dat_es,
  method = "FE"
)


## Random-effects model by REML

fit_re <- rma(
  yi = yi,
  vi = vi,
  data = dat_es,
  method = "REML"
)


## pooled results on OR scale

pooled <- data.frame(
  model = c("FE", "RE-REML"),
  OR = exp(c(coef(fit_fe), coef(fit_re))),
  CI_lower = exp(c(fit_fe$ci.lb, fit_re$ci.lb)),
  CI_upper = exp(c(fit_fe$ci.ub, fit_re$ci.ub))
)

print(pooled, digits = 3)

summary(fit_fe)
summary(fit_re)

###
###

## ベイズ流メタアナリシス

rma01 <- function() {

  for (i in 1:N) {

    rc[i] ~ dbin(pc[i], nc[i])
    rm[i] ~ dbin(pm[i], nm[i])

    logit(pc[i]) <- gamma[i]
    logit(pm[i]) <- gamma[i] + delta[i]

    gamma[i] ~ dnorm(0, 0.0001)
    delta[i] ~ dnorm(mu, precision)

    ORi[i] <- exp(delta[i])
  }

  delta.new ~ dnorm(mu, precision)

  mu ~ dnorm(0, 0.0001)
  tau ~ dunif(0, 5)

  precision <- 1 / (tau * tau)
  tau.sq <- tau * tau

  OR <- exp(mu)
  OR.new <- exp(delta.new)

  # 平均効果が有益：OR < 1 <=> mu < 0
  prob.mu <- step(-mu)

  # 新しい交換可能な研究で真の効果が有益
  prob.new <- step(-delta.new)
}

###

## 初期値の設定

## empirical initial values with 0.5 correction
pc.init <- (rc + 0.5) / (nc + 1)
pm.init <- (rm + 0.5) / (nm + 1)

gamma.init <- qlogis(pc.init)
delta.init <- qlogis(pm.init) - qlogis(pc.init)

mainits <- function() {
  list(
    mu = rnorm(1, mean(delta.init), 0.20),
    tau = runif(1, 0.10, 1.00),
    gamma = gamma.init + rnorm(N, 0, 0.05),
    delta = delta.init + rnorm(N, 0, 0.05)
  )
}


## OpenBUGSによるMCMC

rmaout.01 <- bugs(
  data = bmadata,
  inits = mainits,
  parameters.to.save = c(
    "OR",
    "OR.new",
    "ORi",
    "mu",
    "tau",
    "tau.sq",
    "delta",
    "delta.new",
    "prob.mu",
    "prob.new"
  ),
  model.file = rma01,
  n.chains = 4,
  n.iter = 25000,
  n.burnin = 5000,
  n.thin = 1,
  bugs.seed = 12,
  DIC = FALSE,
  debug = FALSE
)

print(rmaout.01, digits = 3)

###

## 主要な結果の表示

main.par <- c("OR", "mu", "tau", "tau.sq", "OR.new", "prob.mu", "prob.new")
available.par <- intersect(main.par, rownames(rmaout.01$summary))

print(
  rmaout.01$summary[available.par, , drop = FALSE],
  digits = 3
)

if ("prob.mu" %in% rownames(rmaout.01$summary)) {
  cat(
    "\nPosterior probability P(mu < 0 | y) =",
    rmaout.01$summary["prob.mu", "mean"],
    "\n"
  )
}

if ("prob.new" %in% rownames(rmaout.01$summary)) {
  cat(
    "Posterior predictive probability P(delta.new < 0 | y) =",
    rmaout.01$summary["prob.new", "mean"],
    "\n"
  )
}

###

## MCMC収束診断

mcmc.out <- as.mcmc.list(rmaout.01)

# 主要パラメータの trace plots
coda::traceplot(mcmc.out[, c("mu", "tau")])

# Gelman-Rubin convergence diagnostic
print(
  coda::gelman.diag(
    mcmc.out[, c("mu", "tau")],
    autoburnin = FALSE,
    multivariate = FALSE
  )
)

# Effective sample sizes
print(
  coda::effectiveSize(
    mcmc.out[, c("mu", "tau")]
  )
)

# 全監視パラメータのR-hatとeffective sample size
if (all(c("Rhat", "n.eff") %in% colnames(rmaout.01$summary))) {

  convergence.summary <- rmaout.01$summary[
    ,
    c("Rhat", "n.eff"),
    drop = FALSE
  ]

  print(convergence.summary)

  finite.rhat <- convergence.summary[
    is.finite(convergence.summary[, "Rhat"]),
    "Rhat"
  ]

  if (length(finite.rhat) > 0) {
    cat(
      "\nMaximum R-hat among monitored quantities =",
      max(finite.rhat),
      "\n"
    )
  }
}

