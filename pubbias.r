# 「出版バイアスとアウトカム報告バイアス」
#  古川知志雄（横浜国立大学），野間久史（統計数理研究所）
#  2026年7月8日

#  論文中の事例データの解析を再現するためのRプログラムです。

###

## 必要なパッケージの読み込み

library("metafor")
library("meta")
library("metasens")

###

## 事例データセット：心筋梗塞後のマグネシウム静注に関するランダム化比較試験のメタアナリシス

rc <- c(2, 7, 14, 1, 3, 11, 9, 4, 8, 118, 12, 2103, 17, 8, 3, 0, 18, 10, 1, 472, 134, 3)
rm <- c(1, 2, 4, 1, 1, 6, 1, 2, 10, 90, 5, 2216, 4, 4, 3, 1, 6, 2, 0, 475, 101, 1)
nc <- c(36, 93, 74, 46, 23, 81, 53, 25, 148, 1157, 102, 29039, 98, 122, 38, 30, 181, 50, 75, 3100, 1488, 91)
nm <- c(40, 92, 56, 48, 25, 81, 50, 21, 150, 1159, 125, 29011, 96, 130, 40, 31, 169, 50, 75, 3113, 1691, 89)

study <- c("Morton", "Smith", "Rasmussen", "Abraham", "Ceremuzynski", "Singh", "Shechter", "Shechter", "Feldstedt", "Woods",
  "Wu", "ISIS-4", "Shechter", "Thorgersen", "Bhargava", "Urek", "Raghu", "Gyamiaini", "Santoro", "MAGIC", "Zhu", "Nakashima")

year <- c(1984, 1986, 1986, 1987, 1989, 1990, 1990, 1991, 1991, 1992,
  1992, 1995, 1995, 1995, 1995, 1996, 1999, 2000, 2000, 2000, 2002, 2004)

madata <- data.frame(
  study = study,
  year = year,
  rm = rm,
  nm = nm,
  rc = rc,
  nc = nc
)

madata$studlab <- paste0(madata$study, " (", madata$year, ")")



####
####

# metafor packageによる頻度論的解析

## ai: magnesium arm deaths
## bi: magnesium arm non-deaths
## ci: control arm deaths
## di: control arm non-deaths

dat_es <- escalc(
  measure = "OR",
  ai = rm,
  bi = nm - rm,
  ci = rc,
  di = nc - rc,
  data = madata,
  add = 0.5,
  to = "only0"
)		# add = 0.5, to = "only0" は，0セルを含む研究にのみ 0.5 の連続性補正を加える指定．

dat_es$sei <- sqrt(dat_es$vi)
dat_es$OR <- exp(dat_es$yi)
dat_es$OR_ci_lb <- exp(dat_es$yi - 1.96 * dat_es$sei)
dat_es$OR_ci_ub <- exp(dat_es$yi + 1.96 * dat_es$sei)



## 固定効果モデル

fit_fe <- rma(
  yi = yi,
  vi = vi,
  data = dat_es,
  method = "FE"
)

summary(fit_fe)


## 変量効果モデル（REML法による解析）

fit_re <- rma(
  yi = yi,
  vi = vi,
  data = dat_es,
  method = "REML"
)

summary(fit_re)


## フォレストプロット（変量効果モデル）

forest(
  fit_re,
  slab = dat_es$studlab,
  atransf = exp,
  refline = 0,
  xlab = "Odds ratio for death: magnesium vs control",
  at = log(c(0.1, 0.25, 0.5, 1, 2, 4)),
  mlab = "Random-effects model (REML)"
)


## ファンネルプロット

funnel(
  fit_re,
  yaxis = "sei",
  xlab = "Log odds ratio",
  ylab = "Standard error",
  main = "Funnel plot: magnesium trials"
)

abline(v = 0, lty = 2)


## Egger検定

regtest(
  fit_re,
  model = "lm",
  predictor = "sei",
  ret.fit = TRUE
)


## Begg の順位相関検定

ranktest(fit_re)



## Trim-and-fill法

tf <- trimfill(
  fit_re,
  side = "right"
)	# このデータでは，有害方向・無効方向の研究が右側に欠けているとみなすため，side="right" を明示しておく．

summary(tf)

funnel(
  tf,
  yaxis = "sei",
  xlab = "Log odds ratio",
  ylab = "Standard error",
  main = "Trim-and-fill funnel plot"
)	# Trim-and-fill後のファンネルプロット

abline(v = 0, lty = 2)


## Copasの選択モデルによる感度解析

m_from_metafor <- metagen(
  TE = dat_es$yi,
  seTE = sqrt(dat_es$vi),
  studlab = dat_es$studlab,
  sm = "OR",
  method.tau = "REML",
  common = TRUE,
  random = TRUE,
  backtransf = TRUE,
  title = "Magnesium trials"
)

cop <- copas(
  m_from_metafor,
  left = FALSE,   # missing studies expected on right side
  ngrid = 30,
  silent = FALSE,
  warn = -1
)

print(cop)
summary(cop)
plot(cop)

