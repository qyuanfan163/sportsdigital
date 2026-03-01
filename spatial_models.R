
data_dir <- "."
panel_file <- file.path(data_dir, "data.csv")
w_file     <- file.path(data_dir, "W_rowstd.csv") 

req_pkgs <- c("spdep", "splm", "plm")
opt_pkgs <- c("SDPDmod")
missing_req <- req_pkgs[!vapply(req_pkgs, requireNamespace, logical(1), quietly = TRUE)]
suppressPackageStartupMessages({
  library(spdep)
  library(splm)
  library(plm)
})

dat <- read.csv(panel_file, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
A   <- as.matrix(read.csv(adj_file, row.names = 1, check.names = FALSE, fileEncoding = "UTF-8-BOM"))
W_row <- as.matrix(read.csv(w_file, row.names = 1, check.names = FALSE, fileEncoding = "UTF-8-BOM"))
prov_map <- read.csv(prov_file, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")

A <- apply(A, 2, as.numeric)
A <- matrix(A, nrow = nrow(read.csv(adj_file, row.names = 1, check.names = FALSE)), byrow = FALSE,
            dimnames = list(rownames(read.csv(adj_file, row.names = 1, check.names = FALSE)),
                            colnames(read.csv(adj_file, row.names = 1, check.names = FALSE))))

A_raw <- read.csv(adj_file, row.names = 1, check.names = FALSE, fileEncoding = "UTF-8-BOM")
A <- as.matrix(A_raw)
storage.mode(A) <- "numeric"

W_raw <- read.csv(w_file, row.names = 1, check.names = FALSE, fileEncoding = "UTF-8-BOM")
W_row <- as.matrix(W_raw)
storage.mode(W_row) <- "numeric"

province_order <- rownames(A)
dat$province <- factor(dat$province, levels = province_order, ordered = TRUE)
dat <- dat[order(dat$year, dat$province), ]
stopifnot(nrow(dat) == 31 * 11)
tab_check <- table(dat$year)

listw_W <- mat2listw(A, style = "W", zero.policy = TRUE)
listw_B <- mat2listw(A, style = "B", zero.policy = TRUE)

desc_vars <- c("lnPSDCI","lnPDECI","lnGDPpc","Urban","lnPopDen","lnFDIshr","lnRoadDen","lnFiber","ISU","HC","Tech")
desc_tbl <- data.frame(
  Variable = desc_vars,
  Mean = sapply(dat[desc_vars], mean, na.rm = TRUE),
  SD   = sapply(dat[desc_vars], sd, na.rm = TRUE),
  Min  = sapply(dat[desc_vars], min, na.rm = TRUE),
  Max  = sapply(dat[desc_vars], max, na.rm = TRUE),
  Obs  = nrow(dat)
)
print(desc_tbl)

moran_year <- do.call(rbind, lapply(sort(unique(dat$year)), function(yy) {
  dyy <- dat[dat$year == yy, ]
  dyy <- dyy[match(province_order, dyy$province), ]
  m1 <- moran.test(dyy$lnPSDCI, listw_W, zero.policy = TRUE)
  m2 <- moran.test(dyy$lnPDECI, listw_W, zero.policy = TRUE)
  data.frame(
    year = yy,
    I_lnPSDCI = unname(m1$estimate["Moran I statistic"]),
    p_lnPSDCI = m1$p.value,
    I_lnPDECI = unname(m2$estimate["Moran I statistic"]),
    p_lnPDECI = m2$p.value
  )
}))

pdata <- pdata.frame(dat, index = c("province","year"), drop.index = FALSE)

f_base <- lnPSDCI ~ lnPDECI + lnGDPpc + Urban + lnPopDen + lnFDIshr + lnRoadDen

fit_sar <- try(
  spml(f_base, data = pdata, listw = listw_W,
       model = "within", effect = "twoways",
       lag = TRUE, spatial.error = "none"),
  silent = TRUE
)

fit_sem <- try(
  spml(f_base, data = pdata, listw = listw_W,
       model = "within", effect = "twoways",
       lag = FALSE, spatial.error = "b"),
  silent = TRUE
)

fit_sdm <- try(
  spml(f_base, data = pdata, listw = listw_W,
       model = "within", effect = "twoways",
       lag = TRUE, spatial.error = "none",
       Durbin = TRUE),
  silent = TRUE
)

extract_coefs <- function(obj, model_name) {
  if (inherits(obj, "try-error")) return(NULL)
  sm <- summary(obj)
  co <- sm$CoefTable
  if (is.null(co)) co <- sm$coefficients
  if (is.null(co)) return(NULL)
  out <- as.data.frame(co)
  out$term <- rownames(out)
  out$model <- model_name
  rownames(out) <- NULL
  out
}
coef_tbl <- do.call(rbind, Filter(Negate(is.null), list(
  extract_coefs(fit_sdm, "Static SDM"),
  extract_coefs(fit_sar, "Static SAR"),
  extract_coefs(fit_sem, "Static SEM")
)))

