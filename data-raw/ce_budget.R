# Build `ce_budget` from the 2025 Consumer Expenditure Survey (CE)
# Interview public-use microdata (PUMD), Bureau of Labor Statistics.
#
# Source:  https://www.bls.gov/cex/pumd_data.htm  (Interview, CSV,
#          https://www.bls.gov/cex/pumd/data/csv/intrvw25.zip, 39.8 MB)
# Licence: BLS material is in the public domain; BLS asks that it be cited
#          as the source (https://www.bls.gov/opub/copyright-information.htm).
# Dictionary: https://www.bls.gov/cex/pumd/ce-pumd-interview-diary-dictionary.xlsx
#
# Run from the package root:  Rscript data-raw/ce_budget.R
# BLS refuses automated downloads that do not identify the requester. Either
# download intrvw25.zip in a browser and set CE_ZIP to its path, or set
# BLS_USER_AGENT to a User-Agent string that includes your contact e-mail
# (BLS's request for automated access) and let the script download it.
#
# Unit of analysis: one row per interview of a consumer unit (CU, roughly a
# household), with up to four quarterly interviews per CU. The 2025 package
# holds interviews from February 2025 to March 2026; BLS omits October and
# November 2025 (lapse in federal appropriations). Spending in an
# interview covers the three months before it: each category is the sum of
# its "PQ" (previous calendar quarter) and "CQ" (current calendar quarter)
# parts.

zip_path <- Sys.getenv("CE_ZIP", unset = "")
if (!nzchar(zip_path)) {
  ua <- Sys.getenv("BLS_USER_AGENT", unset = "")
  if (!nzchar(ua)) {
    stop("Set CE_ZIP to a downloaded intrvw25.zip, or BLS_USER_AGENT to a ",
         "User-Agent with your contact e-mail.", call. = FALSE)
  }
  zip_path <- tempfile(fileext = ".zip")
  old <- options(HTTPUserAgent = ua)
  utils::download.file(
    "https://www.bls.gov/cex/pumd/data/csv/intrvw25.zip", zip_path,
    mode = "wb"
  )
  options(old)
}

files <- utils::unzip(zip_path, list = TRUE)$Name
fmli <- grep("(^|/)fmli[0-9]+x?\\.csv$", files, value = TRUE,
             ignore.case = TRUE)
if (!length(fmli)) stop("No FMLI files found in ", zip_path, call. = FALSE)
exdir <- tempfile("ce")
utils::unzip(zip_path, files = fmli, exdir = exdir, junkpaths = TRUE)

cols <- c("NEWID", "CUID", "INTERI", "QINTRVMO", "QINTRVYR",
          "GROCERPQ", "GROCERCQ", "HOUSPQ", "HOUSCQ", "TRANSPQ", "TRANSCQ",
          "TOTEXPPQ", "TOTEXPCQ", "FAM_SIZE", "AGE_REF", "PERSLT18",
          "NO_EARNR", "EDUC_REF", "BLS_URBN", "REGION", "FINCBTXM", "VEHQ",
          "FINLWT21")
rd <- function(f) {
  x <- utils::read.csv(file.path(exdir, basename(f)),
                       colClasses = "character")
  names(x) <- toupper(names(x))
  miss <- setdiff(cols, names(x))
  if (length(miss)) {
    stop(basename(f), " lacks ", paste(miss, collapse = ", "), call. = FALSE)
  }
  x[, cols]
}
d <- do.call(rbind, lapply(fmli, rd))
d <- d[!duplicated(d$NEWID), ]
num <- function(x) suppressWarnings(as.numeric(x))

spend <- function(v) num(d[[paste0(v, "PQ")]]) + num(d[[paste0(v, "CQ")]])
total <- spend("TOTEXP")
food <- spend("GROCER")
housing <- spend("HOUS")
transport <- spend("TRANS")

ok <- is.finite(total) & total > 0 & is.finite(food) & is.finite(housing) &
  is.finite(transport) & food >= 0 & housing >= 0 & transport >= 0 &
  food + housing + transport <= total
d <- d[ok, ]
total <- total[ok]

educ <- as.integer(d$EDUC_REF)
region <- factor(num(d$REGION), levels = 1:4,
                 labels = c("Northeast", "Midwest", "South", "West"))
income <- num(d$FINCBTXM)

ce <- data.frame(
  cu = d$CUID,
  interview = as.integer(d$INTERI),
  year = as.integer(d$QINTRVYR),
  month = as.integer(d$QINTRVMO),
  w_food = food[ok] / total,
  w_housing = housing[ok] / total,
  w_transport = transport[ok] / total,
  log_exp = log(total),
  log_size = log(num(d$FAM_SIZE)),
  children = as.integer(d$PERSLT18),
  earners = as.integer(d$NO_EARNR),
  vehicles = as.integer(d$VEHQ),
  age_ref = as.integer(d$AGE_REF),
  college = ifelse(is.na(educ), NA, as.integer(educ >= 15L)),
  rural = as.integer(d$BLS_URBN == "2"),
  region = region,
  log_income = log(ifelse(is.finite(income) & income > 0, income, NA)),
  weight = num(d$FINLWT21)
)
need <- setdiff(names(ce), c("region", "log_income"))
ce <- ce[stats::complete.cases(ce[, need]), ]

# Keep CUs with at least two usable interviews (a selection: say so), then
# a random subset of them to keep the file small.
n_int <- table(ce$cu)
ce <- ce[ce$cu %in% names(n_int)[n_int >= 2L], ]
set.seed(20252)
cus <- sort(unique(ce$cu))
keep <- sort(sample(cus, min(1000L, length(cus))))
ce <- ce[ce$cu %in% keep, ]
ce$cu <- match(ce$cu, keep)
ce <- ce[order(ce$cu, ce$interview), ]

# Unit-level versions of the CU characteristics (their values at the CU's
# first interview in the subset), for membership models with group_var.
first <- !duplicated(ce$cu)
ce$age_first <- ce$age_ref[first][ce$cu]
ce$region <- ce$region[first][ce$cu]
ce$rural <- ce$rural[first][ce$cu]
ce$cu_weight <- as.numeric(tapply(ce$weight, ce$cu, mean))[ce$cu]
rownames(ce) <- NULL

ce_budget <- ce
usethis::use_data(ce_budget, overwrite = TRUE, compress = "xz")
