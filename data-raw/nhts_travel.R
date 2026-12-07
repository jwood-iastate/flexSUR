# Build `nhts_travel` from the 2025 National Household Travel Survey (NHTS)
# public-use files (Federal Highway Administration).
#
# Source:  https://nhts.ornl.gov/downloads  ("2025 NHTS Datasets", CSV,
#          media/2025/download/csv.zip, 15.4 MB)
# Licence: listed on data.gov (catalog.data.gov/dataset/
#          national-household-travel-survey) as a U.S. Government Work,
#          https://www.usa.gov/government-works (public domain in the US).
# Codebook: https://nhts.ornl.gov/media/2025/doc/codebook.xlsx
#
# Run from the package root:  Rscript data-raw/nhts_travel.R
# Set NHTS_ZIP to the path of an already downloaded csv.zip to skip the
# download.
#
# Unit of analysis: one row per adult (18+) who made at least one trip on
# the assigned travel day, nested in households. Conditioning on positive
# travel is a selection (non-travellers are dropped); say so when using it.

zip_path <- Sys.getenv("NHTS_ZIP", unset = "")
if (!nzchar(zip_path)) {
  zip_path <- tempfile(fileext = ".zip")
  utils::download.file(
    "https://nhts.ornl.gov/media/2025/download/csv.zip", zip_path,
    mode = "wb"
  )
}
exdir <- tempfile("nhts")
utils::unzip(zip_path, files = c("perpub.csv", "trippub.csv", "hhpub.csv"),
             exdir = exdir, junkpaths = TRUE)
rd <- function(f, cols) {
  x <- utils::read.csv(file.path(exdir, f), colClasses = "character")
  x[, cols, drop = FALSE]
}

per <- rd("perpub.csv", c("HOUSEID", "PERSONID", "R_AGE_IMP", "R_SEX_IMP",
                          "WORKER", "DRIVER", "EDUC", "WTPERFIN"))
hh <- rd("hhpub.csv", c("HOUSEID", "TRAVDAY", "HHSIZE", "HHVEHCNT",
                        "DRVRCNT", "HHFAMINC", "URBRUR", "RAIL", "CENSUS_R",
                        "WTHHFIN"))
trip <- rd("trippub.csv", c("HOUSEID", "PERSONID", "TRPMILES", "TRVLCMIN",
                            "TRPTRANS"))

# Trips: daily person-miles and travel minutes. Persons with any trip of
# unknown duration (TRVLCMIN < 0) or by airplane (TRPTRANS 14, which
# dominates distance) are dropped.
trip$miles <- as.numeric(trip$TRPMILES)
trip$mins <- as.numeric(trip$TRVLCMIN)
trip$key <- paste(trip$HOUSEID, trip$PERSONID)
bad <- unique(trip$key[trip$mins < 0 | trip$miles < 0 |
                         as.integer(trip$TRPTRANS) == 14L])
trip <- trip[!trip$key %in% bad, ]
agg <- data.frame(
  key = names(tapply(trip$miles, trip$key, sum)),
  miles = as.numeric(tapply(trip$miles, trip$key, sum)),
  minutes = as.numeric(tapply(trip$mins, trip$key, sum)),
  trips = as.integer(tapply(trip$mins, trip$key, length))
)
agg <- agg[agg$miles > 0 & agg$minutes > 0, ]

per$key <- paste(per$HOUSEID, per$PERSONID)
d <- merge(per, agg, by = "key")
d <- merge(d, hh, by = "HOUSEID")
d$age <- as.integer(d$R_AGE_IMP)     # 92 codes "89 and older"
d <- d[d$age >= 18L, ]

# Household income: midpoints (thousands of dollars) of the HHFAMINC
# brackets; the open top bracket ($200,000+) is set to 250.
inc_mid <- c(5, 12.5, 20, 30, 42.5, 62.5, 87.5, 112.5, 137.5, 175, 250)
inc <- as.integer(d$HHFAMINC)
d$income <- ifelse(inc >= 1L & inc <= 11L, inc_mid[pmax(inc, 1L)], NA)

nhts_travel <- data.frame(
  household = as.integer(factor(d$HOUSEID)),
  person = as.integer(d$PERSONID),
  log_miles = log(d$miles),
  log_minutes = log(d$minutes),
  trips = d$trips,
  age = pmin(d$age, 89L),
  female = as.integer(d$R_SEX_IMP == "02"),
  worker = as.integer(d$WORKER == "01"),
  driver = as.integer(d$DRIVER == "01"),
  college = ifelse(as.integer(d$EDUC) > 0L,
                   as.integer(as.integer(d$EDUC) >= 6L), NA),
  weekend = as.integer(d$TRAVDAY %in% c("01", "07")),
  hh_size = as.integer(d$HHSIZE),
  hh_vehicles = as.integer(d$HHVEHCNT),
  hh_drivers = as.integer(d$DRVRCNT),
  income = d$income,
  rural = as.integer(d$URBRUR == "02"),
  rail = as.integer(d$RAIL == "01"),
  region = factor(as.integer(d$CENSUS_R), levels = 1:4,
                  labels = c("Northeast", "Midwest", "South", "West")),
  weight = as.numeric(d$WTPERFIN),
  hh_weight = as.numeric(d$WTHHFIN)
)
nhts_travel <- nhts_travel[stats::complete.cases(nhts_travel), ]

# A random subset of households keeps the file small. All eligible adults
# of a sampled household are kept.
set.seed(20251)
hh_ids <- sort(unique(nhts_travel$household))
keep <- sort(sample(hh_ids, 1500L))
nhts_travel <- nhts_travel[nhts_travel$household %in% keep, ]
nhts_travel$household <- match(nhts_travel$household, keep)
nhts_travel <- nhts_travel[order(nhts_travel$household,
                                 nhts_travel$person), ]
rownames(nhts_travel) <- NULL

usethis::use_data(nhts_travel, overwrite = TRUE, compress = "xz")
