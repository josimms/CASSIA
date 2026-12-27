# Builds data/Hyde_weather_CASSIA.RData (object `data_format`): Hyytiälä daily weather 2005-2023 with
# complete SMEAR II PAR and soil drivers (TSA, TSB, MB). Run from the package root (needs the digest package):
#   Rscript data-raw/Hyde_weather_CASSIA.R
#
# Input: data-raw/Hyde_weather_CASSIA.csv, built outside this package by the TESSERA-AEI framework
# (catalogue dataset `cassia-hyde-weather-smear-v2`; scripts build_hyde_weather_smear.py, 2026-11-29, and
# build_soil_moisture.py, 2026-12-27) from
#   - this package's previous data_format (data-raw/Hyytiala.R): T, Rain, CO2, RH, VPD, fAPAR unchanged;
#   - SMEAR II daily means (Hari and Kulmala 2005, Boreal Env. Res. 10, 315-322):
#       PAR = HYY_RAD.PAR (umol m-2 s-1) x 0.0864 = mol m-2 d-1; days with status missing or poor treated as
#             missing (PAR varies through the day) and filled by linear interpolation;
#       TSA = HYY_SOIL.tsoil_5, TSB = HYY_SOIL.tsoil_10, MB = HYY_SOIL.wsoil_B1 (the mapping of
#             R/Hyytiala_Weather_Fast.R); every measured day used, status poor included (soil temperature
#             and moisture vary slowly). Gaps filled in this order:
#         TSA: regression on tsoil_A   (tsoil_5  = 0.995 tsoil_A  - 0.129, n 3161, r 0.998, residual sd 0.32 degC),
#              then gaps <= 7 days interpolated, then day-of-year mean;
#         TSB: regression on tsoil_B1  (tsoil_10 = 1.019 tsoil_B1 - 0.021, n 2988, r 0.998, residual sd 0.30 degC),
#              then the same;
#         MB until 2017-12-31: gaps <= 7 days interpolated, 18 remaining days day-of-year mean.
#         MB from 2018-01-01 (changed 2026-12-27; full account: cassia.md section 12, in TESSERA_AEI_documentation/ of the
#         CASSIA_ORCHIMIC repository):
#           - missing until 2022-10-10 (877 days): regression on the SMEAR II probes near pit 50 in the organic layer, at 10 and at
#             25 cm: MB = -0.1217 + 0.0269 wsoil_humus_p50 + 0.3130 wsoil_B1_p50 + 1.3050 wsoil_B2_p50 (fitted on the 867 days
#             2018-01-01 to 2021-05-28 with all measured; r 0.96, residual sd 0.028 m3 m-3). Before: regression on wsoil_30
#             (r 0.62, residual sd 0.077);
#           - from 2022-10-11: SMEAR II replaced the wsoil_B1 probes and the new ones read lower in wet soil. Readings scaled to the
#             old level, MB = 0.0699 + 1.2866 wsoil_B1, by matching mean and standard deviation through the ICOS 10 cm probes
#             (FLUXNET product FI-Hyy). Error against pit 50, not used in the scaling: 0.153 before, 0.031 m3 m-3 after (174 days);
#           - 7 remaining days in 2023: linear interpolation.
#     The previous data_format had TSA/TSB missing on 4604 days (2005-2016) and MB on 869 days (2018-2022);
#     CASSIA's root growth is 0 on days with NA soil drivers, so it was switched off in those years.
# data-raw/Hyde_weather_CASSIA_fill.csv records, per day and driver (PAR, TSA, TSB, MB), whether the value
# was measured or how it was filled. Fingerprints (sha256, line endings normalised to LF) are checked below.

files <- c("data-raw/Hyde_weather_CASSIA.csv" = "9942efd65f16178577c0a4cc0a6a2c7e016830d262f1bad6fe99deced391675d",
           "data-raw/Hyde_weather_CASSIA_fill.csv" = "46fbdf80554b338dacd707c56c82e68b532706f15fb7dcc71268e35afb16f995")
for (f in names(files)) {
  bytes <- readBin(f, "raw", file.info(f)$size)
  bytes <- bytes[bytes != as.raw(13)]  # LF line endings, whatever git checked out
  if (digest::digest(bytes, algo = "sha256", serialize = FALSE) != files[[f]]) stop(f, ": fingerprint differs")
}

data_format <- read.csv("data-raw/Hyde_weather_CASSIA.csv")
data_format$Date <- as.Date(data_format$Date)
data_format[names(data_format) != "Date"] <- lapply(data_format[names(data_format) != "Date"], as.numeric)
stopifnot(identical(names(data_format), c("Date", "T", "TSA", "TSB", "MB", "Rain", "PAR", "CO2", "RH", "VPD", "fAPAR")),
          nrow(data_format) == as.integer(as.Date("2023-12-31") - as.Date("2005-01-01")) + 1,
          !anyNA(data_format[c("T", "TSA", "TSB", "MB", "Rain", "PAR", "VPD", "fAPAR")]))

save(data_format, file = "data/Hyde_weather_CASSIA.RData")
