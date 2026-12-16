# check_weeks.R
check_file <- function(fpath) {
  lines <- readLines(fpath, warn = FALSE)
  cleaned <- gsub('"', "", lines)
  cleaned <- gsub(",", ".", cleaned)
  vals <- as.numeric(cleaned[3:length(cleaned)])
  vals <- vals[!is.na(vals)]
  n_w <- floor(length(vals) / 168)
  return(n_w)
}

cat("PM10 KNN:", check_file("PM10/EAMA11-tendênciaKNN - Página1.csv"), "\n")
cat("PM10 MICE:", check_file("PM10/EAMA11-tendênciaMICE - Página1.csv"), "\n")
cat("PM10 SARIMAX:", check_file("PM10/EAMA11-tendênciaSARIMAX - Página1.csv"), "\n")

cat("PM25 KNN:", check_file("PM25/EAMA11-tendênciaKNN - Página1.csv"), "\n")
cat("PM25 MICE:", check_file("PM25/EAMA11-tendênciaMICE - Página1.csv"), "\n")
cat("PM25 SARIMAX:", check_file("PM25/EAMA11-tendênciaSARIMAX - Página1.csv"), "\n")
