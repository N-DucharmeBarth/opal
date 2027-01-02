# The report of the Stock Synthesis run behind opaka_truth$em: numbers, catch and curves at age (ages 0 to 43), and
# the time series, for 1949 to 2023. Used by make-results.R.
read_em <- function(dir) {
  x <- readLines(file.path(dir, "Report.sso")); num <- function(l, from) as.numeric(strsplit(trimws(l), "\\s+")[[1]][from])
  years <- 1949:2023; f <- strsplit(trimws(x), "\\s+")
  pick <- function(test) Filter(test, f)
  n <- pick(function(v) length(v) == 56 && v[11] == "B" && v[12] %in% c("TIME") && v[8] %in% as.character(1949:2024))
  N <- t(vapply(n, function(v) as.numeric(v[13:56]), numeric(44)))[1:76, ] # the first table: numbers; the next has biomass
  rownames(N) <- vapply(n[1:76], `[`, "", 8)
  ts <- pick(function(v) length(v) %in% 28:30 && v[1] == "1" && v[3] == "TIME" && v[2] %in% as.character(1949:2024) && v[4] == "1")
  ts <- t(vapply(ts, function(v) as.numeric(v[c(2, 5, 7, 8, 13, 19, 21, 27)]), numeric(8)))
  colnames(ts) <- c("year", "bio", "ssb", "recruits", "dead1", "F1", "dead2", "F2")
  fac <- function(what, fl) as.numeric(pick(function(v) length(v) == 51 && v[1] == what && v[2] == fl && v[3] == "1949")[[1]][8:51])
  b <- x[(grep("^Biology_at_age_in_endyr", x) + 3):(grep("^Biology_at_age_in_endyr", x) + 46)]; b <- t(vapply(strsplit(trimws(b), "\\s+"), function(v) as.numeric(v[c(7, 12:20)]), numeric(10)))
  colnames(b) <- c("age", "len_beg", "len_mid", "sd_beg", "sd_mid", "wt_beg", "wt_mid", "len_mat", "age_mat", "matfec")
  ca <- function(fl) { k <- pick(function(v) length(v) > 50 && v[1] == "1" && v[2] == fl && v[6] == "dead" && v[11] == "TIME" && v[8] %in% years); t(vapply(k, function(v) as.numeric(tail(v, 44)), numeric(44))) }
  list(N = N, ts = ts, sel = lapply(1:3, function(k) fac("Asel2", k)), body = lapply(1:3, function(k) fac("bodywt", k)), bio = as.data.frame(b), catch = list(ca("1"), ca("2")))
}
