scenario <- Sys.getenv("CRT_INPUT_SCENARIO")
stopifnot(scenario %in% c("control", "smear", "mass", "both"))
affected <- c(8L, 50L, 33L)
exam <- c(1077L, 1039L, 1400L)
old_positive <- c(409,359,1713)
old_total <- c(1077,2078,2800)
smear_positive <- c(419L,189L,885L)
stopifnot(all(v$N[affected]==2*exam), all(v$dens==v$N),
          max(abs(v$p0[affected]-old_positive/old_total)) < 1e-12,
          all(v$lat[affected]==c(-.2833,1.8417,.7758)),
          all(v$lon[affected]==c(30.6,31.3788,34.0147)))
if (scenario %in% c("smear", "both")) {
    v$p0[affected] <- smear_positive/exam
    b <- qlogis(v$p0)
}
if (scenario %in% c("mass", "both")) {
    mass <- v$dens
    mass[affected] <- exam
    stopifnot(sum(mass)==10281)
    C$G <- outer(mass,mass)/(C$Dfloor^2)
    diag(C$G) <- 0
    C$kappa <- 0.5*rowSums(C$G)
    stopifnot(all(C$kappa>0), max(abs(C$G-t(C$G)))==0)
}
