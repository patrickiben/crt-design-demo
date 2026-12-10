# Compare the roots across source-input assumptions, keeping the independently
# seeded batch as the Monte Carlo sampling unit. Run from the containing directory.
scenarios <- c("control","smear","mass","both")
keys <- c("structure","design_site","design_cluster")
read_cells <- function(scenario) {
    q <- read.csv(file.path(scenario,"crossing_brackets.csv"))
    q <- subset(q,denom=="distinct_children")
    stopifnot(nrow(q)==54L, !anyDuplicated(q[keys]))
    batch <- read.csv(file.path(scenario,"production_batches.csv.gz"))
    batch <- subset(batch,denom=="distinct_children")
    read_one <- function(i) {
        row <- q[i,]
        prefix <- paste(row$structure,row$design_site,row$design_cluster)
        if (row$raw_changes!=1L) return(NULL)
        trial <- batch[batch$structure==row$structure,]
        loss <- function(design,c) {
            d <- trial[trial$design==design & abs(trial$strength-c)<1e-10,]
            d <- d[order(d$batch),]
            stopifnot(identical(d$batch,1:100))
            d$mse
        }
        paired <- function(c) loss(row$design_site,c)-loss(row$design_cluster,c)
        left <- as.numeric(row$raw_left); right <- as.numeric(row$raw_right)
        d1 <- paired(left); d2 <- paired(right)
        lo <- mean(d1); hi <- mean(d2)
        root <- left - (right-left)*lo/(hi-lo)
        stopifnot(abs(root-as.numeric(row$linear_descriptive_root))<1e-12)
        influence <- (right-left)*(-hi*(d1-lo)+lo*(d2-hi))/(hi-lo)^2
        list(key=prefix,root=root,se=sd(influence)/10,influence=influence)
    }
    values <- Filter(Negate(is.null),lapply(seq_len(nrow(q)),read_one))
    names(values) <- vapply(values,"[[","","key")
    list(brackets=q,values=values)
}
data <- setNames(lapply(scenarios,read_cells),scenarios)
rows <- list()
for (scenario in scenarios) {
    current <- data[[scenario]]
    for (i in seq_len(nrow(current$brackets))) {
        row <- current$brackets[i,]
        ky <- paste(row$structure,row$design_site,row$design_cluster)
        a <- current$values[[ky]]; b <- data$control$values[[ky]]
        delta <- if (is.null(a) || is.null(b)) NA_real_ else a$root-b$root
        se <- if (!is.finite(delta)) NA_real_ else sd(a$influence-b$influence)/10
        rows[[length(rows)+1L]] <- data.frame(row[keys],scenario,raw_changes=row$raw_changes,
            supported_change=row$simultaneous_negative_to_positive_only,
            simultaneous_left=row$simultaneous_left,simultaneous_right=row$simultaneous_right,
            root=if (is.null(a)) NA_real_ else a$root,root_mcse=if (is.null(a)) NA_real_ else a$se,
            shift=delta,shift_mcse=se,lower=delta-qt(.975,99)*se,upper=delta+qt(.975,99)*se)
    }
}
rows <- do.call(rbind,rows)
write.csv(rows,"comparison.csv",row.names=FALSE,na="")
aggregate_rows <- lapply(split(rows,rows$scenario),function(d)
    data.frame(scenario=d$scenario[1],n=nrow(d),single=sum(d$raw_changes==1),
               supported=sum(d$supported_change),first=min(d$root,na.rm=TRUE),
               last=max(d$root,na.rm=TRUE),min_shift=min(d$shift,na.rm=TRUE),
               max_shift=max(d$shift,na.rm=TRUE),max_mcse=max(d$root_mcse,na.rm=TRUE),
               largest_bracket=max(d$simultaneous_right-d$simultaneous_left,na.rm=TRUE)))
overview <- do.call(rbind,aggregate_rows)
write.csv(overview,"summary.csv",row.names=FALSE)
print(overview,row.names=FALSE)
