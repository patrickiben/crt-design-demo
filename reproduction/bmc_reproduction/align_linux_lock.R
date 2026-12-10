# Install the released package versions in the native lock onto the verified Linux snapshot.
# GNU/Linux binary URLs are pinned to dated Posit repositories for Ubuntu 24.04 on arm64.
stopifnot(getRversion() == "4.6.0")
lock <- jsonlite::fromJSON(commandArgs(trailingOnly=TRUE)[1],simplifyVector=FALSE)$Packages
wanted <- vapply(lock,function(x) x$Version,character(1))
available <- installed.packages()
missing <- setdiff(names(wanted),rownames(available))
different <- names(wanted)[names(wanted) %in% rownames(available) & wanted != available[match(names(wanted),rownames(available)),"Version"]]
todo <- union(missing,different)
repos <- paste0("https://p3m.dev/cran/",c("2026-05-05","2026-05-07","2026-04-28","2026-06-23"),"/bin/linux/noble-aarch64/4.6")
options(repos=c(CRAN=repos[1]))
catalogues <- lapply(repos, function(repo) available.packages(contriburl=contrib.url(repo,"source"),filters=list()))
# Install any extra binary dependencies needed by packages that were absent in the base image.
if (length(missing)) install.packages(missing,repos=repos[1],Ncpus=1L)
for (name in todo) {
  v <- wanted[[name]]
  locations <- which(vapply(catalogues,function(x) name %in% rownames(x) && x[name,"Version"]==v,logical(1)))
  if(length(locations)) {
    location <- repos[locations[1]]
    install.packages(name,repos=location,dependencies=FALSE,Ncpus=1L)
  } else {
    url <- sprintf("%s/src/contrib/Archive/%s/%s_%s.tar.gz",repos[length(repos)],name,name,v)
    install.packages(url,repos=NULL,type="source")
  }
}
final <- installed.packages()
stopifnot(all(names(wanted) %in% rownames(final)), all(final[names(wanted),"Version"]==wanted))
cat("Authenticated versions for",length(wanted),"locked R packages.\n")
