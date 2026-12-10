# Recovered 2026-12-02 from the session record: the shell command (Rscript -e) that wrote
# check2/boundary_censored_cluster_replicates.txt at 18:46 UTC. Run from the reframe folder:
#   Rscript check2/boundary_censored_cluster_replicates.R > check2/boundary_censored_cluster_replicates.txt 2>&1
f<-c("step1/out/step1_icc_objectives_site_ladder_nrep1500.csv","step2/out/step2_cluster_spatial_spatial_range10_nrep1500.csv","step2/out/step2_cluster_spatial_spatial_range50_nrep1500.csv"); d<-do.call(rbind,lapply(f,function(x) read.csv(x)[,c("pool","estimator","n_cl")])); d<-d[d$estimator=="corezone",]; a<-aggregate(n_cl~pool,d,function(x) sprintf("%d to %d", min(x), max(x))); print(a,row.names=FALSE)
