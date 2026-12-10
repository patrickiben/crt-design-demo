// Finite-sample OLS operating characteristics. Trial fits use R's per-allocation QR factors.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;
struct FitPlan {
    std::vector<int> group;
    std::vector<double> mult, weight, q;
    int m=0, rank=0;
    double threshold=0, norm=0;
    FitPlan(SEXP obj) {
        if (Rf_isNull(obj)) return;
        List plan(obj); group=as<std::vector<int>>(plan["group"]); mult=as<std::vector<double>>(plan["mult"]);
        weight=as<std::vector<double>>(plan["weight"]); q=as<std::vector<double>>(plan["Q"]);
        m=weight.size();rank=q.size()/m; threshold=as<double>(plan["threshold"]);norm=as<double>(plan["norm"]);
    }
    void evaluate(const std::vector<double>& y, double delta, double* acc) const {
        if (!m) return;
        double b=0,sse=0,ybar[64]={};
        for (size_t j=0;j<group.size();++j) if(group[j]>=0)ybar[group[j]]+=y[j]*mult[j];
        for(int i=0;i<m;++i){b+=weight[i]*ybar[i];sse+=ybar[i]*ybar[i];}
        for(int j=0;j<rank;++j) {double v=0;for(int i=0;i<m;++i)v+=q[i+m*j]*ybar[i];sse-=v*v;}
        const double half=threshold*norm*std::sqrt(std::max(0.0,sse)/(m-rank)),err=b-delta,loss=err*err;
        acc[0]++;acc[1]+=err;acc[2]+=loss;acc[3]+=loss*loss;
        acc[4]+=(std::abs(err)<=half);acc[5]+=(std::abs(b)>half);
    }
};
// [[Rcpp::export]]
NumericVector fitted_trials(int reps, NumericMatrix arm, NumericMatrix sat, NumericMatrix inv, NumericMatrix g,
                            NumericVector baseline, IntegerVector nobs, NumericMatrix root,
                            List indexes,List cumulative,List fit_plans){
    int n=arm.nrow(),K=indexes.size(); if(n>64)stop("Increase response workspace");
    const int nc=4,nm=3,ns=6;
    NumericVector out(ns*nm*nc*K);out.attr("dim")=IntegerVector::create(ns,nm,nc,K);
    std::vector<std::vector<FitPlan>> plans(arm.ncol());
    for(int j=0;j<arm.ncol();++j){List row=fit_plans[j];for(int t=0;t<nm;++t)plans[j].emplace_back(row[t]);}
    std::vector<std::vector<int>>ids(K);
    std::vector<std::vector<double>>cdf(K),elog(n);
    for(int j=0;j<K;++j){ids[j]=as<std::vector<int>>(indexes[j]);cdf[j]=as<std::vector<double>>(cumulative[j]);}
    for(int i=0;i<n;++i)for(int y=0;y<=nobs[i];++y)elog[i].push_back(std::log((y+.5)/(nobs[i]-y+.5)));
    std::vector<double> z(n),base(n),disp(n),y(n);
    for(int r=0;r<reps;++r){
        for(int i=0;i<n;++i){z[i]=R::rnorm(0,1);base[i]=baseline[i];}
        for(int j=0;j<n;++j)for(int i=0;i<n;++i)base[i]+=root(i,j)*z[j];
        for(int d=0;d<K;++d){
            const int k=ids[d][std::lower_bound(cdf[d].begin(),cdf[d].end(),R::runif(0,1))-cdf[d].begin()]-1;
            std::fill(disp.begin(),disp.end(),0.0);
            for(int j=0;j<n;++j)for(int i=0;i<n;++i)if(arm(i,k)!=arm(j,k))disp[i]+=g(i,j)*base[j];
            for(int i=0;i<n;++i)disp[i]=sat(i,k)*(disp[i]*inv(i,k)-base[i]);
            for(int c=0;c<nc;++c){
                const double delta=c/2 ? std::log(.5) : 0, strength=c%2 ? .35 : 0;
                for(int i=0;i<n;++i){
                    double a=arm(i,k),eta=base[i]+delta*a+strength*(disp[i]+delta*sat(i,k)*(1-2*a));
                    int yy=static_cast<int>(R::rbinom(nobs[i],1/(1+std::exp(-eta))));y[i]=elog[i][yy];
                }
                for(int t=0;t<nm;++t)plans[k][t].evaluate(y,delta,&out[ns*(t+nm*(c+nc*d))]);
            }
        }
    }
    return out;
}
