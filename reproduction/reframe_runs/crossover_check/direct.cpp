// Repeated trials for the conditional site log odds ratio. Input columns index allocations.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
using namespace Rcpp;

static void blend_inputs(const double* arm, const double* kernel, const double* base,
                         const double* inv_exposure, const double* saturation,
                         int n, double* displacement) {
    std::fill(displacement, displacement+n, 0.0);
    for (int j=0; j<n; ++j) {
        const double* col=kernel+n*j;
        for (int i=0; i<n; ++i)
            if (arm[i]!=arm[j]) displacement[i]+=col[i]*base[j];
    }
    for (int i=0; i<n; ++i)
        displacement[i]=saturation[i]*(displacement[i]*inv_exposure[i]-base[i]);
}

// [[Rcpp::export]]
NumericVector check_eta(NumericVector a, NumericMatrix kernel, NumericVector base,
    NumericVector inv_e, NumericVector saturation, double delta, double strength) {
    const int n=a.size(); NumericVector displacement(n), eta(n);
    blend_inputs(a.begin(),kernel.begin(),base.begin(),inv_e.begin(),saturation.begin(),n,displacement.begin());
    for (int i=0; i<n; ++i)
        eta[i]=base[i]+delta*a[i]+strength*(displacement[i]+delta*saturation[i]*(1-2*a[i]));
    return eta;
}

// [[Rcpp::export]]
NumericVector run_batch(int pairs, NumericMatrix all_arm, NumericMatrix contrast,
    NumericMatrix inv_exposure, NumericMatrix saturation, NumericMatrix kernel,
    NumericMatrix covariance_root, NumericVector baseline, IntegerVector n_original,
    IntegerVector n_distinct, List indexes, List cumulative, NumericVector strengths) {
    const int n=baseline.size(), designs=indexes.size(), k=strengths.size();
    const double delta=std::log(0.5);
    NumericVector losses(pairs*designs*k*2), biases(losses.size());
    losses.attr("dim")=IntegerVector::create(pairs,designs,k,2);
    biases.attr("dim")=losses.attr("dim");
    std::vector< std::vector<int> > ids(designs);
    std::vector< std::vector<double> > cum(designs);
    for (int d=0; d<designs; ++d) {
        ids[d]=as<std::vector<int> >(indexes[d]);
        cum[d]=as<std::vector<double> >(cumulative[d]);
    }
    std::vector<double> base(n), z(n), displacement(n), intercept(n), slope(n);
    std::vector< std::vector<double> > elog_original(n), elog_distinct(n);
    for (int i=0; i<n; ++i) {
        for (int y=0; y<=n_original[i]; ++y)
            elog_original[i].push_back(std::log((y+.5)/(n_original[i]-y+.5)));
        for (int y=0; y<=n_distinct[i]; ++y)
            elog_distinct[i].push_back(std::log((y+.5)/(n_distinct[i]-y+.5)));
    }
    for (int r=0; r<pairs; ++r) {
        for (int j=0; j<n; ++j) z[j]=R::rnorm(0,1);
        std::copy(baseline.begin(),baseline.end(),base.begin());
        for (int j=0; j<n; ++j)
            for (int i=0; i<n; ++i) base[i]+=covariance_root(i,j)*z[j];
        for (int d=0; d<designs; ++d) {
            const double u=R::runif(0,1);
            const int ix=ids[d][std::lower_bound(cum[d].begin(),cum[d].end(),u)-cum[d].begin()]-1;
            const double* arm=all_arm.begin()+n*ix;
            const double* sat=saturation.begin()+n*ix;
            const double* weights=contrast.begin()+n*ix;
            blend_inputs(arm,kernel.begin(),base.data(),inv_exposure.begin()+n*ix,sat,n,displacement.data());
            for (int flip=0; flip<=1; ++flip) {
                const int sign=flip ? -1 : 1;
                for (int i=0; i<n; ++i) {
                    const double a=flip ? 1-arm[i] : arm[i];
                    intercept[i]=base[i]+delta*a;
                    slope[i]=displacement[i]+delta*sat[i]*(1-2*a);
                }
                for (int s=0; s<k; ++s) {
                    double est_o=0, est_d=0;
                    for (int i=0; i<n; ++i) {
                        const double p=1/(1+std::exp(-(intercept[i]+strengths[s]*slope[i])));
                        const int y=static_cast<int>(R::rbinom(n_distinct[i],p));
                        int full_y=y;
                        if (n_original[i]!=n_distinct[i])
                            full_y+=static_cast<int>(R::rbinom(n_original[i]-n_distinct[i],p));
                        est_o+=weights[i]*elog_original[i][full_y];
                        est_d+=weights[i]*elog_distinct[i][y];
                    }
                    const int off=r+pairs*(d+designs*s), offset_n=pairs*designs*k;
                    const double error_o=sign*est_o-delta, error_d=sign*est_d-delta;
                    losses[off]+=.5*error_o*error_o; losses[off+offset_n]+=.5*error_d*error_d;
                    biases[off]+=.5*error_o; biases[off+offset_n]+=.5*error_d;
                }
            }
        }
    }
    losses.attr("bias")=biases;
    return losses;
}
