#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;
// The objective uses the opposite-arm fraction of each site's incident gravity.
static double exposure(const NumericVector& arm, const NumericVector& treated,
                       const NumericVector& total, int j=-1, int k=-1,
                       const NumericMatrix* g=nullptr) {
    double z=0.0;
    for(int i=0;i<arm.size();++i){
        double tr=treated[i];
        double a=arm[i];
        if(j>=0){tr+=(*g)(i,k)-(*g)(i,j); if(i==j||i==k)a=1-a;}
        double frac=a>0.5 ? 1-tr/total[i] : tr/total[i];
        z+=1-std::exp(-2*frac);
    }
    return z/arm.size();
}
// [[Rcpp::export]]
NumericMatrix improve_allocations(NumericMatrix starts, NumericMatrix g, NumericMatrix covar,
                                  IntegerVector strat) {
    const int n=g.nrow(); NumericMatrix out=clone(starts); NumericVector total(n);
    for(int j=0;j<n;++j)for(int i=0;i<n;++i)total[i]+=g(i,j);
    for(int col=0;col<out.ncol();++col){
        NumericVector a(n); for (int i=0;i<n;++i) a[i]=out(i,col); NumericVector tr(n);
        double nt=sum(a), nc=n-nt, coeff=1/nt+1/nc, d0=0,d1=0;
        for(int j=0;j<n;++j){
            for(int i=0;i<n;++i)tr[i]+=g(i,j)*a[j];
            d0+=covar(j,0)*(a[j]/nt-(1-a[j])/nc);
            d1+=covar(j,1)*(a[j]/nt-(1-a[j])/nc);
        }
        const double lim=std::abs(d0)+std::abs(d1)+1.e-12;
        double best=exposure(a,tr,total);
        for(int step=0;step<200;++step){
            int from=-1,to=-1; double best0=0,best1=0;
            for(int j=0;j<n;++j) if(a[j]>0.5)
                for(int k=0;k<n;++k)if(a[k]<0.5 && strat[j]==strat[k]){
                    double x=d0+coeff*(covar(k,0)-covar(j,0));
                    double y=d1+coeff*(covar(k,1)-covar(j,1));
                    if(std::abs(x)+std::abs(y)>lim)continue;
                    double value=exposure(a,tr,total,j,k,&g);
                    if(value < best-1.e-12){best=value;from=j;to=k;best0=x;best1=y;}
                }
            if(from<0)break;
            for(int i=0;i<n;++i)tr[i]+=g(i,to)-g(i,from);
            a[from]=0;a[to]=1;d0=best0;d1=best1;
            if(step==199)stop("Iteration limit");
        }
        out(_,col)=a;
    }
    return out;
}
