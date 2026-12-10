#include <Rcpp.h>
using namespace Rcpp;
// [[Rcpp::export]]
List risk_pair(NumericMatrix d, NumericVector f, LogicalVector tr, NumericVector prev) {
    int n=d.nrow();
    NumericVector hist(20), bare(20), hits(20), counts(20);
    double nt=0,nc=0;
    for(int i=0;i<n;i++){ if(tr[i]) nt+=f[i]; else nc+=f[i]; }
    if(nt==0 || nc==0) return List::create(_["valid"]=false);
    for(int i=0;i<n;i++) if(f[i]>0) {
        double nearby=R_PosInf;
        for(int j=0;j<n;j++) if(f[j]>0 && tr[i]!=tr[j]) nearby=std::min(nearby,d(i,j));
        double sign=tr[i]?1.0:-1.0, den_arm=tr[i]?nt:nc;
        for(int k=0;k<20;k++) {
            double ell=(1+k)*0.5, den=0,num=0;
            for(int j=0;j<n;j++) if(f[j]>0 && tr[i]!=tr[j]) {
                double w=f[j]*std::exp(-(d(i,j)-nearby)/ell);
                den+=w;num+=w*prev[j];
            }
            double avg=num/den;
            double origden=den*std::exp(-nearby/ell);
            hist[k]+=sign*f[i]/den_arm*avg*std::min(1.,origden/1e-6);
            bare[k]+=sign*f[i]/den_arm*avg;
            counts[k]+=f[i];hits[k]+=f[i]*(origden<1e-6);
        }
    }
    return List::create(_["valid"]=true,_["hist"]=abs(hist),_["bare"]=abs(bare),_["hits"]=hits,_["count"]=counts);
}
