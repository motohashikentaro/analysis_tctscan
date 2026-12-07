#ifndef PEAK_TIMING_MATH_H
#define PEAK_TIMING_MATH_H
#include "average_math.h"
#include <Fit/Fitter.h>
#include <Math/Functor.h>
#include <array>
#include <limits>
#include <string>
namespace tctscan::timing {
constexpr double halfWindowNs=0.5;
struct Result {
    int imin=-1,ties=0,nbase=0,nfit=0,status=-1,cov=0,ndf=0;
    bool clipped=false,edge=false,boundary=false,fit_ok=false,primary=false;
    double tmin=NAN,vmin=NAN,base=NAN,noise=NAN,amp=NAN,snr=NAN,lo=NAN,hi=NAN;
    double delta=NAN,dsample=NAN,sse=NAN,rms=NAN;
    std::array<double,4> p{NAN,NAN,NAN,NAN},err{NAN,NAN,NAN,NAN};
    std::string reason;
};
inline double model(double t,const double* p) {return p[0]-p[1]*std::exp(-0.5*std::pow((t-p[2])/p[3],2));}
inline Result analyze(const std::vector<float>& v,double t0,double dt,bool clipped,
                      std::pair<double,double> bw,std::pair<double,double> sw) {
    require(v.size()>=2&&std::isfinite(t0)&&std::isfinite(dt)&&dt>0,"Invalid time grid");
    for(auto x:v)require(std::isfinite(x),"Nonfinite voltage");
    Result r;r.clipped=clipped;
    auto time=[&](int i){return (t0+i*dt)*1e9;};
    double eps=dt*1e9*1e-6;
    if(bw.first<time(0)-eps||sw.second>time(int(v.size())-1)+eps){r.reason="window_outside_record";return r;}
    std::vector<double> baseline;std::vector<int> signal;
    for(int i=0;i<int(v.size());++i) {
        double t=time(i);
        if(t>=bw.first-eps&&t<=bw.second+eps)baseline.push_back(v[i]);
        if(t>=sw.first-eps&&t<=sw.second+eps)signal.push_back(i);
    }
    r.nbase=int(baseline.size());
    if(baseline.size()<3||signal.empty()){r.reason="insufficient_window_points";return r;}
    r.base=0;for(double x:baseline)r.base+=x;r.base/=baseline.size();
    double ss=0;for(double x:baseline)ss+=(x-r.base)*(x-r.base);r.noise=std::sqrt(ss/(baseline.size()-1));
    r.imin=signal.front();for(int i:signal)if(v[i]<v[r.imin])r.imin=i;
    r.vmin=v[r.imin];r.tmin=time(r.imin);for(int i:signal)if(v[i]==r.vmin)++r.ties;
    r.edge=r.imin==signal.front()||r.imin==signal.back();r.amp=r.base-r.vmin;
    if(r.noise>0)r.snr=r.amp/r.noise;
    r.lo=r.tmin-halfWindowNs;r.hi=r.tmin+halfWindowNs;
    if(r.lo<sw.first-eps||r.hi>sw.second+eps||r.lo<time(0)-eps||r.hi>time(int(v.size())-1)+eps){r.reason="incomplete_fit_window";return r;}
    std::vector<double> x,y;
    for(int i:signal)if(time(i)>=r.lo-eps&&time(i)<=r.hi+eps){x.push_back(time(i));y.push_back(v[i]);}
    r.nfit=int(x.size());r.ndf=r.nfit-4;
    if(r.nfit<7){r.reason="insufficient_fit_points";return r;}
    if(r.amp<=0){r.reason="nonnegative_pulse";return r;}
    // Fit voltage in mV and time relative to t_min in ns for conditioning.
    for(auto& t:x)t-=r.tmin;
    for(auto& z:y)z*=1e3;
    auto objective=[&](const double* p){double sum=0;for(size_t i=0;i<x.size();++i){double d=y[i]-model(x[i],p);sum+=d*d;}return sum;};
    ROOT::Math::Functor f(objective,4);ROOT::Fit::Fitter fitter;
    double initial[4]={r.base*1e3,r.amp*1e3,0,0.25};
    fitter.Config().SetMinimizer("Minuit2","Migrad");fitter.Config().MinimizerOptions().SetPrintLevel(-1);
    fitter.Config().MinimizerOptions().SetTolerance(1e-6);
    fitter.Config().MinimizerOptions().SetMaxFunctionCalls(10000);
    fitter.Config().SetParamsSettings(4,initial);
    const char* names[]={"baseline_mV","amplitude_mV","center_offset_ns","sigma_ns"};
    for(int i=0;i<4;++i)fitter.Config().ParSettings(i).SetName(names[i]);
    fitter.Config().ParSettings(1).SetLowerLimit(0);
    fitter.Config().ParSettings(2).SetLimits(-halfWindowNs,halfWindowNs);
    double sigmin=dt*1e9/2,sigmax=2*halfWindowNs;
    fitter.Config().ParSettings(3).SetLimits(sigmin,sigmax);
    fitter.SetFCN(f,initial,unsigned(x.size()),true);
    bool ok=fitter.FitFCN();auto& fit=fitter.Result();r.status=fit.Status();r.cov=fit.CovMatrixStatus();
    bool finite=true;
    for(int j=0;j<4;++j){r.p[j]=fit.Parameter(j);r.err[j]=fit.ParError(j);finite&=std::isfinite(r.p[j])&&std::isfinite(r.err[j]);}
    r.sse=fit.MinFcnValue()*1e-6;r.rms=std::sqrt(r.sse/r.nfit);
    // Scale covariance-derived errors by residual variance (equal-weight LS).
    double scale=std::sqrt(std::max(0.,fit.MinFcnValue())/r.ndf);
    for(auto& e:r.err)e*=scale;
    constexpr double tol=1e-5;
    r.boundary=std::abs(r.p[2])>=halfWindowNs-tol||r.p[3]<=sigmin+tol||r.p[3]>=sigmax-tol;
    r.p[0]*=1e-3;r.p[1]*=1e-3;r.err[0]*=1e-3;r.err[1]*=1e-3;r.p[2]+=r.tmin;
    r.fit_ok=ok&&r.status==0&&r.cov==3&&finite&&std::isfinite(r.sse)&&r.p[1]>0&&r.p[3]>0&&!r.boundary;
    r.primary=r.fit_ok&&!r.clipped&&r.ties==1&&!r.edge;
    if(r.fit_ok){r.delta=(r.tmin-r.p[2])*1000;r.dsample=r.delta/(dt*1e12);r.reason="ok";}
    else r.reason=r.boundary?"parameter_boundary":"fit_failed";
    return r;
}
}
#endif
