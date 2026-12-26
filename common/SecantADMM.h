#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace secadmm {
enum class Root { warm, cold, normalized, analytic };
struct Options {
    bool secant=true, implicit=true;
    Root root=Root::warm;
};

template<std::size_t N>
class Kernel {
    static_assert(N==1 || N==4 || N==6, "scalar density or independent lifted slopes");
    using Clock=std::chrono::steady_clock;
    std::size_t cells_;
    int threads_;
    bool nss_, has_y_=false;
    double beta_;
    template<bool NS> double phi(double r) const {
        if constexpr(NS) return beta_-1+r/(1+r);
        return r;
    }
    template<bool NS> double safe_root(double d) const {
        // Solve for the length instead of the multiplier when d is very large.
        if(d==0) return 1/(t+mu);
        const long double w=std::sqrt(static_cast<long double>(d));
        long double lo=0,hi=w/(t+mu);
        if constexpr(!NS) hi=std::min(hi,1.00000000000001L*std::cbrt(w));
        for(int j=0;j<100;++j) {
            const long double r=(lo+hi)*0.5L,q=r*r;
            if(r*(t+(NS?beta_-1+q/(1+q):q))<w) lo=r; else hi=r;
            if(hi-lo<1e-18L*hi) break;
        }
        return static_cast<double>((lo+hi)/(2*w));
    }
    template<bool NS> double root(double d,double old,int& failures) const {
        constexpr double tol=12*std::numeric_limits<double>::epsilon();
        if(d==0) return 1/(t+mu);
        const double hi=1/(t+mu),lo=NS?1/(t+beta_):0;
        double b=options.root==Root::cold?hi:1/(t+phi<NS>(old));
        if constexpr(!NS){
            if(options.root==Root::analytic){
                const double w=std::sqrt(d),a=t/3;
                const double g=std::cbrt(0.5*w+std::hypot(0.5*w,a*std::sqrt(a)));
                // r = g - a/g; use the factored difference of cubes.
                b=1/(g*g+a+(a/g)*(a/g));
            }else if(options.root==Root::normalized){
                const double eta=d*hi*hi*hi;
                double h=1;
                for(int it=0;it<12;++it) {
                    const double r=eta*h*h;
                    if(std::abs(h*(1+r)-1)<=tol) return hi*h;
                    h=(1+2*r*h)/(1+3*r);
                }
                b=hi*h;
            }
        }
        for(int it=0;it<14;++it) {
            const double q=d*b*b,g=t+phi<NS>(q),err=b*g-1;
            if(std::abs(err)<=tol && b>0) return b;
            const double db=err/(g+2*q*(NS?1/((1+q)*(1+q)):1));
            b=std::max(lo,std::min(hi,b-db));
        }
        ++failures;
        return safe_root<NS>(d);
    }
public:
    using View=std::array<double*,N>;
    Options options;
    double s=0,t=0,mu=0,L=0,shift=0,previous_s=0,numerator=0,denominator=0,raw=0;
    int fallbacks=0;
    bool clamped=false,tiny=false;
    double proximal_seconds=0,secant_seconds=0;
    Kernel(std::size_t cells,int threads,bool nss=false,double beta=1)
        :cells_(cells),threads_(std::max(1,threads)),nss_(nss),beta_(beta) {
        if(!cells || (nss && (N==1 || !(beta>=1)))) throw std::invalid_argument("Invalid PADMM/SecADMM grid or beta");
    }
    void begin(double c,View x,View v) {
        if(!(c>0 && std::isfinite(c))) throw std::invalid_argument("Nonpositive quadratic coercivity");
        shift=c; has_y_=false; mu=nss_?beta_-1:0;
        double mx=0;
        int bad=0;
        #pragma omp parallel for num_threads(threads_) schedule(static) reduction(max:mx,bad) if(cells_>=2048)
        for(std::ptrdiff_t i=0;i<static_cast<std::ptrdiff_t>(cells_);++i){
            double r=0;
            for(std::size_t j=0;j<N;++j){double a=x[j][i]; v[j][i]=a; r+=a*a;}
            if(!std::isfinite(r)) bad=1;
            mx=std::max(mx,r);
        }
        L=nss_?beta_+0.125:3*mx;
        s=(mu+L+mu*(L/c))/(std::sqrt(1+mu/c)*std::sqrt(1+L/c)+1);
        if(bad || !std::isfinite(s)) throw std::runtime_error("Nonfinite predictor bound");
        previous_s=s; t=s+2*c;
    }
private:
    template<bool NS,bool Pred>
    void compute(View x,View v,View lambda,View y,const View* prediction) {
        const auto started=Clock::now();
        const bool implicit=has_y_ && options.implicit;
        double up=0,down=0;
        int bad=0,nfail=0;
        #pragma omp parallel for num_threads(threads_) schedule(static) reduction(+:up,down,nfail) reduction(max:bad) if(cells_>=2048)
        for(std::ptrdiff_t i=0;i<static_cast<std::ptrdiff_t>(cells_);++i) {
            std::array<double,N> w{},old{};
            double r0=0,d=0;
            for(std::size_t j=0;j<N;++j){
                old[j]=v[j][i];
                r0+=old[j]*old[j];
                if constexpr(Pred) w[j]=(*prediction)[j][i];
                else {
                    const double u=x[j][i];
                    w[j]=t*u+(implicit?s*u-y[j][i]:lambda[j][i]);
                }
                d+=w[j]*w[j];
            }
            if(!std::isfinite(d)){bad=1;continue;}
            double a=1;
            if constexpr(!Pred) a=root<NS>(d,r0,nfail);
            double r1=0,delta=0,D=0;
            for(std::size_t j=0;j<N;++j) {
                const double b=w[j]*a;
                r1+=b*b; v[j][i]=b;
                w[j]=b;
                if(options.secant) {
                    const double diff=b-old[j];
                    delta+=diff*diff; D+=diff*(b+old[j]);
                }
            }
            const double f0=phi<NS>(r0),f1=phi<NS>(r1);
            if(!std::isfinite(r1)) bad=1;
            if(options.secant){
                down+=delta;
                if constexpr(N==1) up+=delta*(r1+old[0]*w[0]+r0);
                else up+=0.5*((f0+f1)*delta+(NS?D*D/((1+r0)*(1+r1)):D*D));
            }
            if(options.secant) y[0][i]=f1;
            else for(std::size_t j=0;j<N;++j) y[j][i]=(s-f1)*w[j];
        }
        const auto reduced=Clock::now();
        if(bad || !(std::isfinite(up)&&std::isfinite(down))) throw std::runtime_error("Nonfinite SecADMM proximal/secant result");
        fallbacks=nfail; numerator=up; denominator=down;
        tiny=options.secant && down<=1e-26*N*cells_;
        raw=options.secant && !tiny ? up/down : s;
        if(!std::isfinite(raw)) throw std::runtime_error("Nonfinite secant quotient");
        s=std::clamp(raw,mu,std::min(L,previous_s+shift));
        clamped=(raw!=s);
        if(options.secant){
            #pragma omp parallel for simd num_threads(threads_) schedule(static) if(cells_>=2048)
            for(std::ptrdiff_t i=0;i<static_cast<std::ptrdiff_t>(cells_);++i){
                const double coeff=y[0][i];
                for(std::size_t j=0;j<N;++j)
                    y[j][i]=(s-coeff)*v[j][i];
            }
        }
        has_y_=true;
        proximal_seconds=std::chrono::duration<double>(reduced-started).count();
        secant_seconds=std::chrono::duration<double>(Clock::now()-reduced).count();
    }
public:
    void sweep(View x,View v,View lambda,View y,const View* prediction=nullptr) {
        previous_s=s; t=previous_s+2*shift;
        if(!(shift>0 && std::isfinite(t))) throw std::runtime_error("Call begin before a sweep");
        if(prediction) {
            if(nss_) compute<true,true>(x,v,lambda,y,prediction);
            else compute<false,true>(x,v,lambda,y,prediction);
        } else {
            if(nss_) compute<true,false>(x,v,lambda,y,nullptr);
            else compute<false,false>(x,v,lambda,y,nullptr);
        }
    }
    void finish(View x,View,View lambda,View y) const {
        #pragma omp parallel for simd num_threads(threads_) schedule(static) if(cells_>=2048)
        for(std::ptrdiff_t i=0;i<static_cast<std::ptrdiff_t>(cells_);++i)
            for(std::size_t j=0;j<N;++j) lambda[j][i]=s*x[j][i]-y[j][i];
    }
};
} // namespace secadmm

