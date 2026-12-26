// Independent extended-precision check on N=64. q, b, prescribed mean
// are taken from the *same assembled discrete problem* as in the timed run.
// No computed ideal parameter is ever passed to a solver.
using R=long double;
using Z=std::complex<R>;
using Scalar=std::vector<R>;
using Spectral=std::vector<Z>;
using Field=std::vector<std::array<R,4>>;
constexpr int N=64,nn=N*N;
static_assert(std::numeric_limits<R>::digits>=64,
              "Use an extended-precision long double for this diagnostic.");
R square(R a){return a*a;}
R distance(const Field& a,const Field& b,R area){
    R r=0;
    for(int i=0;i<nn;i++) for(int c=0;c<4;c++)r+=square(a[i][c]-b[i][c]);
    return sqrtl(area*r);
}
struct Refine {
    const Target& t;
    R weight,scale,qmin,kappa;
    std::array<Z,N> roots;
    Refine(const Target& t):t(t),weight(t.grid.get_h2()),scale(1/sqrtl(2*weight)),
                            qmin(t.q[1]),kappa(0) {
        if(t.p.nx!=N || t.p.ny!=N || t.p.lx!=t.p.ly)throw std::runtime_error("Expected square 64^2 grid");
        for(int i=0;i<N;++i){
            R a=-2*acosl(-1.L)*i/N;
            roots[i]={cosl(a),sinl(a)};
        }
        for(int i=1;i<nn;i++){
            qmin=std::min(qmin,R(t.q[i]));
            kappa=std::max(kappa,(t.pfc?1.L:R(t.k[i]))/t.q[i]);
        }
        if(!t.pfc)qmin=std::min(qmin,R(t.q[0]));
    }
    void transform(Spectral& a,bool inverse)const {
        for(int stride:{1,N})for(int line=0;line<N;line++){
            auto x=[&](int k)->Z&{return a[(stride==1?N:1)*line+stride*k];};
            for(int i=1,j=0;i<N;i++){
                int bit=N>>1;
                while(j&bit){j^=bit;bit>>=1;}
                j^=bit;
                if(i<j)std::swap(x(i),x(j));
            }
            for(int n=2;n<=N;n*=2)for(int i=0;i<N;i+=n)for(int j=0;j<n/2;j++){
                Z w=roots[N/n*j]; if(inverse)w=conj(w);
                const Z u=x(i+j),v=w*x(i+j+n/2);
                x(i+j)=u+v; x(i+j+n/2)=u-v;
            }
        }
        if(inverse)for(auto& z:a)z/=R(nn);
    }
    void project(Scalar& u,R mean=0)const{
        if(!t.pfc)return;
        R sm=0;
        for(R x:u)sm+=x;
        for(auto& x:u)x+=mean-sm/nn;
    }
    Field lift(const Scalar& u) const {
        Field X(nn);
        for(int i=0;i<nn;i++){
            if(t.pfc){X[i][0]=u[i];continue;}
            const int xp=(i+N)%nn,xm=(i+nn-N)%nn,yp=i/N*N+(i+1)%N,ym=i/N*N+(i+N-1)%N;
            X[i]={scale*(u[xp]-u[i]),scale*(u[i]-u[xm]),scale*(u[yp]-u[i]),scale*(u[i]-u[ym])};
        }
        return X;
    }
    R gradient(Field& X)const{
        R maxnorm=0;
        for(auto& cell:X){
            R z=0;
            for(R x:cell)z+=x*x;
            maxnorm=std::max(maxnorm,z);
            R coeff=t.p.model=="NSS"?R(t.p.beta)-1/(1+z):z;
            for(R& x:cell)x*=coeff;
        }
        return t.p.model=="NSS"?R(t.p.beta)+.125L:3*maxnorm;
    }
    R residual(const Scalar& u,Scalar& r,R& L)const{
        auto X=lift(u);
        L=gradient(X);
        Spectral z(nn);
        for(int i=0;i<nn;i++)z[i]=u[i]-(t.pfc?R(t.mean):0);
        transform(z,false);
        for(int i=0;i<nn;i++)z[i]*=t.q[i];
        transform(z,true);
        for(int i=0;i<nn;i++){
            int xp=(i+N)%nn,xm=(i+nn-N)%nn,yp=i/N*N+(i+1)%N,ym=i/N*N+(i+N-1)%N;
            R fx=t.pfc?X[i][0]:scale*(X[xm][0]-X[i][0]+X[i][1]-X[xp][1]+
                                      X[ym][2]-X[i][2]+X[i][3]-X[yp][3]);
            r[i]=z[i].real()-t.b[i]+fx;
        }
        project(r);
        R sum=0; for(R x:r)sum+=x*x;
        return sqrtl(weight*sum);
    }
    // A preconditioned residual correction in extended precision. Use an
    // independently evaluated projected gradient to decide convergence.
    Field reference(Scalar u,R& err,int& corrections)const{
        project(u,t.mean);
        Scalar r(nn);
        Spectral z(nn);
        for(int it=0;it<=120;it++){
            R L;
            err=residual(u,r,L);
            // The unscaled fourth-order density operator has a higher roundoff floor.
            if(err<(t.pfc?4e-14L:2e-15L)){corrections=it;return lift(u);}
            const R s=.5L*(L+(t.p.model=="NSS"?t.p.beta-1:0));
            for(int i=0;i<nn;i++)z[i]=r[i];
            transform(z,false); if(t.pfc)z[0]=0;
            for(int i=int(t.pfc);i<nn;i++)z[i]/=t.q[i]+s*(t.pfc?1:t.k[i]);
            transform(z,true);
            for(int i=0;i<nn;i++)u[i]-=z[i].real();
            project(u,t.mean);
        }
        throw std::runtime_error("Reference tolerance missed: "+std::to_string(double(err*1e15L))+"e-15");
    }
};
struct Saved {
    Field v;
    R old,sec,raw,lower,upper,den;
    bool skipped;
    double grid, normalized;
};
struct Fit {
    R wnorm,alpha,opt,eo,es,eb;
};
Fit evaluate(const Refine& a,const Field& x,const Saved& step){
    auto df=step.v,ref=x; a.gradient(df); a.gradient(ref);
    R w2=0,wdf=0;
    for(int i=0;i<nn;i++)for(int c=0;c<4;c++){
        const R w=step.v[i][c]-x[i][c];
        df[i][c]-=ref[i][c];
        w2+=w*w; wdf+=w*df[i][c];
    }
    auto error=[&](R s) {
        R e=0;
        for(int i=0;i<nn;i++)for(int c=0;c<4;c++)
            e+=square(s*(step.v[i][c]-x[i][c])-df[i][c]);
        return sqrtl(e*a.weight);
    };
    const R alpha=w2>0?wdf/w2:std::numeric_limits<R>::quiet_NaN();
    const R opt=std::clamp(alpha,step.lower,step.upper);
    return {sqrtl(w2*a.weight),alpha,opt,error(step.old),error(step.sec),error(opt)};
}
const char* oracle_columns=
    "model,N,j,k,initial,grid,first,active,ref_residual,corrections,reference_gap,indicator,"
    "old,secant,raw,lower,upper,secant_norm,skipped,w_norm,cutoff,reliable,alpha_star,opt,"
    "old_error,sec_error,opt_error,old_ratio,sec_ratio,double_opt,opt_difference,sufficient,R_h\n";
void compare(const Parameters& p,const Grid& g,const History& h,std::ostream& out){
    CellField zero(nn,0),rr(nn);
    Target t(g,p);
    t.assemble(h.last,h.older,zero,true);
    Solver solver(t);
    solver.u=h.last; solver.previous2=h.third;
    t.forward(solver.u,solver.uhat);
    t.residual_spectral(solver.u,solver.uhat,rr);
    const double initial=t.norm(rr);
    const double scale=std::max(1.,initial);
    int first=initial/scale<=p.tolerance?0:-1;
    std::vector<Saved> sequence;
    Iteration iteration;
    // Continuation only for the reference check. Active rows end at the
    // first normalized crossing. No counterfactual parameter enters this loop.
    for(int k=0;k<32;k++){
        iteration.k=k;
        auto one_step=[&](auto& kernel){
            solver.sec_sweep(kernel,iteration,h.step);
            t.residual(solver.u,rr);
            double grid=t.norm(rr);
            t.residual_spectral(solver.u,solver.uhat,rr);
            const double normalized=t.norm(rr)/scale;
            if(first<0 && normalized<=p.tolerance)first=k+1;
            Field v(nn);
            for(int i=0;i<nn;i++){
                if(t.pfc)v[i][0]=solver.scalar_v[i];
                else for(int c=0;c<4;c++)v[i][c]=solver.v[c][i];
            }
            sequence.push_back({std::move(v),kernel.previous_s,kernel.s,kernel.raw,kernel.mu,
                std::min(kernel.L,kernel.previous_s+kernel.shift),kernel.denominator,kernel.tiny,grid,normalized});
        };
        if(t.pfc)one_step(solver.pfc_sec);else one_step(solver.mbe_sec);
    }
    if(first<0)throw std::runtime_error("No crossing in the observed trace");
    Refine ref(t);
    Scalar approx(solver.u.begin(),solver.u.end());
    auto alt=ref.lift(approx);
    R residual=0; int corrections=0;
    auto x=ref.reference(approx,residual,corrections);
    R gap=distance(alt,x,ref.weight),indicator=residual*sqrtl(ref.kappa/ref.qmin);
    R domain=sqrtl((t.pfc?1:4)*nn*ref.weight);
    R threshold=std::max(1e-12L*domain,1e4L*std::max(indicator,gap));
    out<<std::setprecision(19);
    for(int k=0;k<int(sequence.size());k++){
        const auto& s=sequence[k];
        auto z=evaluate(ref,x,s),b=evaluate(ref,alt,s);
        const bool reliable=!s.skipped && z.wnorm>threshold && z.eb>0;
        const R diff=fabsl(z.opt-b.opt);
        const bool suff=reliable && 2*fabsl(s.raw-z.alpha)<fabsl(s.sec-s.old);
        if(reliable && (z.eb>std::min(z.es,z.eo)+1e-15L || (suff && z.es>=z.eo)))
            throw std::runtime_error("Projection or sufficient condition violation");
        out<<p.id<<','<<N<<','<<h.step<<','<<k<<','<<initial<<','<<s.grid<<','<<first<<','<<(k<first)
           <<','<<residual<<','<<corrections<<','<<gap<<','<<indicator<<','<<s.old<<','<<s.sec<<','<<s.raw
           <<','<<s.lower<<','<<s.upper<<','<<sqrtl(ref.weight*s.den)<<','<<s.skipped<<','<<z.wnorm
           <<','<<threshold<<','<<reliable<<','<<z.alpha<<','<<z.opt<<','<<z.eo<<','<<z.es<<','<<z.eb
           <<','<<z.eo/z.eb<<','<<z.es/z.eb<<','<<b.opt<<','<<diff<<','<<suff<<','<<s.normalized<<'\n';
    }
}
