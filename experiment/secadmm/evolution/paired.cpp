// Frozen predictor ablation. Only the reference solve advances the trajectory.
#include "frozen_core.inc"
namespace experiment {
namespace {
void ablate(int argc,char** argv) {
    if(argc<4 || argc%2)throw std::invalid_argument("paired_prediction path.csv key value ...");
    Parameters p;
    for(int i=2;i<argc;i+=2)p.set(argv[i],argv[i+1]);
    p.validate();
    const bool normalized=p.absolute_tolerance==0;
    const double delta=normalized?p.tolerance:p.absolute_tolerance;
    if(p.method!="SECADMM"||p.order!=2||p.steps!=1000||p.grid_normalized||p.full_state||
       delta!=(normalized?1.e-8:1.e-6))
        throw std::invalid_argument("E15 1000-step configuration required");
    if(fs::exists(argv[1])||fs::exists(std::string(argv[1])+".bin"))
        throw std::runtime_error("Choose a new destination");
    std::ofstream o(argv[1]);
    o.exceptions(std::ios::failbit|std::ios::badbit);
    o<<std::setprecision(17)<<"model,step,with_prediction,iterations,initial,first,final,"
       "certificate,accepted,reason,criterion,tolerance,denominator\n";
    configure_parallelism(p.threads);
    Grid g(p.nx,p.ny,p.lx,p.ly,true);
    Target t(g,p);
    Solver advance(t);
    auto u=initial_field(g,p),prev=u;
    CellField zero(u.size(),0),candidate,tmp;
    std::vector<GridObservation> points;
    points.reserve(p.max_iterations+1);
    for(int j=1;j<=p.steps;j++){
        t.assemble(u,prev,zero,j>1);
        const bool sample=j==2||j==10||j==50||j%100==0||j==250||j==750;
        auto run=[&](Solver& s,CellField& next,bool use) {
            points.clear();
            s.observations=&points;
            s.with_predictor=use;
            const auto a=s.solve(u,next,j,nullptr);
            if(points.size()!=std::size_t(a.k+1))
                throw std::runtime_error("Incomplete paired residual trace");
            const double scale=normalized?s.normalization_scale:1.;
            const auto observed=[&](int k) {
                const auto& r=points[k].residual;
                return normalized?r.maintained_residual/scale:r.grid_residual;
            };
            // The paired observation also reconstructs a grid residual for
            // diagnosis. In normalized mode it does not determine acceptance.
            const double final=normalized?a.residual:a.absolute.grid_residual;
            o<<p.model<<','<<j<<','<<use<<','<<a.k<<','<<observed(0)<<','
             <<(a.k?observed(1):nan)<<','<<final<<','<<a.certificate<<','<<a.accepted
             <<','<<a.stop_reason<<','<<(normalized?"R_h":"grid_residual")<<','
             <<delta<<','<<scale<<'\n';
            if(!a.accepted||!(final>=0&&final<=delta)||a.common_k!=a.k)
                throw std::runtime_error("Paired acceptance failed at step "+std::to_string(j));
            for(int k=0;k<a.k;++k)
                if(!(observed(k)>delta&&std::isfinite(observed(k))))
                    throw std::runtime_error("Incorrect first crossing in paired solve");
        };
        if(sample){
            // Reassemble both frozen problems from the very same arrays. Both
            // methods start with a fresh spectrum and the same primal guess.
            Target fixed(g,p);
            fixed.assemble(u,prev,zero,true);
            Solver predicted(fixed),plain(fixed);
            predicted.previous2=advance.previous2;
            run(predicted,candidate,true);
            run(plain,tmp,false);
            o.flush();
        }
        auto d=advance.solve(u,candidate,j,nullptr);
        if(!d.accepted)throw std::runtime_error("Reference failed at "+std::to_string(j));
        advance.previous2.swap(prev);prev.swap(u);u.swap(candidate);
    }
    std::ofstream last(std::string(argv[1])+".bin",std::ios::binary);
    last.exceptions(std::ios::badbit|std::ios::failbit);
    put_field(last,u);
}
}
}
int main(int argc,char** argv)try{
    experiment::ablate(argc,argv);
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
