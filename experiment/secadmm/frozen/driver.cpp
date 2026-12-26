// Standalone replays on the original discrete problems, with no updates to
// the trajectory used to define the frozen right-hand sides.
#include "frozen_core.inc"
#include <array>

namespace experiment {
namespace {
struct History {
    int step;
    CellField last, prev, third;
};
struct Variant {
    std::string method;
    bool secant, predictor;
    double rho_factor;
};
Parameters setup(const std::string& model,int n) {
    Parameters p;
    p.study="E12";
    p.model=model.substr(0,3)=="NSS"?"NSS":model;
    p.method="SECADMM";
    p.threads=1;
    p.nx=p.ny=n;
    p.steps=100;
    p.order=2;
    p.max_iterations=500;
    p.epsilon=model=="SS"?.03:.02;
    p.beta=model=="NSS1"?1.:2.;
    p.rho=model=="NSS2"?std::sqrt(17./8.):1.;
    p.final_time=model=="SS"?1.:.4;
    if(model=="PFC"){
        p.mean=-.35; p.epsilon=.35;
        p.final_time=12.5; p.initial="pfc_smooth";
    }
    p.cold=true;
    p.tolerance=1.e-8;
    p.validate();
    return p;
}
std::vector<History> histories(const std::string& model, const Parameters& p,
                               const Grid& g, std::ostream& log) {
    Target t(g,p);
    Solver s(t);
    auto u=initial_field(g,p),older=u;
    CellField source(u.size(),0),candidate(u.size());
    std::vector<History> fields;
    for(int step=1;step<=100;++step){
        if(step==2 || step==50 || step==100)
            fields.push_back({step,u,older,s.previous2});
        t.forward_count=t.inverse_count=0;
        t.assemble(u,older,source,step>1);
        const auto d=s.solve(u,candidate,step,nullptr);
        log << model << ',' << p.nx << ',' << step << ',' << d.k << ',' << d.residual
            << ',' << d.absolute.grid_residual << ',' << d.stop_reason << '\n';
        if(!d.accepted) throw std::runtime_error(model+" trajectory at "+std::to_string(step)+": "+d.stop_reason);
        s.previous2.swap(older); older.swap(u); u.swap(candidate);
    }
    return fields;
}
void replay(const std::string& model, Parameters p, const Grid& g,
            const History& f, const Variant& v, int repeat, std::ostream& stats,
            std::ostream* trace=nullptr) {
    p.method=v.method;
    p.rho*=v.rho_factor;
    p.absolute_tolerance=0;
    if(trace) p.max_iterations=32;
    p.validate();
    Target t(g,p);
    Solver s(t);
    s.with_secant=v.secant;
    s.with_predictor=v.predictor;
    s.continue_only=trace!=nullptr;
    if(s.prediction_enabled()) s.previous2=f.third;
    CellField source(f.last.size(),0),candidate(f.last.size());
    std::vector<GridObservation> trajectory;
    if(trace) s.observations=&trajectory;
    t.forward_count=t.inverse_count=0;
    const auto tic=Clock::now();
    t.assemble(f.last,f.prev,source,true);
    const auto d=s.solve(f.last,candidate,f.step,nullptr);
    const auto elapsed=seconds(tic);
    const auto& z=t.profile;
    if(trace){
        if(d.k!=32 || d.accepted || trajectory.size()!=33)
            throw std::runtime_error("Continuation truncated");
        for(std::size_t k=0;k<trajectory.size();++k){
            const auto& row=trajectory[k];
            const auto& r=row.residual;
            const auto R=r.maintained_residual/s.normalization_scale;
            *trace<<model<<','<<p.nx<<','<<f.step<<','<<k<<','<<r.maintained_residual
                <<','<<r.grid_residual<<','<<p.tolerance<<','<<(R<=p.tolerance)<<",0,"
                <<row.forward<<','<<row.inverse<<','<<r.forward_fft<<','<<r.inverse_fft
                <<','<<r.seconds<<','<<R<<','<<s.normalization_scale<<'\n';
        }
        return;
    }
    if(repeat) stats << model << ',' << p.nx << ',' << f.step << ','
        << (p.shifted()?"SecADMM":v.method) << ',' << v.secant << ',' << v.predictor
        << ',' << (v.method=="ADMM"?p.rho:0) << ',' << repeat << ',' << d.k << ','
        << d.absolute.maintained_residual << ',' << d.absolute.grid_residual << ','
        << d.common_k << ',' << d.stop_reason << ','
        << t.forward_count+t.inverse_count << ',' << d.absolute.forward_fft+d.absolute.inverse_fft
        << ',' << elapsed << ',' << d.absolute.seconds << ',' << z.predictions
        << ',' << z.secants << ',' << z.clamps << ',' << z.tiny << ',' << z.fallbacks
        << ',' << d.residual << ',' << s.normalization_scale << '\n';
    if(!d.accepted || d.k!=d.common_k || !(d.residual<=p.tolerance))
        throw std::runtime_error(model+" "+v.method+" replay at "+std::to_string(f.step)+": "+d.stop_reason);
    if(z.predictions!=(v.predictor && d.k>0) || z.secants!=static_cast<unsigned>(v.secant?d.k:0))
        throw std::runtime_error("Ablation switch mismatch");
}
void run_diagnostics(int n, const std::filesystem::path& dir) {
    if(!std::filesystem::create_directories(dir))
        throw std::runtime_error("Choose an unused output directory");
    std::ofstream log(dir/"trajectory.csv"),stats(dir/"replays.csv"),traces(dir/"continuation.csv");
    for(auto fp:{&log,&stats,&traces}) {
        fp->exceptions(std::ios::failbit|std::ios::badbit);
        *fp << std::setprecision(17);
    }
    log << "model,N,step,sweeps,normalized_internal,absolute_grid,status\n";
    stats << "model,N,step,solver,secant,predictor,rho,repeat,sweeps,internal,grid,first,status,fft,check_fft,seconds,check_seconds,predictions,updates,clipped,tiny,fallbacks,R_h,scale\n";
    traces << "model,N,step,k,internal,grid,tolerance,threshold_reached,accepted,fft_forward,fft_inverse,check_forward,check_inverse,check_seconds,R_h,scale\n";
    configure_parallelism(1);
    for(const std::string model:{"SS","NSS1","NSS2","PFC"}){
        std::cout << model << " N=" << n << std::endl;
        const auto p=setup(model,n);
        Grid g(n,n,p.lx,p.ly,true);
        const auto fields=histories(model,p,g,log);
        for(const auto& f:fields){
            const std::array<Variant,4> modes{{{"SECADMM",false,false,1},{"SECADMM",true,false,1},
                                             {"SECADMM",false,true,1},{"SECADMM",true,true,1}}};
            if(n==128 || n==16){
                // A warm-up and a cyclic order to avoid favoring one variant.
                for(int r=0;r<=(n==16?1:5);++r)
                    for(int j=0;j<4;++j) replay(model,p,g,f,modes[(j+r)%4],r,stats);
                for(double a:{.5,1.,2.}) replay(model,p,g,f,{"ADMM",false,false,a},1,stats);
                replay(model,p,g,f,{"PSD",false,false,1},1,stats);
            }
            replay(model,p,g,f,modes.back(),1,stats,&traces);
        }
        stats.flush(); traces.flush(); log.flush();
    }
}
} // namespace
}
int main(int argc,char** argv) try {
    if(argc!=3) throw std::runtime_error("Usage: frozen_problems N output_directory");
    experiment::run_diagnostics(std::stoi(argv[1]),argv[2]);
} catch(const std::exception& e) {
    std::cerr << e.what() << std::endl;
    return 1;
}
