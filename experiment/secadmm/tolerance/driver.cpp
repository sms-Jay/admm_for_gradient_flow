// Single translation unit to reuse the production discretization and iteration unchanged.
#include "../../src/Experiment.cpp"
#include <array>

namespace experiment {
namespace {
constexpr std::array<int,3> levels={2,50,100};
constexpr std::array<const char*,3> methods={"ADMM","SecADMM","PSD"};

void generate(const Parameters& p, const Grid& g, const fs::path& dir){
    std::ofstream log(dir/"trajectory.csv");
    log.exceptions(std::ios::badbit|std::ios::failbit);
    log<<std::setprecision(17)<<"step,k,normalized_internal,grid,certificate,mean_error\n";
    Target t(g,p);
    Solver solve(t);
    auto u=initial_field(g,p),prev=u;
    const double mean=g.cell_mean(u);
    CellField zero(u.size(),0),candidate;
    for(int j=1;j<=100;++j){
        if(std::find(levels.begin(),levels.end(),j)!=levels.end()){
            std::ofstream h(dir/(std::to_string(j)+".bin"),std::ios::binary);
            h.exceptions(std::ios::badbit|std::ios::failbit);
            put_field(h,u); put_field(h,prev); put_field(h,solve.previous2);
        }
        t.forward_count=t.inverse_count=0;
        t.assemble(u,prev,zero,j>1);
        const auto a=solve.solve(u,candidate,j,nullptr);
        if(!a.accepted)throw std::runtime_error("History at step "+std::to_string(j)+": "+a.stop_reason);
        log<<j<<','<<a.k<<','<<a.residual<<','<<a.absolute.grid_residual<<','<<a.certificate
           <<','<<std::abs(g.cell_mean(candidate)-mean)<<'\n';
        solve.previous2.swap(prev); prev.swap(u); u.swap(candidate);
    }
}

void compare(Parameters p,const Grid& g,const fs::path& dir,const std::string& model) {
    if(fs::exists(dir/"history.csv")||fs::exists(dir/"iteration_history.csv")||
       fs::exists(dir/"solves.csv"))
        throw std::runtime_error("Existing results, choose a new directory");
    std::ofstream log(dir/"iteration_history.csv"),solves(dir/"solves.csv");
    for(auto* s:{&log,&solves}){
        s->exceptions(std::ios::badbit|std::ios::failbit);
        *s<<std::setprecision(17);
    }
    // Keep the production iteration record intact, followed by independent
    // diagnostics at the check, before certification of the accepted step.
    log<<"model,N,solver,step,k,R_h,primal,dual,error_u,objective_gap,joint_error,alpha,"
        "seconds,forward_fft,inverse_fft,error_linf,s_old,t,s,s_raw,denom,c,mu,Lp,predictor_layers,"
        "internal,grid,scale,tolerance,accepted,fft_forward,fft_inverse,"
        "check_forward,check_inverse,check_seconds,seconds_to_test\n";
    solves<<"model,N,solver,step,k,R_h,grid,reason\n";
    p.absolute_tolerance=0;
    p.tolerance=1.e-10;
    p.max_iterations=160;
    const auto m=g.get_cell_count();
    CellField u(m),prev(m),third(m),zero(m,0),ans;
    for(int i=0;i<3;++i){
        const int j=levels[i];
        std::ifstream h(dir/(std::to_string(j)+".bin"),std::ios::binary);
        h.exceptions(std::ios::badbit|std::ios::failbit);
        get_field(h,u); get_field(h,prev); get_field(h,third);
        for(int z=0;z<3;++z){
            const std::string name=methods[(i+z)%3];
            p.method=name=="SecADMM"?"SECADMM":name;
            p.validate();
            Target t(g,p);
            Solver s(t);
            if(s.prediction_enabled())s.previous2=third;
            std::vector<GridObservation> obs;
            obs.reserve(p.max_iterations+1);
            s.observations=&obs;
            std::ostringstream history;
            history<<std::setprecision(17);
            const auto start=Clock::now();
            t.assemble(u,prev,zero,true);
            const double assembly=seconds(start);
            const auto a=s.solve(u,ans,j,&history);
            if(obs.size()!=static_cast<std::size_t>(a.k+1))throw std::logic_error("Observation count");
            std::istringstream rows(history.str());
            std::string row;
            for(int k=0;k<=a.k;++k){
                if(!std::getline(rows,row))throw std::logic_error("Missing iteration record");
                const auto& o=obs[k];
                const auto& b=o.residual;
                log<<model<<','<<p.nx<<','<<name<<','<<row<<','<<b.maintained_residual
                   <<','<<b.grid_residual<<','<<s.normalization_scale<<','<<p.tolerance
                   <<','<<(a.accepted && k==a.k)<<','<<o.forward<<','<<o.inverse<<','<<b.forward_fft
                   <<','<<b.inverse_fft<<','<<b.seconds<<','<<(assembly+o.seconds)<<'\n';
            }
            if(std::getline(rows,row))throw std::logic_error("Extra iteration record");
            solves<<model<<','<<p.nx<<','<<name<<','<<j<<','<<a.k<<','<<a.residual<<','<<a.absolute.grid_residual
                  <<','<<a.stop_reason<<std::endl;
            log.flush();
        }
    }
}
void study(int argc,char** argv){
    if(argc!=6)throw std::invalid_argument("fixed_tolerances generate|compare model N threads directory");
    const std::string stage=argv[1], model=argv[2];
    const fs::path dir=argv[5];
    if(model!="SS"&&model!="NSS1"&&model!="NSS2"&&model!="PFC")throw std::invalid_argument("model");
    Parameters p;
    p.study="E12"; p.role="E14"; p.id=model; p.model=model.substr(0,3);
    p.nx=p.ny=std::stoi(argv[3]); p.threads=std::stoi(argv[4]);
    p.method="SECADMM"; p.steps=100; p.order=2; p.max_iterations=500;
    p.epsilon=model=="SS"?.03:.02; p.beta=model=="NSS1"?1:2;
    p.rho=model=="NSS2"?std::sqrt(17./8.):1.;
    p.final_time=model=="SS"?1.:.4;
    if(model=="PFC"){p.mean=-.35;p.epsilon=.35;p.final_time=12.5;p.initial="pfc_smooth";}
    p.tolerance=1.e-8; p.cold=true; p.validate();
    configure_parallelism(p.threads);
    Grid g(p.nx,p.ny,p.lx,p.ly,true);
    std::ostringstream cfg; p.write(cfg);
    if(stage=="generate"){
        if(!fs::create_directories(dir))throw std::runtime_error("Choose a new directory");
        std::ofstream(dir/"parameters.txt",std::ios::binary)<<cfg.str();
        generate(p,g,dir);
        std::ofstream(dir/"ready")<<"100\n";
    }else if(stage=="compare"){
        std::ifstream in(dir/"parameters.txt",std::ios::binary);
        std::ostringstream saved; saved<<in.rdbuf();
        if(!fs::exists(dir/"ready")||saved.str()!=cfg.str())throw std::runtime_error("Unmatched history");
        compare(p,g,dir,model);
    }else throw std::invalid_argument("stage");
}
}
}
int main(int argc,char** argv)try{
    experiment::study(argc,argv);
}catch(const std::exception& e){
    std::cerr<<e.what()<<'\n';return 1;
}
