// E16. Native 3D MBE BDF2 implementations, one common physical residual check.
#include "ADMMSolver.h"
#include "BDF2Solver.h"
#include "Parallel.h"
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <iostream>
#include <cmath>
#include <fstream>
#include <iomanip>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif

namespace fs=std::filesystem;
using namespace mbe;
constexpr double be_tol=1.e-10, bdf2_tol=1.e-8;
std::uint64_t peak(){
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS pm{};
    if(!GetProcessMemoryInfo(GetCurrentProcess(),&pm,sizeof pm))throw std::runtime_error("RSS");
    return pm.PeakWorkingSetSize;
#else
    rusage pm{}; getrusage(RUSAGE_SELF,&pm);
#ifdef __APPLE__
    return pm.ru_maxrss;
#else
    return 1024ULL*pm.ru_maxrss;
#endif
#endif
}
void save(fs::path path,const CellField& x){
    std::ofstream out(path,std::ios::binary);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out.write(reinterpret_cast<const char*>(x.data()),sizeof(double)*x.size());
}
void load(fs::path path,CellField& x){
    if(fs::file_size(path)!=x.size()*sizeof(double))throw std::runtime_error("Invalid field");
    std::ifstream in(path,std::ios::binary);
    in.exceptions(std::ios::badbit|std::ios::failbit);
    in.read(reinterpret_cast<char*>(x.data()),sizeof(double)*x.size());
}
int main(int argc,char**argv)try{
    if(argc!=7)throw std::invalid_argument("mbe_frozen model N threads method directory run_id");
    const std::string model=argv[1],method=argv[4],id=argv[6];
    const int n=std::stoi(argv[2]);
    const fs::path dir=argv[5];
    if(model!="SS"&&model!="NSS2")throw std::runtime_error("model");
    BDF2Config p;
    p.nx=p.ny=p.nz=n;
    p.num_threads=std::stoi(argv[3]);
    p.model=model=="SS"?MBEModel::slope_selection:MBEModel::no_slope_selection;
    p.epsilon=p.is_nss()?.02:.03;
    p.tau=p.is_nss()?.004:.01;
    p.rho=p.is_nss()?std::sqrt(17./8.):1.;
    p.final_time=2*p.tau;
    p.max_admm_iter=160;
    // Native residual is M*tau times the gradient. The auxiliary split
    // diagnostics are observed, not used as a separate early or late stop.
    p.admm_atol=std::numeric_limits<double>::max(); p.admm_rtol=0;
    p.pde_atol=p.effective_dt()*be_tol; p.pde_rtol=0;
    p.validate();
    configure_parallelism(p.num_threads);
    Grid g(n,n,n,p.lx,p.ly,p.lz);
    if(parallel_thread_count(g.get_cell_count())!=p.num_threads)throw std::runtime_error("threads");
    auto prev=g.make_cell_field(),last=prev,output=prev;
    if(method=="BE"){
        if(!fs::create_directories(dir))throw std::runtime_error("Existing history");
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++){
            const auto x=g.x_center(i),y=g.y_center(j),z=g.z_center(k);
            prev[g.idx_center(i,j,k)]=.1*(std::sin(3*x)*std::sin(2*y)*std::cos(z)
                                       +std::sin(5*x)*std::sin(5*y)*std::cos(2*z));
        }
        const double initial=g.cell_l2_norm(ADMMSolver(g,p).time_step_residual(prev,prev))/p.effective_dt();
        if(!std::isfinite(initial))throw std::runtime_error("Invalid BE residual");
        const auto denominator=std::max(1.,initial);
        p.pde_atol=p.effective_dt()*be_tol*denominator;
        std::ofstream log(dir/"BE.csv");
        log.exceptions(std::ios::badbit|std::ios::failbit);
        log<<std::setprecision(17)<<"k,grid,R_h\n";
        if(initial/denominator<=be_tol){
            last=prev;
            log<<"0,"<<initial<<','<<initial/denominator<<'\n';
        }else{
            SolveOptions opt;
            opt.observer=[&](const ADMMIterationView& v){
                const double raw=v.diagnostics.pde_scaled_norm/p.effective_dt();
                log<<v.k<<','<<raw<<','<<raw/denominator<<'\n';
            };
            ADMMSolver be(g,p);
            auto init=be.solve_time_step(prev,1,last,opt);
            if(!init.accepted)throw std::runtime_error("BE startup failed");
        }
        save(dir/"u0.bin",prev);save(dir/"u1.bin",last);
        // Share the k=0 scale across methods. Each measured run evaluates
        // the same residual at k=0 and checks it against this value.
        TimeStepTarget target(g,p);
        target.assemble(last,prev);
        target.residual(last,g.B_h(last),output);
        std::ofstream scale(dir/"initial_norm.txt");
        scale.exceptions(std::ios::badbit|std::ios::failbit);
        scale<<std::setprecision(17)<<g.cell_l2_norm(output)/p.effective_dt()<<'\n';
        return 0;
    }
    load(dir/"u0.bin",prev);load(dir/"u1.bin",last);
    if(method!="ADMM"&&method!="PSD"&&method!="SecADMM")throw std::runtime_error("method");
    double initial;
    std::ifstream scale(dir/"initial_norm.txt");
    if(!(scale>>initial)||initial<0||!std::isfinite(initial))
        throw std::runtime_error("Missing or invalid BDF2 normalization");
    const double denominator=std::max(1.,initial);
    p.pde_atol=p.effective_dt()*bdf2_tol*denominator;
    const auto alg=method=="ADMM"?BDF2Method::admm:method=="PSD"?BDF2Method::psd:BDF2Method::secadmm;
    BDF2Solver s(g,p,alg);
    // Set the initial ADMM multiplier to zero without extrapolating it.
    if(alg==BDF2Method::admm){
        BDF2ADMMState state{g.make_lifted_field(),g.make_lifted_field(),true,{}};
        s.import_state(state);
    }
    std::vector<double> history;
    history.reserve(p.max_admm_iter+1);
    BDF2SolveOptions opt;
    opt.observer=[&](int k,const CellField&, const BDF2Diagnostics& d){
        if(k!=int(history.size()))throw std::runtime_error("history gap");
        history.push_back(d.pde_scaled_norm/p.effective_dt());
    };
    // Native ADMM otherwise always takes at least one iteration.
    BDF2Diagnostics report;
    if(initial/denominator<=bdf2_tol){
        const auto t0=std::chrono::steady_clock::now();
        TimeStepTarget target(g,p);
        target.assemble(last,prev);
        auto residual=g.make_cell_field();
        target.residual(last,g.B_h(last),residual);
        output=last;
        history.push_back(g.cell_l2_norm(residual)/p.effective_dt());
        const double energy=target.modified_energy(last,last);
        report.certificate_defect=target.certificate(last,residual,energy);
        report.accepted=report.certificate_defect<=p.energy_roundoff_factor*
            std::numeric_limits<double>::epsilon()*std::max(1.,std::abs(energy));
        report.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    }else{
        report=s.solve_time_step(last,prev,output,opt);
    }
    auto memory=peak();
    const auto expected=2*report.iterations+(method=="PSD"||!report.iterations?0:1);
    if(history.size()!=std::size_t(report.iterations+1)||
       std::abs(initial-history.front())>1.e-12*denominator)
        throw std::runtime_error("Initial residual differs from common history");
    if(!report.accepted||!(history.back()/denominator<=bdf2_tol)||report.fft_count!=std::uint64_t(expected))
        throw std::runtime_error("Acceptance or FFT mismatch");
    for(int k=0;k<report.iterations;++k)
        if(!(history[k]/denominator>bdf2_tol))throw std::runtime_error("Not first hit");
    std::ofstream trace(dir/(id+".csv"));
    trace<<std::setprecision(17)<<"k,grid,R_h\n";
    for(std::size_t k=0;k<history.size();k++)
        trace<<k<<','<<history[k]<<','<<history[k]/denominator<<'\n';
    if(id==method+"_1")save(dir/(method+".bin"),output);
    std::cout<<std::setprecision(17)<<report.iterations<<','<<report.fft_count<<','
             <<report.seconds<<','<<memory<<','<<history.back()<<','<<report.certificate_defect<<','
             <<initial<<','<<denominator<<','<<history.back()/denominator<<'\n';
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
