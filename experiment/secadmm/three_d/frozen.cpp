// E16: one common physical-array residual test on a frozen 3D BDF2 problem.
// The production drivers use cheaper intermediate tests for ADMM and PSD.
// Use their proximal, Fourier and line search routines but recompute P grad J
// from u at each iteration, as in the production SecADMM smooth-data solver.
#include "PFCSecantDriver.h"
#include "ADMMSolver.h"
#include "PSDSolver.h"
#include "NonlinearSolver.h"
#include "lineSearch.h"
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif

namespace fs = std::filesystem;
using namespace mbe;
using namespace mbe::pfc;
constexpr double be_tol=1.e-10, bdf2_tol=1.e-8;

static std::uint64_t peak_bytes() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS pm{};
    if (!GetProcessMemoryInfo(GetCurrentProcess(), &pm, sizeof pm))
        throw std::runtime_error("GetProcessMemoryInfo failed");
    return pm.PeakWorkingSetSize;
#else
    struct rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage)) throw std::runtime_error("getrusage failed");
#ifdef __APPLE__
    return usage.ru_maxrss;
#else
    return 1024ULL * usage.ru_maxrss;
#endif
#endif
}

static void save(const fs::path& f, const CellField& u) {
    if (fs::exists(f)) throw std::runtime_error("Refusing to overwrite " + f.string());
    std::ofstream out(f, std::ios::binary);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.write(reinterpret_cast<const char*>(u.data()), u.size()*sizeof(double));
}

static CellField read(const fs::path& f, std::size_t count) {
    if (fs::file_size(f) != count*sizeof(double)) throw std::runtime_error("Wrong history size");
    CellField u(count);
    std::ifstream in(f, std::ios::binary);
    in.exceptions(std::ios::failbit | std::ios::badbit);
    in.read(reinterpret_cast<char*>(u.data()), count*sizeof(double));
    return u;
}

struct Iteration {
    int k;
    double residual;
    std::uint64_t fft;
};

class GridSolver {
    const Grid& grid;
    const Config& c;
    const bool sec, psd;
    CellField v, lambda, w, r;
    FourierField hat;
    std::unique_ptr<SecADMMSolver> solver;

    void psd_step(StepTarget& target, CellField& u, double gamma) {
        target.solve_psd(r, gamma, w, hat);
        long double a0 = 0, a1 = 0, a2 = 0, a3 = 0;
#pragma omp parallel for schedule(static) reduction(+:a0,a1,a2,a3)
        for (std::size_t i=0; i<u.size(); ++i) {
            const long double x=u[i], d=w[i], d2=d*d;
            a0+=r[i]*d;
            a1+=3*x*x*d2;
            a2+=3*x*d2*d;
            a3+=d2*d2;
        }
        a1+=target.quadratic_form(hat)/grid.get_cell_volume();
        const auto alpha=positive_stationary_point(a0,a1,a2,a3);
#pragma omp parallel for schedule(static)
        for (std::size_t i=0; i<u.size(); ++i) u[i]+=alpha*w[i];
    }

    void admm_step(StepTarget& target, CellField& u) {
        proximal_quartic(u,lambda,c.rho,v);
#pragma omp parallel for schedule(static)
        for (std::size_t i=0; i<u.size(); ++i) w[i]=c.rho*v[i]-lambda[i];
        target.solve_admm(w,u,hat);
#pragma omp parallel for schedule(static)
        for (std::size_t i=0; i<u.size(); ++i) lambda[i]+=c.rho*(u[i]-v[i]);
    }

  public:
    GridSolver(const Grid& g, const Config& params)
        :grid(g),c(params),sec(c.secant()),psd(c.method=="PSD"),
         v((sec||psd)?0:grid.get_cell_count()),lambda(v.size()),
         w(sec?0:grid.get_cell_count()),r(w.size()),hat(w.size()) {
        if (sec) solver=std::make_unique<SecADMMSolver>(grid,c);
    }
    StepDiagnostics solve(StepTarget& target, CellField& u, const CellField* older,
                          const IterationObserver& trace) {
        if (sec) return solver->solve_time_step(target,u,trace,older);
        std::fill(lambda.begin(),lambda.end(),0.);
        u=target.previous();
        const bool startup=!older;
        const double gamma=psd?3*grid.cell_inner_product(u,u)/
            (grid.get_lx()*grid.get_ly()*grid.get_lz()):0;
        StepDiagnostics d;
        d.opt_tolerance=c.opt_atol;
        if (startup) target.transforms().forward(u,hat);
        for (int k=0; k<=c.max_iterations; ++k) {
            // BE uses the maintained Fourier coefficients. All BDF2 solvers
            // transform the actual array for the normalized stopping test.
            if (startup) target.residual(u,hat,r);
            else target.residual(u,r);
            d.iterations=k;
            d.opt_norm=grid.cell_l2_norm(r);
            if (!std::isfinite(d.opt_norm)) throw std::runtime_error("Nonfinite residual");
            if (!k && startup) d.opt_tolerance=be_tol*std::max(1.,d.opt_norm);
            const bool done=d.opt_norm<=d.opt_tolerance || k==c.max_iterations;
            if (done) target.verify(u,d.opt_tolerance,d,startup?&hat:nullptr);
            trace(d);
            if (done) break;
            if (psd) psd_step(target,u,gamma);
            else admm_step(target,u);
        }
        return d;
    }
};

int main(int argc,char** argv) try {
    if (argc!=6) throw std::invalid_argument("pfc_frozen N threads BE|ADMM|SecADMM|PSD folder run_id");
    const int n=std::stoi(argv[1]);
    const std::string method=argv[3];
    const fs::path dir=argv[4];
    const std::string id=argv[5];
    const bool startup=method=="BE";
    Config c;
    c.method=startup?"ADMM":(method=="SecADMM"?"SECADMM":method);
    if (!c.secant() && c.method!="PSD" && c.method!="ADMM") throw std::invalid_argument("method");
    c.nx=c.ny=c.nz=n;
    c.lx=c.ly=c.lz=2*std::acos(-1.);
    c.pfc_epsilon=0.35; c.mean=-0.35; c.amplitude=0.1;
    c.rho=1; c.tau=0.125; c.final_time=0.25; c.stabilization_sigma=0.125;
    double initial=0;
    if (!startup) {
        std::ifstream in(dir/"initial_norm.txt");
        if (!(in>>initial) || initial<0 || !std::isfinite(initial))
            throw std::runtime_error("Missing or invalid BDF2 normalization");
    }
    // Supply the same equivalent threshold to all native solvers, whose
    // relative options use different scales for smooth and crystal data.
    c.opt_atol=startup?be_tol:bdf2_tol*std::max(1.,initial);
    c.opt_rtol=0; c.max_iterations=160;
    c.num_threads=std::stoi(argv[2]);
    c.validate();
    configure_parallelism(c.num_threads);
    Grid grid(n,n,n,c.lx,c.ly,c.lz);
    if (parallel_thread_count(grid.get_cell_count())!=c.num_threads)
        throw std::invalid_argument("Unexpected thread count");
    CellField u0,u1;
    if (startup) {
        fs::create_directories(dir);
        u0.resize(grid.get_cell_count());
        for(int i=0;i<n;++i) for(int j=0;j<n;++j) for(int k=0;k<n;++k)
            u0[grid.idx_center(i,j,k)]=c.mean+c.amplitude*std::cos(grid.x_center(i))*
                                 std::cos(grid.y_center(j))*std::cos(grid.z_center(k));
        save(dir/"u0.bin",u0);
    } else {
        u0=read(dir/"u0.bin",grid.get_cell_count());
        u1=read(dir/"u1.bin",grid.get_cell_count());
    }
    c.mean=grid.cell_mean(u0);
    CellField u(grid.get_cell_count());
    StepTarget target(grid,c);
    GridSolver solver(grid,c);
    std::vector<Iteration> history;
    history.reserve(c.max_iterations+1);
    // The separate complete warmup for each method primes the machine.
    // Also activate OpenMP workers and FFT plans in each new process.
    // The repeated assembly cannot reuse a previous transform since u0!=u1.
    if (!startup) target.assemble(u1,nullptr,&u0);
    const auto first=target.transforms().fft_count();
    const IterationObserver trace=[&](const auto& d) {
        history.push_back({d.iterations,d.opt_norm,target.transforms().fft_count()-first});
    };
    const auto start=std::chrono::steady_clock::now();
    target.assemble(startup?u0:u1,nullptr,startup?nullptr:&u0);
    auto d=solver.solve(target,u,startup?nullptr:&u0,trace);
    const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    const auto peak=peak_bytes();
    const auto count=target.transforms().fft_count()-first;
    if (history.empty() || history.front().k!=0) throw std::runtime_error("Missing k=0");
    if (startup) initial=history.front().residual;
    const auto denominator=std::max(1.,initial);
    if (std::abs(initial-history.front().residual)>1.e-12*denominator)
        throw std::runtime_error("Initial residual differs from common history");
    if (!startup && count!=std::uint64_t(4*d.iterations+7)) throw std::runtime_error("FFT accounting");
    if (fs::exists(dir/(id+".csv"))) throw std::runtime_error("Repeated run id");
    std::ofstream log(dir/(id+".csv"));
    log.exceptions(std::ios::failbit | std::ios::badbit);
    log<<std::setprecision(17)<<"iteration,residual,fft,R_h\n";
    for(const auto& row:history)
        log<<row.k<<','<<row.residual<<','<<row.fft<<','<<row.residual/denominator<<'\n';
    std::cout<<std::setprecision(17)<<n<<','<<c.num_threads<<','<<method<<','<<d.iterations
             <<','<<count<<','<<elapsed<<','<<peak<<','<<d.opt_norm<<','<<d.opt_tolerance<<','
             <<d.mass_error<<','<<d.energy<<','<<d.certificate<<','<<d.accepted<<','
             <<initial<<','<<denominator<<','<<d.opt_norm/denominator<<'\n';
    if (!d.accepted) return 2;
    if (startup) {
        save(dir/"u1.bin",u);
        // The common BDF2 initial iterate is u1. Each timed solver also
        // evaluates this residual at k=0 and checks the shared scale above.
        target.assemble(u,nullptr,&u0);
        CellField r0(grid.get_cell_count());
        target.residual(u,r0);
        std::ofstream scale(dir/"initial_norm.txt");
        scale.exceptions(std::ios::failbit | std::ios::badbit);
        scale<<std::setprecision(17)<<grid.cell_l2_norm(r0)<<'\n';
    }
    else if (id.substr(0,2)=="01") save(dir/(method+".bin"),u);
    if (!startup && !c.secant() && id.substr(0,5)=="check") {
        // Independent check against the full native 3D production drivers.
        CellField copy;
        StepDiagnostics check;
        if (method=="ADMM") {
            ADMMSolver native(grid,c);
            native.import_multiplier(CellField(u.size(),0.));
            check=native.solve_time_step(target,copy);
        } else {
            PSDSolver native(grid,c);
            check=native.solve_time_step(target,copy);
        }
        if (!check.accepted || check.iterations!=d.iterations)
            throw std::runtime_error("Native acceptance mismatch");
        for (std::size_t i=0; i<u.size(); ++i)
            if (std::abs(u[i]-copy[i])>1e-12) throw std::runtime_error("Native field mismatch");
    }
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
