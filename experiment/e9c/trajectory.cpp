// Target and Solver are private to Experiment.cpp. Compile the existing
// implementation once, inside this separate driver, without changing the
// common executable or the fingerprints used by E1--E10.
#include "../src/Experiment.cpp"

namespace experiment {
void start_step(Solver& solver, bool reuse) {
    // With warm=true and cold=false the kernel takes lambda as supplied.
    // The next proximal subproblem overwrites v. Do not use the conditional
    // warm-start flag set by the previous solve.
    if (!reuse)
        for (int j = 0; j < 4; ++j)
            std::fill(solver.lambda[j].begin(), solver.lambda[j].end(), 0.);
    solver.warm = true;
    solver.spectral_state = false;
}

double multiplier_norm(const Solver& solver) {
    double norm2 = 0;
    for (int j = 0; j < 4; ++j)
        norm2 += solver.t.dot(solver.lambda[j], solver.lambda[j]);
    return std::sqrt(norm2);
}

int trajectory(Parameters p, const std::string& strategy) {
    p.validate();
    if (p.study!="E9c" || p.model!="NSS" || p.initial!="two_mode" || p.source!="none" ||
        p.order!=2 || p.beta!=1 || p.rho!=1 || p.fixed_alpha!=1 || p.cold || p.full_state ||
        p.mode!="evolution" || p.absolute_tolerance<=0 || p.method=="PSD" ||
        (strategy!="Reset" && strategy!="Reuse"))
        throw std::runtime_error("Not an E9c trajectory.");
    if (!fs::create_directories(p.output))
        throw std::runtime_error("Choose a new E9c output directory.");
    const fs::path dir(p.output);
    std::ofstream config(dir/"config.txt"), steps(dir/"steps.csv"),
                  verification(dir/"absolute_history.csv"), history(dir/"iteration_history.csv");
    for (auto* file : {&config,&steps,&verification,&history}) {
        file->exceptions(std::ios::badbit | std::ios::failbit);
        *file << std::setprecision(17);
    }
    p.write(config);
    config << "restart_strategy=" << strategy << "\nstopping_residual=unscaled_projected_grid_gradient\n";
    config.close();
    configure_parallelism(p.threads);
    Grid grid(p.nx,p.ny,p.lx,p.ly,true);
    Target target(grid,p);
    Solver solver(target);
    CellField u=initial_field(grid,p), older=u, candidate(u.size()), source(u.size(),0);
    solver.absolute_history=&verification;
    verification << "step,k,maintained_residual,grid_residual,absolute_tolerance,threshold_reached,"
                    "accepted,solver_forward_fft,solver_inverse_fft,verification_forward_fft,"
                    "verification_inverse_fft,verification_seconds\n";
    history << "step,k,R_h,primal,dual,error_u,objective_gap,joint_error,alpha,seconds,forward_fft,"
               "inverse_fft,error_linf\n";
    steps << "model,solver,restart_strategy,N,time_step,physical_time,final_absolute_residual,"
             "inner_iterations,cumulative_iterations,FFT_count,zero_sweep,convergence_status,"
             "stop_reason,solver_fft,verification_fft,initial_multiplier_norm,final_multiplier_norm\n";
    int cumulative=0;
    for (int j=1; j<=p.steps; ++j) {
        target.forward_count=target.inverse_count=0;
        target.assemble(u,older,source,j>1);
        start_step(solver,j>1 && strategy=="Reuse");
        const double initial_lambda=multiplier_norm(solver);
        const auto result=solver.solve(u,candidate,j,&history);
        const auto& check=result.absolute;
        const bool first_hit=result.accepted && check.first_below_tolerance==result.k;
        // OpenMP reduction order can change the last bits of a norm even
        // though the multiplier array was untouched during a zero-sweep step.
        const double final_lambda=multiplier_norm(solver);
        const bool preserved=result.k>0 || (candidate==u &&
            std::abs(final_lambda-initial_lambda)<=8*std::numeric_limits<double>::epsilon()*initial_lambda);
        const bool ok=first_hit && preserved;
        cumulative+=result.k;
        const auto solver_fft=target.forward_count+target.inverse_count;
        const auto verification_fft=check.forward_fft+check.inverse_fft;
        steps << p.model << ',' << (p.method=="ADMM"?"ADMM":"ADMM-Search") << ',' << strategy
              << ',' << p.nx << ',' << j << ',' << j*target.tau << ',' << check.grid_residual
              << ',' << result.k << ',' << cumulative << ',' << solver_fft+verification_fft
              << ',' << (result.k==0 && ok) << ',' << (ok?"converged":"failed") << ','
              << (!preserved?"zero_sweep_changed":result.accepted && !first_hit?
                  "rejected_first_hit":result.stop_reason) << ',' << solver_fft << ','
              << verification_fft << ',' << initial_lambda << ',' << final_lambda << '\n';
        steps.flush();
        verification.flush();
        history.flush();
        if (!ok) return 2;
        older.swap(u);
        u.swap(candidate);
    }
    return 0;
}
} // namespace experiment

int main(int argc,char** argv) {
    try {
        experiment::Parameters p;
        std::string strategy;
        for (int i=1; i<argc; i+=2) {
            const std::string option=argv[i];
            if (i+1>=argc || option.rfind("--",0)!=0) throw std::runtime_error("Expected --key value.");
            if (option=="--restart_strategy") strategy=argv[i+1];
            else p.set(option.substr(2),argv[i+1]);
        }
        return experiment::trajectory(p,strategy);
    } catch (const std::exception& e) {
        std::cerr << "E9c: " << e.what() << '\n';
        return 1;
    }
}
