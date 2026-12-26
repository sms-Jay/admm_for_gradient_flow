// Matched replays. The diagnostic target observes the outputs separately;
// no reference arrays are constructed during timed runs.
#include "frozen_core.inc"
#include <array>
#include <vector>
#include <complex>

namespace experiment {
namespace {
struct History {
    CellField last,older,third;
    int step;
};
Parameters frozen_case(const std::string& model,int n,const fs::path& input) {
    Parameters p;
    p.study="E12"; p.role="E14"; p.id=model; p.model=model.substr(0,3);
    p.nx=p.ny=n; p.threads=4; p.method="SECADMM"; p.steps=100;
    p.order=2; p.max_iterations=500; p.epsilon=model=="SS"?.03:.02;
    p.beta=model=="NSS1"?1:2; p.rho=model=="NSS2"?std::sqrt(17./8.):1.;
    p.final_time=model=="SS"?1.:.4;
    if(model=="PFC"){p.mean=-.35;p.epsilon=.35;p.final_time=12.5;p.initial="pfc_smooth";}
    p.tolerance=1.e-8; p.cold=true; p.validate();
    std::ifstream in(input/"parameters.txt",std::ios::binary);
    std::ostringstream cfg,archive;
    archive<<in.rdbuf(); p.write(cfg);
    if(archive.str()!=cfg.str())throw std::runtime_error("Inconsistent history "+input.string());
    p.absolute_tolerance=0;
    p.threads=1; p.validate();
    return p;
}
History read_fields(const Grid& g,const fs::path& input,int step) {
    const auto file=input/(std::to_string(step)+".bin");
    const auto m=g.get_cell_count();
    if(fs::file_size(file)!=3*m*sizeof(double))throw std::runtime_error("Unexpected array size");
    std::ifstream h(file,std::ios::binary);
    h.exceptions(std::ios::badbit|std::ios::failbit);
    History f{CellField(m),CellField(m),CellField(m),step};
    get_field(h,f.last); get_field(h,f.older); get_field(h,f.third);
    return f;
}
#ifndef SECANT_ORACLE
void compare(const Parameters& p,const Grid& grid,const History& h,std::ostream& out) {
    CellField zero(h.last.size(),0),answer(h.last.size());
    for(int r=0;r<=4;r++){
        for(int pos=0;pos<4;pos++) {
            const int mask=(pos+r)%4;
            Target t(grid,p);
            Solver solver(t);
            solver.with_secant=(mask&1)!=0; solver.with_predictor=(mask&2)!=0;
            solver.previous2=h.third;
            const auto start=Clock::now();
            t.assemble(h.last,h.older,zero,true);
            const auto a=solver.solve(h.last,answer,h.step,nullptr);
            const double elapsed=seconds(start);
            const auto& z=t.profile;
            out<<p.id<<','<<p.nx<<','<<h.step<<','<<r<<','<<pos<<','<<mask<<','
               <<solver.with_secant<<','<<solver.with_predictor<<','<<a.k<<','<<elapsed<<','
               <<a.absolute.grid_residual<<','<<a.absolute.maintained_residual<<','
               <<a.common_k<<','<<a.accepted<<','<<a.stop_reason<<','
               <<t.forward_count+t.inverse_count<<','<<a.absolute.forward_fft+a.absolute.inverse_fft<<','
               <<z.predictions<<','<<z.secants<<','<<z.clamps<<','<<z.tiny<<','<<a.certificate
               <<','<<a.residual<<','<<solver.normalization_scale<<'\n';
            if(!a.accepted || a.k!=a.common_k || !(a.residual<=p.tolerance) ||
               z.predictions!=(solver.with_predictor && a.k>0) ||
               z.secants!=static_cast<unsigned>(solver.with_secant?a.k:0))
                throw std::runtime_error("Acceptance/switch check failed");
        }
    }
}
#else
#include "oracle.inc"
#endif

void run_study(const fs::path& source,const fs::path& out) {
    if(fs::exists(out))throw std::runtime_error("Use an unused output path");
    fs::create_directories(out.parent_path());
    std::ofstream csv(out);
    csv.exceptions(std::ios::badbit|std::ios::failbit);
    csv<<std::setprecision(17);
#ifdef SECANT_ORACLE
    csv<<oracle_columns;
#else
    csv<<"model,N,j,repeat,position,setting,secant,predictor,k,seconds,grid,internal,first,accepted,status,"
         "fft,check_fft,predictions,updates,clipped,tiny,certificate,R_h,scale\n";
#endif
    configure_parallelism(1);
    for(int n:{64,128,256}) {
#ifdef SECANT_ORACLE
        if(n!=64)continue;
#endif
        for(const std::string model:{"SS","NSS1","NSS2","PFC"}) {
            const auto input=source/(model+"_"+std::to_string(n));
            const auto p=frozen_case(model,n,input);
            const Grid g(n,n,p.lx,p.ly,true);
            for(int step:{2,50,100}) {
                auto hist=read_fields(g,input,step);
                compare(p,g,hist,csv);
                csv.flush();
            }
            std::cout<<model<<' '<<n<<" done"<<std::endl;
        }
    }
}
}
}
int main(int argc,char** argv) try {
    if(argc!=3)throw std::runtime_error("Expected: executable INPUT_HISTORY_ROOT OUTPUT_FILE.csv");
    experiment::run_study(argv[1],argv[2]);
}catch(const std::exception& e){
    std::cerr<<e.what()<<'\n';return 1;
}
