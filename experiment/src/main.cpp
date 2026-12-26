#include "Experiment.h"
#include <fstream>
#include <iostream>
#include <stdexcept>

int main(int argc, char** argv) {
    try {
        experiment::Parameters parameters;
#ifdef EXPERIMENT_DEFAULT_OUTPUT_DIRECTORY
        parameters.output = EXPERIMENT_DEFAULT_OUTPUT_DIRECTORY;
#endif
        for (int i = 1; i < argc; ++i) {
            std::string key = argv[i];
            if (key == "--help") {
                std::cout << "phase_experiment --config case.cfg [--key value]\n"
                             "E12 solvers: SECADMM, PADMM. Also ADMM, ADMM_J and PSD.\nUse run_experiment.ps1 -List for E1-E7 configurations.\n";
                return 0;
            }
            if (++i == argc || key.rfind("--", 0) != 0)
                throw std::runtime_error("Expected --key value.");
            if (key == "--padmm_oracle" && std::string(argv[i]) == "true")
                return experiment::padmm_oracle();
            if (key == "--self_check") {
                if (std::string(argv[i]) != "true")
                    throw std::runtime_error("Use --self_check true.");
                return experiment::self_check();
            }
            if (key == "--config") {
                std::ifstream file(argv[i]);
                if (!file)
                    throw std::runtime_error("Cannot open configuration.");
                std::string line;
                while (std::getline(file, line)) {
                    if (line.empty() || line[0] == '#')
                        continue;
                    auto equal = line.find('=');
                    if (equal == std::string::npos)
                        throw std::runtime_error("Expected key=value.");
                    parameters.set(line.substr(0, equal), line.substr(equal + 1));
                }
            } else
                parameters.set(key.substr(2), argv[i]);
        }
        parameters.validate();
        return experiment::run(parameters);
    } catch (const std::exception& e) {
        std::cerr << "Experiment failed: " << e.what() << '\n';
        return 1;
    }
}
