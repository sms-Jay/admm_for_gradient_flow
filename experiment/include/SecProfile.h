#pragma once
#include <cstdint>
#include <ostream>
namespace experiment {
struct SecProfile {
    std::uint64_t prox_calls=0,predictions=0,secants=0,clamps=0,tiny=0,fallbacks=0;
    double parameters=0,prediction=0,proximal=0,secant=0,gradient=0,adjoint=0,forward=0,
           inverse=0,fourier=0,multiplier=0,residual=0,copy=0;
    std::uint64_t allocations=0,allocated_bytes=0,linear_solves=0,linear_fft=0,residual_fft=0;
    void begin();
    void end();
    void emit(std::ostream&,int) const;
    static constexpr auto header="step,prox_calls,predictions,secants,clamps,tiny,fallbacks,parameters,prediction,proximal,secant,gradient,adjoint,forward,inverse,fourier,multiplier,residual,copy,allocations,allocated_bytes,peak_bytes,linear_solves,linear_fft,residual_fft";
};
}
