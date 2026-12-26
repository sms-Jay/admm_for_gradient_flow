#include "SecProfile.h"
#include <cstdlib>
#include <new>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif

// Count ordinary new/new[] in the serial caller only (no OpenMP runtime malloc).
// The observed span includes progress streams but excludes checkpoint/field writes.
namespace {
thread_local experiment::SecProfile* active=nullptr;
std::uint64_t peak() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS m{};
    return GetProcessMemoryInfo(GetCurrentProcess(),&m,sizeof m)?m.PeakWorkingSetSize:0;
#else
    rusage r{};
    getrusage(RUSAGE_SELF,&r);
#ifdef __APPLE__
    return r.ru_maxrss;
#else
    return r.ru_maxrss*1024ULL;
#endif
#endif
}
}
void* operator new(std::size_t n) {
    if(void* p=std::malloc(n?n:1)) {
        if(active){++active->allocations; active->allocated_bytes+=n;}
        return p;
    }
    throw std::bad_alloc{};
}
void* operator new[](std::size_t n){return ::operator new(n);}
void operator delete(void* p) noexcept {std::free(p);}
void operator delete[](void* p) noexcept {std::free(p);}
void operator delete(void* p,std::size_t) noexcept {std::free(p);}
void operator delete[](void* p,std::size_t) noexcept {std::free(p);}
namespace experiment {
void SecProfile::begin(){*this={};active=this;}
void SecProfile::end(){active=nullptr;}
void SecProfile::emit(std::ostream& o,int step) const {
    o<<step<<','<<prox_calls<<','<<predictions<<','<<secants<<','<<clamps<<','<<tiny
     <<','<<fallbacks<<','<<parameters<<','<<prediction<<','<<proximal<<','<<secant
     <<','<<gradient<<','<<adjoint<<','<<forward<<','<<inverse<<','<<fourier
     <<','<<multiplier<<','<<residual<<','<<copy<<','<<allocations<<','<<allocated_bytes
     <<','<<peak()<<','<<linear_solves<<','<<linear_fft<<','<<residual_fft<<'\n';
}
}
