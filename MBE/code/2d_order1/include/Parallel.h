#ifndef MBE_2D_PARALLEL_H
#define MBE_2D_PARALLEL_H

#include <algorithm>
#include <cstddef>
#include <stdexcept>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace mbe {

inline int available_thread_count() noexcept {
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

// Avoid starting a large team for small arrays. num_threads and
// OMP_NUM_THREADS set the upper bound; each worker gets at least 1024 cells.
inline int parallel_thread_count(std::size_t cell_count) noexcept {
#ifdef _OPENMP
    if (omp_in_parallel())
        return 1;
    const std::size_t useful_threads = std::max<std::size_t>(1, cell_count / 1024);
    return static_cast<int>(
        std::min<std::size_t>(static_cast<std::size_t>(omp_get_max_threads()), useful_threads));
#else
    (void)cell_count;
    return 1;
#endif
}

inline int current_thread_index() noexcept {
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

inline void configure_parallelism(int num_threads) {
    if (num_threads < 0) {
        throw std::invalid_argument("num_threads must be nonnegative.");
    }
#ifdef _OPENMP
    if (num_threads > 0)
        omp_set_num_threads(num_threads);
#else
    if (num_threads > 1) {
        throw std::invalid_argument("This executable was built without OpenMP.");
    }
#endif
}

} // namespace mbe

#endif // MBE_2D_PARALLEL_H
