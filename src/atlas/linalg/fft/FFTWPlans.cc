/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "atlas/linalg/fft/FFTWPlans.h"

#if ATLAS_HAVE_FFTW

#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <map>
#include <mutex>
#include <set>
#include <tuple>
#include <utility>

#include "fftw3.h"

#include "eckit/utils/SafeCasts.h"

#include "atlas/linalg/fft/VendorTraps.h"
#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Log.h"
#include "atlas/runtime/Trace.h"

namespace atlas::linalg::fftw {

namespace {

// FFTW's functions in double precision (libfftw3) or single (libfftw3f, if of the build): separate libraries, each
// with its plans and wisdom. But for wisdom (only of FFTW itself, which builds with its threads library are of),
// these are functions that the FFTW interfaces of vendor libraries have as well
template <typename Real>
struct Functions;

#if ATLAS_HAVE_FFTW_THREADS
#define ATLAS_FFTW_WISDOM(X)                                                                                           \
    static char* export_wisdom() { return X(export_wisdom_to_string)(); }                                              \
    static int import_wisdom(const char* wisdom) { return X(import_wisdom_from_string)(wisdom); }                      \
    static void forget_wisdom() { X(forget_wisdom)(); }
#else
#define ATLAS_FFTW_WISDOM(X)                                                                                           \
    static void forget_wisdom() {}
#endif

#define ATLAS_FFTW_FUNCTIONS(REAL, X)                                                                                  \
    template <>                                                                                                        \
    struct Functions<REAL> {                                                                                           \
        using Plan    = X(plan);                                                                                       \
        using Complex = X(complex);                                                                                    \
        static Plan plan(const Transform& t, REAL* real, std::complex<REAL>* complex, unsigned flags) {                \
            auto* c = reinterpret_cast<Complex*>(complex);                                                             \
            return t.inverse ? X(plan_many_dft_c2r)(1, &t.n, t.howmany, c, nullptr, 1, t.dist_complex, real, nullptr,  \
                                                    1, t.dist_real, flags)                                             \
                             : X(plan_many_dft_r2c)(1, &t.n, t.howmany, real, nullptr, 1, t.dist_real, c, nullptr, 1,  \
                                                    t.dist_complex, flags);                                            \
        }                                                                                                              \
        static void execute(Plan plan, bool inverse, REAL* real, std::complex<REAL>* complex) {                        \
            auto* c = reinterpret_cast<Complex*>(complex);                                                             \
            inverse ? X(execute_dft_c2r)(plan, c, real) : X(execute_dft_r2c)(plan, real, c);                           \
        }                                                                                                              \
        static void destroy(Plan plan) { X(destroy_plan)(plan); }                                                      \
        static void* allocate(size_t bytes) { return X(malloc)(bytes); }                                               \
        static void free(void* memory) { X(free)(memory); }                                                            \
        ATLAS_FFTW_WISDOM(X)                                                                                           \
    }

#define ATLAS_FFTW_DOUBLE(name) fftw_##name
#define ATLAS_FFTW_SINGLE(name) fftwf_##name

ATLAS_FFTW_FUNCTIONS(double, ATLAS_FFTW_DOUBLE);
#if ATLAS_HAVE_FFTW_SINGLE
ATLAS_FFTW_FUNCTIONS(float, ATLAS_FFTW_SINGLE);
#endif

// Never destroyed: plans can be destroyed with static objects, at exit
std::mutex& planner_mutex() {
    static auto* mutex = new std::mutex;
    return *mutex;
}

// Where FFTW has its threads library, its planner is also made to serialise those planning elsewhere in the process,
// under other locks
void make_planner_thread_safe() {
#if ATLAS_HAVE_FFTW_THREADS
    static std::once_flag once;
    std::call_once(once, [] {
        fftw_make_planner_thread_safe();
#if ATLAS_HAVE_FFTW_SINGLE_THREADS
        fftwf_make_planner_thread_safe();
#endif
    });
#endif
}

std::atomic<size_t> planned_estimated{0};
std::atomic<size_t> planned_from_wisdom{0};
std::atomic<size_t> planned_measured{0};

// FFTW executes a plan on arrays aligned as those it was made with. Its notion of alignment is of the instruction
// set it runs with (16 to 64 bytes): positions within 64 bytes tell apart all it can
constexpr size_t alignment = 64;

int alignment_of(const void* p) {
    return static_cast<int>(reinterpret_cast<std::uintptr_t>(p) % alignment);
}

// An array of FFTW's, positioned within its memory as another array is aligned
template <typename Real, typename T>
struct Scratch {
    Scratch(const size_t size, const T* like):
        memory(Functions<Real>::allocate(size * sizeof(T) + alignment)),
        data(reinterpret_cast<T*>(static_cast<char*>(memory) + alignment_of(like))) {
        ATLAS_ASSERT(memory != nullptr);
    }
    ~Scratch() { Functions<Real>::free(memory); }

    Scratch(const Scratch&)            = delete;
    Scratch& operator=(const Scratch&) = delete;

    void* const memory;
    T* const data;
};

// A plan, destroyed with the last of its users
template <typename Real>
struct Plan {
    explicit Plan(typename Functions<Real>::Plan p): plan(p) {}
    ~Plan() {
        std::lock_guard lock(planner_mutex());
        Functions<Real>::destroy(plan);
    }

    Plan(const Plan&)            = delete;
    Plan& operator=(const Plan&) = delete;

    const typename Functions<Real>::Plan plan;
};

// (planning, inverse, n, howmany, dist_real, dist_complex, alignment of the real and of the complex array)
using Key = std::tuple<Planning, bool, int, int, int, int, int, int>;

template <typename Real>
Key key_of(const Planning planning, const Transform& t, const Real* real, const std::complex<Real>* complex) {
    ATLAS_ASSERT_MSG(static_cast<const void*>(real) != static_cast<const void*>(complex),
                     "FFTW: transforms in place are not supported");
    return Key(planning, t.inverse, t.n, t.howmany, t.dist_real, t.dist_complex, alignment_of(real),
               alignment_of(complex));
}

// What the process has of FFTW's, used under the planner's lock: the plans made (thousands for a reduced grid), and
// which wisdom was imported (megabytes of text, not parsed again). Never destroyed, as the lock
template <typename Real>
struct Process {
    std::map<Key, std::shared_ptr<Plan<Real>>> plans;
    std::set<std::pair<size_t, size_t>> imported;  // (hash, size) of wisdom
};

template <typename Real>
Process<Real>& process() {
    static auto* p = new Process<Real>;
    return *p;
}

// A plan of the process, made if there is none: estimated, or measured unless FFTW has wisdom of it
template <typename Real>
std::shared_ptr<Plan<Real>> shared_plan(const Key& key, const Transform& t, const Real* real_like,
                                        const std::complex<Real>* complex_like) {
    std::lock_guard lock(planner_mutex());
    std::shared_ptr<Plan<Real>>& shared = process<Real>().plans[key];
    if (shared) {
        return shared;
    }

    ATLAS_TRACE("FFTW: plan");
    const size_t many = eckit::into_unsigned(t.howmany - 1);
    Scratch<Real, Real> real(many * eckit::into_unsigned(t.dist_real) + eckit::into_unsigned(t.n), real_like);
    Scratch<Real, std::complex<Real>> complex(
        many * eckit::into_unsigned(t.dist_complex) + eckit::into_unsigned(t.n / 2 + 1), complex_like);

    typename Functions<Real>::Plan p = nullptr;
    if (std::get<Planning>(key) == Planning::estimate) {
        p = Functions<Real>::plan(t, real.data, complex.data, FFTW_ESTIMATE);
        ++planned_estimated;
    }
    else {
        p = Functions<Real>::plan(t, real.data, complex.data, FFTW_MEASURE | FFTW_WISDOM_ONLY);
        if (p != nullptr) {
            ++planned_from_wisdom;
        }
        else {
            static bool warned = false;  // (under the lock)
            if (not warned) {
                warned = true;
                Log::warning() << "FFT backend \"fftw-measure\" without FFTW wisdom of its plans, which are measured "
                                  "(slow): import the wisdom of a process that has made them"
                               << std::endl;
            }
            p = Functions<Real>::plan(t, real.data, complex.data, FFTW_MEASURE);
            ++planned_measured;
        }
    }
    ATLAS_ASSERT_MSG(p != nullptr, "FFTW: plan not created");

    shared.reset(new Plan<Real>(p));
    return shared;
}

int to_int(const size_t value) {
    return eckit::into_signed<int>(value);
}

}  // namespace

// --------------------------------------------------------------------------------------------------------------------

Transform inverse(size_t howmany, size_t n, size_t dist_complex, size_t dist_real) {
    return {true, to_int(n), to_int(howmany), to_int(dist_real), to_int(dist_complex)};
}

Transform forward(size_t howmany, size_t n, size_t dist_real, size_t dist_complex) {
    return {false, to_int(n), to_int(howmany), to_int(dist_real), to_int(dist_complex)};
}

Planned planned() {
    return {planned_estimated, planned_from_wisdom, planned_measured};
}

// --------------------------------------------------------------------------------------------------------------------

template <typename Real>
struct Plans<Real>::Used {
    typename Functions<Real>::Plan get(const Key& key, const Transform& t, const Real* real,
                                       const std::complex<Real>* complex) {
        std::lock_guard lock(mutex);
        auto it = plans.find(key);
        if (it == plans.end()) {
            it = plans.emplace(key, shared_plan(key, t, real, complex)).first;
        }
        return it->second->plan;
    }

    std::map<Key, std::shared_ptr<Plan<Real>>> plans;
    std::mutex mutex;  // protects plans
};

template <typename Real>
Plans<Real>::Plans(const Planning planning): planning_(planning), used_(new Used) {
    make_planner_thread_safe();
}

template <typename Real>
Plans<Real>::~Plans() = default;

template <typename Real>
void Plans<Real>::plan(const Transform& t, const Real* real, const std::complex<Real>* complex) {
    used_->get(key_of(planning_, t, real, complex), t, real, complex);
}

template <typename Real>
void Plans<Real>::execute(const Transform& t, Real* real, std::complex<Real>* complex) {
    const auto plan = used_->get(key_of(planning_, t, real, complex), t, real, complex);

#if ATLAS_FFTW_IS_VENDOR
    const fft::VendorTraps untrapped;
#endif
    Functions<Real>::execute(plan, t.inverse, real, complex);
}

template class Plans<double>;
#if ATLAS_HAVE_FFTW_SINGLE
template class Plans<float>;
#endif

// --------------------------------------------------------------------------------------------------------------------

namespace {

// (plans in use are their users', and the others are destroyed after the lock, which their destructors take)
template <typename Real>
std::map<Key, std::shared_ptr<Plan<Real>>> forget_plans() {
    std::map<Key, std::shared_ptr<Plan<Real>>> plans;
    plans.swap(process<Real>().plans);
    process<Real>().imported.clear();
    Functions<Real>::forget_wisdom();
    return plans;
}

}  // namespace

void forget() {
    make_planner_thread_safe();

    std::map<Key, std::shared_ptr<Plan<double>>> fp64;
#if ATLAS_HAVE_FFTW_SINGLE
    std::map<Key, std::shared_ptr<Plan<float>>> fp32;
#endif
    std::lock_guard lock(planner_mutex());
    fp64 = forget_plans<double>();
#if ATLAS_HAVE_FFTW_SINGLE
    fp32 = forget_plans<float>();
#endif
}

// --------------------------------------------------------------------------------------------------------------------

#if ATLAS_HAVE_FFTW_THREADS

namespace {

// Wisdom of a precision, under the planner's lock

template <typename Real>
bool import_once(const std::string& wisdom) {
    const std::pair<size_t, size_t> id(std::hash<std::string>()(wisdom), wisdom.size());
    if (process<Real>().imported.count(id) == 0) {
        if (Functions<Real>::import_wisdom(wisdom.c_str()) == 0) {
            return false;
        }
        process<Real>().imported.insert(id);
    }
    return true;
}

template <typename Real>
std::string exported() {
    char* wisdom = Functions<Real>::export_wisdom();
    const std::string text(wisdom == nullptr ? "" : wisdom);
    std::free(wisdom);
    return text;
}

// (FFTW's text of wisdom in single precision starts "(fftw-<version> fftwf_wisdom ...")
const char* const single_precision_wisdom = " fftwf_wisdom ";

}  // namespace

// The text of FFTW's wisdom in double precision, followed by that of single precision if the process has plans or
// wisdom of it

std::string wisdom() {
    std::lock_guard lock(planner_mutex());
    std::string wisdom = exported<double>();
#if ATLAS_HAVE_FFTW_SINGLE_THREADS
    if (not process<float>().plans.empty() || not process<float>().imported.empty()) {
        wisdom += exported<float>();
    }
#endif
    return wisdom;
}

bool import_wisdom(const std::string& wisdom) {
    const size_t name   = wisdom.find(single_precision_wisdom);
    const size_t single = name == std::string::npos ? wisdom.size() : wisdom.rfind('(', name);
    if (single == std::string::npos) {
        return false;
    }

    std::lock_guard lock(planner_mutex());
    if (not import_once<double>(wisdom.substr(0, single))) {
        return false;
    }
#if ATLAS_HAVE_FFTW_SINGLE_THREADS
    if (single < wisdom.size()) {
        return import_once<float>(wisdom.substr(single));
    }
#endif
    return true;
}

#else

std::string wisdom() {
    return {};
}

bool import_wisdom(const std::string&) {
    return false;
}

#endif

std::string version() {
    return fftw_version;
}

}  // namespace atlas::linalg::fftw

#else

// Without FFTW: its backends are not of the build (see fft/Backend.cc), so not constructed

namespace atlas::linalg::fftw {

Planned planned() {
    return {0, 0, 0};
}

void forget() {}

std::string wisdom() {
    return {};
}

bool import_wisdom(const std::string&) {
    return false;
}

std::string version() {
    return {};
}

// (for the backends' classes to compile)
template <typename Real>
struct Plans<Real>::Used {};

template <typename Real>
Plans<Real>::Plans(const Planning planning): planning_(planning) {}

template <typename Real>
Plans<Real>::~Plans() = default;

template class Plans<double>;

}  // namespace atlas::linalg::fftw

#endif
