/*
 * (C) Copyright 2026- ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#include "FFTWMeasure.h"

#include "atlas/library/defines.h"

#if ATLAS_HAVE_FFTW_THREADS

#include <atomic>
#include <cstdlib>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <tuple>
#include <utility>

#include "eckit/utils/SafeCasts.h"

#include "atlas/linalg/fft/FFTWFunctions.h"
#include "atlas/linalg/fft/FFTWPlanner.h"
#include "atlas/runtime/Exception.h"
#include "atlas/runtime/Log.h"
#include "atlas/runtime/Trace.h"

namespace atlas::linalg {

namespace {

void make_planner_thread_safe() {
    static std::once_flag once;
    std::call_once(once, [] {
        fftw_make_planner_thread_safe();
#if ATLAS_HAVE_FFTW_SINGLE_THREADS
        fftwf_make_planner_thread_safe();
#endif
    });
}

int alignment_of(const double* p) {
    return fftw_alignment_of(const_cast<double*>(p));
}

#if ATLAS_HAVE_FFTW_SINGLE_THREADS
int alignment_of(const float* p) {
    return fftwf_alignment_of(const_cast<float*>(p));
}
#endif

template <typename Real>
int alignment_of(const std::complex<Real>* p) {
    return alignment_of(reinterpret_cast<const Real*>(p));
}

std::atomic<size_t> planned_from_wisdom{0};
std::atomic<size_t> planned_measured{0};

// An array of FFTW's, from the position aligned as another array: for plans of arrays aligned alike
template <typename T>
struct Scratch {
    Scratch(const size_t size, const T* like):
        memory(fftw_malloc(size * sizeof(T) + padding)),
        data(reinterpret_cast<T*>(static_cast<char*>(memory) + alignment_of(like))) {
        ATLAS_ASSERT(memory != nullptr);
    }
    ~Scratch() { fftw_free(memory); }

    Scratch(const Scratch&)            = delete;
    Scratch& operator=(const Scratch&) = delete;

    static constexpr size_t padding = 64;  // (beyond any alignment of FFTW's)
    void* const memory;
    T* const data;
};

struct Transform {
    bool inverse;  // c2r (or r2c)
    int n;         // real values of each transform
    int howmany;
    int dist_real;  // between transforms
    int dist_complex;
};

// A plan, destroyed with the last of its users
template <typename Real>
struct Plan {
    using Functions = FFTWFunctions<Real>;

    explicit Plan(typename Functions::Plan p): plan(p) {}
    ~Plan() {
        std::lock_guard lock(fftw_planner_mutex());
        Functions::destroy(plan);
    }

    Plan(const Plan&)            = delete;
    Plan& operator=(const Plan&) = delete;

    const typename Functions::Plan plan;
};

// A plan is of a transform and of the alignment of its arrays, which FFTW requires of the arrays it is executed on
using Key = std::tuple<bool, int, int, int, int, int, int>;

// What the process has of FFTW's, used under the planner's lock: the plans made, kept for the transforms to come
// (as a client setting up a transform per field does, each with the same plans: thousands for a reduced grid, not
// made again), and which wisdom was imported (megabytes of text, not parsed again). Never destroyed, as the lock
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

// The process' plan, made if there is none: from wisdom, else measured, which is slow (a cache with wisdom avoids it)
template <typename Real>
std::shared_ptr<Plan<Real>> shared_plan(const Key& key, const Transform& t, const Real* real_like,
                                        const std::complex<Real>* complex_like) {
    std::lock_guard lock(fftw_planner_mutex());
    std::shared_ptr<Plan<Real>>& shared = process<Real>().plans[key];
    if (shared) {
        return shared;
    }

    ATLAS_TRACE("FFTWMeasure: plan");
    const size_t many = eckit::into_unsigned(t.howmany - 1);
    Scratch<Real> real(many * eckit::into_unsigned(t.dist_real) + eckit::into_unsigned(t.n), real_like);
    Scratch<std::complex<Real>> complex(many * eckit::into_unsigned(t.dist_complex) + eckit::into_unsigned(t.n / 2 + 1),
                                        complex_like);

    using Functions = FFTWFunctions<Real>;
    auto plan       = [&](unsigned flags) {
        return t.inverse
                   ? Functions::plan_c2r(t.n, t.howmany, complex.data, t.dist_complex, real.data, t.dist_real, flags)
                   : Functions::plan_r2c(t.n, t.howmany, real.data, t.dist_real, complex.data, t.dist_complex, flags);
    };

    auto p = plan(FFTW_MEASURE | FFTW_WISDOM_ONLY);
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
        p = plan(FFTW_MEASURE);
        ATLAS_ASSERT_MSG(p != nullptr, "FFTWMeasure: plan not created");
        ++planned_measured;
    }

    shared.reset(new Plan<Real>(p));
    return shared;
}

}  // namespace

// --------------------------------------------------------------------------------------------------------------------

namespace {

// The plans used, of the process' (looked up there once: transforms on several threads share one lock only when they
// plan)
template <typename Real>
class UsedPlans {
public:
    typename FFTWFunctions<Real>::Plan get(const Transform& t, const Real* real, const std::complex<Real>* complex) {
        const Key key(t.inverse, t.n, t.howmany, t.dist_real, t.dist_complex, alignment_of(real),
                      alignment_of(complex));
        std::lock_guard lock(mutex_);
        auto it = plans_.find(key);
        if (it == plans_.end()) {
            it = plans_.emplace(key, shared_plan(key, t, real, complex)).first;
        }
        return it->second->plan;
    }

private:
    std::map<Key, std::shared_ptr<Plan<Real>>> plans_;
    std::mutex mutex_;  // protects plans_
};

}  // namespace

struct FFTWMeasure::Plans {
    fftw_plan get(const Transform& t, const double* real, const std::complex<double>* complex) {
        return fp64.get(t, real, complex);
    }
    UsedPlans<double> fp64;

#if ATLAS_HAVE_FFTW_SINGLE_THREADS
    fftwf_plan get(const Transform& t, const float* real, const std::complex<float>* complex) {
        return fp32.get(t, real, complex);
    }
    UsedPlans<float> fp32;
#endif
};

// --------------------------------------------------------------------------------------------------------------------

FFTWMeasure::FFTWMeasure(): plans_(new Plans) {
    make_planner_thread_safe();
}

FFTWMeasure::~FFTWMeasure() = default;

namespace {

// Wisdom of a precision, under the planner's lock: imported (once), and exported as text

template <typename Real, typename Import>
bool import_once(const std::string& wisdom, Import import) {
    const std::pair<size_t, size_t> id(std::hash<std::string>()(wisdom), wisdom.size());
    if (process<Real>().imported.count(id) == 0) {
        if (import(wisdom.c_str()) == 0) {
            return false;
        }
        process<Real>().imported.insert(id);
    }
    return true;
}

std::string exported(char* wisdom) {
    const std::string text(wisdom == nullptr ? "" : wisdom);
    std::free(wisdom);
    return text;
}

}  // namespace

// The wisdom of both precisions: the text of FFTW's in double precision, followed by that of single precision if there
// are plans or wisdom of it

bool FFTWMeasure::import_wisdom(const std::string& wisdom) {
    // (FFTW's text: "(<version> fftwf_wisdom ..." in single precision)
    const size_t name   = wisdom.find(" fftwf_wisdom ");
    const size_t single = name == std::string::npos ? wisdom.size() : wisdom.rfind('(', name);
    if (single == std::string::npos) {
        return false;
    }

    std::lock_guard lock(fftw_planner_mutex());
    if (not import_once<double>(wisdom.substr(0, single), fftw_import_wisdom_from_string)) {
        return false;
    }
#if ATLAS_HAVE_FFTW_SINGLE_THREADS
    if (single < wisdom.size()) {
        return import_once<float>(wisdom.substr(single), fftwf_import_wisdom_from_string);
    }
#endif
    return true;
}

std::string FFTWMeasure::wisdom() const {
    std::lock_guard lock(fftw_planner_mutex());
    std::string wisdom = exported(fftw_export_wisdom_to_string());
#if ATLAS_HAVE_FFTW_SINGLE_THREADS
    if (not process<float>().plans.empty() || not process<float>().imported.empty()) {
        wisdom += exported(fftwf_export_wisdom_to_string());
    }
#endif
    return wisdom;
}

void FFTWMeasure::forget() {
    make_planner_thread_safe();

    // (plans in use are their users', and the others destroyed after the lock their destructors take)
    std::map<Key, std::shared_ptr<Plan<double>>> plans;
#if ATLAS_HAVE_FFTW_SINGLE_THREADS
    std::map<Key, std::shared_ptr<Plan<float>>> plans_single;
#endif
    std::lock_guard lock(fftw_planner_mutex());
    plans.swap(process<double>().plans);
    process<double>().imported.clear();
    fftw_forget_wisdom();
#if ATLAS_HAVE_FFTW_SINGLE_THREADS
    plans_single.swap(process<float>().plans);
    process<float>().imported.clear();
    fftwf_forget_wisdom();
#endif
}

FFTWMeasure::Planned FFTWMeasure::planned() {
    return {planned_from_wisdom, planned_measured};
}

// --------------------------------------------------------------------------------------------------------------------

namespace {

Transform inverse(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out) {
    return {true, eckit::into_signed<int>(size_out), eckit::into_signed<int>(howmany), eckit::into_signed<int>(dist_out),
            eckit::into_signed<int>(dist_in)};
}

Transform forward(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out) {
    return {false, eckit::into_signed<int>(size_in), eckit::into_signed<int>(howmany), eckit::into_signed<int>(dist_in),
            eckit::into_signed<int>(dist_out)};
}

}  // namespace

void FFTWMeasure::do_plan_inverse_c2r(size_t size_out, std::complex<double>* in, double* out) const {
    plans_->get(inverse(1, size_out, size_out / 2 + 1, size_out), out, in);
}

void FFTWMeasure::do_plan_inverse_c2r_many(size_t howmany, size_t /*size_in*/, size_t size_out, size_t dist_in,
                                            size_t dist_out, std::complex<double>* in, double* out) const {
    plans_->get(inverse(howmany, size_out, dist_in, dist_out), out, in);
}

void FFTWMeasure::do_inverse_c2r(size_t size_out, std::complex<double>* in, double* out) const {
    fftw_execute_dft_c2r(plans_->get(inverse(1, size_out, size_out / 2 + 1, size_out), out, in),
                         reinterpret_cast<fftw_complex*>(in), out);
}

void FFTWMeasure::do_inverse_c2r_many(size_t howmany, size_t /*size_in*/, size_t size_out, size_t dist_in,
                                       size_t dist_out, std::complex<double>* in, double* out) const {
    fftw_execute_dft_c2r(plans_->get(inverse(howmany, size_out, dist_in, dist_out), out, in),
                         reinterpret_cast<fftw_complex*>(in), out);
}

void FFTWMeasure::do_plan_forward_r2c(size_t size_in, double* in, std::complex<double>* out) const {
    plans_->get(forward(1, size_in, size_in, size_in / 2 + 1), in, out);
}

void FFTWMeasure::do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t /*size_out*/, size_t dist_in,
                                            size_t dist_out, double* in, std::complex<double>* out) const {
    plans_->get(forward(howmany, size_in, dist_in, dist_out), in, out);
}

void FFTWMeasure::do_forward_r2c(size_t size_in, double* in, std::complex<double>* out) const {
    fftw_execute_dft_r2c(plans_->get(forward(1, size_in, size_in, size_in / 2 + 1), in, out), in,
                         reinterpret_cast<fftw_complex*>(out));
}

void FFTWMeasure::do_forward_r2c_many(size_t howmany, size_t size_in, size_t /*size_out*/, size_t dist_in,
                                       size_t dist_out, double* in, std::complex<double>* out) const {
    fftw_execute_dft_r2c(plans_->get(forward(howmany, size_in, dist_in, dist_out), in, out), in,
                         reinterpret_cast<fftw_complex*>(out));
}

// --------------------------------------------------------------------------------------------------------------------

#if ATLAS_HAVE_FFTW_SINGLE_THREADS

void FFTWMeasure::do_plan_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out,
                                           std::complex<float>* in, float* out) const {
    plans_->get(inverse(howmany, size_out, dist_in, dist_out), out, in);
}

void FFTWMeasure::do_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out,
                                      std::complex<float>* in, float* out) const {
    FFTWFunctions<float>::execute(plans_->get(inverse(howmany, size_out, dist_in, dist_out), out, in), in, out);
}

void FFTWMeasure::do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in,
                                           std::complex<float>* out) const {
    plans_->get(forward(howmany, size_in, dist_in, dist_out), in, out);
}

void FFTWMeasure::do_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in,
                                      std::complex<float>* out) const {
    FFTWFunctions<float>::execute(plans_->get(forward(howmany, size_in, dist_in, dist_out), in, out), in, out);
}

#else

void FFTWMeasure::do_plan_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out,
                                           std::complex<float>* in, float* out) const {
    FFT::do_plan_inverse_c2r_many(howmany, size_out, dist_in, dist_out, in, out);
}

void FFTWMeasure::do_inverse_c2r_many(size_t howmany, size_t size_out, size_t dist_in, size_t dist_out,
                                      std::complex<float>* in, float* out) const {
    FFT::do_inverse_c2r_many(howmany, size_out, dist_in, dist_out, in, out);
}

void FFTWMeasure::do_plan_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in,
                                           std::complex<float>* out) const {
    FFT::do_plan_forward_r2c_many(howmany, size_in, dist_in, dist_out, in, out);
}

void FFTWMeasure::do_forward_r2c_many(size_t howmany, size_t size_in, size_t dist_in, size_t dist_out, float* in,
                                      std::complex<float>* out) const {
    FFT::do_forward_r2c_many(howmany, size_in, dist_in, dist_out, in, out);
}

#endif

}  // namespace atlas::linalg

#else

// Without FFTW and its threads library: not a backend of the build (see fft/Backend.cc), so not constructed

namespace atlas::linalg {

void FFTWMeasure::forget() {}

FFTWMeasure::Planned FFTWMeasure::planned() {
    return {0, 0};
}

}  // namespace atlas::linalg

#endif
