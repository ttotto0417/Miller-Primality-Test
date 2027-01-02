#include "dataset_gen.hpp"
#include "deterministic_baselines.hpp"
#include "miller_grh.hpp"
#include "miller_rabin.hpp"
#include "modular_arith.hpp"
#include "sieve.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace primality;
using Clock = std::chrono::steady_clock;

// ============================================================================
// Anti-Optimization Barrier & Robust Timing Statistics
// ============================================================================

/// Compiler optimization barrier preventing dead-code elimination of benchmark sums.
template <typename T>
inline void do_not_optimize(const T& value) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    __asm__ __volatile__("" : : "g"(value) : "memory");
#else
    volatile T sink = value;
    (void)sink;
#endif
}

/// Compiler read-write barrier preventing loop-invariant code motion (LICM) of inputs.
template <typename T>
inline T opaque_input(T value) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    __asm__ __volatile__("" : "+r"(value) : : "memory");
#else
    volatile T tmp = value;
    value = tmp;
#endif
    return value;
}

[[nodiscard]] inline double safe_qps(size_t count, double ms) noexcept {
    return (ms > 0.0) ? (static_cast<double>(count) / (ms * 1e-3)) : 0.0;
}

struct TimingStats {
    size_t trials = 0U;
    double median_ms = 0.0;
    double iqr_ms = 0.0;
    double mean_ms = 0.0;
    double stddev_ms = 0.0;
    double min_ms = 0.0;
    double max_ms = 0.0;
};

[[nodiscard]] double percentile_sorted(const std::vector<double>& sorted,
                                       double p) {
    if (sorted.empty()) {
        return 0.0;
    }
    if (sorted.size() == 1U) {
        return sorted[0];
    }
    const double idx = p * static_cast<double>(sorted.size() - 1U);
    const size_t lo = static_cast<size_t>(std::floor(idx));
    const size_t hi = static_cast<size_t>(std::ceil(idx));
    const double frac = idx - static_cast<double>(lo);
    return sorted[lo] * (1.0 - frac) + sorted[hi] * frac;
}

[[nodiscard]] TimingStats compute_stats(std::vector<double> samples_ms) {
    TimingStats st;
    st.trials = samples_ms.size();
    if (samples_ms.empty()) {
        return st;
    }
    std::sort(samples_ms.begin(), samples_ms.end());
    st.min_ms = samples_ms.front();
    st.max_ms = samples_ms.back();
    st.median_ms = percentile_sorted(samples_ms, 0.5);
    const double q1 = percentile_sorted(samples_ms, 0.25);
    const double q3 = percentile_sorted(samples_ms, 0.75);
    st.iqr_ms = q3 - q1;

    const double sum =
        std::accumulate(samples_ms.begin(), samples_ms.end(), 0.0);
    st.mean_ms = sum / static_cast<double>(samples_ms.size());

    if (samples_ms.size() > 1U) {
        double sq_diff = 0.0;
        for (double v : samples_ms) {
            const double d = v - st.mean_ms;
            sq_diff += d * d;
        }
        st.stddev_ms =
            std::sqrt(sq_diff / static_cast<double>(samples_ms.size() - 1U));
    }
    return st;
}

/// Runs `warmups` untimed passes + `trials` timed passes of `fn()`, checking that every
/// pass returns `expected_hits` (defeating DCE and asserting algorithmic correctness).
/// Auto-scales inner repetitions for short/sub-ms batches (>= 15 ms/trial) to suppress
/// OS scheduling jitter, and re-measures once if relative IQR (`iqr / median`) > 10%.
template <typename Fn>
[[nodiscard]] TimingStats measure_batch(Fn&& fn, uint64_t expected_hits,
                                        size_t trials, size_t warmups = 1U) {
    constexpr double kMinTrialMs = 15.0;
    constexpr size_t kMaxInnerReps = 100'000U;

    double last_warmup_ms = 0.0;
    for (size_t w = 0U; w < warmups; ++w) {
        const auto t0 = Clock::now();
        const uint64_t hits = fn();
        const auto t1 = Clock::now();
        do_not_optimize(hits);
        if (hits != expected_hits) {
            throw std::runtime_error(
                "Benchmark correctness mismatch during warmup: got " +
                std::to_string(hits) + ", expected " +
                std::to_string(expected_hits));
        }
        last_warmup_ms =
            std::chrono::duration<double, std::milli>(t1 - t0).count();
    }

    size_t inner_reps = 1U;
    if (warmups > 0U && last_warmup_ms < kMinTrialMs) {
        double probe_ms = last_warmup_ms;
        for (int round = 0; round < 4 && probe_ms < kMinTrialMs * 0.75 &&
                            inner_reps < kMaxInnerReps;
             ++round) {
            size_t next_reps = inner_reps;
            if (probe_ms <= 1e-4) {
                next_reps = std::min<size_t>(inner_reps * 16U, kMaxInnerReps);
            } else {
                const double scale =
                    std::min(std::ceil(kMinTrialMs / probe_ms), 64.0);
                next_reps = std::min<size_t>(
                    std::max<size_t>(
                        inner_reps + 1U,
                        static_cast<size_t>(std::ceil(
                            static_cast<double>(inner_reps) * scale))),
                    kMaxInnerReps);
            }
            if (next_reps == inner_reps) {
                break;
            }
            inner_reps = next_reps;
            const auto t0 = Clock::now();
            for (size_t rep = 0U; rep < inner_reps; ++rep) {
                const uint64_t hits = fn();
                do_not_optimize(hits);
                if (hits != expected_hits) {
                    throw std::runtime_error(
                        "Benchmark correctness mismatch during calibration: "
                        "got " +
                        std::to_string(hits) + ", expected " +
                        std::to_string(expected_hits));
                }
            }
            const auto t1 = Clock::now();
            probe_ms =
                std::chrono::duration<double, std::milli>(t1 - t0).count();
        }
    }

    auto run_trials = [&]() -> TimingStats {
        std::vector<double> samples;
        samples.reserve(trials);
        for (size_t t = 0U; t < trials; ++t) {
            const auto t0 = Clock::now();
            for (size_t rep = 0U; rep < inner_reps; ++rep) {
                const uint64_t hits = fn();
                do_not_optimize(hits);
                if (hits != expected_hits) {
                    throw std::runtime_error(
                        "Benchmark correctness mismatch during trial: got " +
                        std::to_string(hits) + ", expected " +
                        std::to_string(expected_hits));
                }
            }
            const auto t1 = Clock::now();
            const double ms =
                std::chrono::duration<double, std::milli>(t1 - t0).count() /
                static_cast<double>(inner_reps);
            samples.push_back(ms);
        }
        return compute_stats(std::move(samples));
    };

    TimingStats st = run_trials();
    auto rel_iqr = [](const TimingStats& s) {
        return (s.median_ms > 0.0) ? (s.iqr_ms / s.median_ms) : 1e300;
    };
    double best_rel = rel_iqr(st);
    constexpr size_t kMaxRetries = 3U;
    if (trials >= 2U && st.median_ms > 0.0 && best_rel > 0.10) {
        size_t retries_done = 0U;
        for (size_t attempt = 0U; attempt < kMaxRetries && best_rel > 0.10;
             ++attempt) {
            ++retries_done;
            const TimingStats retry = run_trials();
            const double retry_rel = rel_iqr(retry);
            if (retry_rel < best_rel) {
                st = retry;
                best_rel = retry_rel;
            }
        }
        if (best_rel > 0.10) {
            std::cerr << "[WARN] high IQR persists after " << retries_done
                      << " retries (" << std::fixed << std::setprecision(2)
                      << (best_rel * 100.0) << "%, median=" << st.median_ms
                      << " ms, iqr=" << st.iqr_ms
                      << " ms, inner_reps=" << inner_reps << ")\n"
                      << std::flush;
        }
    }
    return st;
}

/// Computes ordinary least-squares (OLS) linear regression `y = slope * x + intercept`
/// and coefficient of determination `R^2`.
struct LinearFit {
    double slope = 0.0;
    double intercept = 0.0;
    double r_squared = 0.0;
};

[[nodiscard]] LinearFit fit_ols(const std::vector<double>& xs,
                                const std::vector<double>& ys) {
    LinearFit fit;
    const size_t n = xs.size();
    if (n < 2U || n != ys.size()) {
        return fit;
    }
    const double nd = static_cast<double>(n);
    const double mean_x = std::accumulate(xs.begin(), xs.end(), 0.0) / nd;
    const double mean_y = std::accumulate(ys.begin(), ys.end(), 0.0) / nd;

    double sxx = 0.0;
    double sxy = 0.0;
    double syy = 0.0;
    for (size_t i = 0U; i < n; ++i) {
        const double dx = xs[i] - mean_x;
        const double dy = ys[i] - mean_y;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    if (sxx == 0.0) {
        return fit;
    }
    fit.slope = sxy / sxx;
    fit.intercept = mean_y - fit.slope * mean_x;
    fit.r_squared = (syy > 0.0) ? ((sxy * sxy) / (sxx * syy)) : 1.0;
    return fit;
}

/// Aggregated Miller-GRH witness introspection statistics across a dataset.
struct WitnessSummary {
    double mean_bases = 0.0;
    size_t max_bases = 0U;
    size_t min_bases = 0U;
    size_t div_rejects = 0U;
    size_t sprp_rejects = 0U;
    uint64_t mean_raw_bound = 0ULL;
};

[[nodiscard]] WitnessSummary
summarize_witnesses_u64(std::span<const uint64_t> data, GRHBound bound,
                        const PrimeTable& table) {
    WitnessSummary ws;
    if (data.empty()) {
        return ws;
    }
    ws.min_bases = std::numeric_limits<size_t>::max();
    double sum_bases = 0.0;
    double sum_bound = 0.0;
    for (uint64_t x : data) {
        const MillerGRHReport rep = inspect_miller_grh(x, bound, table);
        sum_bases += static_cast<double>(rep.bases_tested);
        sum_bound += static_cast<double>(rep.raw_bound);
        ws.max_bases = std::max(ws.max_bases, rep.bases_tested);
        ws.min_bases = std::min(ws.min_bases, rep.bases_tested);
        if (!rep.is_prime) {
            if (rep.rejected_by_divisibility) {
                ++ws.div_rejects;
            } else {
                ++ws.sprp_rejects;
            }
        }
    }
    ws.mean_bases = sum_bases / static_cast<double>(data.size());
    ws.mean_raw_bound =
        static_cast<uint64_t>(sum_bound / static_cast<double>(data.size()));
    return ws;
}

[[nodiscard]] WitnessSummary
summarize_witnesses_mpz(const std::vector<mpz_class>& data, GRHBound bound,
                        const PrimeTable& table) {
    WitnessSummary ws;
    if (data.empty()) {
        return ws;
    }
    ws.min_bases = std::numeric_limits<size_t>::max();
    double sum_bases = 0.0;
    double sum_bound = 0.0;
    for (const mpz_class& x : data) {
        const MillerGRHReport rep = inspect_miller_grh(x, bound, table);
        sum_bases += static_cast<double>(rep.bases_tested);
        sum_bound += static_cast<double>(rep.raw_bound);
        ws.max_bases = std::max(ws.max_bases, rep.bases_tested);
        ws.min_bases = std::min(ws.min_bases, rep.bases_tested);
        if (!rep.is_prime) {
            if (rep.rejected_by_divisibility) {
                ++ws.div_rejects;
            } else {
                ++ws.sprp_rejects;
            }
        }
    }
    ws.mean_bases = sum_bases / static_cast<double>(data.size());
    ws.mean_raw_bound =
        static_cast<uint64_t>(sum_bound / static_cast<double>(data.size()));
    return ws;
}

struct BenchOptions {
    bool run_track1 = true;
    bool run_track2 = true;
    bool run_track3 = true;
    bool run_track4a = true;
    bool run_track4b = true;
    bool run_track5 = true;
    bool quick_mode = false;
    bool run_2048_full_grh = true;
    std::string output_dir = "results";
};

using Options = BenchOptions;

// ============================================================================
// Track 1: Sieve Comparison (1..N Preprocessing + Bulk Query Break-Even K*)
// ============================================================================

void run_track1_sieve(const BenchOptions& opts) {
    std::cout << "\n============================================================"
                 "========\n"
              << "[Track 1] Sieve of Eratosthenes vs. MR & Miller-GRH "
                 "(Break-Even K*)\n"
              << "============================================================"
                 "========\n"
              << std::flush;

    const std::filesystem::path csv_path =
        std::filesystem::path(opts.output_dir) / "track1_sieve.csv";
    const std::filesystem::path be_path =
        std::filesystem::path(opts.output_dir) / "track1_breakeven.csv";

    std::ofstream csv(csv_path);
    csv << "limit_N,query_dist,query_count_K,algorithm,build_ms,query_median_ms,"
           "total_median_ms,query_iqr_ms,query_mean_ms,query_stddev_ms,"
           "ns_per_query_amortized,queries_per_sec,prime_hits,memory_bytes\n";
    csv << std::fixed << std::setprecision(6);

    std::ofstream be_csv(be_path);
    be_csv << "limit_N,query_dist,comparator,sieve_build_ms,sieve_ns_per_query,"
              "algo_ns_per_query,breakeven_K_star,memory_bytes\n";
    be_csv << std::fixed << std::setprecision(4);

    const std::vector<uint64_t> limits =
        opts.quick_mode
            ? std::vector<uint64_t>{100'000ULL, 1'000'000ULL}
            : std::vector<uint64_t>{100'000ULL, 1'000'000ULL, 10'000'000ULL,
                                    100'000'000ULL};
    const std::vector<size_t> k_values =
        opts.quick_mode
            ? std::vector<size_t>{1'000U, 10'000U, 100'000U}
            : std::vector<size_t>{1'000U, 10'000U, 100'000U, 1'000'000U};
    const std::vector<std::string> dists = {"uniform", "odd", "primes"};

    const size_t trials = opts.quick_mode ? 3U : 7U;
    const PrimeTable grh_table(grh_bound_u64(100'000'000ULL, GRHBound::Bach));

    for (uint64_t N : limits) {
        std::cout << "  -> N = " << N << ": measuring sieve preprocessing... "
                  << std::flush;

        // Measure fresh SieveOfEratosthenes(N) construction time without full-bitset popcount.
        uint64_t expected_pi = 0ULL;
        size_t sieve_mem = 0U;
        uint64_t expected_probe = 0ULL;
        const uint64_t probe_points[4] = {
            2ULL, std::max<uint64_t>(3ULL, N / 2ULL), N - 1ULL, N};
        {
            const SieveOfEratosthenes ref(N);
            expected_pi = ref.count_primes();
            sieve_mem = ref.memory_bytes();
            for (uint64_t pt : probe_points) {
                expected_probe =
                    (expected_probe << 1U) | static_cast<uint64_t>(ref.is_prime(pt));
            }
        }
        const TimingStats build_st = measure_batch(
            [N, &probe_points]() -> uint64_t {
                SieveOfEratosthenes s(N);
                uint64_t mask = 0ULL;
                for (uint64_t pt : probe_points) {
                    mask = (mask << 1U) | static_cast<uint64_t>(s.is_prime(pt));
                }
                return mask;
            },
            expected_probe, opts.quick_mode ? 3U : 5U, 1U);

        const SieveOfEratosthenes sieve(N);
        std::cout << "build = " << std::fixed << std::setprecision(3)
                  << build_st.median_ms << " ms ("
                  << (static_cast<double>(sieve_mem) / (1024.0 * 1024.0))
                  << " MiB, pi(N) = " << expected_pi << ")\n"
                  << std::flush;

        for (const std::string& dist : dists) {
            const size_t max_k = k_values.back();
            std::vector<uint64_t> full_queries;
            if (dist == "uniform") {
                full_queries =
                    generate_sieve_queries_uniform(N, max_k, 1001ULL + N);
            } else if (dist == "odd") {
                full_queries =
                    generate_sieve_queries_odd(N, max_k, 2001ULL + N);
            } else {
                full_queries =
                    generate_sieve_queries_primes(sieve, max_k, 3001ULL + N);
            }

            // Track per-query ns at largest K for exact K*(N) derivation.
            double sieve_ns_q = 0.0;
            double mr32_ns_q = 0.0;
            double mr64_ns_q = 0.0;
            double grh_lls_ns_q = 0.0;
            double grh_bach_ns_q = 0.0;

            for (size_t K : k_values) {
                const std::span<const uint64_t> qspan(full_queries.data(), K);
                const uint64_t truth_hits =
                    sieve.count_primes_bulk_unchecked(qspan);

                auto log_row = [&](const std::string& algo, double b_ms,
                                   const TimingStats& q_st, size_t mem) {
                    const double tot_ms = b_ms + q_st.median_ms;
                    const double ns_per_q =
                        (tot_ms * 1e6) / static_cast<double>(K);
                    const double qps = safe_qps(K, tot_ms);
                    csv << N << "," << dist << "," << K << "," << algo << ","
                        << b_ms << "," << q_st.median_ms << "," << tot_ms << ","
                        << q_st.iqr_ms << "," << q_st.mean_ms << ","
                        << q_st.stddev_ms << "," << ns_per_q << "," << qps
                        << "," << truth_hits << "," << mem << "\n";
                };

                // 1. Sieve bulk query.
                const TimingStats s_q = measure_batch(
                    [&]() { return sieve.count_primes_bulk_unchecked(qspan); },
                    truth_hits, trials);
                log_row("Sieve_Bulk", build_st.median_ms, s_q, sieve_mem);

                // 2. Efficient MR u32 (3 bases: {2, 7, 61}).
                const TimingStats mr32_st = measure_batch(
                    [&]() {
                        uint64_t cnt = 0ULL;
                        for (uint64_t x : qspan) {
                            cnt += static_cast<uint64_t>(
                                is_prime_mr_u32(static_cast<uint32_t>(x)));
                        }
                        return cnt;
                    },
                    truth_hits, trials);
                log_row("MR_u32", 0.0, mr32_st, 0U);

                // 3. Efficient MR Sinclair 7-base.
                const TimingStats mr64_st = measure_batch(
                    [&]() {
                        uint64_t cnt = 0ULL;
                        for (uint64_t x : qspan) {
                            cnt += static_cast<uint64_t>(
                                is_prime_mr_u64_sinclair(x));
                        }
                        return cnt;
                    },
                    truth_hits, trials);
                log_row("MR_Sinclair7", 0.0, mr64_st, 0U);

                // 4. Miller-GRH LLS (precomputed PrimeTable).
                // On `primes` at K = 10^6, cap trials slightly so wall time stays ~2-3s.
                const size_t grh_trials =
                    (dist == "primes" && K >= 1'000'000U) ? 3U : trials;
                const TimingStats lls_st = measure_batch(
                    [&]() {
                        uint64_t cnt = 0ULL;
                        for (uint64_t x : qspan) {
                            cnt += static_cast<uint64_t>(is_prime_miller_grh(
                                x, GRHBound::LLS, grh_table));
                        }
                        return cnt;
                    },
                    truth_hits, grh_trials);
                log_row("MillerGRH_LLS_Table", 0.0, lls_st,
                        grh_table.size() * sizeof(uint64_t));

                // 5. Miller-GRH Bach (precomputed PrimeTable).
                const TimingStats bach_st = measure_batch(
                    [&]() {
                        uint64_t cnt = 0ULL;
                        for (uint64_t x : qspan) {
                            cnt += static_cast<uint64_t>(is_prime_miller_grh(
                                x, GRHBound::Bach, grh_table));
                        }
                        return cnt;
                    },
                    truth_hits, grh_trials);
                log_row("MillerGRH_Bach_Table", 0.0, bach_st,
                        grh_table.size() * sizeof(uint64_t));
                if (K == max_k) {
                    grh_bach_ns_q = (bach_st.median_ms * 1e6) /
                                    static_cast<double>(K);
                }

                if (K == max_k) {
                    sieve_ns_q =
                        (s_q.median_ms * 1e6) / static_cast<double>(K);
                    mr32_ns_q =
                        (mr32_st.median_ms * 1e6) / static_cast<double>(K);
                    mr64_ns_q =
                        (mr64_st.median_ms * 1e6) / static_cast<double>(K);
                    grh_lls_ns_q =
                        (lls_st.median_ms * 1e6) / static_cast<double>(K);
                }
            }

            // Derive break-even query count:
            //   K*(N) = ceil( T_build(N) / (t_algo_query - t_sieve_query) ).
            auto write_be = [&](const std::string& comp, double algo_ns) {
                const double diff_ns = algo_ns - sieve_ns_q;
                const double k_star =
                    (diff_ns > 0.0)
                        ? std::ceil((build_st.median_ms * 1e6) / diff_ns)
                        : -1.0;
                be_csv << N << "," << dist << "," << comp << ","
                       << build_st.median_ms << "," << sieve_ns_q << ","
                       << algo_ns << "," << k_star << "," << sieve_mem << "\n";
                return k_star;
            };

            const double k_mr32 = write_be("MR_u32", mr32_ns_q);
            const double k_mr64 = write_be("MR_Sinclair7", mr64_ns_q);
            const double k_lls = write_be("MillerGRH_LLS_Table", grh_lls_ns_q);
            const double k_bach =
                write_be("MillerGRH_Bach_Table", grh_bach_ns_q);

            std::cout << "     [" << std::setw(7) << dist << "] "
                      << "sieve=" << std::setprecision(2) << sieve_ns_q
                      << " ns/q | K*(MR32)=" << std::setprecision(0) << k_mr32
                      << " | K*(MR64)=" << k_mr64 << " | K*(GRH-LLS)=" << k_lls
                      << " | K*(GRH-Bach)=" << k_bach << "\n"
                      << std::flush;
        }
    }

    std::cout << "  Saved: " << csv_path.string() << " & " << be_path.string()
              << "\n"
              << std::flush;
}

// ============================================================================
// Track 2: 64-bit Scaling Across Bit Ranges (32, 48, 60, 63, 64-bit)
// ============================================================================

void run_track2_64bit(const BenchOptions& opts) {
    std::cout << "\n============================================================"
                 "========\n"
              << "[Track 2] 64-bit Scaling Across Ranges & All 4 Input "
                 "Categories\n"
              << "============================================================"
                 "========\n"
              << std::flush;

    const std::filesystem::path csv_path =
        std::filesystem::path(opts.output_dir) / "track2_64bit.csv";
    const std::filesystem::path adv_path =
        std::filesystem::path(opts.output_dir) /
        "track2_adversarial_detail.csv";

    std::ofstream csv(csv_path);
    csv << "bits,category,dataset_size,algorithm,median_ms,iqr_ms,mean_ms,"
           "stddev_ms,us_per_item,queries_per_sec,lls_mean_bases,lls_max_bases,"
           "lls_div_rejects,lls_sprp_rejects\n";
    csv << std::fixed << std::setprecision(6);

    const PrimeTable full_table(grh_bound_u64(
        std::numeric_limits<uint64_t>::max(), GRHBound::Bach));

    const std::vector<unsigned int> bit_ranges = {32U, 48U, 60U, 63U, 64U};
    const size_t trials = opts.quick_mode ? 3U : 7U;

    for (unsigned int bits : bit_ranges) {
        DatasetConfig64 cfg;
        cfg.bits = bits;
        cfg.num_primes = opts.quick_mode ? 300U : 2000U;
        cfg.num_semiprimes = opts.quick_mode ? 300U : 2000U;
        cfg.num_composites = opts.quick_mode ? 300U : 2000U;
        cfg.num_carmichaels = opts.quick_mode ? 20U : (bits == 32U ? 25U : 120U);
        cfg.num_base2_sprps = opts.quick_mode ? 20U : 120U;
        cfg.num_arnault_sprps = opts.quick_mode ? 5U : 25U;
        cfg.seed = 0x20260417ULL + bits * 101ULL;

        std::cout << "  -> bits = " << bits << ": generating dataset... "
                  << std::flush;
        const Dataset64 ds = generate_dataset_u64(cfg);
        std::cout << "primes=" << ds.primes.size()
                  << ", semiprimes=" << ds.semiprimes.size()
                  << ", composites=" << ds.composites.size()
                  << ", adversarial=" << ds.adversarial.size() << "\n"
                  << std::flush;

        struct CatEntry {
            std::string name;
            const std::vector<uint64_t>* vec;
            bool is_prime_cat;
        };
        const std::vector<CatEntry> cats = {
            {"primes", &ds.primes, true},
            {"semiprimes", &ds.semiprimes, false},
            {"composites", &ds.composites, false},
            {"adversarial", &ds.adversarial, false},
        };

        for (const auto& cat : cats) {
            const auto& data = *cat.vec;
            if (data.empty()) {
                continue;
            }
            const uint64_t exp_hits =
                cat.is_prime_cat ? static_cast<uint64_t>(data.size()) : 0ULL;
            const WitnessSummary ws =
                summarize_witnesses_u64(data, GRHBound::LLS, full_table);

            auto run_and_log = [&](const std::string& algo, auto&& fn,
                                   size_t n_items, uint64_t expected) {
                const TimingStats st = measure_batch(fn, expected, trials);
                const double us_per =
                    (st.median_ms * 1000.0) / static_cast<double>(n_items);
                const double qps = safe_qps(n_items, st.median_ms);
                csv << bits << "," << cat.name << "," << n_items << "," << algo
                    << "," << st.median_ms << "," << st.iqr_ms << ","
                    << st.mean_ms << "," << st.stddev_ms << "," << us_per << ","
                    << qps << "," << ws.mean_bases << "," << ws.max_bases << ","
                    << ws.div_rejects << "," << ws.sprp_rejects << "\n";
                return us_per;
            };

            if (bits == 32U) {
                (void)run_and_log(
                    "MR_u32",
                    [&]() {
                        uint64_t c = 0ULL;
                        for (uint64_t x : data) {
                            c += static_cast<uint64_t>(
                                is_prime_mr_u32(static_cast<uint32_t>(x)));
                        }
                        return c;
                    },
                    data.size(), exp_hits);
            }

            const double us_sinclair = run_and_log(
                "MR_Sinclair7",
                [&]() {
                    uint64_t c = 0ULL;
                    for (uint64_t x : data) {
                        c += static_cast<uint64_t>(is_prime_mr_u64_sinclair(x));
                    }
                    return c;
                },
                data.size(), exp_hits);

            const double us_p12 = run_and_log(
                "MR_Primes12",
                [&]() {
                    uint64_t c = 0ULL;
                    for (uint64_t x : data) {
                        c += static_cast<uint64_t>(is_prime_mr_u64_primes12(x));
                    }
                    return c;
                },
                data.size(), exp_hits);

            const double us_lls = run_and_log(
                "MillerGRH_LLS_Table",
                [&]() {
                    uint64_t c = 0ULL;
                    for (uint64_t x : data) {
                        c += static_cast<uint64_t>(
                            is_prime_miller_grh(x, GRHBound::LLS, full_table));
                    }
                    return c;
                },
                data.size(), exp_hits);

            const double us_bach = run_and_log(
                "MillerGRH_Bach_Table",
                [&]() {
                    uint64_t c = 0ULL;
                    for (uint64_t x : data) {
                        c += static_cast<uint64_t>(
                            is_prime_miller_grh(x, GRHBound::Bach, full_table));
                    }
                    return c;
                },
                data.size(), exp_hits);

            const double us_percall = run_and_log(
                "MillerGRH_LLS_PerCallSieve",
                [&]() {
                    uint64_t c = 0ULL;
                    for (uint64_t x : data) {
                        c += static_cast<uint64_t>(is_prime_miller_grh(
                            x, GRHBound::LLS, BaseMode::PrimesOnly));
                    }
                    return c;
                },
                data.size(), exp_hits);

            // AllIntegers runs ~6.5x more bases than PrimesOnly on primes:
            // cap primes slice to 500 items so 64-bit Bach AllIntegers stays snappy.
            const size_t ai_n =
                cat.is_prime_cat ? std::min<size_t>(data.size(), 500U)
                                 : data.size();
            const uint64_t ai_exp =
                cat.is_prime_cat ? static_cast<uint64_t>(ai_n) : 0ULL;
            const std::span<const uint64_t> ai_span(data.data(), ai_n);

            const double us_lls_ai = run_and_log(
                "MillerGRH_LLS_AllIntegers",
                [&]() {
                    uint64_t c = 0ULL;
                    for (uint64_t x : ai_span) {
                        c += static_cast<uint64_t>(is_prime_miller_grh(
                            x, GRHBound::LLS, BaseMode::AllIntegers));
                    }
                    return c;
                },
                ai_n, ai_exp);

            (void)run_and_log(
                "MillerGRH_Bach_AllIntegers",
                [&]() {
                    uint64_t c = 0ULL;
                    for (uint64_t x : ai_span) {
                        c += static_cast<uint64_t>(is_prime_miller_grh(
                            x, GRHBound::Bach, BaseMode::AllIntegers));
                    }
                    return c;
                },
                ai_n, ai_exp);

            const double us_1976 = run_and_log(
                "Miller_1976_Original_LLS",
                [&]() {
                    uint64_t c = 0ULL;
                    for (uint64_t x : ai_span) {
                        c += static_cast<uint64_t>(
                            is_prime_miller_original_1976_u64(
                                x, GRHBound::LLS, full_table));
                    }
                    return c;
                },
                ai_n, ai_exp);

            std::cout << "     [" << std::setw(11) << cat.name << "] "
                      << std::setprecision(3) << "MR7=" << us_sinclair
                      << " us | MR12=" << us_p12 << " us | GRH-LLS=" << us_lls
                      << " us | GRH-Bach=" << us_bach
                      << " us | PerCall=" << us_percall
                      << " us | AllInt=" << us_lls_ai
                      << " us | M1976=" << us_1976 << " us | bases(avg/max)="
                      << std::setprecision(1) << ws.mean_bases << "/"
                      << ws.max_bases << "\n"
                      << std::flush;
        }
    }

    // Curated OEIS A014233 & Classic Carmichael specimen trace.
    std::ofstream adv_csv(adv_path);
    adv_csv << "label,value,bits,fooled_prefix,lls_bound,lls_bases_tested,"
               "witness_or_factor,rejected_by_divisibility,"
               "mr_sinclair_ns,mr_primes12_ns,grh_lls_ns\n";
    adv_csv << std::fixed << std::setprecision(3);

    const auto catalog = known_adversarial_catalog_u64();
    constexpr size_t kCatalogRepeats = 5000U;
    for (const auto& entry : catalog) {
        const MillerGRHReport rep =
            inspect_miller_grh(entry.value, GRHBound::LLS, full_table);
        const TimingStats st_s = measure_batch(
            [&]() {
                uint64_t c = 0ULL;
                for (size_t i = 0U; i < kCatalogRepeats; ++i) {
                    const uint64_t val = opaque_input(entry.value);
                    c += static_cast<uint64_t>(is_prime_mr_u64_sinclair(val));
                }
                return c;
            },
            0ULL, 5U);
        const TimingStats st_p12 = measure_batch(
            [&]() {
                uint64_t c = 0ULL;
                for (size_t i = 0U; i < kCatalogRepeats; ++i) {
                    const uint64_t val = opaque_input(entry.value);
                    c += static_cast<uint64_t>(is_prime_mr_u64_primes12(val));
                }
                return c;
            },
            0ULL, 5U);
        const TimingStats st_grh = measure_batch(
            [&]() {
                uint64_t c = 0ULL;
                for (size_t i = 0U; i < kCatalogRepeats; ++i) {
                    const uint64_t val = opaque_input(entry.value);
                    c += static_cast<uint64_t>(
                        is_prime_miller_grh(val, GRHBound::LLS, full_table));
                }
                return c;
            },
            0ULL, 5U);

        const double scale_ns = 1e6 / static_cast<double>(kCatalogRepeats);
        adv_csv << entry.label << "," << entry.value << ","
                << std::bit_width(entry.value) << ","
                << entry.fooled_prime_prefix << "," << rep.raw_bound << ","
                << rep.bases_tested << "," << rep.witness_or_factor << ","
                << (rep.rejected_by_divisibility ? 1 : 0) << ","
                << (st_s.median_ms * scale_ns) << ","
                << (st_p12.median_ms * scale_ns) << ","
                << (st_grh.median_ms * scale_ns) << "\n";
    }

    std::cout << "  Saved: " << csv_path.string() << " & " << adv_path.string()
              << "\n"
              << std::flush;
}

// ============================================================================
// Track 3: Multi-Precision GMP Algorithm Comparison (128, 256, 512, 1024-bit)
// ============================================================================

void run_track3_bigint(const BenchOptions& opts) {
    std::cout << "\n============================================================"
                 "========\n"
              << "[Track 3] Multi-Precision GMP Comparison (128..1024-bit)\n"
              << "============================================================"
                 "========\n"
              << std::flush;

    const std::filesystem::path csv_path =
        std::filesystem::path(opts.output_dir) / "track3_bigint.csv";
    std::ofstream csv(csv_path);
    csv << "bits,category,dataset_size,algorithm,median_ms,iqr_ms,mean_ms,"
           "stddev_ms,ms_per_item,queries_per_sec,lls_mean_bases,lls_max_bases,"
           "lls_div_rejects,lls_sprp_rejects\n";
    csv << std::fixed << std::setprecision(6);

    // Precompute shared PrimeTable covering Bach bound up to 1024-bit (~1.01M).
    const PrimeTable table(1'050'000ULL);
    std::cout << "  PrimeTable ready: up to " << table.max_covered() << " ("
              << table.size() << " primes)\n"
              << std::flush;

    struct TierSpec {
        unsigned int bits;
        size_t n_primes;
        size_t n_sp;
        size_t n_comp;
        size_t n_carm;
        size_t n_arn;
        size_t trials_prime;
        size_t trials_comp;
    };

    const std::vector<TierSpec> tiers =
        opts.quick_mode
            ? std::vector<TierSpec>{
                  {128U, 20U, 20U, 20U, 5U, 5U, 3U, 3U},
                  {256U, 10U, 20U, 20U, 5U, 5U, 3U, 3U},
                  {512U, 3U, 15U, 15U, 3U, 3U, 2U, 3U},
                  {1024U, 1U, 10U, 10U, 2U, 2U, 2U, 3U},
              }
            : std::vector<TierSpec>{
                  {128U, 150U, 200U, 200U, 40U, 40U, 5U, 5U},
                  {256U, 60U, 100U, 100U, 25U, 25U, 5U, 5U},
                  {512U, 15U, 100U, 100U, 15U, 15U, 3U, 5U},
                  {1024U, 3U, 50U, 50U, 8U, 10U, 3U, 5U},
              };

    const std::vector<uint64_t> arnault_bases = {2ULL,  3ULL,  5ULL,  7ULL,
                                                 11ULL, 13ULL, 17ULL, 19ULL,
                                                 23ULL, 29ULL};

    for (const auto& tier : tiers) {
        std::cout << "  -> bits = " << tier.bits << ": generating datasets... "
                  << std::flush;
        const auto gen_t0 = Clock::now();
        const auto primes =
            generate_primes_mpz(tier.bits, tier.n_primes, 101ULL + tier.bits);
        const auto semiprimes =
            generate_semiprimes_mpz(tier.bits, tier.n_sp, 201ULL + tier.bits);
        const auto composites = generate_odd_composites_mpz(
            tier.bits, tier.n_comp, 301ULL + tier.bits);
        const auto carmichaels = generate_chernick_carmichaels_mpz(
            tier.bits, tier.n_carm, 401ULL + tier.bits);
        const auto arnaults = generate_arnault_sprps_mpz(
            tier.bits, tier.n_arn, arnault_bases, 501ULL + tier.bits);
        const double gen_s =
            std::chrono::duration<double>(Clock::now() - gen_t0).count();
        std::cout << "done in " << std::setprecision(2) << gen_s
                  << " s (P=" << primes.size() << ", SP=" << semiprimes.size()
                  << ", C=" << composites.size()
                  << ", Carm=" << carmichaels.size()
                  << ", Arn=" << arnaults.size() << ")\n"
                  << std::flush;

        struct CatEntry {
            std::string name;
            const std::vector<mpz_class>* vec;
            bool is_prime_cat;
        };
        const std::vector<CatEntry> cats = {
            {"primes", &primes, true},
            {"semiprimes", &semiprimes, false},
            {"composites", &composites, false},
            {"carmichael", &carmichaels, false},
            {"arnault_sprp", &arnaults, false},
        };

        for (const auto& cat : cats) {
            const auto& data = *cat.vec;
            if (data.empty()) {
                continue;
            }
            const uint64_t exp_hits =
                cat.is_prime_cat ? static_cast<uint64_t>(data.size()) : 0ULL;
            const size_t n_trials =
                cat.is_prime_cat ? tier.trials_prime : tier.trials_comp;

            // Summarize witnesses (for >=512-bit primes, inspect 1 prime to avoid redundant
            // multi-second full runs; every prime tests exact pi(B) bases).
            WitnessSummary ws;
            if (cat.is_prime_cat && tier.bits >= 512U) {
                const std::vector<mpz_class> sample(data.begin(),
                                                    data.begin() + 1);
                ws = summarize_witnesses_mpz(sample, GRHBound::LLS, table);
            } else {
                ws = summarize_witnesses_mpz(data, GRHBound::LLS, table);
            }

            auto run_and_log = [&](const std::string& algo, auto&& fn,
                                   size_t n_items, uint64_t expected,
                                   size_t tr, size_t warm = 1U) {
                const TimingStats st = measure_batch(fn, expected, tr, warm);
                const double ms_per =
                    st.median_ms / static_cast<double>(n_items);
                const double qps = safe_qps(n_items, st.median_ms);
                csv << tier.bits << "," << cat.name << "," << n_items << ","
                    << algo << "," << st.median_ms << "," << st.iqr_ms << ","
                    << st.mean_ms << "," << st.stddev_ms << "," << ms_per << ","
                    << qps << "," << ws.mean_bases << "," << ws.max_bases << ","
                    << ws.div_rejects << "," << ws.sprp_rejects << "\n";
                return ms_per;
            };

            // 1. Probabilistic MR k = 20.
            MpzRng rng_mr20(0xAA0001ULL + tier.bits);
            const double ms_mr20 = run_and_log(
                "MR_Prob_k20",
                [&]() {
                    uint64_t c = 0ULL;
                    for (const mpz_class& x : data) {
                        c += static_cast<uint64_t>(
                            is_prime_mr_probabilistic(x, 20U, rng_mr20));
                    }
                    return c;
                },
                data.size(), exp_hits, tier.trials_comp);

            // 2. Probabilistic MR k = 40.
            MpzRng rng_mr40(0xBB0002ULL + tier.bits);
            const double ms_mr40 = run_and_log(
                "MR_Prob_k40",
                [&]() {
                    uint64_t c = 0ULL;
                    for (const mpz_class& x : data) {
                        c += static_cast<uint64_t>(
                            is_prime_mr_probabilistic(x, 40U, rng_mr40));
                    }
                    return c;
                },
                data.size(), exp_hits, tier.trials_comp);

            // 2b. GMP built-in Baillie-PSW baseline (mpz_probab_prime_p, reps = 25).
            const double ms_bpsw = run_and_log(
                "GMP_BPSW",
                [&]() {
                    uint64_t c = 0ULL;
                    for (const mpz_class& x : data) {
                        c += static_cast<uint64_t>(
                            mpz_probab_prime_p(x.get_mpz_t(), 25) > 0);
                    }
                    return c;
                },
                data.size(), exp_hits, tier.trials_comp);

            // 3. Miller-GRH LLS (shared PrimeTable).
            const size_t grh_warm =
                (cat.is_prime_cat && tier.bits >= 1024U) ? 0U : 1U;
            const double ms_lls = run_and_log(
                "MillerGRH_LLS_Table",
                [&]() {
                    uint64_t c = 0ULL;
                    for (const mpz_class& x : data) {
                        c += static_cast<uint64_t>(
                            is_prime_miller_grh(x, GRHBound::LLS, table));
                    }
                    return c;
                },
                data.size(), exp_hits, n_trials, grh_warm);

            // 4. Miller-GRH Bach (shared PrimeTable).
            // At 1024-bit primes, Bach tests 79,060 bases (~1.89x LLS, ~23 s/prime).
            const size_t bach_n =
                (cat.is_prime_cat && tier.bits >= 1024U)
                    ? 1U
                    : data.size();
            const uint64_t bach_exp =
                cat.is_prime_cat ? static_cast<uint64_t>(bach_n) : 0ULL;
            const double ms_bach = run_and_log(
                "MillerGRH_Bach_Table",
                [&]() {
                    uint64_t c = 0ULL;
                    for (size_t i = 0U; i < bach_n; ++i) {
                        c += static_cast<uint64_t>(is_prime_miller_grh(
                            data[i], GRHBound::Bach, table));
                    }
                    return c;
                },
                bach_n, bach_exp,
                (cat.is_prime_cat && tier.bits >= 1024U) ? 2U : n_trials,
                grh_warm);

            // 5. Miller-GRH LLS with packed small-prime pre-filter (`3 <= p <= 1009`)
            //    to isolate the trial-division effect on random odd composites vs GMP_BPSW.
            const size_t pf_n =
                (cat.is_prime_cat && tier.bits >= 1024U) ? 1U : data.size();
            const uint64_t pf_exp =
                cat.is_prime_cat ? static_cast<uint64_t>(pf_n) : 0ULL;
            const double ms_lls_pf = run_and_log(
                "MillerGRH_LLS_PreFilter",
                [&]() {
                    uint64_t c = 0ULL;
                    for (size_t i = 0U; i < pf_n; ++i) {
                        c += static_cast<uint64_t>(
                            is_prime_miller_grh_prefiltered(
                                data[i], GRHBound::LLS, table));
                    }
                    return c;
                },
                pf_n, pf_exp,
                (cat.is_prime_cat && tier.bits >= 1024U) ? 2U : n_trials,
                grh_warm);

            // 6. Miller-GRH LLS (per-call sieve) — proves sieve cost is negligible vs powm.
            if (cat.is_prime_cat || tier.bits <= 512U) {
                const size_t pc_n =
                    (cat.is_prime_cat && tier.bits >= 1024U)
                        ? 1U
                        : data.size();
                const uint64_t pc_exp =
                    cat.is_prime_cat ? static_cast<uint64_t>(pc_n) : 0ULL;
                (void)run_and_log(
                    "MillerGRH_LLS_PerCallSieve",
                    [&]() {
                        uint64_t c = 0ULL;
                        for (size_t i = 0U; i < pc_n; ++i) {
                            c += static_cast<uint64_t>(is_prime_miller_grh(
                                data[i], GRHBound::LLS, BaseMode::PrimesOnly));
                        }
                        return c;
                    },
                    pc_n, pc_exp,
                    (cat.is_prime_cat && tier.bits >= 1024U) ? 2U : n_trials,
                    grh_warm);
            }

            // 6. Miller-GRH LLS AllIntegers & Miller 1976 Original (at 128 & 256-bit)
            // to quantify empirical Theta(ln ln n) prime-base speedup & SPRP improvement.
            if (tier.bits <= 256U) {
                const size_t sub_n =
                    cat.is_prime_cat
                        ? std::min<size_t>(data.size(),
                                           tier.bits == 128U ? 25U : 8U)
                        : data.size();
                const uint64_t sub_exp =
                    cat.is_prime_cat ? static_cast<uint64_t>(sub_n) : 0ULL;
                (void)run_and_log(
                    "MillerGRH_LLS_AllIntegers",
                    [&]() {
                        uint64_t c = 0ULL;
                        for (size_t i = 0U; i < sub_n; ++i) {
                            c += static_cast<uint64_t>(is_prime_miller_grh(
                                data[i], GRHBound::LLS, BaseMode::AllIntegers));
                        }
                        return c;
                    },
                    sub_n, sub_exp, 3U);

                (void)run_and_log(
                    "Miller_1976_Original_LLS",
                    [&]() {
                        uint64_t c = 0ULL;
                        for (size_t i = 0U; i < sub_n; ++i) {
                            c += static_cast<uint64_t>(
                                is_prime_miller_original_1976_mpz(
                                    data[i], GRHBound::LLS, table));
                        }
                        return c;
                    },
                    sub_n, sub_exp, 3U);
            }

            std::cout << "     [" << std::setw(12) << cat.name << "] "
                      << std::setprecision(4) << "MR20=" << ms_mr20
                      << " ms | MR40=" << ms_mr40 << " ms | BPSW=" << ms_bpsw
                      << " ms | GRH-LLS=" << ms_lls
                      << " ms | GRH-PF=" << ms_lls_pf
                      << " ms | GRH-Bach=" << ms_bach
                      << " ms | bases(avg/max)=" << std::setprecision(1)
                      << ws.mean_bases << "/" << ws.max_bases << "\n"
                      << std::flush;
        }
    }

    std::cout << "  Saved: " << csv_path.string() << "\n" << std::flush;
}

// ============================================================================
// Track 4: O(ln^4 n) Scaling Verification & Very Large Numbers (64..8192-bit)
// ============================================================================

void run_track4a_scaling(const BenchOptions& opts) {
    std::cout << "\n============================================================"
                 "========\n"
              << "[Track 4A] Empirical O(ln^4 n) Complexity Verification on "
                 "Primes\n"
              << "============================================================"
                 "========\n"
              << std::flush;

    const std::filesystem::path sc_path =
        std::filesystem::path(opts.output_dir) / "track4_scaling.csv";
    std::ofstream sc_csv(sc_path);
    sc_csv << "bits,num_primes,mean_ln_n,lls_bound,prime_bases_piB,"
              "grh_lls_median_ms,grh_lls_iqr_ms,mr40_median_ms,"
              "grh_us_per_base,mr40_us_per_base,grh_ns_div_ln4,"
              "grh_ns_div_ln5_over_lnln,local_alpha_grh,local_alpha_mr40,"
              "mode\n";
    sc_csv << std::fixed << std::setprecision(6);

    // Precompute PrimeTable up to LLS bound for 2048-bit (~2.02M; ~149,950 primes, ~2 ms!).
    const PrimeTable table(2'100'000ULL);

    struct ScalePoint {
        unsigned int bits;
        size_t count;
        size_t trials;
    };
    const std::vector<ScalePoint> ladder =
        opts.quick_mode
            ? std::vector<ScalePoint>{
                  {64U, 20U, 3U},
                  {128U, 10U, 3U},
                  {256U, 5U, 3U},
                  {512U, 2U, 2U},
                  {1024U, 1U, 2U},
              }
            : std::vector<ScalePoint>{
                  {64U, 50U, 5U},
                  {96U, 40U, 5U},
                  {128U, 30U, 5U},
                  {192U, 20U, 5U},
                  {256U, 15U, 5U},
                  {384U, 8U, 3U},
                  {512U, 6U, 3U},
                  {768U, 3U, 3U},
                  {1024U, 2U, 3U},
                  {1536U, 1U, 3U},
              };

    std::vector<double> reg_x_all;
    std::vector<double> reg_y_grh_all;
    std::vector<double> reg_y_mr40_all;
    std::vector<double> reg_y_pib_all;
    std::vector<double> reg_y_base_all;
    std::vector<double> reg_x_hi;
    std::vector<double> reg_y_grh_hi;

    double prev_ln_n = 0.0;
    double prev_grh_ms = 0.0;
    double prev_mr40_ms = 0.0;
    double last_1536_ms = 0.0;

    for (const auto& pt : ladder) {
        const auto primes =
            generate_primes_mpz(pt.bits, pt.count, 77000ULL + pt.bits);

        double sum_ln = 0.0;
        for (const mpz_class& p : primes) {
            sum_ln += static_cast<double>(ln_mpz(p));
        }
        const double mean_ln = sum_ln / static_cast<double>(primes.size());
        const uint64_t lls_b = grh_bound_mpz(primes[0], GRHBound::LLS);
        const size_t pi_b = table.count_up_to(lls_b);

        // Match `1024-bit` warmup (`1`) with `1536-bit` and smaller tiers for symmetry.
        const size_t warm = (pt.bits > 1536U) ? 0U : 1U;
        const TimingStats grh_st = measure_batch(
            [&]() {
                uint64_t c = 0ULL;
                for (const mpz_class& p : primes) {
                    c += static_cast<uint64_t>(
                        is_prime_miller_grh(p, GRHBound::LLS, table));
                }
                return c;
            },
            static_cast<uint64_t>(primes.size()), pt.trials, warm);

        MpzRng rng_mr40(88000ULL + pt.bits);
        const TimingStats mr40_st = measure_batch(
            [&]() {
                uint64_t c = 0ULL;
                for (const mpz_class& p : primes) {
                    c += static_cast<uint64_t>(
                        is_prime_mr_probabilistic(p, 40U, rng_mr40));
                }
                return c;
            },
            static_cast<uint64_t>(primes.size()),
            std::max<size_t>(pt.trials, 3U), 1U);

        const double grh_per_ms =
            grh_st.median_ms / static_cast<double>(primes.size());
        const double grh_iqr_per_ms =
            grh_st.iqr_ms / static_cast<double>(primes.size());
        const double mr40_per_ms =
            mr40_st.median_ms / static_cast<double>(primes.size());

        const double grh_us_base =
            (grh_per_ms * 1000.0) / static_cast<double>(pi_b);
        const double mr40_us_base = (mr40_per_ms * 1000.0) / 40.0;
        const double ln4 = std::pow(mean_ln, 4.0);
        const double ln5_over_lnln =
            std::pow(mean_ln, 5.0) / std::log(mean_ln);
        const double ns_div_ln4 = (grh_per_ms * 1e6) / ln4;
        const double ns_div_ln5 = (grh_per_ms * 1e6) / ln5_over_lnln;

        double alpha_grh = 0.0;
        double alpha_mr40 = 0.0;
        if (prev_ln_n > 0.0) {
            const double d_ln = std::log(mean_ln / prev_ln_n);
            alpha_grh = std::log(grh_per_ms / prev_grh_ms) / d_ln;
            alpha_mr40 = std::log(mr40_per_ms / prev_mr40_ms) / d_ln;
        }
        prev_ln_n = mean_ln;
        prev_grh_ms = grh_per_ms;
        prev_mr40_ms = mr40_per_ms;
        if (pt.bits == 1536U) {
            last_1536_ms = grh_per_ms;
        }

        if (pt.bits >= 128U) {
            reg_x_all.push_back(std::log(mean_ln));
            reg_y_grh_all.push_back(std::log(grh_per_ms));
            reg_y_mr40_all.push_back(std::log(mr40_per_ms));
            reg_y_pib_all.push_back(std::log(static_cast<double>(pi_b)));
            reg_y_base_all.push_back(std::log(grh_us_base));
        }
        if (pt.bits >= 384U) {
            reg_x_hi.push_back(std::log(mean_ln));
            reg_y_grh_hi.push_back(std::log(grh_per_ms));
        }

        sc_csv << pt.bits << "," << primes.size() << "," << mean_ln << ","
               << lls_b << "," << pi_b << "," << grh_per_ms << ","
               << grh_iqr_per_ms << "," << mr40_per_ms << "," << grh_us_base
               << "," << mr40_us_base << "," << ns_div_ln4 << "," << ns_div_ln5
               << "," << alpha_grh << "," << alpha_mr40 << ",measured\n";

        std::cout << "  bits=" << std::setw(4) << pt.bits
                  << " | pi(B)=" << std::setw(7) << pi_b
                  << " | GRH=" << std::setw(9) << std::setprecision(3)
                  << grh_per_ms << " ms"
                  << " | MR40=" << std::setw(7) << mr40_per_ms << " ms"
                  << " | us/base=" << std::setw(7) << std::setprecision(2)
                  << grh_us_base << " (MR:" << mr40_us_base << ")"
                  << " | T/(ln n)^4=" << std::setw(7) << std::setprecision(4)
                  << ns_div_ln4 << " ns"
                  << " | alpha=" << std::setprecision(2) << alpha_grh << "\n"
                  << std::flush;
    }

    // Optional full end-to-end 2048-bit prime run (runs if estimated time < 120s).
    if (!opts.quick_mode && opts.run_2048_full_grh &&
        (last_1536_ms == 0.0 || last_1536_ms * 4.5 < 120'000.0)) {
        std::cout << "  -> Running full end-to-end Miller-GRH (LLS) on a "
                     "2048-bit prime... "
                  << std::flush;
        const auto p2048 = generate_primes_mpz(2048U, 1U, 77000ULL + 2048U);
        const double mean_ln = static_cast<double>(ln_mpz(p2048[0]));
        const uint64_t lls_b = grh_bound_mpz(p2048[0], GRHBound::LLS);
        const size_t pi_b = table.count_up_to(lls_b);

        const TimingStats grh_st = measure_batch(
            [&]() {
                return static_cast<uint64_t>(
                    is_prime_miller_grh(p2048[0], GRHBound::LLS, table));
            },
            1ULL, 1U, 0U);
        MpzRng rng_mr40(88000ULL + 2048U);
        const TimingStats mr40_st = measure_batch(
            [&]() {
                return static_cast<uint64_t>(
                    is_prime_mr_probabilistic(p2048[0], 40U, rng_mr40));
            },
            1ULL, 5U, 1U);

        const double grh_per_ms = grh_st.median_ms;
        const double mr40_per_ms = mr40_st.median_ms;
        const double grh_us_base =
            (grh_per_ms * 1000.0) / static_cast<double>(pi_b);
        const double mr40_us_base = (mr40_per_ms * 1000.0) / 40.0;
        const double ns_div_ln4 =
            (grh_per_ms * 1e6) / std::pow(mean_ln, 4.0);
        const double ns_div_ln5 =
            (grh_per_ms * 1e6) / (std::pow(mean_ln, 5.0) / std::log(mean_ln));
        const double d_ln = std::log(mean_ln / prev_ln_n);
        const double alpha_grh = std::log(grh_per_ms / prev_grh_ms) / d_ln;
        const double alpha_mr40 = std::log(mr40_per_ms / prev_mr40_ms) / d_ln;

        reg_x_all.push_back(std::log(mean_ln));
        reg_y_grh_all.push_back(std::log(grh_per_ms));
        reg_y_mr40_all.push_back(std::log(mr40_per_ms));
        reg_y_pib_all.push_back(std::log(static_cast<double>(pi_b)));
        reg_y_base_all.push_back(std::log(grh_us_base));
        reg_x_hi.push_back(std::log(mean_ln));
        reg_y_grh_hi.push_back(std::log(grh_per_ms));

        sc_csv << 2048 << ",1," << mean_ln << "," << lls_b << "," << pi_b << ","
               << grh_per_ms << ",0.0," << mr40_per_ms << "," << grh_us_base
               << "," << mr40_us_base << "," << ns_div_ln4 << "," << ns_div_ln5
               << "," << alpha_grh << "," << alpha_mr40 << ",measured\n";

        std::cout << "DONE! GRH=" << std::setprecision(3) << grh_per_ms
                  << " ms (pi(B)=" << pi_b << ", " << std::setprecision(2)
                  << grh_us_base << " us/base, alpha=" << alpha_grh << ")\n"
                  << std::flush;
    }

    const LinearFit fit_grh_all = fit_ols(reg_x_all, reg_y_grh_all);
    const LinearFit fit_mr40_all = fit_ols(reg_x_all, reg_y_mr40_all);
    const LinearFit fit_pib_all = fit_ols(reg_x_all, reg_y_pib_all);
    const LinearFit fit_base_all = fit_ols(reg_x_all, reg_y_base_all);
    const LinearFit fit_grh_hi = fit_ols(reg_x_hi, reg_y_grh_hi);

    std::cout << "\n  [Log-Log Regression Summary (T(n) ~ C * (ln n)^alpha)]\n"
              << std::setprecision(4)
              << "    Miller-GRH total (128..max bit): alpha = "
              << fit_grh_all.slope << "  (R^2 = " << fit_grh_all.r_squared
              << ")\n"
              << "      = prime bases pi(B) slope    : alpha = "
              << fit_pib_all.slope << "  (R^2 = " << fit_pib_all.r_squared
              << ")\n"
              << "      + per-base SPRP cost slope   : alpha = "
              << fit_base_all.slope << "  (R^2 = " << fit_base_all.r_squared
              << ", mul_gamma ~= " << (fit_base_all.slope - 1.0) << ")\n"
              << "    Miller-GRH total (384..max bit): alpha = "
              << fit_grh_hi.slope << "  (R^2 = " << fit_grh_hi.r_squared
              << ")\n"
              << "    MR-Prob40  total (128..max bit): alpha = "
              << fit_mr40_all.slope << "  (R^2 = " << fit_mr40_all.r_squared
              << ")\n"
              << "  Saved: " << sc_path.string() << "\n"
              << std::flush;
}

// ============================================================================
// Track 4B: Very Large Numbers Stress Test (2048..16384-bit)
// ============================================================================

void run_track4b_very_large(const BenchOptions& opts) {
    std::cout << "\n============================================================"
                 "========\n"
              << "[Track 4B] Very Large Numbers Stress Test (2048..16384-bit)\n"
              << "============================================================"
                 "========\n"
              << std::flush;

    const std::filesystem::path vl_path =
        std::filesystem::path(opts.output_dir) / "track4_very_large.csv";
    std::ofstream vl_csv(vl_path);
    vl_csv << "bits,category,dataset_size,algorithm,median_ms,ms_per_item,"
              "lls_bound,prime_bases_piB,per_base_us,projected_grh_prime_sec,"
              "local_mul_gamma,local_projected_grh_alpha,lls_mean_bases,"
              "measurement_type,mean_ln_n\n";
    vl_csv << std::fixed << std::setprecision(6);

    const std::vector<unsigned int> large_bits =
        opts.quick_mode
            ? std::vector<unsigned int>{2048U, 4096U}
            : std::vector<unsigned int>{2048U, 3072U, 4096U, 8192U, 16384U};

    // PrimeTable expanded lazily up to each tier's LLS bound (e.g., ~8.1M at 4096-bit,
    // ~32.2M at 8192-bit; segmented sieve takes <15 ms).
    PrimeTable large_table(8'100'000ULL);
    const std::vector<uint64_t> arn_bases = {2ULL,  3ULL,  5ULL,  7ULL,  11ULL,
                                             13ULL, 17ULL, 19ULL, 23ULL, 29ULL};

    double prev_vl_ln_n = 0.0;
    double prev_vl_base_us = 0.0;
    double prev_vl_proj_sec = 0.0;

    for (unsigned int bits : large_bits) {
        std::cout << "  -> bits = " << bits << ": generating very large "
                     "datasets... "
                  << std::flush;
        const size_t n_items =
            opts.quick_mode ? 2U : (bits <= 4096U ? 5U : (bits <= 8192U ? 3U : 2U));

        const auto primes = generate_primes_mpz(bits, n_items, 91000ULL + bits);
        const auto semiprimes =
            generate_semiprimes_mpz(bits, n_items, 92000ULL + bits);
        const auto composites =
            generate_odd_composites_mpz(bits, n_items, 93000ULL + bits);

        std::vector<mpz_class> arnaults;
        std::vector<mpz_class> carmichaels;
        std::vector<mpz_class> prime_squares;
        if (bits == 2048U) {
            const size_t n_adv = opts.quick_mode ? 1U : 2U;
            arnaults = generate_arnault_sprps_mpz(bits, n_adv, arn_bases,
                                                  94000ULL + bits);
            if (!opts.quick_mode) {
                carmichaels = generate_chernick_carmichaels_mpz(
                    bits, 2U, 95000ULL + bits);
            }
        } else {
            // Prime squares p^2 of exact `bits` bit-width (exercises Theorem 4.3
            // prime-power subgroup containment at 3072..8192-bit instantly).
            // Generate extra candidates and keep those with exact bit-width `bits`.
            const auto half_primes =
                generate_primes_mpz(bits / 2U, n_items * 6U, 95500ULL + bits);
            for (const mpz_class& hp : half_primes) {
                const mpz_class sq = hp * hp;
                if (mpz_sizeinbase(sq.get_mpz_t(), 2) == bits) {
                    prime_squares.push_back(sq);
                    if (prime_squares.size() >= n_items) {
                        break;
                    }
                }
            }
        }

        const uint64_t lls_b = grh_bound_mpz(primes[0], GRHBound::LLS);
        const uint64_t max_lls_b =
            grh_bound_mpz((mpz_class(1) << bits) - 1, GRHBound::LLS);
        large_table.ensure_covered(max_lls_b);
        const uint64_t exact_pi_b =
            static_cast<uint64_t>(large_table.count_up_to(lls_b));
        std::cout << "ready (B=" << lls_b << ", pi(B)=" << exact_pi_b << ")\n"
                  << std::flush;

        // 1. Measure per-base Miller-GRH cost directly (divisibility filter +
        //    MpzSprpContext::is_sprp_u64) using equidistant primes across `large_table`
        //    up to `lls_b`.
        const size_t sample_bases =
            (bits <= 4096U) ? 60U : (bits <= 8192U ? 30U : 15U);
        const auto all_primes = large_table.primes();
        const size_t avail_primes =
            std::min<size_t>(static_cast<size_t>(exact_pi_b), all_primes.size());
        const size_t n_sample = std::min(sample_bases, avail_primes);
        std::vector<uint64_t> sampled_primes;
        sampled_primes.reserve(n_sample);
        for (size_t i = 0U; i < n_sample; ++i) {
            const size_t idx =
                (n_sample > 1U) ? (i * (avail_primes - 1U)) / (n_sample - 1U)
                                : 0U;
            sampled_primes.push_back(all_primes[idx]);
        }

        const TimingStats base_st = measure_batch(
            [&]() {
                uint64_t passed = 0ULL;
                mpz_class div_scratch;
                for (const mpz_class& p : primes) {
                    const MpzSprpContext ctx(p);
                    for (uint64_t l : sampled_primes) {
                        if (!mpz_is_divisible_u64(p.get_mpz_t(), l,
                                                  div_scratch.get_mpz_t()) &&
                            ctx.is_sprp_u64(l)) {
                            ++passed;
                        }
                    }
                }
                return passed;
            },
            static_cast<uint64_t>(primes.size() * sampled_primes.size()), 3U,
            1U);

        const double per_base_us =
            (base_st.median_ms * 1000.0) /
            static_cast<double>(primes.size() * sampled_primes.size());
        const double proj_grh_sec =
            (per_base_us * 1e-6) * static_cast<double>(exact_pi_b);

        double sum_ln = 0.0;
        for (const mpz_class& p : primes) {
            sum_ln += static_cast<double>(ln_mpz(p));
        }
        const double mean_ln = sum_ln / static_cast<double>(primes.size());

        double mul_gamma = 0.0;
        double proj_alpha = 0.0;
        if (prev_vl_ln_n > 0.0) {
            const double d_ln = std::log(mean_ln / prev_vl_ln_n);
            // Per-base SPRP cost is O(ln n * M(ln n)) => M exponent gamma = slope(per_base) - 1.
            mul_gamma = std::log(per_base_us / prev_vl_base_us) / d_ln - 1.0;
            proj_alpha =
                std::log(proj_grh_sec / prev_vl_proj_sec) / d_ln;
        }
        prev_vl_ln_n = mean_ln;
        prev_vl_base_us = per_base_us;
        prev_vl_proj_sec = proj_grh_sec;

        vl_csv << bits << ",primes," << primes.size()
               << ",MillerGRH_LLS_Projected," << (proj_grh_sec * 1000.0) << ","
               << (proj_grh_sec * 1000.0) << "," << lls_b << "," << exact_pi_b
               << "," << per_base_us << "," << proj_grh_sec << "," << mul_gamma
               << "," << proj_alpha << "," << static_cast<double>(exact_pi_b)
               << ",projected_from_sprp_base," << mean_ln << "\n";

        // 2. Live MR_Prob_k20, MR_Prob_k40, and live MillerGRH_LLS on all non-primes.
        struct CatEntry {
            std::string name;
            const std::vector<mpz_class>* vec;
            bool is_prime_cat;
        };
        const std::vector<CatEntry> cats = {
            {"primes", &primes, true},
            {"semiprimes", &semiprimes, false},
            {"composites", &composites, false},
            {"carmichael", &carmichaels, false},
            {"arnault_sprp", &arnaults, false},
            {"prime_square", &prime_squares, false},
        };

        for (const auto& cat : cats) {
            const auto& data = *cat.vec;
            if (data.empty()) {
                continue;
            }
            const uint64_t exp_hits =
                cat.is_prime_cat ? static_cast<uint64_t>(data.size()) : 0ULL;

            MpzRng rng_mr20(96000ULL + bits);
            const TimingStats mr20_st = measure_batch(
                [&]() {
                    uint64_t c = 0ULL;
                    for (const mpz_class& x : data) {
                        c += static_cast<uint64_t>(
                            is_prime_mr_probabilistic(x, 20U, rng_mr20));
                    }
                    return c;
                },
                exp_hits, 3U, 1U);
            const double mr20_per =
                mr20_st.median_ms / static_cast<double>(data.size());
            vl_csv << bits << "," << cat.name << "," << data.size()
                   << ",MR_Prob_k20," << mr20_st.median_ms << "," << mr20_per
                   << "," << lls_b << "," << exact_pi_b << "," << per_base_us
                   << "," << proj_grh_sec << "," << mul_gamma << ","
                   << proj_alpha << ",0.0,measured," << mean_ln << "\n";

            MpzRng rng_mr40(97000ULL + bits);
            const TimingStats mr40_st = measure_batch(
                [&]() {
                    uint64_t c = 0ULL;
                    for (const mpz_class& x : data) {
                        c += static_cast<uint64_t>(
                            is_prime_mr_probabilistic(x, 40U, rng_mr40));
                    }
                    return c;
                },
                exp_hits, 3U, 1U);
            const double mr40_per =
                mr40_st.median_ms / static_cast<double>(data.size());
            vl_csv << bits << "," << cat.name << "," << data.size()
                   << ",MR_Prob_k40," << mr40_st.median_ms << "," << mr40_per
                   << "," << lls_b << "," << exact_pi_b << "," << per_base_us
                   << "," << proj_grh_sec << "," << mul_gamma << ","
                   << proj_alpha << ",0.0,measured," << mean_ln << "\n";

            double grh_per = -1.0;
            double mean_b = 0.0;
            if (!cat.is_prime_cat) {
                const WitnessSummary ws =
                    summarize_witnesses_mpz(data, GRHBound::LLS, large_table);
                mean_b = ws.mean_bases;
                const TimingStats grh_st = measure_batch(
                    [&]() {
                        uint64_t c = 0ULL;
                        for (const mpz_class& x : data) {
                            c += static_cast<uint64_t>(is_prime_miller_grh(
                                x, GRHBound::LLS, large_table));
                        }
                        return c;
                    },
                    0ULL, 3U, 1U);
                grh_per = grh_st.median_ms / static_cast<double>(data.size());
                vl_csv << bits << "," << cat.name << "," << data.size()
                       << ",MillerGRH_LLS_Table," << grh_st.median_ms << ","
                       << grh_per << "," << lls_b << "," << exact_pi_b << ","
                       << per_base_us << "," << proj_grh_sec << ","
                       << mul_gamma << "," << proj_alpha << "," << mean_b
                       << ",measured," << mean_ln << "\n";
            }

            std::cout << "     [" << std::setw(12) << cat.name << "] "
                      << std::setprecision(3) << "MR20=" << mr20_per
                      << " ms | MR40=" << mr40_per << " ms";
            if (grh_per >= 0.0) {
                std::cout << " | GRH-LLS(live)=" << grh_per
                          << " ms (avg bases=" << std::setprecision(1) << mean_b
                          << ")";
            } else if (cat.is_prime_cat) {
                std::cout << " | per_base=" << std::setprecision(1)
                          << per_base_us << " us | GRH-LLS(proj)="
                          << std::setprecision(2) << proj_grh_sec << " s"
                          << " | mul_gamma=" << std::setprecision(2)
                          << mul_gamma << " | proj_alpha=" << proj_alpha;
            }
            std::cout << "\n" << std::flush;
        }
    }

    std::cout << "  Saved: " << vl_path.string() << "\n" << std::flush;
}

// ============================================================================
// Track 5: Deterministic Primality Comparison (Miller-GRH vs APR-CL vs
//          Sinclair7 vs O(sqrt(n)) Trial Division vs AKS 2004, 24..1024-bit)
// ============================================================================

/// Calibrates 64-bit `6k +/- 1` trial division throughput over exactly 1,000,000
/// candidate divisors (`500,000` wheel steps `d = 5, 11, ...`).
[[nodiscard]] inline bool trial_division_1m_divisors_u64(uint64_t n) noexcept {
    constexpr uint64_t kWheelSteps = 500'000ULL;  // 2 divisors/step = 1,000,000 divisors
    uint64_t d = 5ULL;
    for (uint64_t step = 0ULL; step < kWheelSteps; ++step, d += 6ULL) {
        if ((n % d) == 0ULL || (n % (d + 2ULL)) == 0ULL) {
            return false;
        }
    }
    return true;
}

void run_track5_deterministic(const Options& opts) {
    std::cout << "\n[Track 5] Deterministic Primality Comparison "
                 "(24..1024-bit: Miller-GRH vs APR-CL vs Sinclair7 vs TrialDiv vs AKS)\n"
              << std::flush;

    const std::filesystem::path csv_path =
        std::filesystem::path(opts.output_dir) / "track5_deterministic.csv";
    std::ofstream csv(csv_path);
    if (!csv) {
        throw std::runtime_error("Failed to open output CSV: " +
                                 csv_path.string());
    }
    csv << "bits,algorithm,mode,median_ms,iqr_ms,aks_r,aks_lmax,per_round_ms,"
           "speedup_vs_grh\n";
    csv << std::setprecision(10);

    auto write_row = [&](unsigned int bits, const std::string& algo,
                         const std::string& mode, double median_ms,
                         double iqr_ms, uint64_t aks_r, uint64_t aks_lmax,
                         double per_round_ms, double speedup_vs_grh) {
        csv << bits << ',' << algo << ',' << mode << ',' << median_ms << ','
            << iqr_ms << ',' << aks_r << ',' << aks_lmax << ',' << per_round_ms
            << ',' << speedup_vs_grh << '\n';
    };

    auto next_splitmix64 = [](uint64_t& state) noexcept -> uint64_t {
        uint64_t z = (state += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30U)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27U)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31U);
    };

    auto generate_fixed_primes = [&](unsigned int bits, size_t count) {
        uint64_t rng_state =
            0xA5A5'5A5A'2026'0005ULL ^
            (static_cast<uint64_t>(bits) * 0x9E3779B97F4A7C15ULL);
        std::vector<mpz_class> out;
        out.reserve(count);
        while (out.size() < count) {
            mpz_class cand = 0;
            unsigned int rem_bits = bits;
            while (rem_bits > 0U) {
                const unsigned int chunk = std::min(rem_bits, 64U);
                uint64_t word = next_splitmix64(rng_state);
                if (chunk < 64U) {
                    word &= ((1ULL << chunk) - 1ULL);
                }
                cand <<= chunk;
                cand += detail::aks_u64_to_mpz(word);
                rem_bits -= chunk;
            }
            mpz_setbit(cand.get_mpz_t(), static_cast<mp_bitcnt_t>(bits - 1U));
            mpz_setbit(cand.get_mpz_t(), 0U);

            mpz_class p;
            mpz_nextprime(p.get_mpz_t(), cand.get_mpz_t());
            if (mpz_sizeinbase(p.get_mpz_t(), 2) == bits &&
                std::find(out.begin(), out.end(), p) == out.end()) {
                out.push_back(std::move(p));
            }
        }
        return out;
    };

    // For 1024-bit inputs, LLS bound `floor((ln n)^2) <= 503,791 < 600,000`.
    const PrimeTable prime_table(600'000ULL);
    const size_t num_primes = opts.quick_mode ? 3U : 4U;
    const size_t fast_trials = opts.quick_mode ? 5U : 7U;
    const std::vector<unsigned int> bit_ladder = {
        24U, 32U, 40U, 48U, 56U, 64U, 96U, 128U, 256U, 512U, 1024U};

    for (unsigned int bits : bit_ladder) {
        const std::vector<mpz_class> primes_mpz =
            generate_fixed_primes(bits, num_primes);
        std::vector<uint64_t> primes_u64;
        if (bits <= 64U) {
            primes_u64.reserve(num_primes);
            for (const mpz_class& p : primes_mpz) {
                primes_u64.push_back(
                    static_cast<uint64_t>(mpz_getlimbn(p.get_mpz_t(), 0)));
            }
        }

        // 1. MillerGRH_LLS_Table (`24..1024`-bit measured)
        const size_t grh_n =
            (bits >= 1024U)
                ? 1U
                : ((bits >= 512U) ? (opts.quick_mode ? 1U : 2U) : num_primes);
        const size_t grh_trials =
            (bits >= 1024U)
                ? (opts.quick_mode ? 1U : 3U)
                : ((bits >= 512U) ? (opts.quick_mode ? 2U : 3U)
                                  : ((bits >= 256U)
                                         ? (opts.quick_mode ? 3U : 5U)
                                         : fast_trials));
        const size_t grh_warmups = (bits >= 1024U) ? 0U : 1U;

        TimingStats grh_st;
        if (bits <= 64U) {
            grh_st = measure_batch(
                [&]() -> uint64_t {
                    uint64_t hits = 0ULL;
                    for (uint64_t p : primes_u64) {
                        hits += is_prime_miller_grh(opaque_input(p),
                                                    GRHBound::LLS, prime_table)
                                    ? 1ULL
                                    : 0ULL;
                    }
                    return hits;
                },
                primes_u64.size(), grh_trials, grh_warmups);
        } else {
            grh_st = measure_batch(
                [&]() -> uint64_t {
                    uint64_t hits = 0ULL;
                    for (size_t idx = 0U; idx < grh_n; ++idx) {
                        hits += is_prime_miller_grh(primes_mpz[idx],
                                                    GRHBound::LLS, prime_table)
                                    ? 1ULL
                                    : 0ULL;
                    }
                    return hits;
                },
                grh_n, grh_trials, grh_warmups);
        }
        const double grh_med =
            grh_st.median_ms / static_cast<double>(grh_n);
        const double grh_iqr =
            grh_st.iqr_ms / static_cast<double>(grh_n);
        write_row(bits, "MillerGRH_LLS_Table", "measured", grh_med, grh_iqr,
                  0ULL, 0ULL, 0.0, 1.0);

        // 2. APR_CL (`24..1024`-bit unconditional Jacobi-sum proof via mpz_aprcl)
        const size_t apr_trials =
            (bits >= 1024U) ? (opts.quick_mode ? 2U : 5U) : fast_trials;
        const TimingStats apr_st = measure_batch(
            [&]() -> uint64_t {
                uint64_t hits = 0ULL;
                for (const mpz_class& p : primes_mpz) {
                    hits += is_prime_aprcl(p) ? 1ULL : 0ULL;
                }
                return hits;
            },
            primes_mpz.size(), apr_trials);
        const double apr_med =
            apr_st.median_ms / static_cast<double>(num_primes);
        const double apr_iqr =
            apr_st.iqr_ms / static_cast<double>(num_primes);
        write_row(bits, "APR_CL", "measured", apr_med, apr_iqr, 0ULL, 0ULL, 0.0,
                  grh_med / apr_med);

        // 3. MR_Sinclair7 (`24..64`-bit measured)
        if (bits <= 64U) {
            const TimingStats mr_st = measure_batch(
                [&]() -> uint64_t {
                    uint64_t hits = 0ULL;
                    for (uint64_t p : primes_u64) {
                        hits += is_prime_mr_u64_sinclair(opaque_input(p))
                                    ? 1ULL
                                    : 0ULL;
                    }
                    return hits;
                },
                primes_u64.size(), fast_trials);
            const double mr_med =
                mr_st.median_ms / static_cast<double>(num_primes);
            const double mr_iqr =
                mr_st.iqr_ms / static_cast<double>(num_primes);
            write_row(bits, "MR_Sinclair7", "measured", mr_med, mr_iqr, 0ULL,
                      0ULL, 0.0, grh_med / mr_med);
        }

        // 4. Trial_Division (`24..56`-bit measured; `64`-bit projected from 1e6 divisors * (sqrt(n)/3))
        if (bits <= 56U) {
            const size_t td_trials =
                (bits == 56U) ? (opts.quick_mode ? 1U : 3U) : fast_trials;
            const size_t td_warmups = (bits == 56U) ? 0U : 1U;
            const TimingStats td_st = measure_batch(
                [&]() -> uint64_t {
                    uint64_t hits = 0ULL;
                    for (uint64_t p : primes_u64) {
                        hits += is_prime_trial_division_u64(opaque_input(p))
                                    ? 1ULL
                                    : 0ULL;
                    }
                    return hits;
                },
                primes_u64.size(), td_trials, td_warmups);
            const double td_med =
                td_st.median_ms / static_cast<double>(num_primes);
            const double td_iqr =
                td_st.iqr_ms / static_cast<double>(num_primes);
            write_row(bits, "Trial_Division", "measured", td_med, td_iqr, 0ULL,
                      0ULL, 0.0, grh_med / td_med);
        } else if (bits == 64U) {
            const TimingStats cal_st = measure_batch(
                [&]() -> uint64_t {
                    uint64_t hits = 0ULL;
                    for (uint64_t p : primes_u64) {
                        hits += trial_division_1m_divisors_u64(opaque_input(p))
                                    ? 1ULL
                                    : 0ULL;
                    }
                    return hits;
                },
                primes_u64.size(), fast_trials);
            long double mean_divisor_blocks = 0.0L;
            for (uint64_t p : primes_u64) {
                const long double total_divs =
                    std::sqrt(static_cast<long double>(p)) / 3.0L;
                mean_divisor_blocks += total_divs / 1.0e6L;
            }
            mean_divisor_blocks /= static_cast<long double>(num_primes);
            const double scale = static_cast<double>(mean_divisor_blocks);
            const double td_med =
                (cal_st.median_ms / static_cast<double>(num_primes)) * scale;
            const double td_iqr =
                (cal_st.iqr_ms / static_cast<double>(num_primes)) * scale;
            write_row(bits, "Trial_Division", "projected", td_med, td_iqr,
                      0ULL, 0ULL, 0.0, grh_med / td_med);
        }

        // 5. AKS (`24..32`-bit full measured; `40..128`-bit projected_from_poly_round)
        if (bits <= 128U) {
            struct PrimeAksEntry {
                mpz_class prime;
                AksParams params;
            };
            std::vector<PrimeAksEntry> aks_entries;
            aks_entries.reserve(num_primes);
            for (const mpz_class& p : primes_mpz) {
                aks_entries.push_back(PrimeAksEntry{p, aks_find_r(p)});
            }
            std::sort(aks_entries.begin(), aks_entries.end(),
                      [](const PrimeAksEntry& lhs, const PrimeAksEntry& rhs) {
                          return (lhs.params.r != rhs.params.r)
                                     ? (lhs.params.r < rhs.params.r)
                                     : (lhs.params.l_max < rhs.params.l_max);
                      });
            const PrimeAksEntry& rep = aks_entries[aks_entries.size() / 2U];

            if (bits <= 32U) {
                std::vector<double> aks_samples;
                const size_t max_full_runs =
                    (bits == 24U) ? (opts.quick_mode ? 2U : 3U)
                                  : (opts.quick_mode ? 1U : 2U);
                aks_samples.reserve(max_full_runs);
                for (size_t run = 0U; run < max_full_runs; ++run) {
                    const auto t0 = Clock::now();
                    const bool ok = is_prime_aks(rep.prime);
                    const auto t1 = Clock::now();
                    do_not_optimize(ok);
                    if (!ok) {
                        throw std::runtime_error(
                            "AKS failed on known prime in Track 5");
                    }
                    const double elapsed_ms =
                        std::chrono::duration<double, std::milli>(t1 - t0)
                            .count();
                    aks_samples.push_back(elapsed_ms);
                    if (bits == 32U && elapsed_ms > 28'000.0) {
                        break;
                    }
                }
                const TimingStats aks_st =
                    compute_stats(std::move(aks_samples));
                const double per_round =
                    (rep.params.l_max > 0ULL)
                        ? (aks_st.median_ms /
                           static_cast<double>(rep.params.l_max))
                        : 0.0;
                write_row(bits, "AKS", "measured", aks_st.median_ms,
                          aks_st.iqr_ms, rep.params.r, rep.params.l_max,
                          per_round, grh_med / aks_st.median_ms);
            } else {
                const size_t target_rounds =
                    (bits >= 128U) ? (opts.quick_mode ? 1U : 2U)
                                   : (opts.quick_mode ? 1U : 3U);
                std::vector<double> round_samples;
                round_samples.reserve(target_rounds);
                for (uint64_t a = 1ULL; a <= target_rounds; ++a) {
                    const auto t0 = Clock::now();
                    const bool ok =
                        aks_check_poly_round(rep.prime, rep.params.r, a);
                    const auto t1 = Clock::now();
                    do_not_optimize(ok);
                    if (!ok) {
                        throw std::runtime_error(
                            "AKS polynomial round failed on known prime in Track 5");
                    }
                    const double r_ms =
                        std::chrono::duration<double, std::milli>(t1 - t0)
                            .count();
                    round_samples.push_back(r_ms);
                    if (bits >= 96U && r_ms > 20'000.0) {
                        break;
                    }
                }
                const TimingStats rnd_st =
                    compute_stats(std::move(round_samples));
                const double aks_med =
                    rnd_st.median_ms * static_cast<double>(rep.params.l_max);
                const double aks_iqr =
                    rnd_st.iqr_ms * static_cast<double>(rep.params.l_max);
                write_row(bits, "AKS", "projected_from_poly_round", aks_med,
                          aks_iqr, rep.params.r, rep.params.l_max,
                          rnd_st.median_ms, grh_med / aks_med);
            }

            std::cout << "  [" << std::setw(4) << bits
                      << "-bit] GRH_LLS=" << std::setprecision(4) << grh_med
                      << " ms | APR_CL=" << apr_med << " ms | AKS(r="
                      << rep.params.r << ", l_max=" << rep.params.l_max
                      << ")\n"
                      << std::flush;
        } else {
            std::cout << "  [" << std::setw(4) << bits
                      << "-bit] GRH_LLS=" << std::setprecision(4) << grh_med
                      << " ms | APR_CL=" << apr_med << " ms (GRH/APR="
                      << std::setprecision(2) << (grh_med / apr_med) << "x)\n"
                      << std::flush;
        }
    }

    std::cout << "  Saved: " << csv_path.string() << "\n" << std::flush;
}

void print_usage(const char* prog) {
    std::cout << "Usage: " << prog
              << " [--quick] [--track=1|2|3|4|4a|4b|5] [--no-2048-full] "
                 "[--output-dir=DIR]\n";
}

}  // namespace

int main(int argc, char** argv) {
    BenchOptions opts;
    bool track_filter = false;

    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--quick") {
            opts.quick_mode = true;
        } else if (arg == "--no-2048-full") {
            opts.run_2048_full_grh = false;
        } else if (arg.rfind("--track=", 0U) == 0U) {
            if (!track_filter) {
                opts.run_track1 = false;
                opts.run_track2 = false;
                opts.run_track3 = false;
                opts.run_track4a = false;
                opts.run_track4b = false;
                opts.run_track5 = false;
                track_filter = true;
            }
            const std::string val = arg.substr(8U);
            if (val == "1") {
                opts.run_track1 = true;
            } else if (val == "2") {
                opts.run_track2 = true;
            } else if (val == "3") {
                opts.run_track3 = true;
            } else if (val == "4") {
                opts.run_track4a = true;
                opts.run_track4b = true;
            } else if (val == "4a") {
                opts.run_track4a = true;
            } else if (val == "4b") {
                opts.run_track4b = true;
            } else if (val == "5") {
                opts.run_track5 = true;
            } else {
                print_usage(argv[0]);
                return 1;
            }
        } else if (arg.rfind("--output-dir=", 0U) == 0U) {
            opts.output_dir = arg.substr(13U);
        } else if (arg == "--help" || arg == "-h") {
            print_usage(argv[0]);
            return 0;
        } else {
            std::cerr << "Unknown option: " << arg << "\n";
            print_usage(argv[0]);
            return 1;
        }
    }

    std::filesystem::create_directories(opts.output_dir);

    const auto total_t0 = Clock::now();
    std::cout << std::fixed;
    std::cout << "============================================================"
                 "========\n"
              << "Miller Deterministic Primality Test (GRH) — Phase 4 "
                 "Benchmarks\n"
              << "GMP " << gmp_version << " | Mode: "
              << (opts.quick_mode ? "QUICK" : "FULL")
              << " | Output: " << opts.output_dir << "/\n"
              << "============================================================"
                 "========\n"
              << std::flush;

    try {
        if (opts.run_track1) {
            run_track1_sieve(opts);
        }
        if (opts.run_track2) {
            run_track2_64bit(opts);
        }
        if (opts.run_track3) {
            run_track3_bigint(opts);
        }
        if (opts.run_track4a) {
            run_track4a_scaling(opts);
        }
        if (opts.run_track4b) {
            run_track4b_very_large(opts);
        }
        if (opts.run_track5) {
            run_track5_deterministic(opts);
        }
    } catch (const std::exception& ex) {
        std::cerr << "\n[ERROR] Benchmark aborted: " << ex.what() << "\n";
        return 1;
    }

    const double total_s =
        std::chrono::duration<double>(Clock::now() - total_t0).count();
    std::cout << "\n============================================================"
                 "========\n"
              << "ALL SELECTED BENCHMARK TRACKS COMPLETED in " << std::fixed
              << std::setprecision(2) << total_s << " s\n"
              << "============================================================"
                 "========\n";
    return 0;
}
