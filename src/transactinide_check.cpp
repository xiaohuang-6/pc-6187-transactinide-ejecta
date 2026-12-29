// Independent zero-dependency ISO C++17 cross-check for PC-6187.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror src/transactinide_check.cpp -o src/transactinide_check

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double PI = 3.141592653589793238462643383279502884;

struct SplitMix64 {
    uint64_t s;
    explicit SplitMix64(uint64_t seed) : s(seed) {}
    uint64_t next_u64() {
        uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double uniform01() {
        return static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    double normal01() {
        double u1 = uniform01();
        if (u1 < 1e-300) u1 = 1e-300;
        double u2 = uniform01();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
    }
};

struct Row {
    double t;
    double x;
};

struct Fit {
    double lambda_per_s;
    double t_half_days;
    double max_rel;
};

Fit ols_log_linear(const std::vector<Row>& pts) {
    const double n = static_cast<double>(pts.size());
    double tbar = 0.0, ybar = 0.0;
    for (const auto& p : pts) {
        tbar += p.t;
        ybar += std::log(p.x);
    }
    tbar /= n;
    ybar /= n;
    double stt = 0.0, sty = 0.0;
    for (const auto& p : pts) {
        double dt = p.t - tbar;
        double dy = std::log(p.x) - ybar;
        stt += dt * dt;
        sty += dt * dy;
    }
    double slope = sty / stt;
    double intercept = ybar - slope * tbar;
    double lam = -slope;
    double thd = std::log(2.0) / lam / 86400.0;
    double max_rel = 0.0;
    for (const auto& p : pts) {
        double pred = std::exp(intercept + slope * p.t);
        double rel = std::abs(pred - p.x) / p.x;
        if (rel > max_rel) max_rel = rel;
    }
    return {lam, thd, max_rel};
}

struct CycleOut {
    double xs_star, xa_star, xt_star;
    double xs_t, xa_t, xt_t;
    double mass_err;
    double gap;
};

// Independent RK4 integrator for 3-pool mass-conserving fission-cycling ODE:
// dX/dt = G X, with sub-stepping for stiff l_fT.
CycleOut run_cycle(double rsa, double rat, double lfa, double lft, double lbt, double t_end) {
    auto rhs = [&](const std::array<double, 3>& x) {
        return std::array<double, 3>{
            -rsa * x[0] + lfa * x[1] + lft * x[2],
            rsa * x[0] - (rat + lfa) * x[1] + lbt * x[2],
            rat * x[1] - (lft + lbt) * x[2]
        };
    };

    const double max_rate = rsa + rat + lfa + lft + lbt;
    const int n_steps = static_cast<int>(std::ceil(t_end * max_rate * 25.0)) + 200;
    const double dt = t_end / static_cast<double>(n_steps);
    std::array<double, 3> x{1.0, 0.0, 0.0};
    for (int i = 0; i < n_steps; ++i) {
        auto k1 = rhs(x);
        std::array<double, 3> x2{x[0] + 0.5 * dt * k1[0], x[1] + 0.5 * dt * k1[1], x[2] + 0.5 * dt * k1[2]};
        auto k2 = rhs(x2);
        std::array<double, 3> x3{x[0] + 0.5 * dt * k2[0], x[1] + 0.5 * dt * k2[1], x[2] + 0.5 * dt * k2[2]};
        auto k3 = rhs(x3);
        std::array<double, 3> x4{x[0] + dt * k3[0], x[1] + dt * k3[1], x[2] + dt * k3[2]};
        auto k4 = rhs(x4);
        for (int j = 0; j < 3; ++j) {
            x[j] += (dt / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
        }
    }
    const double dn = (rat + lfa) * (lft + lbt) - rat * lbt + rsa * (lft + lbt + rat);
    const double xs_s = ((rat + lfa) * (lft + lbt) - rat * lbt) / dn;
    const double xa_s = rsa * (lft + lbt) / dn;
    const double xt_s = rsa * rat / dn;
    const double tr = -(rsa + rat + lfa + lft + lbt);
    const double disc = tr * tr - 4.0 * dn;
    const double gap = (disc >= 0.0) ? -(tr + std::sqrt(disc)) * 0.5 : -tr * 0.5;
    const double merr = std::abs(x[0] + x[1] + x[2] - 1.0);
    return {xs_s, xa_s, xt_s, x[0], x[1], x[2], merr, gap};
}

double sigmoid_val(double ye, double yec, double k, double xmax) {
    return xmax / (1.0 + std::exp(k * (ye - yec)));
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: " << argv[0] << " <out_json>\n";
        return 1;
    }

    // --- T1: Sprouse+24 truncation, Lund+24 b10 overlap, Jensen bimodal ---
    const double ms = 3.557e30, ml = 6.567e31;
    const double frac_missed = 1.0 - ms / ml;
    const double sp_ratio = ml / ms;
    const double max_bias_030 = frac_missed * 0.030;
    const double w_e = 0.198, w_i = 0.538, w_p = 0.264;
    const double xa_e = 2.17e-2, xa_i = 3.84e-3, xa_p = 1.91e-3;
    const double f_wind = w_i * xa_i + w_p * xa_p;
    const double f_polar = w_p * xa_p;
    const double f_union = f_wind + f_polar - f_polar;
    const double overcount_rel = (f_wind + f_polar) / f_union - 1.0;
    const double j_k = 1.0 / 0.015;
    const double j_true1 = 0.40 * sigmoid_val(0.05, 0.12, j_k, 0.030) + 0.60 * sigmoid_val(0.30, 0.12, j_k, 0.030);
    const double j_naive1 = sigmoid_val(0.20, 0.12, j_k, 0.030);
    const double j_under1 = j_true1 / j_naive1;
    (void)w_e;
    (void)xa_e;

    // --- T2: Holmbeck+23 Table 1-4 sums (transcribed independently from Tables 1-4) ---
    const std::vector<double> hfb_75{
        9.36e-7, 9.89e-3, 2.01e-3, 9.51e-3, 6.44e-9, 1.98e-3, 2.27e-11, 5.36e-3, 1.13e-10, 1.06e-5, 9.24e-12, 3.61e-9,
        5.91e-7, 2.65e-4, 9.90e-5, 1.57e-9, 2.88e-5, 2.65e-6, 9.55e-9, 8.54e-10, 3.45e-10,
        4.27e-7, 1.83e-4, 1.42e-12, 7.82e-6, 7.15e-9, 1.16e-4, 2.27e-9, 1.70e-6, 9.35e-10, 6.28e-12,
        5.39e-10, 1.01e-10, 2.40e-11, 3.48e-12, 1.61e-12
    };
    const std::vector<double> frdm_75{
        6.56e-7, 2.79e-10, 6.08e-6, 3.34e-6, 6.61e-10, 6.95e-12, 1.19e-6, 5.45e-12, 1.47e-8, 1.37e-9,
        3.64e-6, 1.14e-12, 9.51e-7, 4.64e-12, 3.30e-9, 8.32e-11,
        6.32e-9, 2.92e-9, 1.83e-9, 9.57e-12, 1.86e-9,
        3.80e-11
    };
    const std::vector<double> hfb_1mo{
        7.79e-3, 9.14e-10, 1.87e-5, 7.28e-11, 6.53e-11,
        4.67e-7, 1.19e-11, 5.13e-11,
        1.12e-11, 1.10e-6
    };
    const std::vector<double> frdm_1mo{3.68e-11, 3.30e-11, 4.95e-8};
    auto sum_vec = [](const std::vector<double>& v) {
        double s = 0.0;
        for (double x : v) s += x;
        return s;
    };
    const double s_hfb_75 = sum_vec(hfb_75);
    const double s_frdm_75 = sum_vec(frdm_75);
    const double s_hfb_1mo = sum_vec(hfb_1mo);
    const double s_frdm_1mo = sum_vec(frdm_1mo);
    const double ratio_75 = s_hfb_75 / s_frdm_75;
    const double ratio_1mo = s_hfb_1mo / s_frdm_1mo;

    const Fit fit_269rf = ols_log_linear({{86400.0, 1.02e-2}, {604800.0, 9.65e-3}, {2592000.0, 7.79e-3}});
    const Fit fit_271rf = ols_log_linear({{27000.0, 9.51e-3}, {86400.0, 7.63e-3}, {604800.0, 2.20e-3}, {2592000.0, 1.87e-5}});
    const Fit fit_281sg = ols_log_linear({{27000.0, 1.70e-6}, {86400.0, 1.68e-6}, {604800.0, 1.54e-6}, {2592000.0, 1.10e-6}});

    // --- T3: Independent RK4 fission-cycling verification + WKB barrier shift ---
    const CycleOut cyc_hi = run_cycle(2.0, 1.5, 0.5, 0.2, 0.04, 1.0);
    const CycleOut cyc_mid = run_cycle(2.0, 1.5, 0.5, 20.0, 0.04, 1.0);
    const CycleOut cyc_lo = run_cycle(2.0, 1.5, 0.5, 300.0, 0.04, 1.0);
    const double dbf_k5 = 0.7 * std::log(ratio_75) / (2.0 * PI * 5.0);

    // --- T4: Illustrative single-trajectory scaling at 7.5 h (upper-benchmark claim withdrawn) ---
    const double f_q6 = 0.046 / 0.067;
    const double f_q4_dd2 = 0.039 / 0.070;
    const double f_q4_sfho = 0.012 / 0.031;
    const double f_kiuchi = 6.0e-3 / (6.0e-3 + 8.0e-3);

    // --- T5: Dilution boost at 7.5 h (w=0.56) + 500k deterministic MC for BSkG3 3.0414-dex SF dispersion ---
    const double m_ej_g = 0.005 * 1.988409870698051e33;
    const double q_bg_75 = 1.0e10 * std::pow(0.3125, -1.3) * m_ej_g;
    const double q_hfb_75 = 1.41e39 + 2.31e41 + 3.17e41 + 1.07e38 + 2.60e42 + 3.30e36 + 1.41e42
        + 3.12e35 + 9.20e37 + 5.06e32 + 9.01e34 + 6.69e36
        + 4.74e38 + 1.22e41 + 2.34e42 + 2.85e37 + 3.14e40 + 8.47e39 + 3.14e37 + 4.48e36 + 1.27e36
        + 1.83e40 + 6.58e41 + 1.05e36 + 6.03e40 + 1.36e39 + 4.54e40 + 1.53e37 + 5.00e36 + 3.10e35 + 2.87e33
        + 5.20e37 + 1.94e35 + 3.81e33 + 7.56e33 + 2.54e31;
    const double b_hfb_056 = 1.0 + 0.56 * q_hfb_75 / q_bg_75;

    // 500,000-sample deterministic log-normal MC propagating BSkG3 GS SF rms factor (1.1e3)
    constexpr int N_MC = 500000;
    const double sigma_ln = std::log(1.1e3);
    SplitMix64 rng(618720261229ULL);
    double sum_log10_xt = 0.0, sum_sq = 0.0;
    int count_ge_1e2 = 0, count_lt_1e4 = 0;
    for (int i = 0; i < N_MC; ++i) {
        double lft = 2.0 * std::exp(sigma_ln * rng.normal01());
        double dn = (1.5 + 0.5) * (lft + 0.04) - 1.5 * 0.04 + 2.0 * (lft + 0.04 + 1.5);
        double xt = (2.0 * 1.5) / dn;
        double lx = std::log10(xt);
        sum_log10_xt += lx;
        sum_sq += lx * lx;
        if (xt >= 1e-2) ++count_ge_1e2;
        if (xt < 1e-4) ++count_lt_1e4;
    }
    const double mc_mean_log10 = sum_log10_xt / N_MC;
    const double mc_std_log10 = std::sqrt(std::max(0.0, sum_sq / N_MC - mc_mean_log10 * mc_mean_log10));
    const double mc_p_ge_1e2 = static_cast<double>(count_ge_1e2) / N_MC;
    const double mc_p_lt_1e4 = static_cast<double>(count_lt_1e4) / N_MC;

    std::ofstream out(argv[1]);
    if (!out) {
        std::cerr << "Failed to open output file\n";
        return 2;
    }
    out << std::setprecision(16)
        << "{\n"
        << "  \"compiler\": \"ISO_C++17_zero_dep\",\n"
        << "  \"mc_bskg3_gs_500k\": {\n"
        << "    \"mean_log10_XT_star\": " << mc_mean_log10 << ",\n"
        << "    \"n_samples\": " << N_MC << ",\n"
        << "    \"prob_XT_ge_1e-2\": " << mc_p_ge_1e2 << ",\n"
        << "    \"prob_XT_lt_1e-4\": " << mc_p_lt_1e4 << ",\n"
        << "    \"seed\": 618720261229,\n"
        << "    \"std_log10_XT_star\": " << mc_std_log10 << "\n"
        << "  },\n"
        << "  \"t1\": {\n"
        << "    \"jensen_bimodal1_underestimate\": " << j_under1 << ",\n"
        << "    \"lund_b10_overcount_rel\": " << overcount_rel << ",\n"
        << "    \"sprouse_frac_missed\": " << frac_missed << ",\n"
        << "    \"sprouse_mass_ratio\": " << sp_ratio << ",\n"
        << "    \"sprouse_max_bias_0p030\": " << max_bias_030 << "\n"
        << "  },\n"
        << "  \"t2\": {\n"
        << "    \"X_FRDM_1mo\": " << s_frdm_1mo << ",\n"
        << "    \"X_FRDM_7p5h\": " << s_frdm_75 << ",\n"
        << "    \"X_HFB_1mo\": " << s_hfb_1mo << ",\n"
        << "    \"X_HFB_7p5h\": " << s_hfb_75 << ",\n"
        << "    \"ratio_1mo\": " << ratio_1mo << ",\n"
        << "    \"ratio_7p5h\": " << ratio_75 << ",\n"
        << "    \"thalf_269Rf_days\": " << fit_269rf.t_half_days << ",\n"
        << "    \"thalf_271Rf_days\": " << fit_271rf.t_half_days << ",\n"
        << "    \"thalf_281Sg_days\": " << fit_281sg.t_half_days << "\n"
        << "  },\n"
        << "  \"t3\": {\n"
        << "    \"delta_Bf_MeV_K5\": " << dbf_k5 << ",\n"
        << "    \"hi_XT_star\": " << cyc_hi.xt_star << ",\n"
        << "    \"hi_XT_t1\": " << cyc_hi.xt_t << ",\n"
        << "    \"hi_mass_err\": " << cyc_hi.mass_err << ",\n"
        << "    \"lo_XT_star\": " << cyc_lo.xt_star << ",\n"
        << "    \"lo_XT_t1\": " << cyc_lo.xt_t << ",\n"
        << "    \"lo_mass_err\": " << cyc_lo.mass_err << ",\n"
        << "    \"mid_XT_star\": " << cyc_mid.xt_star << ",\n"
        << "    \"mid_XT_t1\": " << cyc_mid.xt_t << ",\n"
        << "    \"mid_mass_err\": " << cyc_mid.mass_err << "\n"
        << "  },\n"
        << "  \"t4\": {\n"
        << "    \"F104_illust_kiuchi_HFB_7p5h\": " << (f_kiuchi * s_hfb_75) << ",\n"
        << "    \"F104_illust_Q4DD2_HFB_7p5h\": " << (f_q4_dd2 * s_hfb_75) << ",\n"
        << "    \"F104_illust_Q4SFHo_HFB_7p5h\": " << (f_q4_sfho * s_hfb_75) << ",\n"
        << "    \"F104_illust_Q6DD2_HFB_7p5h\": " << (f_q6 * s_hfb_75) << "\n"
        << "  },\n"
        << "  \"t5\": {\n"
        << "    \"B_HFB_w056_7p5h\": " << b_hfb_056 << ",\n"
        << "    \"Qdot_HFB_7p5h_erg_s\": " << q_hfb_75 << "\n"
        << "  }\n"
        << "}\n";
    out.close();
    if (!out) return 3;
    return 0;
}
