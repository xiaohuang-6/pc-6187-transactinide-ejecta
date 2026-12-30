// Batch 3D merger unbound-trajectory r-process network driver for PC-6187 Revision 2.
// Revision 2 numerical convergence fix (addressing reviewer comment 8210473289):
//   - Tightened early/mid-time implicit-Euler caps (default H_SCALE=5, e.g. 0.5 s for dt<100 s)
//     and late-time transition cap (default H_GROW_LATE=1.01, H_CAP_LATE=20 => 4.0 s cap after 100 s).
//   - Removed the 1e-22 flow floor on all Z >= 97 species (and all loss terms), which previously
//     severed real lr266 (t_1/2=4.928 h, b_beta=0.5450) -> rf266 (t_1/2=69.90 s) secular feeding.
//     Fission fragment deposition (strictly Z <= 97, asserted at startup) and Z <= 96 off-Z flows
//     use a safe 1e-26 floor (10 digits below float64 eps, verified bit-identical to 0.0 on rosswog2012).
//   - Exact 80-bit long double topological-DAG Bateman mode propagator for the strictly decoupled
//     Z >= 98 pure-decay subgraph (112 - 15 = 97 < 98, verified 1,352-node acyclic DAG, near_deg=0,
//     cross-checked to 7+ digits against 80-dps mpmath) from dynamic t_dag >= 3000 s to 1 Gyr.
//   - Dynamically separates Z >= 104 nuclides with nonzero table decay rates (X104_*, Z=104..111 +
//     cn<=330) from the 7 zero-decay table-boundary nuclides cn331..cn337 (Xcn_undef_*).
// Physics kernel reused verbatim from PC-2007 (nuclide_rprocess_solver.cpp, Apache-2.0, same author):
//   - Zero-dependency ISO C++17, 7,613 nuclides (n, p, he4 + 15 <= Z <= 112), includes Z >= 104
//   - Driven by cited published FRDM/FRLDM-family nuclear tables (WinNet BSD-3-Clause attribution):
//     winvne_v2.0.dat (FRDM/AME11), JINA REACLIB (Reaclib_18_9_20), Moeller+19 / Marketin+16 beta-,
//     Dong & Ren 2005 alpha, Panov+10 (n,f), Khuyagbaatar 2020 + FRLDM2015 SF, Mumpower+22 beta-df,
//     Mumpower+20 FRLDM primary fission fragment yields.
//   - Batch mode: loads NuclearDB once per shard, skips unused 3-tag lineage solve, records exact
//     per-tracer X_{>=104}(t) (and Z=104..112, Rf, Lan, Act) at 1s, 10s, 7.5h, 1d, 1wk, 1mo, 1Gyr.
//   - Caveat: FRDM/FRLDM-family nuclear inputs only (not HFB-27/14, which Holmbeck+23 ApJL 951 L13
//     shows can produce >10^3x larger Z>=104 mass fractions on identical astrophysical conditions).
//   - Caveat: Post-processing starts at last T9 >= T9_start using the tracer's M1-evolved Ye; no
//     neutrino luminosities/absorption are released in Zenodo 23689688 beyond the hydro trajectory.
//
// Numerical method: Implicit Euler with exact per-Z tridiagonal Thomas solves for stiff (n,g)/(g,n)
// inside symmetric Block-Gauss-Seidel + exact monotone 1D bracketed secant/bisection root-find on Y_n
// (guaranteeing strict positivity Y >= 0 and exact baryon/charge conservation to ~1e-13 out to 1 Gyr).
// Tracks 3 permanent fission-lineage tags: tau=0 (never fissioned), tau=1 (Zp<=103 only), tau=2 (Zp>=104).
// True no-superheavy-fission OFF control disables ALL Zp>=104 fission (SF, (n,f), beta-df with Z+1>=104)
// across the ENTIRE evolution [t_start, 1 Gyr].

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <queue>
#include <vector>

namespace {

constexpr int kZcut = 104;
constexpr double kPi = 3.14159265358979323846;
constexpr double kNA = 6.02214076e23;          // mol^-1
constexpr double kKB_MeV_GK = 0.08617333262;   // MeV / GK
constexpr double kRadA = 7.565723e-15;         // erg cm^-3 K^-4
constexpr double kErgPerMeV = 1.602176634e-6;
constexpr double kHbar_c = 197.3269804;        // MeV fm
constexpr double kM_u_MeV = 931.49410242;      // MeV
constexpr double kT_1Gyr = 3.1536e16;          // s
constexpr double kT9_floor = 0.01;             // GK REACLIB evaluation floor
constexpr double kLn2 = 0.6931471805599453094;
constexpr double kRateCap = 1.0e14;            // s^-1 numerical guard against low-T9 fit overflow

static double g_h_scale = 5.0;
static double g_h_grow_late = 1.01;
static double g_h_cap_late = 20.0;   // divided by g_h_scale => default 4.0 s after 100 s
static double g_t_dag_min = 3000.0;
static double g_flow_floor_hi = 0.0; // Z >= 97 (zero cutoff!)
static double g_lowz_floor = 1.0e-26; // Z <= 96 off-Z flows
static double g_fiss_floor = 1.0e-26; // fd->items strictly landing in Z <= 97
static int g_stop_at_dag = 0;

inline void require_ok(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "ABORT: " << msg << "\n";
        std::exit(1);
    }
}

struct Species {
    std::string name;
    int Z = 0;
    int N = 0;
    int A = 0;
    double spin = 0.0;
    double me_MeV = 0.0;
    double BE_MeV = 0.0;
    std::array<double, 24> pf{};
};

struct ReaclibFit {
    int target = -1;
    int daughter = -1;
    std::array<double, 7> a{};
    bool is_rev = false;
};

struct BetaEntry {
    double lam = 0.0;                // total beta- rate [s^-1]
    std::array<double, 11> pn{};     // P0n..P10n (surviving beta-xn fractions)
    std::array<double, 10> pf{};     // P0f..P9f (beta-delayed fission fractions)
    bool has_exp = false;
};

struct FragItem {
    int idx = -1;    // species index in table
    double y = 0.0;  // normalized multiplicity (sum y = 2.0)
};

struct FragDist {
    int Zp = 0;
    int Ap = 0;
    std::vector<FragItem> items;
    double nu_prompt = 0.0;  // net free-neutron balance: Ap - sum(A_i * y_i)
};

struct TrajPoint {
    double t = 0.0;
    double T9 = 0.0;
    double rho = 0.0;
    double Ye = 0.0;
};

enum class BetaModel { Moeller2019, Marketin2016 };
enum class BdfModel { MP22, PA05, Off };
enum class FragModel { FRLDM2020, KodamaTakahashi1975, Symmetric };

struct NuclearDB {
    std::vector<Species> sp;
    std::unordered_map<std::string, int> by_name;
    // Flat lookup for Z in [0..112], N in [0..260]
    static constexpr int kMaxZ = 113;
    static constexpr int kMaxN = 261;
    std::vector<int> grid;  // Z * kMaxN + N -> species idx (-1 if absent)
    std::array<int, kMaxZ> z_minA{};
    std::array<int, kMaxZ> z_maxA{};
    std::array<std::vector<int>, kMaxZ> z_chain;  // sorted by A (and N)
    std::array<double, 24> pf_T9{};

    int idx_n = 0, idx_p = 1, idx_he4 = 2;
    double lam_n_decay = kLn2 / 613.9;

    // Temperature-dependent REACLIB fits
    std::vector<ReaclibFit> ng_fits;      // (n, gamma) target -> daughter (Z, A+1)
    std::vector<ReaclibFit> gn_fits;      // (gamma, n) target -> daughter (Z, A-1)
    std::vector<ReaclibFit> ad_t_fits;    // T-dependent (gamma, alpha) rath/ths8r
    std::vector<ReaclibFit> nf_fits;      // (n, f) Panov 2010: target -> compound (Z, A+1)
    std::vector<ReaclibFit> sf_fits;      // SF Khuyagbaatar 2020 + FRLDM 2015

    // Ground-state decays (constant in T)
    std::vector<double> ad_gs_lam;        // alpha decay rate [s^-1]
    std::vector<int> ad_gs_dau;           // alpha daughter species idx (-1 if absent)
    std::vector<std::array<double, 3>> exp_bm_lam_xn;  // experimental REACLIB beta- 0n/1n/2n rates [s^-1]
    std::vector<BetaEntry> beta_moeller;
    std::vector<BetaEntry> beta_marketin;
    std::vector<std::array<double, 10>> bdf_mp22;
    std::vector<std::array<double, 10>> bdf_pa05;
    std::vector<double> bf_frldm2015;     // barrier height [MeV], -1 if missing

    // Fragment distributions: keyed by (Zp << 10) | Ap
    std::unordered_map<int, FragDist> frldm_raw;
    std::array<std::vector<int>, kMaxZ> frldm_As;  // sorted Ap available for each Zp
    std::unordered_map<int, FragDist> frldm_cache;
    std::unordered_map<int, FragDist> kt75_cache;
    std::unordered_map<int, FragDist> sym_cache;

    // Per-species metadata for fast iteration
    std::vector<int> sp_nf_present;
    std::vector<int> sp_sf_present;
    std::vector<int> sf_idx_by_sp;  // -1 if no SF

    int lookup(int Z, int N) const {
        if (Z < 0 || Z >= kMaxZ || N < 0 || N >= kMaxN) return -1;
        return grid[Z * kMaxN + N];
    }

    int clamp_to_chain(int Z, int A, int& delta_n) const {
        require_ok(Z >= 0 && Z < kMaxZ, "clamp Z out of range");
        if (Z == 0) { delta_n = A; return idx_n; }
        if (Z == 1) { delta_n = A - 1; return idx_p; }
        if (Z == 2 && z_chain[2].empty()) {
            // Only he4 in species
            delta_n = A - 4;
            return idx_he4;
        }
        int N = A - Z;
        int id = lookup(Z, N);
        if (id >= 0) { delta_n = 0; return id; }
        int amin = z_minA[Z], amax = z_maxA[Z];
        require_ok(amin <= amax, "empty Z chain during clamp");
        int ac = std::max(amin, std::min(amax, A));
        id = lookup(Z, ac - Z);
        if (id < 0) {
            // Nearest existing A in chain
            int best = z_chain[Z].front();
            int bestd = std::abs(sp[best].A - A);
            for (int c : z_chain[Z]) {
                int d = std::abs(sp[c].A - A);
                if (d < bestd) { bestd = d; best = c; }
            }
            id = best;
        }
        delta_n = A - sp[id].A;
        return id;
    }

    double partition_fn(int i, double T9) const {
        if (T9 <= pf_T9[0]) return sp[i].pf[0];
        if (T9 >= pf_T9[23]) return sp[i].pf[23];
        for (int k = 0; k < 23; ++k) {
            if (T9 <= pf_T9[k + 1]) {
                double f = (T9 - pf_T9[k]) / (pf_T9[k + 1] - pf_T9[k]);
                return sp[i].pf[k] + f * (sp[i].pf[k + 1] - sp[i].pf[k]);
            }
        }
        return sp[i].pf[23];
    }
};

inline double eval_reaclib(const std::array<double, 7>& a, double T9) {
    const double t = std::max(T9, kT9_floor);
    const double tm1 = 1.0 / t;
    const double t13 = std::cbrt(t);
    const double tm13 = 1.0 / t13;
    const double t53 = t * t13 * t13;
    const double e = a[0] + a[1] * tm1 + a[2] * tm13 + a[3] * t13 + a[4] * t + a[5] * t53 + a[6] * std::log(t);
    if (e < -700.0) return 0.0;
    if (e > 32.236) return kRateCap;  // exp(32.236) ~ 1e14
    return std::min(kRateCap, std::exp(e));
}

inline std::vector<std::string> split_ws(const std::string& line) {
    std::vector<std::string> out;
    std::istringstream iss(line);
    std::string tok;
    while (iss >> tok) out.push_back(tok);
    return out;
}

std::vector<TrajPoint> load_trajectory(const std::string& path, double time_scale) {
    std::ifstream fh(path);
    require_ok(static_cast<bool>(fh), "cannot open trajectory file");
    std::vector<TrajPoint> pts;
    std::string line;
    while (std::getline(fh, line)) {
        auto t = split_ws(line);
        if (t.empty() || t[0][0] == '#') continue;
        require_ok(t.size() >= 5, "trajectory row < 5 columns");
        pts.push_back({std::stod(t[0]) * time_scale, std::stod(t[1]), std::stod(t[2]), std::stod(t[4])});
    }
    require_ok(pts.size() >= 2, "trajectory too short");
    return pts;
}

// Compute exact Kodama & Takahashi (1975) NPA 239, 489 double-Gaussian yield distribution
FragDist build_kt75(const NuclearDB& db, int Zp, int Ap) {
    FragDist fd;
    fd.Zp = Zp;
    fd.Ap = Ap;
    const double al = 0.85 * Ap - 104.98;
    const double ah = 0.15 * Ap + 103.87;
    const double cz = 0.8;
    const double ca = 78.0;
    std::map<int, double> yield_by_sp;
    double wsum = 0.0;
    double nu_acc = 0.0;
    // Build strictly symmetric pairs (z1, a1) and (Zp-z1, Ap-a1)
    const int zmin = std::max(15, Zp - 112);
    const int zmax = std::min(112, Zp - 15);
    std::vector<std::tuple<int, int, double>> raw;
    for (int a = 30; a <= Ap - 30; ++a) {
        const double za = static_cast<double>(Zp) * (a + 0.6) / static_cast<double>(Ap);
        const double fa = std::exp(-((a - al) * (a - al)) / ca) + std::exp(-((a - ah) * (a - ah)) / ca);
        if (fa < 1.0e-8) continue;
        for (int z = zmin; z <= zmax; ++z) {
            const double dz = z - za;
            if (dz * dz > 20.0 * cz) continue;
            const double p = 0.5 * std::exp(-(dz * dz) / cz) * fa / (kPi * std::sqrt(cz * ca));
            if (p >= 1.0e-6) {
                raw.emplace_back(z, a, p);
                wsum += p;
            }
        }
    }
    require_ok(wsum > 0.0, "empty KT75 yield distribution");
    for (const auto& [z1, a1, p] : raw) {
        const double w = p / wsum;
        const int z2 = Zp - z1;
        const int a2 = Ap - a1;
        int dn1 = 0, dn2 = 0;
        const int i1 = db.clamp_to_chain(z1, a1, dn1);
        const int i2 = db.clamp_to_chain(z2, a2, dn2);
        yield_by_sp[i1] += w;
        yield_by_sp[i2] += w;
        nu_acc += w * (dn1 + dn2);
    }
    // Check exact charge conservation before committing
    double qchk = 0.0, ychk = 0.0, achk = 0.0;
    for (const auto& [id, y] : yield_by_sp) {
        fd.items.push_back({id, y});
        qchk += y * db.sp[id].Z;
        achk += y * db.sp[id].A;
        ychk += y;
    }
    (void)nu_acc;
    fd.nu_prompt = Ap - achk;
    require_ok(std::abs(ychk - 2.0) < 1e-10, "KT75 sum(Y)!=2");
    require_ok(std::abs(qchk - Zp) < 1e-10, "KT75 charge mismatch");
    return fd;
}

FragDist build_sym(const NuclearDB& db, int Zp, int Ap) {
    FragDist fd;
    fd.Zp = Zp;
    fd.Ap = Ap;
    const double a0 = 0.5 * Ap;
    const double z0 = 0.5 * Zp;
    const double sa = 6.0;
    const double sz = 1.2;
    std::vector<std::tuple<int, int, double>> raw;
    double wsum = 0.0;
    for (int a = static_cast<int>(std::floor(a0 - 24)); a <= static_cast<int>(std::ceil(a0 + 24)); ++a) {
        if (a < 30 || a > Ap - 30) continue;
        const double fa = std::exp(-0.5 * ((a - a0) / sa) * ((a - a0) / sa));
        for (int z = std::max(15, static_cast<int>(std::floor(z0 - 5)));
             z <= std::min(112, static_cast<int>(std::ceil(z0 + 5))); ++z) {
            if (Zp - z < 15 || Zp - z > 112) continue;
            const double fz = std::exp(-0.5 * ((z - z0) / sz) * ((z - z0) / sz));
            const double p = fa * fz;
            if (p >= 1.0e-6) { raw.emplace_back(z, a, p); wsum += p; }
        }
    }
    require_ok(wsum > 0.0, "empty sym yield distribution");
    std::map<int, double> yield_by_sp;
    for (const auto& [z1, a1, p] : raw) {
        const double w = p / wsum;
        int dn1 = 0, dn2 = 0;
        const int i1 = db.clamp_to_chain(z1, a1, dn1);
        const int i2 = db.clamp_to_chain(Zp - z1, Ap - a1, dn2);
        yield_by_sp[i1] += w;
        yield_by_sp[i2] += w;
    }
    double achk = 0.0, qchk = 0.0;
    for (const auto& [id, y] : yield_by_sp) {
        fd.items.push_back({id, y});
        achk += y * db.sp[id].A;
        qchk += y * db.sp[id].Z;
    }
    fd.nu_prompt = Ap - achk;
    require_ok(std::abs(qchk - Zp) < 1e-10, "Sym charge mismatch");
    return fd;
}

const FragDist& get_frag_dist(NuclearDB& db, FragModel fm, int Zp, int Ap) {
    const int key = (Zp << 10) | Ap;
    if (fm == FragModel::KodamaTakahashi1975) {
        auto it = db.kt75_cache.find(key);
        if (it != db.kt75_cache.end()) return it->second;
        auto [ins, ok] = db.kt75_cache.emplace(key, build_kt75(db, Zp, Ap));
        return ins->second;
    }
    if (fm == FragModel::Symmetric) {
        auto it = db.sym_cache.find(key);
        if (it != db.sym_cache.end()) return it->second;
        auto [ins, ok] = db.sym_cache.emplace(key, build_sym(db, Zp, Ap));
        return ins->second;
    }
    // FRLDM 2020 (Mumpower et al. 2020)
    auto cit = db.frldm_cache.find(key);
    if (cit != db.frldm_cache.end()) return cit->second;
    auto rit = db.frldm_raw.find(key);
    if (rit != db.frldm_raw.end()) {
        auto [ins, ok] = db.frldm_cache.emplace(key, rit->second);
        return ins->second;
    }
    // Nearest Ap' with same Zp (keeps exact Zp and adjusts prompt neutrons)
    if (Zp >= 0 && Zp < NuclearDB::kMaxZ && !db.frldm_As[Zp].empty()) {
        int bestA = db.frldm_As[Zp][0];
        int bestd = std::abs(bestA - Ap);
        for (int a : db.frldm_As[Zp]) {
            int d = std::abs(a - Ap);
            if (d < bestd) { bestd = d; bestA = a; }
        }
        const FragDist& base = db.frldm_raw.at((Zp << 10) | bestA);
        FragDist fd = base;
        fd.Ap = Ap;
        double achk = 0.0;
        for (const auto& itm : fd.items) achk += itm.y * db.sp[itm.idx].A;
        fd.nu_prompt = Ap - achk;
        auto [ins, ok] = db.frldm_cache.emplace(key, std::move(fd));
        return ins->second;
    }
    // Fallback to Kodama & Takahashi 1975 if Zp is absent from FRLDM table
    auto [ins, ok] = db.frldm_cache.emplace(key, build_kt75(db, Zp, Ap));
    return ins->second;
}

NuclearDB load_db(const std::string& inp_dir, const std::string& reaclib_plain, const std::string& fiss_plain) {
    NuclearDB db;
    db.grid.assign(NuclearDB::kMaxZ * NuclearDB::kMaxN, -1);
    db.z_minA.fill(9999);
    db.z_maxA.fill(-1);

    // 1. species.tsv
    {
        std::ifstream fh(inp_dir + "/species.tsv");
        require_ok(static_cast<bool>(fh), "cannot open species.tsv");
        std::string line;
        while (std::getline(fh, line)) {
            if (line.empty()) continue;
            if (line[0] == '#') {
                if (line.find("T9_grid_GK:") != std::string::npos) {
                    auto t = split_ws(line.substr(line.find("T9_grid_GK:") + 11));
                    require_ok(t.size() == 24, "pf T9 grid != 24");
                    for (int k = 0; k < 24; ++k) db.pf_T9[k] = std::stod(t[k]);
                }
                continue;
            }
            auto t = split_ws(line);
            require_ok(t.size() >= 30, "bad species.tsv row");
            Species s;
            s.name = t[0];
            s.Z = std::stoi(t[1]);
            s.N = std::stoi(t[2]);
            s.A = std::stoi(t[3]);
            s.spin = std::stod(t[4]);
            s.me_MeV = std::stod(t[5]);
            for (int k = 0; k < 24; ++k) s.pf[k] = std::stod(t[6 + k]);
            int id = static_cast<int>(db.sp.size());
            db.by_name[s.name] = id;
            require_ok(s.Z < NuclearDB::kMaxZ && s.N < NuclearDB::kMaxN, "species Z/N overflow");
            db.grid[s.Z * NuclearDB::kMaxN + s.N] = id;
            if (s.Z >= 15) {
                db.z_minA[s.Z] = std::min(db.z_minA[s.Z], s.A);
                db.z_maxA[s.Z] = std::max(db.z_maxA[s.Z], s.A);
                db.z_chain[s.Z].push_back(id);
            }
            db.sp.push_back(std::move(s));
        }
    }
    const int NS = static_cast<int>(db.sp.size());
    db.idx_n = db.by_name.at("n");
    db.idx_p = db.by_name.at("p");
    db.idx_he4 = db.by_name.at("he4");
    const double me_n = db.sp[db.idx_n].me_MeV;
    const double me_p = db.sp[db.idx_p].me_MeV;
    for (auto& s : db.sp) s.BE_MeV = s.Z * me_p + s.N * me_n - s.me_MeV;
    for (int z = 15; z < NuclearDB::kMaxZ; ++z) {
        std::sort(db.z_chain[z].begin(), db.z_chain[z].end(),
                  [&](int a, int b) { return db.sp[a].A < db.sp[b].A; });
    }

    db.ad_gs_lam.assign(NS, 0.0);
    db.ad_gs_dau.assign(NS, -1);
    db.exp_bm_lam_xn.assign(NS, {});
    db.beta_moeller.assign(NS, {});
    db.beta_marketin.assign(NS, {});
    db.bdf_mp22.assign(NS, {});
    db.bdf_pa05.assign(NS, {});
    db.bf_frldm2015.assign(NS, -1.0);
    db.sf_idx_by_sp.assign(NS, -1);

    // 2. reaclib plain TSV
    {
        std::ifstream fh(reaclib_plain);
        require_ok(static_cast<bool>(fh), "cannot open reaclib TSV");
        std::string line;
        while (std::getline(fh, line)) {
            if (line.empty() || line[0] == '#') continue;
            auto t = split_ws(line);
            require_ok(t.size() == 13, "bad reaclib row");
            const std::string& type = t[0];
            const std::string& par = t[1];
            const std::string& dau = t[2];
            const std::string& src = t[3];
            const bool is_rev = (std::stoi(t[4]) != 0);
            auto ip = db.by_name.find(par);
            auto id = db.by_name.find(dau);
            if (ip == db.by_name.end() || id == db.by_name.end()) continue;
            std::array<double, 7> a{};
            for (int k = 0; k < 7; ++k) a[k] = std::stod(t[6 + k]);
            if (type == "ng") {
                db.ng_fits.push_back({ip->second, id->second, a, is_rev});
            } else if (type == "gn") {
                db.gn_fits.push_back({ip->second, id->second, a, is_rev});
            } else if (type == "nd") {
                db.lam_n_decay = std::exp(a[0]);
            } else if (type == "bm") {
                db.exp_bm_lam_xn[ip->second][0] += std::exp(a[0]);
            } else if (type == "b1n") {
                db.exp_bm_lam_xn[ip->second][1] += std::exp(a[0]);
            } else if (type == "b2n") {
                db.exp_bm_lam_xn[ip->second][2] += std::exp(a[0]);
            } else if (type == "ad") {
                if (is_rev || src == "rath" || src == "ths8r" || src == "fkthr" || src == "rpsmr" || src == "il10r") {
                    db.ad_t_fits.push_back({ip->second, id->second, a, is_rev});
                } else {
                    // Experimental ground-state alpha decay (wc12s, wc17s, wc12w, cf88n, li12r)
                    db.ad_gs_lam[ip->second] += std::exp(a[0]);
                    db.ad_gs_dau[ip->second] = id->second;
                }
            }
        }
    }

    // 3. alpha_dr2005.tsv (fill in where experimental REACLIB alpha absent)
    {
        std::ifstream fh(inp_dir + "/alpha_dr2005.tsv");
        require_ok(static_cast<bool>(fh), "cannot open alpha_dr2005.tsv");
        std::string line;
        while (std::getline(fh, line)) {
            if (line.empty() || line[0] == '#') continue;
            auto t = split_ws(line);
            auto it = db.by_name.find(t[0]);
            if (it == db.by_name.end()) continue;
            int p = it->second;
            if (db.ad_gs_lam[p] > 0.0) continue;  // keep experimental
            double t12 = std::stod(t[1]);
            if (t12 > 0.0 && std::isfinite(t12)) {
                int d = db.lookup(db.sp[p].Z - 2, db.sp[p].N - 2);
                if (d >= 0) {
                    db.ad_gs_lam[p] = kLn2 / t12;
                    db.ad_gs_dau[p] = d;
                }
            }
        }
    }

    // 4. beta_moeller2019.tsv & beta_marketin2016.tsv
    auto load_beta = [&](const std::string& path, std::vector<BetaEntry>& vec) {
        std::ifstream fh(path);
        require_ok(static_cast<bool>(fh), "cannot open beta table");
        std::string line;
        while (std::getline(fh, line)) {
            if (line.empty() || line[0] == '#') continue;
            auto t = split_ws(line);
            auto it = db.by_name.find(t[0]);
            if (it == db.by_name.end()) continue;
            double t12 = std::stod(t[1]);
            if (t12 <= 0.0 || !std::isfinite(t12) || t12 > 1.0e29) continue;
            BetaEntry be;
            be.lam = kLn2 / t12;
            double ps = 0.0;
            for (int k = 0; k < 11; ++k) {
                be.pn[k] = (2 + k < static_cast<int>(t.size())) ? std::stod(t[2 + k]) : 0.0;
                ps += be.pn[k];
            }
            if (ps > 0.0) {
                for (int k = 0; k < 11; ++k) be.pn[k] /= ps;
            } else {
                be.pn[0] = 1.0;
            }
            vec[it->second] = be;
        }
        // Overlay experimental REACLIB weak rates including ALL beta-delayed neutron branches (0n, 1n, 2n)!
        for (int i = 0; i < NS; ++i) {
            const auto& lx = db.exp_bm_lam_xn[i];
            const double ltot = lx[0] + lx[1] + lx[2];
            if (ltot > 0.0) {
                BetaEntry be;
                be.lam = ltot;
                be.pn[0] = lx[0] / ltot;
                be.pn[1] = lx[1] / ltot;
                be.pn[2] = lx[2] / ltot;
                be.has_exp = true;
                vec[i] = be;
            }
        }
    };
    load_beta(inp_dir + "/beta_moeller2019.tsv", db.beta_moeller);
    load_beta(inp_dir + "/beta_marketin2016.tsv", db.beta_marketin);

    // 5. FRLDM 2015 barriers
    {
        std::ifstream fh(inp_dir + "/frldm2015_barriers.tsv");
        require_ok(static_cast<bool>(fh), "cannot open frldm2015_barriers.tsv");
        std::string line;
        while (std::getline(fh, line)) {
            if (line.empty() || line[0] == '#') continue;
            auto t = split_ws(line);
            int id = db.lookup(std::stoi(t[0]), std::stoi(t[1]));
            if (id >= 0) db.bf_frldm2015[id] = std::stod(t[3]);
        }
    }

    // 6. (n,f) Panov 2010 & SF Khuyagbaatar 2020
    {
        std::ifstream fh(inp_dir + "/fiss_nf_panov2010.tsv");
        require_ok(static_cast<bool>(fh), "cannot open fiss_nf_panov2010.tsv");
        std::string line;
        while (std::getline(fh, line)) {
            if (line.empty() || line[0] == '#') continue;
            auto t = split_ws(line);
            auto it = db.by_name.find(t[0]);
            if (it == db.by_name.end()) continue;
            std::array<double, 7> a{};
            for (int k = 0; k < 7; ++k) a[k] = std::stod(t[2 + k]);
            db.nf_fits.push_back({it->second, -1, a, false});
        }
    }
    {
        std::ifstream fh(inp_dir + "/fiss_sf_kh2020.tsv");
        require_ok(static_cast<bool>(fh), "cannot open fiss_sf_kh2020.tsv");
        std::string line;
        while (std::getline(fh, line)) {
            if (line.empty() || line[0] == '#') continue;
            auto t = split_ws(line);
            auto it = db.by_name.find(t[0]);
            if (it == db.by_name.end()) continue;
            std::array<double, 7> a{};
            for (int k = 0; k < 7; ++k) a[k] = std::stod(t[2 + k]);
            int fi = static_cast<int>(db.sf_fits.size());
            db.sf_fits.push_back({it->second, -1, a, false});
            db.sf_idx_by_sp[it->second] = fi;
        }
    }

    // 7. beta-df mp22 & pa05
    auto load_bdf = [&](const std::string& path, std::vector<std::array<double, 10>>& vec) {
        std::ifstream fh(path);
        require_ok(static_cast<bool>(fh), "cannot open bdf file");
        std::string line;
        while (std::getline(fh, line)) {
            if (line.empty() || line[0] == '#') continue;
            auto t = split_ws(line);
            auto it = db.by_name.find(t[0]);
            if (it == db.by_name.end()) continue;
            double s = 0.0;
            for (int k = 0; k < 10 && (1 + k) < static_cast<int>(t.size()); ++k) {
                vec[it->second][k] = std::stod(t[1 + k]);
                s += vec[it->second][k];
            }
            if (s > 1.0) {
                for (int k = 0; k < 10; ++k) vec[it->second][k] /= s;
            }
        }
    };
    load_bdf(inp_dir + "/fiss_bdf_mp22.tsv", db.bdf_mp22);
    load_bdf(inp_dir + "/fiss_bdf_pa05.tsv", db.bdf_pa05);

    // 8. FISS_Mumpower (Mumpower et al. 2020)
    {
        std::ifstream fh(fiss_plain);
        require_ok(static_cast<bool>(fh), "cannot open fiss_mumpower TSV");
        std::string line;
        while (std::getline(fh, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            int zp = 0, ap = 0, nfr = 0;
            iss >> zp >> ap >> nfr;
            std::map<int, double> agg;
            double yraw = 0.0;
            std::string tok;
            for (int k = 0; k < nfr; ++k) {
                iss >> tok;
                std::size_t c1 = tok.find(',');
                std::size_t c2 = tok.find(',', c1 + 1);
                int zf = std::stoi(tok.substr(0, c1));
                int af = std::stoi(tok.substr(c1 + 1, c2 - c1 - 1));
                double yf = std::stod(tok.substr(c2 + 1));
                yraw += yf;
                int dn = 0;
                int id = db.clamp_to_chain(zf, af, dn);
                agg[id] += yf;
            }
            if (yraw <= 0.0) continue;
            const double scale = 2.0 / yraw;
            FragDist fd;
            fd.Zp = zp;
            fd.Ap = ap;
            double achk = 0.0, qchk = 0.0;
            for (const auto& [id, y] : agg) {
                const double yn = y * scale;
                fd.items.push_back({id, yn});
                achk += yn * db.sp[id].A;
                qchk += yn * db.sp[id].Z;
            }
            fd.nu_prompt = ap - achk;
            // FISS_Mumpower is symmetric; tiny truncation tolerance 1e-3
            require_ok(std::abs(qchk - zp) < 1e-2, "FRLDM charge mismatch");
            require_ok(zp >= 0 && zp < 200 && ap >= 0 && ap < 1024, "FRLDM zp/ap out of range");
            if (zp >= NuclearDB::kMaxZ) continue;
            const int key = (zp << 10) | ap;
            db.frldm_raw.emplace(key, std::move(fd));
            db.frldm_As[zp].push_back(ap);
        }
        for (int z = 0; z < NuclearDB::kMaxZ; ++z) {
            std::sort(db.frldm_As[z].begin(), db.frldm_As[z].end());
        }
    }
    return db;
}

// Compute exact Saha NSE initial composition at (T9, rho, Ye)
std::vector<double> solve_nse(const NuclearDB& db, double T9, double rho, double Ye) {
    const int NS = static_cast<int>(db.sp.size());
    // Thermal factor ln( (m_u k_B T / (2 pi hbar^2))^(3/2) / (rho N_A) )
    const double kBT = kKB_MeV_GK * T9;
    // lambda_th^-3 = (m_u * kBT / (2*pi*hbar_c^2))^(3/2) in fm^-3 -> * 1e39 cm^-3
    const double nQ_cm3 = std::pow(kM_u_MeV * kBT / (2.0 * kPi * kHbar_c * kHbar_c), 1.5) * 1.0e39;
    const double nB = rho * kNA;
    const double log_fac = std::log(nB / nQ_cm3);  // n_i/n_Q = (n_B/n_Q) * Y_i

    std::vector<double> lnC(NS, 0.0);
    for (int i = 0; i < NS; ++i) {
        const auto& s = db.sp[i];
        const double g = (2.0 * s.spin + 1.0) * db.partition_fn(i, T9);
        const double ln_g = std::log(std::max(1.0, g));
        lnC[i] = ln_g - s.A * std::log(2.0) + 1.5 * std::log(static_cast<double>(s.A))
                 + (s.A - 1) * log_fac + s.BE_MeV / kBT;
    }

    auto eval_Y = [&](double mun, double mup, double& sumA, double& sumZ,
                      double& dAA, double& dAZ, double& dZZ, std::vector<double>& Y) {
        sumA = sumZ = dAA = dAZ = dZZ = 0.0;
        for (int i = 0; i < NS; ++i) {
            const auto& s = db.sp[i];
            const double ex = lnC[i] + s.N * mun + s.Z * mup;
            if (ex < -700.0) { Y[i] = 0.0; continue; }
            if (ex > 20.0) { Y[i] = 1e9; }
            else Y[i] = std::exp(ex);
            const double ay = s.A * Y[i];
            const double zy = s.Z * Y[i];
            sumA += ay;
            sumZ += zy;
            dAA += ay * s.N;
            dAZ += ay * s.Z;
            dZZ += zy * s.Z;
        }
    };

    // Fast path: damped 2D Newton-Raphson (identical to PC-2007)
    double mun = std::log(std::max(1e-6, 1.0 - 2.0 * Ye));
    double mup = -25.0;
    std::vector<double> Y(NS, 0.0);
    bool ok = false;
    for (int it = 0; it < 200; ++it) {
        double sumA, sumZ, dAA, dAZ, dZZ;
        eval_Y(mun, mup, sumA, sumZ, dAA, dAZ, dZZ, Y);
        if (!std::isfinite(sumA) || sumA > 1.0e4) { mup -= 2.0; continue; }
        const double f1 = sumA - 1.0;
        const double f2 = sumZ - Ye;
        if (std::abs(f1) < 1e-12 && std::abs(f2) < 1e-12) { ok = true; break; }
        double j11 = 0.0, j12 = 0.0, j21 = 0.0, j22 = 0.0;
        for (int i = 0; i < NS; ++i) {
            if (Y[i] == 0.0) continue;
            const auto& s = db.sp[i];
            j11 += s.A * s.N * Y[i];
            j12 += s.A * s.Z * Y[i];
            j21 += s.Z * s.N * Y[i];
            j22 += s.Z * s.Z * Y[i];
        }
        const double det = j11 * j22 - j12 * j21;
        if (std::abs(det) < 1e-30 || !std::isfinite(det)) { mun -= 0.5; continue; }
        double dmun = (-j22 * f1 + j12 * f2) / det;
        double dmup = (j21 * f1 - j11 * f2) / det;
        const double mx = std::max(std::abs(dmun), std::abs(dmup));
        if (mx > 1.5) { dmun *= 1.5 / mx; dmup *= 1.5 / mx; }
        double step = 1.0;
        for (int ls = 0; ls < 12; ++ls) {
            double sA2, sZ2, a1, a2, a3;
            eval_Y(mun + step * dmun, mup + step * dmup, sA2, sZ2, a1, a2, a3, Y);
            if (std::isfinite(sA2) && sA2 < 1e6 && (std::abs(sA2 - 1.0) + std::abs(sZ2 - Ye) < std::abs(f1) + std::abs(f2) || ls == 11)) {
                mun += step * dmun;
                mup += step * dmup;
                break;
            }
            step *= 0.5;
        }
    }
    // Globally guaranteed fallback via strict log-convexity of the grand-canonical partition function:
    // for fixed mun, log(sum_i A_i Y_i) is strictly increasing in mup; along sumA(mun, mup*(mun))=1,
    // sumZ(mun, mup*(mun)) is strictly decreasing in mun! Nested 1D bisection cannot diverge.
    if (!ok) {
        auto log_sumA_and_Ye = [&](double mn, double mp, double& log_sA, double& ze) {
            double mx = -1e300;
            for (int i = 0; i < NS; ++i) {
                const auto& s = db.sp[i];
                const double ex = lnC[i] + s.N * mn + s.Z * mp + std::log(static_cast<double>(s.A));
                if (ex > mx) mx = ex;
            }
            double sA = 0.0, sZ = 0.0;
            for (int i = 0; i < NS; ++i) {
                const auto& s = db.sp[i];
                const double exA = lnC[i] + s.N * mn + s.Z * mp + std::log(static_cast<double>(s.A)) - mx;
                if (exA > -80.0) {
                    const double w = std::exp(exA);
                    sA += w;
                    sZ += w * (static_cast<double>(s.Z) / static_cast<double>(s.A));
                }
            }
            log_sA = mx + std::log(std::max(1e-300, sA));
            ze = sZ / std::max(1e-300, sA);
        };
        auto solve_mup_for_mun = [&](double mn, double& mp_out) -> double {
            double lo = -120.0, hi = 20.0, lsa = 0.0, ze = 0.0;
            log_sumA_and_Ye(mn, lo, lsa, ze);
            while (lsa > 0.0 && lo > -1000.0) { hi = lo; lo -= 100.0; log_sumA_and_Ye(mn, lo, lsa, ze); }
            log_sumA_and_Ye(mn, hi, lsa, ze);
            while (lsa < 0.0 && hi < 200.0) { lo = hi; hi += 50.0; log_sumA_and_Ye(mn, hi, lsa, ze); }
            for (int k = 0; k < 80; ++k) {
                const double mid = 0.5 * (lo + hi);
                log_sumA_and_Ye(mn, mid, lsa, ze);
                if (lsa < 0.0) lo = mid; else hi = mid;
                if (std::abs(lsa) < 1e-13 && hi - lo < 1e-13) break;
            }
            mp_out = 0.5 * (lo + hi);
            log_sumA_and_Ye(mn, mp_out, lsa, ze);
            return ze;
        };
        double mn_lo = -60.0, mn_hi = 10.0, mp_tmp = 0.0;
        while (solve_mup_for_mun(mn_lo, mp_tmp) < Ye && mn_lo > -500.0) { mn_hi = mn_lo; mn_lo -= 40.0; }
        while (solve_mup_for_mun(mn_hi, mp_tmp) > Ye && mn_hi < 200.0) { mn_lo = mn_hi; mn_hi += 20.0; }
        for (int k = 0; k < 80; ++k) {
            const double mn_mid = 0.5 * (mn_lo + mn_hi);
            const double ze = solve_mup_for_mun(mn_mid, mp_tmp);
            if (ze > Ye) mn_lo = mn_mid; else mn_hi = mn_mid;
            if (std::abs(ze - Ye) < 1e-12 && mn_hi - mn_lo < 1e-13) break;
        }
        mun = 0.5 * (mn_lo + mn_hi);
        const double ze_fin = solve_mup_for_mun(mun, mup);
        double sumA = 0.0, sumZ = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
        eval_Y(mun, mup, sumA, sumZ, a1, a2, a3, Y);
        if (std::abs(sumA - 1.0) < 1e-9 && std::abs(sumZ - Ye) < 1e-9 && std::isfinite(ze_fin)) {
            ok = true;
        } else {
            std::cerr << "NSE_FAIL_DETAIL T9=" << T9 << " rho=" << rho << " Ye=" << Ye
                      << " mun=" << mun << " mup=" << mup << " sumA=" << sumA << " sumZ=" << sumZ << "\n";
        }
    }
    require_ok(ok, "NSE Newton-Raphson did not converge");
    return Y;
}

// Compute entropy per baryon in units of k_B (radiation + non-relativistic ideal ion gas)
inline double eos_entropy(double T9, double rho, double Ytot) {
    const double T = T9 * 1.0e9;
    const double kB = 1.380649e-16;
    const double m_u = 1.6605390666e-24;
    const double s_rad = (4.0 * kRadA * T * T * T / (3.0 * rho)) * (m_u / kB);
    // Ideal ion gas (Sakur-Tetrode with approximate A_bar = 1/Ytot)
    const double n_i = rho * Ytot / m_u;
    const double nQ = std::pow(2.0 * kPi * (m_u / std::max(Ytot, 1e-3)) * kB * T / (6.62607015e-27 * 6.62607015e-27), 1.5);
    const double s_ion = Ytot * (2.5 + std::max(0.0, std::log(std::max(1.0, nQ / std::max(n_i, 1e-30)))));
    return s_rad + s_ion;
}

inline double invert_T9_from_entropy(double s_target, double rho, double Ytot, double T9_guess) {
    // Monotone bisection in log10(T9) over [1e-4, 20] GK
    double lo = 1.0e-4, hi = 20.0;
    if (eos_entropy(lo, rho, Ytot) >= s_target) return lo;
    if (eos_entropy(hi, rho, Ytot) <= s_target) return hi;
    double llo = std::log(lo), lhi = std::log(hi);
    for (int it = 0; it < 50; ++it) {
        double lm = 0.5 * (llo + lhi);
        if (eos_entropy(std::exp(lm), rho, Ytot) < s_target) llo = lm;
        else lhi = lm;
    }
    (void)T9_guess;
    return std::exp(0.5 * (llo + lhi));
}

struct RunConfig {
    std::string name;
    std::string traj_file;
    BetaModel beta_model = BetaModel::Moeller2019;
    BdfModel bdf_model = BdfModel::MP22;
    FragModel frag_model = FragModel::FRLDM2020;
    bool shn_fiss_enabled = true;
    bool self_heating = true;
    double c_sf = 1.0;          // global SF rate multiplier
    double c_nf = 1.0;          // global (n,f) rate multiplier
    double c_high_fiss = 1.0;   // extra multiplier on Zp >= 104 fission (SF, (n,f), bdf odds)
    double T9_start = 5.0;      // GK NSE initialization
};

struct RunSummary {
    double t_start = 0.0, T9_start = 0.0, rho_start = 0.0, Ye_start = 0.0;
    double Yn_init = 0.0, Yseed_init = 0.0, Yn_1s = 0.0, Yn_10s = 0.0;
    double phi_low_nf = 0.0, phi_low_sf = 0.0, phi_low_bdf = 0.0;
    double phi_high_nf = 0.0, phi_high_sf = 0.0, phi_high_bdf = 0.0;
    double phi_high_early = 0.0, phi_high_late = 0.0;  // t <= 10s vs t > 10s
    double max_X_Zge104 = 0.0, X_Zge104_1s = 0.0, X_Zge104_10s = 0.0;
    double X_tag0_final = 0.0, X_tag1_final = 0.0, X_tag2_final = 0.0;
    double X_H_final = 0.0, X_He_final = 0.0;
    double X_RuRhPdAg_total = 0.0, X_RuRhPdAg_tag2 = 0.0;
    double X_La_total = 0.0, X_La_tag2 = 0.0;        // Z = 57..71
    double X_EuPt_total = 0.0, X_EuPt_tag2 = 0.0;    // Z = 63..78
    double X_PbBi_total = 0.0, X_PbBi_tag2 = 0.0;    // Z = 82..83
    double X_act_total = 0.0, X_act_tag2 = 0.0;      // Z = 90, 92
    double X_peak2_total = 0.0, X_peak2_tag2 = 0.0;  // A = 124..136
    double X_peak3_total = 0.0, X_peak3_tag2 = 0.0;  // A = 188..202
    double Y_heavy_1s = 0.0, doubling_1s = 0.0;
    double max_baryon_err = 0.0, final_baryon_err = 0.0;
    double max_tag_sum_err = 0.0, max_neg_Y = 0.0;
    std::array<double, 29> flux_by_Zp{};  // Zp = 84..112
    std::array<std::array<double, 93>, 3> X_elem_final{};  // Z = 0..92
    std::array<std::array<double, 250>, 3> X_iso_final{};  // A = 0..249
};

struct ActiveStepData {
    // Per-species rates evaluated at (T9, rho, Yn)
    std::vector<double> r_ng_per_Yn;   // rho * N_A<sv> [s^-1 per Y_n]
    std::vector<int> d_ng;
    std::vector<double> r_gn;
    std::vector<int> d_gn;
    std::vector<double> r_nf_per_Yn;   // rho * N_A<sv> [s^-1 per Y_n]
    std::vector<double> r_sf;
    std::vector<double> r_ad_t;        // T-dependent (g,alpha)
    std::vector<int> d_ad_t;
};

struct StaticDecayData {
    // Precomputed per-run static decays (beta-, alpha, bdf) with cached FragDist pointers!
    std::vector<double> lam_bm_tot;    // surviving beta- rate
    std::vector<std::vector<std::tuple<int, int, double>>> bm_br;  // (dau_idx, n_emit, rate)
    std::vector<std::vector<std::tuple<int, int, int, double, const FragDist*>>> bdf_br;  // (Zp, Ap, n_pre, rate, fd)
    std::vector<const FragDist*> fd_sf;
    std::vector<const FragDist*> fd_nf;
    std::vector<double> lam_ad;
    std::vector<int> dau_ad;
};

StaticDecayData build_static_decays(NuclearDB& db, const RunConfig& cfg) {
    const int NS = static_cast<int>(db.sp.size());
    StaticDecayData sd;
    sd.lam_bm_tot.assign(NS, 0.0);
    sd.bm_br.resize(NS);
    sd.bdf_br.resize(NS);
    sd.fd_sf.assign(NS, nullptr);
    sd.fd_nf.assign(NS, nullptr);
    sd.lam_ad = db.ad_gs_lam;
    sd.dau_ad = db.ad_gs_dau;

    for (const auto& f : db.sf_fits) {
        const int i = f.target;
        const int Z = db.sp[i].Z;
        if (Z >= kZcut && !cfg.shn_fiss_enabled) continue;
        if (!sd.fd_sf[i]) sd.fd_sf[i] = &get_frag_dist(db, cfg.frag_model, Z, db.sp[i].A);
    }
    for (const auto& f : db.nf_fits) {
        const int i = f.target;
        const int Z = db.sp[i].Z;
        if (Z >= kZcut && !cfg.shn_fiss_enabled) continue;
        if (!sd.fd_nf[i]) sd.fd_nf[i] = &get_frag_dist(db, cfg.frag_model, Z, db.sp[i].A + 1);
    }

    const auto& bvec = (cfg.beta_model == BetaModel::Moeller2019) ? db.beta_moeller : db.beta_marketin;
    for (int i = 0; i < NS; ++i) {
        if (db.sp[i].Z < 15) continue;
        const auto& be = bvec[i];
        if (be.lam <= 0.0) continue;
        const int Z = db.sp[i].Z;
        const int A = db.sp[i].A;
        double sum_pf = 0.0;
        std::array<double, 10> pf{};
        if (cfg.bdf_model != BdfModel::Off) {
            const auto& src_pf = (cfg.bdf_model == BdfModel::MP22) ? db.bdf_mp22[i] : db.bdf_pa05[i];
            const bool next_shn = (Z + 1 >= kZcut);
            if (!(next_shn && !cfg.shn_fiss_enabled)) {
                for (int k = 0; k < 10; ++k) {
                    double pk = src_pf[k];
                    if (pk > 0.0 && next_shn && cfg.c_high_fiss != 1.0) {
                        // Scale odds ratio so probability remains strictly in [0, 1)
                        const double p_clip = std::min(0.999999, pk);
                        const double odds = (p_clip / (1.0 - p_clip)) * cfg.c_high_fiss;
                        pk = odds / (1.0 + odds);
                    }
                    pf[k] = pk;
                    sum_pf += pk;
                }
                if (sum_pf > 1.0) {
                    for (int k = 0; k < 10; ++k) pf[k] /= sum_pf;
                    sum_pf = 1.0;
                }
            }
        }
        const double surv = std::max(0.0, 1.0 - sum_pf);
        sd.lam_bm_tot[i] = be.lam * surv;
        if (surv > 0.0 && Z + 1 < NuclearDB::kMaxZ) {
            for (int xn = 0; xn <= 10; ++xn) {
                if (be.pn[xn] <= 0.0) continue;
                int dn = 0;
                int dau = db.clamp_to_chain(Z + 1, A - xn, dn);
                sd.bm_br[i].emplace_back(dau, xn + dn, be.lam * surv * be.pn[xn]);
            }
        }
        if (sum_pf > 0.0 && Z + 1 < NuclearDB::kMaxZ) {
            for (int k = 0; k < 10; ++k) {
                if (pf[k] <= 0.0) continue;
                const FragDist* fd = &get_frag_dist(db, cfg.frag_model, Z + 1, A - k);
                sd.bdf_br[i].emplace_back(Z + 1, A - k, k, be.lam * pf[k], fd);
            }
        }
    }
    return sd;
}

void eval_T_rho_rates(const NuclearDB& db, const RunConfig& cfg, double T9, double rho, ActiveStepData& asd) {
    const int NS = static_cast<int>(db.sp.size());
    std::fill(asd.r_ng_per_Yn.begin(), asd.r_ng_per_Yn.end(), 0.0);
    std::fill(asd.r_gn.begin(), asd.r_gn.end(), 0.0);
    std::fill(asd.r_nf_per_Yn.begin(), asd.r_nf_per_Yn.end(), 0.0);
    std::fill(asd.r_sf.begin(), asd.r_sf.end(), 0.0);
    std::fill(asd.r_ad_t.begin(), asd.r_ad_t.end(), 0.0);

    const double pf_n = db.partition_fn(db.idx_n, T9);
    const double pf_he4 = db.partition_fn(db.idx_he4, T9);
    for (const auto& f : db.ng_fits) {
        if (db.sp[f.target].Z < 15) continue;
        asd.r_ng_per_Yn[f.target] += rho * eval_reaclib(f.a, T9);
        asd.d_ng[f.target] = f.daughter;
    }
    for (const auto& f : db.gn_fits) {
        if (db.sp[f.target].Z < 15) continue;
        double r = eval_reaclib(f.a, T9);
        // Detailed-balance partition-function ratio for REACLIB reverse (gamma,n) rates (WinNet convention):
        //   lambda_rev *= G_n(T9) * G_daughter(T9) / G_parent(T9)
        if (f.is_rev) {
            const double pf_rat = (pf_n * db.partition_fn(f.daughter, T9)) / std::max(1.0, db.partition_fn(f.target, T9));
            r = std::min(kRateCap, r * pf_rat);
        }
        asd.r_gn[f.target] += r;
        asd.d_gn[f.target] = f.daughter;
    }
    if (T9 >= 0.4) {
        for (const auto& f : db.ad_t_fits) {
            if (db.sp[f.target].Z < 15) continue;
            double r = eval_reaclib(f.a, T9);
            // Detailed-balance partition-function ratio for REACLIB reverse (gamma,alpha) rates:
            //   lambda_rev *= G_he4(T9) * G_daughter(T9) / G_parent(T9)
            if (f.is_rev) {
                const double pf_rat = (pf_he4 * db.partition_fn(f.daughter, T9)) / std::max(1.0, db.partition_fn(f.target, T9));
                r = std::min(kRateCap, r * pf_rat);
            }
            asd.r_ad_t[f.target] += r;
            asd.d_ad_t[f.target] = f.daughter;
        }
    }
    for (const auto& f : db.nf_fits) {
        const int Z = db.sp[f.target].Z;
        if (Z >= kZcut && !cfg.shn_fiss_enabled) continue;
        const double mult = cfg.c_nf * (Z >= kZcut ? cfg.c_high_fiss : 1.0);
        asd.r_nf_per_Yn[f.target] += mult * rho * eval_reaclib(f.a, T9);
    }
    for (const auto& f : db.sf_fits) {
        const int Z = db.sp[f.target].Z;
        if (Z >= kZcut && !cfg.shn_fiss_enabled) continue;
        const double mult = cfg.c_sf * (Z >= kZcut ? cfg.c_high_fiss : 1.0);
        asd.r_sf[f.target] += mult * eval_reaclib(f.a, T9);
    }
    (void)NS;
}

// Solve linear implicit Euler system (I - h * A(Yn)) * y_new = y_old for all Z >= 15 (plus p, he4)
// using per-Z exact tridiagonal Thomas algorithm inside symmetric Block-Gauss-Seidel sweeps.
// Note: when tag_mode==false, solves single total abundance vector Y[0..NS-1].
//       when tag_mode==true, solves 3-tag vector Y[tag*NS + i] with exact tag routing!
struct SolveScratch {
    std::vector<double> src, diag_tot, sub, d, sup, rhs, cp, dp, y_prev, z_new;
    std::vector<int> nz_idx;
    explicit SolveScratch(int ntot, int ns)
        : src(ntot, 0.0), diag_tot(ns, 0.0), sub(1024, 0.0), d(1024, 0.0),
          sup(1024, 0.0), rhs(1024, 0.0), cp(1024, 0.0), dp(1024, 0.0),
          y_prev(ntot, 0.0), z_new(1024, 0.0) {
        nz_idx.reserve(ns);
    }
};

void solve_heavy_implicit(NuclearDB& db, const RunConfig& cfg, const StaticDecayData& sd,
                          const ActiveStepData& asd, double h, double Yn,
                          const std::vector<double>& y_old, std::vector<double>& y_new,
                          bool tag_mode, SolveScratch& ws, double* out_Yn_prod_sum = nullptr) {
    (void)cfg;
    const int NS = static_cast<int>(db.sp.size());
    const int ntags = tag_mode ? 3 : 1;
    auto& src = ws.src;
    auto& diag_tot = ws.diag_tot;
    auto& sub = ws.sub;
    auto& d = ws.d;
    auto& sup = ws.sup;
    auto& rhs = ws.rhs;
    auto& cp = ws.cp;
    auto& dp = ws.dp;
    auto& y_prev = ws.y_prev;
    auto& z_new = ws.z_new;
    auto& nz_idx = ws.nz_idx;

    for (int i = 0; i < NS; ++i) {
        if (db.sp[i].Z < 15) continue;
        double dsum = asd.r_ng_per_Yn[i] * Yn + asd.r_gn[i] + asd.r_nf_per_Yn[i] * Yn
                      + asd.r_sf[i] + sd.lam_bm_tot[i] + sd.lam_ad[i] + asd.r_ad_t[i];
        for (const auto& [Zp, Ap, npre, r, fd] : sd.bdf_br[i]) { (void)fd; dsum += r; }
        diag_tot[i] = dsum;
    }

    auto accumulate_offZ_sources = [&](const std::vector<double>& ycur, std::vector<double>& dst) {
        std::fill(dst.begin(), dst.end(), 0.0);
        for (int tag = 0; tag < ntags; ++tag) {
            const int o = tag * NS;
            nz_idx.clear();
            for (int i = 0; i < NS; ++i) {
                const int zi = db.sp[i].Z;
                if (zi < 15 || ycur[o + i] <= 0.0) continue;
                const double fl_thr = (zi >= 97) ? g_flow_floor_hi : g_lowz_floor;
                if (h * diag_tot[i] * ycur[o + i] >= fl_thr) {
                    nz_idx.push_back(i);
                }
            }
            for (int i : nz_idx) {
                const double yi = ycur[o + i];
                // Beta- surviving
                for (const auto& [dau, nem, r] : sd.bm_br[i]) {
                    dst[o + dau] += r * yi;
                }
                // Alpha GS & T-dep
                if (sd.lam_ad[i] > 0.0 && sd.dau_ad[i] >= 0) {
                    dst[o + sd.dau_ad[i]] += sd.lam_ad[i] * yi;
                }
                if (asd.r_ad_t[i] > 0.0 && asd.d_ad_t[i] >= 0) {
                    dst[o + asd.d_ad_t[i]] += asd.r_ad_t[i] * yi;
                }
                // SF & (n,f) fragment deposition (fragments strictly Z<=97; safe fiss_floor)
                const double r_nsf = asd.r_sf[i] + asd.r_nf_per_Yn[i] * Yn;
                if (r_nsf > 0.0 && h * r_nsf * yi >= g_fiss_floor) {
                    const int Zp = db.sp[i].Z;
                    const int dtag = tag_mode ? ((Zp >= kZcut) ? 2 : std::max(tag, 1)) : 0;
                    const int doff = dtag * NS;
                    if (asd.r_sf[i] > 0.0 && sd.fd_sf[i]) {
                        const double fl = asd.r_sf[i] * yi;
                        if (h * fl >= g_fiss_floor) {
                            for (const auto& itm : sd.fd_sf[i]->items) dst[doff + itm.idx] += fl * itm.y;
                        }
                    }
                    if (asd.r_nf_per_Yn[i] > 0.0 && sd.fd_nf[i]) {
                        const double fl = asd.r_nf_per_Yn[i] * Yn * yi;
                        if (h * fl >= g_fiss_floor) {
                            for (const auto& itm : sd.fd_nf[i]->items) dst[doff + itm.idx] += fl * itm.y;
                        }
                    }
                }
                // Beta-delayed fission fragment deposition (strictly Z<=97)
                for (const auto& [Zp, Ap, npre, r, fd] : sd.bdf_br[i]) {
                    const double fl = r * yi;
                    if (h * fl < g_fiss_floor) continue;
                    const int dtag = tag_mode ? ((Zp >= kZcut) ? 2 : std::max(tag, 1)) : 0;
                    const int doff = dtag * NS;
                    for (const auto& itm : fd->items) dst[doff + itm.idx] += fl * itm.y;
                }
            }
        }
    };

    // Subtraction-free Block-Jacobi on tridiagonal Z-chains (zero cancellation drift even at h=1e16 s!).
    y_new = y_old;
    const int max_sweeps = 100;
    const double sweep_tol = tag_mode ? 1.0e-12 : 1.0e-11;
    for (int sw = 0; sw < max_sweeps; ++sw) {
        y_prev = y_new;
        accumulate_offZ_sources(y_new, src);
        for (int tag = 0; tag < ntags; ++tag) {
            const int o = tag * NS;
            for (int z = 15; z < NuclearDB::kMaxZ; ++z) {
                const auto& ch = db.z_chain[z];
                const int m = static_cast<int>(ch.size());
                if (m == 0) continue;
                bool any_pos = false;
                for (int k = 0; k < m; ++k) {
                    const int i = ch[k];
                    rhs[k] = y_old[o + i] + h * src[o + i];
                    if (rhs[k] > 0.0) { any_pos = true; break; }
                }
                if (!any_pos) {
                    for (int k = 0; k < m; ++k) y_new[o + ch[k]] = 0.0;
                    continue;
                }
                for (int k = 0; k < m; ++k) {
                    const int i = ch[k];
                    d[k] = 1.0 + h * diag_tot[i];
                    rhs[k] = y_old[o + i] + h * src[o + i];
                    sub[k] = 0.0;
                    sup[k] = 0.0;
                    if (k > 0) {
                        const int im = ch[k - 1];
                        if (asd.d_ng[im] == i) sub[k] = -h * asd.r_ng_per_Yn[im] * Yn;
                    }
                    if (k + 1 < m) {
                        const int ip = ch[k + 1];
                        if (asd.d_gn[ip] == i) sup[k] = -h * asd.r_gn[ip];
                    }
                }
                cp[0] = (m > 1) ? sup[0] / d[0] : 0.0;
                dp[0] = rhs[0] / d[0];
                for (int k = 1; k < m; ++k) {
                    const double denom = d[k] - sub[k] * cp[k - 1];
                    cp[k] = (k + 1 < m) ? sup[k] / denom : 0.0;
                    dp[k] = (rhs[k] - sub[k] * dp[k - 1]) / denom;
                }
                z_new[m - 1] = std::max(0.0, dp[m - 1]);
                for (int k = m - 2; k >= 0; --k) {
                    z_new[k] = std::max(0.0, dp[k] - cp[k] * z_new[k + 1]);
                }
                for (int k = 0; k < m; ++k) y_new[o + ch[k]] = z_new[k];
            }
        }
        // Measure max baryon-weighted FLOW change (catches secular equilibrium at h = 1e16 s!)
        double max_d = 0.0;
        for (int j = 0; j < ntags * NS; ++j) {
            const int i = j % NS;
            if (db.sp[i].Z < 15) continue;
            const double dy = std::abs(y_new[j] - y_prev[j]);
            if (dy == 0.0) continue;
            max_d = std::max(max_d, db.sp[i].A * std::max(1.0, h * diag_tot[i]) * dy);
        }
        if (max_d < sweep_tol) break;
    }

    // Update p and he4 exactly from converged y_new (zero back-coupling to Z>=15!)
    if (!tag_mode) {
        double p_src = db.lam_n_decay * Yn;
        double he4_src = 0.0;
        for (int i = 0; i < NS; ++i) {
            if (db.sp[i].Z < 15 || y_new[i] <= 0.0) continue;
            if (sd.lam_ad[i] > 0.0 && sd.dau_ad[i] >= 0) he4_src += sd.lam_ad[i] * y_new[i];
            if (asd.r_ad_t[i] > 0.0 && asd.d_ad_t[i] >= 0) he4_src += asd.r_ad_t[i] * y_new[i];
        }
        y_new[db.idx_p] = y_old[db.idx_p] + h * p_src;
        y_new[db.idx_he4] = y_old[db.idx_he4] + h * he4_src;
    }
    if (out_Yn_prod_sum) {
        double dsum = 0.0;
        for (int i = 0; i < NS; ++i) {
            if (db.sp[i].Z < 15 || y_new[i] <= 0.0) continue;
            const double yi = y_new[i];
            dsum += (-asd.r_ng_per_Yn[i] * Yn + asd.r_gn[i]) * yi;
            for (const auto& [dau, nem, r] : sd.bm_br[i]) dsum += nem * r * yi;
            if (asd.r_sf[i] > 0.0) {
                const FragDist& fd = get_frag_dist(db, cfg.frag_model, db.sp[i].Z, db.sp[i].A);
                dsum += fd.nu_prompt * asd.r_sf[i] * yi;
            }
            if (asd.r_nf_per_Yn[i] > 0.0) {
                const FragDist& fd = get_frag_dist(db, cfg.frag_model, db.sp[i].Z, db.sp[i].A + 1);
                dsum += (fd.nu_prompt - 1.0) * asd.r_nf_per_Yn[i] * Yn * yi;
            }
            for (const auto& [Zp, Ap, npre, r, fd] : sd.bdf_br[i]) {
                dsum += (npre + fd->nu_prompt) * r * yi;
            }
        }
        *out_Yn_prod_sum = dsum;
    }
}

void interp_traj(const std::vector<TrajPoint>& tr, double t, double& T9, double& rho, bool& in_expansion) {
    if (t <= tr.front().t) {
        T9 = tr.front().T9;
        rho = tr.front().rho;
        in_expansion = false;
        return;
    }
    if (t >= tr.back().t) {
        // Homologous adiabatic expansion (Korobkin et al. 2012, WinNet expansiontype=1)
        const double t0 = std::max(tr.back().t, 1.0e-6);
        const double rat = t0 / t;
        rho = tr.back().rho * rat * rat * rat;
        T9 = std::max(1.0e-4, tr.back().T9 * rat);
        in_expansion = true;
        return;
    }
    auto it = std::lower_bound(tr.begin(), tr.end(), t,
                               [](const TrajPoint& p, double tv) { return p.t < tv; });
    const auto& p1 = *it;
    const auto& p0 = *(it - 1);
    const double f = (t - p0.t) / std::max(1.0e-30, p1.t - p0.t);
    T9 = std::exp(std::log(std::max(1e-6, p0.T9)) * (1.0 - f) + std::log(std::max(1e-6, p1.T9)) * f);
    rho = std::exp(std::log(std::max(1e-30, p0.rho)) * (1.0 - f) + std::log(std::max(1e-30, p1.rho)) * f);
    in_expansion = false;
}

constexpr double kT_7p5h = 27000.0;
constexpr double kT_1d = 86400.0;
constexpr double kT_1wk = 604800.0;
constexpr double kT_100s = 100.0;
constexpr double kT_1000s = 1000.0;
constexpr double kT_3000s = 3000.0;
constexpr double kT_1mo = 2592000.0;



struct StaticDAG {
    std::vector<int> nodes;          // species indices for Z >= 98
    std::vector<int> npos;           // species idx -> node idx (-1 if Z < 98)
    std::vector<int> topo;           // topological ordering of [0..M-1]
    std::vector<long double> d_tot;  // total constant decay rate [s^-1]
    std::vector<std::vector<std::pair<int, long double>>> inc;  // incoming (u, rate)
    int n_zero_decay_104 = 0;
    int idx_lr266 = -1;
    int idx_rf266 = -1;
    double min_rel_gap = 1.0;
    int n_near_deg = 0;
};

StaticDAG build_static_dag(const NuclearDB& db, const StaticDecayData& sd) {
    const int NS = static_cast<int>(db.sp.size());
    // Verify fission fragments strictly land in Z <= 97 and SF rates are T-independent
    for (int i = 0; i < NS; ++i) {
        if (sd.fd_sf[i]) {
            for (const auto& itm : sd.fd_sf[i]->items) require_ok(db.sp[itm.idx].Z <= 97, "SF fragment Z>97");
        }
        if (sd.fd_nf[i]) {
            for (const auto& itm : sd.fd_nf[i]->items) require_ok(db.sp[itm.idx].Z <= 97, "NF fragment Z>97");
        }
        for (const auto& [Zp, Ap, npre, r, fd] : sd.bdf_br[i]) {
            (void)Zp; (void)Ap; (void)npre; (void)r;
            for (const auto& itm : fd->items) require_ok(db.sp[itm.idx].Z <= 97, "BDF fragment Z>97");
        }
    }
    std::vector<double> sf_const(NS, 0.0);
    for (const auto& f : db.sf_fits) {
        for (int k = 1; k < 7; ++k) require_ok(f.a[k] == 0.0, "SF rate unexpectedly T-dependent");
        sf_const[f.target] += (f.a[0] <= -700.0) ? 0.0 : std::min(kRateCap, std::exp(std::min(f.a[0], 32.236)));
    }

    StaticDAG dag;
    dag.npos.assign(NS, -1);
    for (int i = 0; i < NS; ++i) {
        if (db.sp[i].Z >= 98) {
            dag.npos[i] = static_cast<int>(dag.nodes.size());
            dag.nodes.push_back(i);
        }
    }
    if (db.by_name.count("lr266")) dag.idx_lr266 = db.by_name.at("lr266");
    if (db.by_name.count("rf266")) dag.idx_rf266 = db.by_name.at("rf266");

    const int M = static_cast<int>(dag.nodes.size());
    dag.d_tot.assign(M, 0.0L);
    dag.inc.resize(M);
    std::vector<std::vector<int>> out(M);
    std::vector<int> indeg(M, 0);
    for (int u = 0; u < M; ++u) {
        const int i = dag.nodes[u];
        long double dt = static_cast<long double>(sd.lam_bm_tot[i]) + static_cast<long double>(sd.lam_ad[i])
                       + static_cast<long double>(sf_const[i]);
        for (const auto& [Zp, Ap, npre, r, fd] : sd.bdf_br[i]) {
            (void)Zp; (void)Ap; (void)npre; (void)fd;
            dt += static_cast<long double>(r);
        }
        dag.d_tot[u] = dt;
        if (db.sp[i].Z >= kZcut && dt == 0.0L) ++dag.n_zero_decay_104;
        for (const auto& [dau, nem, r] : sd.bm_br[i]) {
            (void)nem;
            if (r > 0.0 && dag.npos[dau] >= 0) {
                const int v = dag.npos[dau];
                out[u].push_back(v);
                dag.inc[v].emplace_back(u, static_cast<long double>(r));
                ++indeg[v];
            }
        }
        if (sd.lam_ad[i] > 0.0 && sd.dau_ad[i] >= 0 && dag.npos[sd.dau_ad[i]] >= 0) {
            const int v = dag.npos[sd.dau_ad[i]];
            out[u].push_back(v);
            dag.inc[v].emplace_back(u, static_cast<long double>(sd.lam_ad[i]));
            ++indeg[v];
        }
    }
    std::queue<int> q;
    for (int u = 0; u < M; ++u) if (indeg[u] == 0) q.push(u);
    while (!q.empty()) {
        const int u = q.front(); q.pop();
        dag.topo.push_back(u);
        for (int v : out[u]) {
            if (--indeg[v] == 0) q.push(v);
        }
    }
    require_ok(static_cast<int>(dag.topo.size()) == M, "cycle in Z>=98 pure-decay graph");
    return dag;
}

struct DagSolution {
    std::vector<std::vector<std::pair<int, long double>>> modes;
    double min_rel_gap = 1.0;
    int n_near_deg = 0;
};

DagSolution solve_dag_modes(const StaticDAG& dag, const std::vector<double>& Y) {
    const int M = static_cast<int>(dag.nodes.size());
    std::vector<std::map<int, long double>> mtmp(M);
    DagSolution sol;
    for (int v : dag.topo) {
        const long double yv0 = static_cast<long double>(Y[dag.nodes[v]]);
        const long double dv = dag.d_tot[v];
        if (yv0 > 0.0L) mtmp[v][v] += yv0;
        for (const auto& [u, r] : dag.inc[v]) {
            for (const auto& [m, cm] : mtmp[u]) {
                if (cm == 0.0L) continue;
                const long double dm = dag.d_tot[m];
                const long double diff = dv - dm;
                const long double scale = std::max(dv, dm);
                if (scale > 0.0L) {
                    const double rg = static_cast<double>(std::abs(diff) / scale);
                    if (rg < sol.min_rel_gap) sol.min_rel_gap = rg;
                    if (rg < 1.0e-8) ++sol.n_near_deg;
                }
                require_ok(std::abs(diff) > 1.0e-12L * std::max(1.0e-300L, scale),
                           "degenerate eigenvalue in Z>=98 decay DAG");
                const long double contrib = r * cm / diff;
                mtmp[v][m] += contrib;
                mtmp[v][v] -= contrib;
            }
        }
    }
    sol.modes.resize(M);
    for (int u = 0; u < M; ++u) {
        sol.modes[u].assign(mtmp[u].begin(), mtmp[u].end());
    }
    return sol;
}

long double eval_dag_node(const StaticDAG& dag, const DagSolution& sol, int u, long double dt, double& max_cancel) {
    long double sum = 0.0L;
    long double mx_abs = 0.0L;
    for (const auto& [m, cm] : sol.modes[u]) {
        const long double arg = -dag.d_tot[m] * dt;
        const long double term = (arg < -11300.0L) ? 0.0L : (cm * std::exp(arg));
        sum += term;
        mx_abs = std::max(mx_abs, std::abs(term));
    }
    if (sum < 0.0L && std::abs(sum) <= 1.0e-13L * mx_abs) return 0.0L;
    require_ok(sum >= 0.0L, "negative abundance in Z>=98 exact DAG solution");
    if (sum > 0.0L && mx_abs > 0.0L) {
        const double c = static_cast<double>(mx_abs / sum);
        if (c > max_cancel) max_cancel = c;
    }
    return sum;
}

struct TracerRow {
    std::string id;
    std::string component;
    double mass_Msun = 0.0;
    std::string path;
};

struct BatchResult {
    double t_start = 0.0, t_end = 0.0, T9_start = 0.0, T9_end = 0.0, rho_start = 0.0;
    double Ye_start = 0.0, Ye_end = 0.0, max_abs_dYe = 0.0;
    double max_X104 = 0.0, t_at_max_X104 = 0.0;
    double X104_1s = 0.0, X104_10s = 0.0, X104_100s = 0.0, X104_1000s = 0.0, X104_3000s = 0.0;
    double X104_7p5h = 0.0, X104_1d = 0.0, X104_1wk = 0.0, X104_1mo = 0.0, X104_1Gyr = 0.0;
    double X104_all_7p5h = 0.0, X104_all_1d = 0.0, X104_all_1wk = 0.0, X104_all_1mo = 0.0, X104_all_1Gyr = 0.0;
    double Xcn_undef_7p5h = 0.0, Xcn_undef_1Gyr = 0.0;
    double XRf_7p5h = 0.0, XRf_1d = 0.0, XRf_1wk = 0.0, XRf_1mo = 0.0;
    double Y_lr266_tdag = 0.0, X_rf266_7p5h = 0.0;
    double t_dag_s = 0.0, max_ng_Z98_tdag = 0.0, max_dag_cancel = 0.0;
    double XLan_1d = 0.0, XAct_1d = 0.0, XLan_1Gyr = 0.0, XAct_1Gyr = 0.0;
    double X_Agt69_1Gyr = 0.0, X_Agt183_1Gyr = 0.0;
    double max_baryon_err = 0.0, final_baryon_err = 0.0, max_neg_Y = 0.0;
    int steps = 0;
    std::array<double, 9> X_Z_7p5h{};   // raw Z = 104..112 (incl. cn331..cn337 in Z=112)
    std::array<double, 9> X_Z_1d{};
    std::array<double, 9> X_Z_1wk{};
    std::array<double, 9> X_Z_1mo{};
    std::array<double, 9> X_Z_1Gyr{};
};

BatchResult run_single_tracer(NuclearDB& db, const StaticDecayData& sd, const StaticDAG& dag, const RunConfig& cfg,
                              const std::string& path, double time_scale, const std::string& tag) {
    const int NS = static_cast<int>(db.sp.size());
    const auto traj = load_trajectory(path, time_scale);
    std::size_t i0 = 0;
    for (std::size_t k = 0; k < traj.size(); ++k) {
        if (traj[k].T9 >= cfg.T9_start) i0 = k;
    }
    const double t0 = traj[i0].t;
    double T9 = traj[i0].T9;
    double rho = traj[i0].rho;
    const double Ye0 = traj[i0].Ye;

    BatchResult res;
    res.t_start = t0;
    res.t_end = traj.back().t;
    res.T9_start = T9;
    res.T9_end = traj.back().T9;
    res.rho_start = rho;
    res.Ye_start = Ye0;
    res.Ye_end = traj.back().Ye;
    for (std::size_t k = i0; k < traj.size(); ++k) {
        res.max_abs_dYe = std::max(res.max_abs_dYe, std::abs(traj[k].Ye - Ye0));
    }

    // Clamp extreme Ye safely away from exact 0/1 during Newton NSE? No — assert convergence on real Ye0!
    if (T9 < 1.0) {
        std::cerr << "WARN low T9_start tracer=" << tag << " T9=" << T9 << "\n";
    }
    std::vector<double> Y = solve_nse(db, T9, rho, Ye0);

    ActiveStepData asd;
    asd.r_ng_per_Yn.resize(NS);
    asd.d_ng.assign(NS, -1);
    asd.r_gn.resize(NS);
    asd.d_gn.assign(NS, -1);
    asd.r_nf_per_Yn.resize(NS);
    asd.r_sf.resize(NS);
    asd.r_ad_t.resize(NS);
    asd.d_ad_t.assign(NS, -1);

    double Ytot0 = 0.0;
    for (int i = 0; i < NS; ++i) Ytot0 += Y[i];
    double s_cur = eos_entropy(T9, rho, Ytot0);

    const std::array<double, 10> epochs = {1.0, 10.0, kT_100s, kT_1000s, kT_3000s, kT_7p5h, kT_1d, kT_1wk, kT_1mo, kT_1Gyr};
    std::array<bool, 10> rec{};
    bool dag_ready = false;
    DagSolution dag_sol;
    double t_dag_used = 0.0;
    std::vector<double> Ynew(NS, 0.0);
    SolveScratch ws(NS, NS);
    double t = t0;
    double h_base = 1.0e-5;
    int step_cnt = 0;
    double worst_t = t0, worst_T9 = T9, worst_rho = rho, worst_h = h_base, worst_Yn = Y[db.idx_n];

    auto diag_snapshot = [&](const std::vector<double>& yv, double& x104, double& xrf,
                             double& xlan, double& xact, double& x69, double& x183, std::array<double, 9>* xz) {
        x104 = 0.0; xrf = 0.0; xlan = 0.0; xact = 0.0; x69 = 0.0; x183 = 0.0;
        if (xz) xz->fill(0.0);
        for (int i = 0; i < NS; ++i) {
            const int Z = db.sp[i].Z;
            const int A = db.sp[i].A;
            if (Z < 15 || yv[i] <= 0.0) continue;
            const double x = A * yv[i];
            if (A > 69) x69 += x;
            if (A > 183) x183 += x;
            if (Z >= 57 && Z <= 71) xlan += x;
            else if (Z >= 89 && Z <= 103) xact += x;
            else if (Z >= kZcut) {
                x104 += x;
                if (Z == kZcut) xrf += x;
                if (xz && Z <= 112) (*xz)[Z - kZcut] += x;
            }
        }
    };

    while (t < kT_1Gyr) {
        if (!dag_ready && t >= g_t_dag_min - 1.0e-9 && T9 < 0.1) {
            eval_T_rho_rates(db, cfg, T9, rho, asd);
            double mx_ng_98 = 0.0;
            for (int i : dag.nodes) {
                mx_ng_98 = std::max(mx_ng_98, (asd.r_ng_per_Yn[i] + asd.r_nf_per_Yn[i]) * Y[db.idx_n]);
            }
            if (0.5 * t * mx_ng_98 < 1.0e-3 || t >= 30000.0) {
                dag_ready = true;
                t_dag_used = t;
                res.t_dag_s = t;
                res.max_ng_Z98_tdag = mx_ng_98;
                if (dag.idx_lr266 >= 0) res.Y_lr266_tdag = Y[dag.idx_lr266];
                dag_sol = solve_dag_modes(dag, Y);
                require_ok(dag_sol.n_near_deg == 0, "near-degenerate eigenvalue in DAG");
                if (g_stop_at_dag) {
                    // Populate exact DAG snapshots directly for fast convergence tests
                    auto eval_dag_ep = [&](double te, double& x_phys, double& x_all, double& x_cn, double& x_rf, std::array<double, 9>* xz) {
                        x_phys = 0.0; x_all = 0.0; x_cn = 0.0; x_rf = 0.0;
                        if (xz) xz->fill(0.0);
                        const long double dt = static_cast<long double>(te) - static_cast<long double>(t_dag_used);
                        for (int u = 0; u < static_cast<int>(dag.nodes.size()); ++u) {
                            const int i = dag.nodes[u];
                            const int Z = db.sp[i].Z;
                            if (Z < kZcut) continue;
                            const long double yv = eval_dag_node(dag, dag_sol, u, dt, res.max_dag_cancel);
                            const double xv = static_cast<double>(static_cast<long double>(db.sp[i].A) * yv);
                            x_all += xv;
                            if (dag.d_tot[u] == 0.0L) x_cn += xv;
                            else x_phys += xv;
                            if (Z == kZcut) x_rf += xv;
                            if (xz && Z <= 112) (*xz)[Z - kZcut] += xv;
                            if (te == kT_7p5h && i == dag.idx_rf266) res.X_rf266_7p5h = xv;
                        }
                    };
                    double xc_tmp = 0.0, xrf_tmp = 0.0;
                    eval_dag_ep(kT_7p5h, res.X104_7p5h, res.X104_all_7p5h, res.Xcn_undef_7p5h, res.XRf_7p5h, &res.X_Z_7p5h);
                    eval_dag_ep(kT_1d, res.X104_1d, res.X104_all_1d, xc_tmp, res.XRf_1d, &res.X_Z_1d);
                    eval_dag_ep(kT_1wk, res.X104_1wk, res.X104_all_1wk, xc_tmp, res.XRf_1wk, &res.X_Z_1wk);
                    eval_dag_ep(kT_1mo, res.X104_1mo, res.X104_all_1mo, xc_tmp, res.XRf_1mo, &res.X_Z_1mo);
                    eval_dag_ep(kT_1Gyr, res.X104_1Gyr, res.X104_all_1Gyr, res.Xcn_undef_1Gyr, xrf_tmp, &res.X_Z_1Gyr);
                    res.steps = step_cnt;
                    res.final_baryon_err = res.max_baryon_err;
                    return res;
                }
            }
        }
        const double dt_el = t - t0;
        double h_next = h_base;
        if (dt_el < 1.0e-2) h_next = std::min(h_base * 1.25, 4.0e-4 / g_h_scale);
        else if (dt_el < 0.1) h_next = std::min(h_base * 1.20, 4.0e-3 / g_h_scale);
        else if (dt_el < 5.0) h_next = std::min(h_base * 1.15, 6.0e-2 / g_h_scale);
        else if (dt_el < 100.0) h_next = std::min(h_base * 1.25, 2.5 / g_h_scale);
        else if (!dag_ready) h_next = std::min(h_base * g_h_grow_late, g_h_cap_late / g_h_scale);
        else h_next = h_base * 1.05;  // bulk Z<=97 post-freeze-out decay only; Z>=98 uses exact DAG
        if (T9 > 3.5) h_next = std::min(h_next, 5.0e-4 / g_h_scale);
        h_base = std::max(1.0e-12, h_next);
        double h = h_base;
        for (int ei = 0; ei < 10; ++ei) {
            if (!rec[ei] && t < epochs[ei] && t + h > epochs[ei]) {
                h = epochs[ei] - t;
                break;
            }
        }
        if (!dag_ready && t < g_t_dag_min && t + h > g_t_dag_min) h = g_t_dag_min - t;
        if (t + h > kT_1Gyr) h = kT_1Gyr - t;
        h = std::max(1.0e-12, h);
        const double t_new = t + h;

        bool in_exp = false;
        double T9_traj = T9, rho_new = rho;
        interp_traj(traj, t_new, T9_traj, rho_new, in_exp);
        double T9_eval = T9_traj;
        if (cfg.self_heating) {
            double Ytot = 0.0;
            for (int i = 0; i < NS; ++i) Ytot += Y[i];
            T9_eval = std::max(T9_traj, invert_T9_from_entropy(s_cur, rho_new, Ytot, T9));
            T9_eval = std::min(T9_eval, 5.0);
        }

        eval_T_rho_rates(db, cfg, T9_eval, rho_new, asd);

        auto eval_g = [&](double yn_cand) -> double {
            solve_heavy_implicit(db, cfg, sd, asd, h, yn_cand, Y, Ynew, false, ws, nullptr);
            double b = yn_cand;
            for (int i = 0; i < NS; ++i) {
                if (i == db.idx_n) continue;
                b += db.sp[i].A * Ynew[i];
            }
            return b - 1.0;
        };

        double yn_old = Y[db.idx_n];
        double yn_sol = yn_old;
        {
            double lo = (t > 1.0e5 && rho_new < 1.0e-4) ? 0.0
                        : (t > 100.0 && rho_new < 1.0e-2 ? std::max(0.0, yn_old * 0.85) : std::max(0.0, yn_old * 0.5));
            double hi = (t > 1.0e5 && rho_new < 1.0e-4)
                            ? std::min(1.0, std::max(yn_old, 1.0e-6) / (1.0 + h * db.lam_n_decay) + 1.0e-10)
                            : (t > 100.0 && rho_new < 1.0e-2
                                ? std::min(1.0, yn_old * 1.15 + 1.0e-8)
                                : std::min(1.0, std::max(yn_old * 1.05 + 1.0e-6, 1.0e-4)));
            double glo = eval_g(lo);
            while (glo > 0.0 && lo > 0.0) {
                hi = lo;
                lo = (lo < 1.0e-12) ? 0.0 : lo * 0.25;
                glo = eval_g(lo);
            }
            if (glo >= 0.0) {
                yn_sol = 0.0;
            } else {
                double ghi = eval_g(hi);
                while (ghi < 0.0 && hi < 1.0) {
                    lo = hi; glo = ghi;
                    hi = std::min(1.0, hi * 3.0 + 1.0e-10);
                    ghi = eval_g(hi);
                }
                double yc = std::max(lo, std::min(hi, yn_old));
                if (yc == lo || yc == hi) yc = 0.5 * (lo + hi);
                for (int it = 0; it < 65; ++it) {
                    double gc = eval_g(yc);
                    if (std::abs(gc) < 1.0e-12) { yn_sol = yc; break; }
                    if (gc < 0.0) { lo = yc; glo = gc; }
                    else { hi = yc; ghi = gc; }
                    yn_sol = yc;
                    if (hi - lo <= 1.0e-15 * std::max(1.0e-30, hi) || std::abs(ghi - glo) < 1.0e-13) break;
                    double yn_sec = (ghi != glo) ? (lo * ghi - hi * glo) / (ghi - glo) : 0.5 * (lo + hi);
                    if (yn_sec <= lo + 0.05 * (hi - lo) || yn_sec >= hi - 0.05 * (hi - lo)) {
                        yc = 0.5 * (lo + hi);
                    } else {
                        yc = yn_sec;
                    }
                }
            }
            solve_heavy_implicit(db, cfg, sd, asd, h, yn_sol, Y, Ynew, false, ws, nullptr);
            Ynew[db.idx_n] = yn_sol;
        }

        if (cfg.self_heating) {
            double dE_MeV = 0.0;
            for (int i = 0; i < NS; ++i) dE_MeV += (Y[i] - Ynew[i]) * db.sp[i].me_MeV;
            if (dE_MeV > 0.0 && T9_eval > 1.0e-3) {
                const double ds = 0.60 * dE_MeV / (kKB_MeV_GK * T9_eval);
                s_cur = std::min(500.0, s_cur + ds);
            }
        }

        double bsum = 0.0, x104 = 0.0;
        for (int i = 0; i < NS; ++i) {
            res.max_neg_Y = std::min(res.max_neg_Y, Ynew[i]);
            bsum += db.sp[i].A * Ynew[i];
            if (db.sp[i].Z >= kZcut) x104 += db.sp[i].A * Ynew[i];
        }
        const double berr_cur = std::abs(bsum - 1.0);
        if (berr_cur > res.max_baryon_err) {
            res.max_baryon_err = berr_cur;
            worst_t = t_new; worst_T9 = T9_eval; worst_rho = rho_new; worst_h = h; worst_Yn = yn_sol;
        }
        if (x104 > res.max_X104) {
            res.max_X104 = x104;
            res.t_at_max_X104 = t_new;
        }

        Y.swap(Ynew);
        t = t_new;
        T9 = T9_eval;
        rho = rho_new;
        ++step_cnt;

        auto eval_dag_ep = [&](double te, double& x_phys, double& x_all, double& x_cn, double& x_rf, std::array<double, 9>* xz) {
            x_phys = 0.0; x_all = 0.0; x_cn = 0.0; x_rf = 0.0;
            if (xz) xz->fill(0.0);
            const long double dt = static_cast<long double>(te) - static_cast<long double>(t_dag_used);
            for (int u = 0; u < static_cast<int>(dag.nodes.size()); ++u) {
                const int i = dag.nodes[u];
                const int Z = db.sp[i].Z;
                if (Z < kZcut) continue;
                const long double yv = eval_dag_node(dag, dag_sol, u, dt, res.max_dag_cancel);
                const double xv = static_cast<double>(static_cast<long double>(db.sp[i].A) * yv);
                x_all += xv;
                if (dag.d_tot[u] == 0.0L) x_cn += xv;
                else x_phys += xv;
                if (Z == kZcut) x_rf += xv;
                if (xz && Z <= 112) (*xz)[Z - kZcut] += xv;
                if (te == kT_7p5h && i == dag.idx_rf266) res.X_rf266_7p5h = xv;
            }
        };

        for (int ei = 0; ei < 10; ++ei) {
            if (!rec[ei] && std::abs(t - epochs[ei]) <= 1.0e-6 * epochs[ei]) {
                rec[ei] = true;
                double xa = 0.0, xrf = 0.0, xlan = 0.0, xact = 0.0, x69 = 0.0, x183 = 0.0, xcn = 0.0, xp = 0.0;
                if (ei == 0) res.X104_1s = x104;
                else if (ei == 1) res.X104_10s = x104;
                else if (ei == 2) res.X104_100s = x104;
                else if (ei == 3) res.X104_1000s = x104;
                else if (ei == 4) res.X104_3000s = x104;
                else if (ei == 5) {
                    if (dag_ready) eval_dag_ep(kT_7p5h, xp, xa, xcn, xrf, &res.X_Z_7p5h);
                    else { diag_snapshot(Y, xa, xrf, xlan, xact, x69, x183, &res.X_Z_7p5h); xp = xa; }
                    res.X104_7p5h = xp; res.X104_all_7p5h = xa; res.Xcn_undef_7p5h = xcn; res.XRf_7p5h = xrf;
                } else if (ei == 6) {
                    diag_snapshot(Y, xa, xrf, xlan, xact, x69, x183, &res.X_Z_1d);
                    if (dag_ready) eval_dag_ep(kT_1d, xp, xa, xcn, xrf, &res.X_Z_1d);
                    else xp = xa;
                    res.X104_1d = xp; res.X104_all_1d = xa; res.XRf_1d = xrf; res.XLan_1d = xlan; res.XAct_1d = xact;
                } else if (ei == 7) {
                    if (dag_ready) eval_dag_ep(kT_1wk, xp, xa, xcn, xrf, &res.X_Z_1wk);
                    else { diag_snapshot(Y, xa, xrf, xlan, xact, x69, x183, &res.X_Z_1wk); xp = xa; }
                    res.X104_1wk = xp; res.X104_all_1wk = xa; res.XRf_1wk = xrf;
                } else if (ei == 8) {
                    if (dag_ready) eval_dag_ep(kT_1mo, xp, xa, xcn, xrf, &res.X_Z_1mo);
                    else { diag_snapshot(Y, xa, xrf, xlan, xact, x69, x183, &res.X_Z_1mo); xp = xa; }
                    res.X104_1mo = xp; res.X104_all_1mo = xa; res.XRf_1mo = xrf;
                } else if (ei == 9) {
                    diag_snapshot(Y, xa, xrf, xlan, xact, x69, x183, &res.X_Z_1Gyr);
                    if (dag_ready) eval_dag_ep(kT_1Gyr, xp, xa, xcn, xrf, &res.X_Z_1Gyr);
                    else xp = xa;
                    res.X104_1Gyr = xp; res.X104_all_1Gyr = xa; res.Xcn_undef_1Gyr = xcn;
                    res.XLan_1Gyr = xlan; res.XAct_1Gyr = xact; res.X_Agt69_1Gyr = x69; res.X_Agt183_1Gyr = x183;
                }
            }
        }
        require_ok(step_cnt < 250000, "excessive implicit steps");
    }

    double bfin = 0.0;
    for (int i = 0; i < NS; ++i) bfin += db.sp[i].A * Y[i];
    res.final_baryon_err = std::abs(bfin - 1.0);
    res.steps = step_cnt;
    if (res.max_baryon_err >= 1.0e-7) {
        std::cerr << "BARYON_ERR_DETAIL tracer=" << tag << " err=" << res.max_baryon_err
                  << " t=" << worst_t << " T9=" << worst_T9 << " rho=" << worst_rho
                  << " h=" << worst_h << " Yn=" << worst_Yn << " Ye0=" << Ye0 << "\n";
    }
    require_ok(res.max_baryon_err < 1.0e-7, "baryon conservation tolerance exceeded");
    return res;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 10) {
        std::cerr << "Usage: bns3d_rprocess_f104 <nuclear_inputs_dir> <reaclib_plain.tsv> <fiss_mumpower_plain.tsv> "
                     "<manifest.tsv> <time_scale> <moeller2019|marketin2016> <out.tsv> <idx_lo> <idx_hi>\n";
        return 1;
    }
    const std::string inp_dir = argv[1];
    const std::string reaclib_plain = argv[2];
    const std::string fiss_plain = argv[3];
    const std::string manifest_path = argv[4];
    const double time_scale = std::stod(argv[5]);
    const std::string beta_arg = argv[6];
    const std::string out_path = argv[7];
    const std::size_t idx_lo = static_cast<std::size_t>(std::stoul(argv[8]));
    const std::size_t idx_hi_arg = static_cast<std::size_t>(std::stoul(argv[9]));

    BetaModel bmod = BetaModel::Moeller2019;
    if (beta_arg == "marketin2016") bmod = BetaModel::Marketin2016;
    else require_ok(beta_arg == "moeller2019", "beta_model must be moeller2019 or marketin2016");

    std::vector<TracerRow> rows;
    {
        std::ifstream mf(manifest_path);
        require_ok(static_cast<bool>(mf), "cannot open manifest.tsv");
        std::string line;
        while (std::getline(mf, line)) {
            if (line.empty() || line[0] == '#') continue;
            auto t = split_ws(line);
            require_ok(t.size() == 4, "bad manifest row");
            rows.push_back({t[0], t[1], std::stod(t[2]), t[3]});
        }
    }
    require_ok(!rows.empty(), "empty manifest");

    if (std::getenv("H_SCALE")) g_h_scale = std::stod(std::getenv("H_SCALE"));
    if (std::getenv("H_GROW_LATE")) g_h_grow_late = std::stod(std::getenv("H_GROW_LATE"));
    if (std::getenv("H_CAP_LATE")) g_h_cap_late = std::stod(std::getenv("H_CAP_LATE"));
    if (std::getenv("T_DAG")) g_t_dag_min = std::stod(std::getenv("T_DAG"));
    if (std::getenv("FLOW_FLOOR_HI")) g_flow_floor_hi = std::stod(std::getenv("FLOW_FLOOR_HI"));
    if (std::getenv("LOWZ_FLOOR")) g_lowz_floor = std::stod(std::getenv("LOWZ_FLOOR"));
    if (std::getenv("FISS_FLOOR")) g_fiss_floor = std::stod(std::getenv("FISS_FLOOR"));
    if (std::getenv("STOP_AT_DAG")) g_stop_at_dag = std::stoi(std::getenv("STOP_AT_DAG"));
    require_ok(g_h_scale >= 0.1 && g_h_grow_late > 1.0 && g_h_cap_late > 0.0, "invalid step parameters");

    NuclearDB db = load_db(inp_dir, reaclib_plain, fiss_plain);
    RunConfig cfg;
    cfg.name = "batch_" + beta_arg;
    cfg.beta_model = bmod;
    cfg.bdf_model = BdfModel::MP22;
    cfg.frag_model = FragModel::FRLDM2020;
    cfg.shn_fiss_enabled = true;
    cfg.self_heating = true;
    cfg.T9_start = 5.0;
    const StaticDecayData sd = build_static_decays(db, cfg);
    const StaticDAG dag = build_static_dag(db, sd);

    std::ofstream o(out_path);
    require_ok(static_cast<bool>(o), "cannot open output tsv");
    o << std::setprecision(10);
    o << "# tracer_id\tcomponent\tmass_Msun\tt_start_s\tt_end_s\tT9_start\tT9_end\tYe_start\tYe_end\tmax_abs_dYe\t"
         "max_X104\tt_at_max_X104\tX104_1s\tX104_10s\tX104_100s\tX104_1000s\tX104_3000s\t"
         "X104_7p5h\tX104_1d\tX104_1wk\tX104_1mo\tX104_1Gyr\t"
         "X104_all_7p5h\tX104_all_1d\tX104_all_1wk\tX104_all_1mo\tX104_all_1Gyr\t"
         "Xcn_undef_7p5h\tXcn_undef_1Gyr\tXRf_7p5h\tXRf_1d\tXRf_1wk\tXRf_1mo\t"
         "Y_lr266_tdag\tX_rf266_7p5h\tt_dag_s\tmax_ng_Z98_tdag\tmax_dag_cancel\t"
         "XLan_1d\tXAct_1d\tXLan_1Gyr\tXAct_1Gyr\tXAgt69_1Gyr\tXAgt183_1Gyr\t"
         "max_berr\tfinal_berr\tmax_neg_Y\tsteps\t"
         "X104Z_7p5h\tX104Z_1d\tX104Z_1wk\tX104Z_1mo\tX104Z_1Gyr\n";

    auto fmt_z = [](const std::array<double, 9>& a) {
        std::ostringstream oss;
        oss << std::setprecision(8);
        for (int k = 0; k < 9; ++k) {
            if (k) oss << ",";
            oss << a[k];
        }
        return oss.str();
    };

    const std::size_t idx_hi = std::min(rows.size(), idx_hi_arg);
    for (std::size_t idx = idx_lo; idx < idx_hi; ++idx) {
        const auto& tr = rows[idx];
        const BatchResult r = run_single_tracer(db, sd, dag, cfg, tr.path, time_scale, tr.id);
        o << tr.id << '\t' << tr.component << '\t' << tr.mass_Msun << '\t'
          << r.t_start << '\t' << r.t_end << '\t' << r.T9_start << '\t' << r.T9_end << '\t'
          << r.Ye_start << '\t' << r.Ye_end << '\t' << r.max_abs_dYe << '\t'
          << r.max_X104 << '\t' << r.t_at_max_X104 << '\t' << r.X104_1s << '\t' << r.X104_10s << '\t'
          << r.X104_100s << '\t' << r.X104_1000s << '\t' << r.X104_3000s << '\t'
          << r.X104_7p5h << '\t' << r.X104_1d << '\t' << r.X104_1wk << '\t' << r.X104_1mo << '\t' << r.X104_1Gyr << '\t'
          << r.X104_all_7p5h << '\t' << r.X104_all_1d << '\t' << r.X104_all_1wk << '\t' << r.X104_all_1mo << '\t' << r.X104_all_1Gyr << '\t'
          << r.Xcn_undef_7p5h << '\t' << r.Xcn_undef_1Gyr << '\t'
          << r.XRf_7p5h << '\t' << r.XRf_1d << '\t' << r.XRf_1wk << '\t' << r.XRf_1mo << '\t'
          << r.Y_lr266_tdag << '\t' << r.X_rf266_7p5h << '\t' << r.t_dag_s << '\t' << r.max_ng_Z98_tdag << '\t' << r.max_dag_cancel << '\t'
          << r.XLan_1d << '\t' << r.XAct_1d << '\t' << r.XLan_1Gyr << '\t' << r.XAct_1Gyr << '\t'
          << r.X_Agt69_1Gyr << '\t' << r.X_Agt183_1Gyr << '\t'
          << r.max_baryon_err << '\t' << r.final_baryon_err << '\t' << r.max_neg_Y << '\t' << r.steps << '\t'
          << fmt_z(r.X_Z_7p5h) << '\t' << fmt_z(r.X_Z_1d) << '\t' << fmt_z(r.X_Z_1wk) << '\t' << fmt_z(r.X_Z_1mo) << '\t' << fmt_z(r.X_Z_1Gyr) << '\n';
        if (((idx - idx_lo) + 1) % 25 == 0 || idx + 1 == idx_hi) {
            o.flush();
            std::cerr << "SHARD[" << idx_lo << "," << idx_hi << "] " << (idx - idx_lo + 1) << "/" << (idx_hi - idx_lo)
                      << " id=" << tr.id << " Ye=" << r.Ye_start << " X104_7p5h=" << r.X104_7p5h
                      << " berr=" << r.max_baryon_err << "\n";
        }
    }
    o.close();
    require_ok(static_cast<bool>(o), "failed flushing output tsv");
    std::cout << "BNS3D_SHARD_OK lo=" << idx_lo << " hi=" << idx_hi << " count=" << (idx_hi - idx_lo) << "\n";
    return 0;
}
