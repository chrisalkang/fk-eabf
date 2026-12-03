/*
 * Copyright (C) 2026 The FK-eABF authors
 *
 * This file is part of FK-eABF.
 *
 * FK-eABF is free software: you can redistribute it and/or modify it under the
 * terms of the GNU Lesser General Public License as published by the Free
 * Software Foundation, either version 3 of the License, or (at your option)
 * any later version.
 *
 * FK-eABF is distributed in the hope that it will be useful, but WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 * FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License for
 * more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with FK-eABF. If not, see <https://www.gnu.org/licenses/>.
 */

/*
 * czar_integrate: recover the free energy surface from FK-eABF CZAR kernel files.
 *
 * Reads the z-kernel pool written by FK-eABF (Colvars .czar or .czar.hist, PLUMED
 * czar_kernels snapshots), evaluates the CZAR free energy gradient (Nadaraya-Watson
 * mean force plus a log-density term) and integrates it: a running sum in 1D, the
 * Colvars Poisson discretization in 2D and 3D, and above three axes (or from two on request) a
 * neural network fitted at the kernel centers, written as Boltzmann marginals.
 * Reference: Kang et al., J. Chem. Theory Comput. 22, 7313 (2026), doi 10.1021/acs.jctc.6c00879.
 *
 * Plain C++11, no PLUMED dependency:
 *   g++ -O3 -fopenmp -o czar_integrate czar_integrate.cpp -lm
 * Run without arguments for the options.  OpenMP is optional and the result does not
 * depend on the number of threads.
 */

#include <cstdio>
#include <cstdlib>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstring>
#include <ctime>
#include <vector>
#include <map>
#include <string>
#include <sstream>
#include <fstream>
#include <chrono>
#include <algorithm>
#include <random>
#include <cstdint>
#include <dirent.h>
#include <sys/stat.h>
#ifdef _OPENMP
#include <omp.h>
#endif

// Build identity printed at startup; build.sh sets it to the sha256 of the source.
#ifndef CZAR_BUILD_ID
#define CZAR_BUILD_ID "unpinned " __DATE__ " " __TIME__
#endif

static void print_build_banner(void) {
    printf("czar_integrate  [build %s]\n", CZAR_BUILD_ID);
}

// Optional OpenMP for long CG loops (at least CG_PARALLEL_MIN elements).  Each thread computes
// whole elements and every sum is serial in a fixed order, so results do not depend on threads.
static const long long CG_PARALLEL_MIN = 100000;
#ifdef _OPENMP
#define CZAR_PRAGMA(x) _Pragma(#x)
#define CZAR_PARALLEL_FOR(n, sched) \
    CZAR_PRAGMA(omp parallel for schedule(sched) if((n) >= CG_PARALLEL_MIN))
#else
#define CZAR_PARALLEL_FOR(n, sched)
#endif

// SplitMix64 hash (as in forcekernel.cpp), used to derive reproducible seeds.
static inline uint64_t czar_splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// One z-kernel: sample weight Nk, and center, mean force and width per axis.
struct Kernel {
    double Nk;
    std::vector<double> center;
    std::vector<double> mu;
    std::vector<double> sigma;
};

struct Meta {
    int dim;
    double kT;
    std::vector<double> kappa;
    std::vector<bool> periodic;
    std::vector<double> domMin, domMax;
    std::vector<double> sigma0;     // reference width, used for the KDE normalization
    std::vector<double> sigma_min;  // smallest kernel width, used to size the grid
    std::string kernel_form;        // must be standard_gauss; empty in older files
    std::vector<std::string> axis_estimator;  // czar, ti or abf per axis; empty if not in the file
    std::string energy_unit;                  // label only, for example kcal/mol or native
    long step = -1;                           // snapshot step, or -1 if the file has none
};

// Output files not written completely; main exits with status 1 if this is not zero.
static int g_write_failures = 0;

// Close f, reporting any write error on the stream or on closing it.
static bool close_checked(FILE *f, const char *path)
{
    const bool bad = ferror(f) != 0;
    const bool closed = (fclose(f) == 0);
    if (bad || !closed) {
        fprintf(stderr, "ERROR: writing %s failed (disk full or I/O error); the file is incomplete.\n", path);
        g_write_failures++;
        return false;
    }
    return true;
}

// A short per-axis header line is refused: a missing kappa read as zero would make a TI axis.
static bool hdr_short(const char *path, const char *field, int dim) {
    fprintf(stderr, "ERROR: %s: header field '%s' has fewer than dim=%d values.\n",
            path, field, dim);
    return false;
}

// kT after any -t override.
bool kT_usable(const Meta &meta, const char *path) {
    if (std::isfinite(meta.kT) && meta.kT > 0) return true;
    fprintf(stderr, "ERROR: kT not found or non-positive in %s; give it with -t.\n", path);
    return false;
}

// Read one CZAR kernel file: header lines are a key and values, every other line is a kernel.
// allow_partial uses the usable kernel lines of a damaged or truncated file.
bool parse_czar_file(const char *path, Meta &meta, std::vector<Kernel> &kernels,
                     bool allow_partial = false) {
    std::ifstream fh(path);
    if (!fh.is_open()) {
        fprintf(stderr, "ERROR: cannot open %s\n", path);
        return false;
    }

    meta.dim = 0;
    meta.kT = 0;
    kernels.clear();

    // A .czar.hist holds cumulative frames between snapshot_begin/snapshot_end lines, each with a
    // full header; only the last complete frame is used (merging would count samples repeatedly).
    bool framed = false, in_frame = false, have_complete = false;
    long n_frames = 0;
    // Kernel count declared by nkernels and data lines read, per frame.
    long declared_nk = -1, n_rows = 0, complete_declared_nk = -1, complete_rows = 0;
    // First per-axis header or kernel line seen before the dim line (an error).
    std::string before_dim;
    std::string frame_step, frame_tag, last_step;
    Meta complete_meta;
    std::vector<Kernel> complete_kernels;

    std::string line;
    long n_bad = 0;   // malformed data lines, reported at the end
    long frame_bad0 = 0;   // n_bad when the current frame began
    long n_rejected = 0;   // frames closed but not accepted
    // Inside a history frame a header error rejects only that frame (at its snapshot_end),
    // so an earlier complete frame is still used; outside frames it is fatal.
    std::string frame_err;
    while (std::getline(fh, line)) {
        if (line.compare(0, 17, "# snapshot_begin ") == 0) {
            framed = true;
            in_frame = true;
            frame_bad0 = n_bad;
            std::istringstream fs(line.substr(17));
            fs >> frame_step;
            // The whole tag (step and write index), which snapshot_end must repeat.
            frame_tag.clear();
            { std::string t; while (fs >> t) frame_tag += t + " "; }
            frame_tag = frame_step + " " + frame_tag;
            meta = Meta();
            meta.dim = 0;
            meta.kT = 0;
            kernels.clear();
            declared_nk = -1;
            n_rows = 0;
            frame_err.clear();
            continue;
        }
        if (line.compare(0, 15, "# snapshot_end ") == 0) {
            // A frame counts only with a matching end tag, its declared kernel count and no
            // malformed line; otherwise it is damaged and the last good frame is kept.
            std::string end_tag;
            { std::istringstream es(line.substr(15)); std::string t; while (es >> t) end_tag += t + " "; }
            if (in_frame) {
                const char *why = NULL;
                if (end_tag != frame_tag) why = "its snapshot_end line does not match its snapshot_begin line";
                else if (declared_nk >= 0 && declared_nk != n_rows) why = "its kernel count differs from its nkernels line";
                else if (n_bad > frame_bad0) why = "it has malformed kernel lines";
                else if (!frame_err.empty()) why = frame_err.c_str();
                else if (meta.dim == 0) why = "it has no dim line";
                if (why) {
                    fprintf(stderr, "WARNING: %s: frame at step %s rejected: %s.\n", path,
                            frame_step.c_str(), why);
                    ++n_rejected;
                    in_frame = false;
                    continue;
                }
                complete_meta = meta;
                if (complete_meta.step < 0) complete_meta.step = std::strtol(frame_step.c_str(), NULL, 10);
                complete_kernels = kernels;
                complete_declared_nk = declared_nk;
                complete_rows = n_rows;
                have_complete = true;
                last_step = frame_step;
                ++n_frames;
            }
            in_frame = false;
            continue;
        }
        // The Colvars writer records the step in a comment line.
        if (line.compare(0, 20, "# Generated at step ") == 0)
            meta.step = std::strtol(line.c_str() + 20, NULL, 10);   // atol is undefined on overflow
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        std::string key;
        iss >> key;
        // Per-axis header lines need dim; both writers put dim first.
        if (meta.dim == 0 && (key == "kappa" || key == "periodic" || key == "domMin" ||
                              key == "domMax" || key == "sigma0" || key == "sigma_min" ||
                              key == "axis_estimator")) {
            if (in_frame) { if (frame_err.empty()) frame_err = "header field '" + key + "' appears before the dim line"; continue; }
            if (before_dim.empty()) before_dim = "header field '" + key + "'";
            continue;
        }
        // A short per-axis line: fatal in a single file, rejects the frame in a history.
        auto short_field = [&](const char *field) {
            if (!in_frame) return hdr_short(path, field, meta.dim);
            if (frame_err.empty()) frame_err = std::string("header field '") + field + "' has fewer than dim values";
            return true;
        };

        if (key == "kernel_form") {
            iss >> meta.kernel_form;
        } else if (key == "dim") {
            int dim = 0;
            iss >> dim;
            // Check dim before anything is sized with it.
            if (dim < 1 || dim > 64) {
                if (in_frame) {
                    if (frame_err.empty()) frame_err = "its dim line is invalid";
                    meta.dim = 0;
                    continue;
                }
                fprintf(stderr, "ERROR: %s: invalid dim=%d (expected 1..64).\n",
                        path, dim);
                return false;
            }
            // A second, different dim (two files joined with cat?) is refused.
            if (meta.dim != 0 && dim != meta.dim) {
                if (in_frame) {
                    if (frame_err.empty()) frame_err = "it has two different dim lines";
                    continue;
                }
                fprintf(stderr, "ERROR: %s: a second dim line gives dim=%d after dim=%d "
                        "(two kernel files joined?).\n", path, dim, meta.dim);
                return false;
            }
            meta.dim = dim;
        } else if (key == "kT") {
            iss >> meta.kT;
        } else if (key == "kappa") {
            meta.kappa.resize(meta.dim);
            for (int i = 0; i < meta.dim; i++) iss >> meta.kappa[i];
            if (!iss) { if (!short_field("kappa")) return false; continue; }
        } else if (key == "periodic") {
            meta.periodic.resize(meta.dim);
            for (int i = 0; i < meta.dim; i++) {
                int v = 0;
                if (!(iss >> v)) break;   // a short line is refused just below
                meta.periodic[i] = (v != 0);
            }
            if (!iss) { if (!short_field("periodic")) return false; continue; }
        } else if (key == "domMin") {
            meta.domMin.resize(meta.dim);
            for (int i = 0; i < meta.dim; i++) iss >> meta.domMin[i];
            if (!iss) { if (!short_field("domMin")) return false; continue; }
        } else if (key == "domMax") {
            meta.domMax.resize(meta.dim);
            for (int i = 0; i < meta.dim; i++) iss >> meta.domMax[i];
            if (!iss) { if (!short_field("domMax")) return false; continue; }
        } else if (key == "sigma0") {
            meta.sigma0.resize(meta.dim);
            for (int i = 0; i < meta.dim; i++) iss >> meta.sigma0[i];
            if (!iss) { if (!short_field("sigma0")) return false; continue; }
        } else if (key == "sigma_min") {
            meta.sigma_min.resize(meta.dim);
            for (int i = 0; i < meta.dim; i++) iss >> meta.sigma_min[i];
            if (!iss) { if (!short_field("sigma_min")) return false; continue; }
        } else if (key == "axis_estimator") {
            // Per-axis estimator (Colvars port only): czar axes get the density term.
            meta.axis_estimator.assign(meta.dim, "");
            for (int i = 0; i < meta.dim; i++) iss >> meta.axis_estimator[i];
            if (!iss) { if (!short_field("axis_estimator")) return false; continue; }
            // Any other token would silently drop the density term from that axis.
            for (int i = 0; i < meta.dim; i++) {
                const std::string &t = meta.axis_estimator[i];
                if (t == "czar" || t == "ti" || t == "abf") continue;
                if (in_frame) {
                    if (frame_err.empty()) frame_err = "its axis_estimator line has the unknown token '" + t + "'";
                    break;
                }
                fprintf(stderr, "ERROR: %s: axis_estimator '%s' for axis %d is not czar, ti or abf.\n",
                        path, t.c_str(), i);
                return false;
            }
        } else if (key == "energy_unit") {
            iss >> meta.energy_unit;   // only a label; the arithmetic uses kT
        } else if (key == "nkernels") {
            iss >> declared_nk;   // checked against the data lines at the end
        } else if (key == "sigma_min_mode") {
            // Informational only.
        } else {
            // Data line: Nk, dim centers, dim mean forces, dim widths.  A line that does not
            // start with a number is an unknown header key and is ignored.
            char *end = NULL;
            const double first = std::strtod(key.c_str(), &end);
            if (end == key.c_str() || *end != '\0') continue;
            if (meta.dim == 0) {
                if (in_frame) { if (frame_err.empty()) frame_err = "kernel data appears before the dim line"; continue; }
                if (before_dim.empty()) before_dim = "kernel data";
                continue;
            }
            n_rows++;
            std::vector<double> vals;
            vals.push_back(first);
            double v;
            while (iss >> v) vals.push_back(v);
            if ((int)vals.size() != 1 + 3 * meta.dim) { n_bad++; continue; }

            Kernel k;
            k.Nk = vals[0];
            k.center.resize(meta.dim);
            k.mu.resize(meta.dim);
            k.sigma.resize(meta.dim);
            for (int i = 0; i < meta.dim; i++) {
                k.center[i] = vals[1 + i];
                k.mu[i]     = vals[1 + meta.dim + i];
                k.sigma[i]  = vals[1 + 2*meta.dim + i];
            }
            // Non-finite values or a non-positive Nk or sigma would corrupt the density estimate.
            bool ok = std::isfinite(k.Nk) && k.Nk > 0;
            for (int i = 0; i < meta.dim && ok; i++)
                ok = std::isfinite(k.center[i]) && std::isfinite(k.mu[i]) &&
                     std::isfinite(k.sigma[i]) && k.sigma[i] > 0;
            if (!ok) { n_bad++; continue; }
            kernels.push_back(k);
        }
    }

    if (framed) {
        if (!have_complete) {
            fprintf(stderr, "ERROR: %s: framed history without any complete "
                    "snapshot_begin/snapshot_end frame.\n", path);
            return false;
        }
        if (in_frame)
            fprintf(stderr, "WARNING: %s: the last frame is truncated (no snapshot_end); "
                    "it is ignored.\n", path);
        if (n_rejected > 0)
            fprintf(stderr, "WARNING: %s: %ld damaged frame(s) rejected; the last good frame "
                    "is used.\n", path, n_rejected);
        meta = complete_meta;
        kernels = complete_kernels;
        declared_nk = complete_declared_nk;
        n_rows = complete_rows;
        fprintf(stderr, "NOTE: %s: framed history with %ld complete snapshot(s); using the "
                "last one (step %s).  Frames are cumulative and are never merged.\n",
                path, n_frames, last_step.c_str());
    }

    // A malformed line in a file without frames is fatal (usually an interrupted write); in a
    // history its frame was already rejected.
    if (n_bad > 0) {
        const bool fatal = !framed && !allow_partial;
        fprintf(stderr, "%s: %s: %ld malformed kernel line(s) (wrong field count, non-finite "
                "value, or non-positive Nk/sigma)%s\n", fatal ? "ERROR" : "WARNING", path, n_bad,
                framed ? "; skipped." : fatal ? ".  --allow-partial uses the other lines." :
                "; --allow-partial: skipped.");
        if (fatal) return false;
    }
    if (meta.dim == 0) {
        fprintf(stderr, "ERROR: %s: dim missing (no dim line).\n", path);
        return false;
    }
    if (!before_dim.empty()) {
        fprintf(stderr, "ERROR: %s: %s appears before the dim line.\n", path,
                before_dim.c_str());
        return false;
    }
    // Missing kernels (a truncated write) would leave a spurious density edge.
    if (declared_nk >= 0 && declared_nk != (long)kernels.size()) {
        fprintf(stderr, "%s: %s: the nkernels line says %ld kernels but %ld kernel lines "
                "were read, %ld of them usable (a truncated or damaged file?)%s\n",
                allow_partial ? "WARNING" : "ERROR", path, declared_nk, n_rows, (long)kernels.size(),
                allow_partial ? "; --allow-partial: using them." : ".  --allow-partial uses "
                "the usable lines.");
        if (!allow_partial) return false;
    }
    if (kernels.empty()) {
        fprintf(stderr, "ERROR: no kernel data found in %s\n", path);
        return false;
    }
    // czar_on_grid relies on the periodic and domain lines.
    if ((int)meta.periodic.size() != meta.dim) {
        fprintf(stderr, "ERROR: %s: missing 'periodic' header line.\n", path);
        return false;
    }
    if ((int)meta.domMin.size() != meta.dim || (int)meta.domMax.size() != meta.dim) {
        fprintf(stderr, "ERROR: %s: missing 'domMin'/'domMax' header line(s).\n", path);
        return false;
    }
    for (int d = 0; d < meta.dim; d++) {
        if (!(meta.domMax[d] > meta.domMin[d])) {      // also rejects NaN
            fprintf(stderr, "ERROR: %s: domMax <= domMin (or non-finite) on axis %d "
                    "(%g, %g).\n", path, d, meta.domMin[d], meta.domMax[d]);
            return false;
        }
    }
    if ((int)meta.sigma_min.size() == meta.dim) {
        for (int d = 0; d < meta.dim; d++) {
            if (!(meta.sigma_min[d] > 0)) {
                fprintf(stderr, "ERROR: %s: sigma_min[%d]=%g must be > 0 (it sets the "
                        "automatic grid spacing).\n", path, d, meta.sigma_min[d]);
                return false;
            }
        }
    }
    if ((int)meta.sigma0.size() == meta.dim) {
        for (int d = 0; d < meta.dim; d++) {
            if (!(meta.sigma0[d] > 0)) {
                fprintf(stderr, "ERROR: %s: sigma0[%d]=%g must be > 0 (it sets the kernel "
                        "normalization).\n", path, d, meta.sigma0[d]);
                return false;
            }
        }
    }
    if ((int)meta.sigma0.size() != meta.dim) {
        fprintf(stderr, "ERROR: %s has no sigma0 line, which sets the kernel normalization\n"
                "  alpha_k = prod(sigma0/sigma_k).  Files written by older FK versions are not read.\n", path);
        return false;
    }
    if (meta.kernel_form.empty()) {
        fprintf(stderr, "ERROR: %s has no kernel_form line.  Files written by older FK versions, whose\n"
                "  kernel was exp(-d^2/(4 sigma^2)), are not read.\n", path);
        return false;
    } else if (meta.kernel_form != "standard_gauss") {
        fprintf(stderr, "ERROR: unrecognized kernel_form=%s in %s (expected standard_gauss)\n",
                meta.kernel_form.c_str(), path);
        return false;
    }
    return true;
}

// Minimum-image difference on a periodic axis.
static inline double periodic_delta(double delta, double period) {
    return delta - period * std::round(delta / period);
}

// Grid nodes per axis: spacing about sigma_min/2, at least 72 nodes; above AUTO_GRID_BUDGET
// nodes in all, every spacing is scaled by one common factor.  fallback_pts without sigma_min.
static const double AUTO_GRID_BUDGET = 2.0e6;
std::vector<int> auto_grid_sizes(const Meta &meta, int fallback_pts) {
    int dim = meta.dim;
    std::vector<int> sizes(dim);
    if ((int)meta.sigma_min.size() != dim) {
        sizes.assign(dim, std::max(fallback_pts, 72));
        return sizes;
    }
    const double frac = 0.5;
    double scale = 1.0;
    for (int pass = 0; pass < 2; pass++) {
        double total = 1.0;
        for (int d = 0; d < dim; d++) {
            const double range_d = meta.domMax[d] - meta.domMin[d];
            const double spacing = frac * meta.sigma_min[d] * scale;
            const double nbins = std::ceil(range_d / spacing - 1e-9);
            double nodes = meta.periodic[d] ? nbins : nbins + 1.0;
            nodes = std::max(nodes, 72.0);
            nodes = std::min(nodes, 1.0e6);
            sizes[d] = (int)nodes;
            total *= nodes;
        }
        if (total <= AUTO_GRID_BUDGET) break;
        scale = std::pow(total / AUTO_GRID_BUDGET, 1.0 / dim);   // coarsen evenly once
    }
    return sizes;
}

// Axes integrated by TI instead of CZAR (no spring, e.g. alchemical lambda: no density term).
// Precedence: --all-czar, --ti-dims, the file's axis_estimator line, then kappa == 0.
std::vector<bool> resolve_ti_dims(const Meta &meta,
                                  const std::vector<int> &explicit_ti,
                                  bool all_czar)
{
    std::vector<bool> ti(meta.dim, false);
    if (all_czar) {
        // Every axis gets the CZAR density term.
    } else if (!explicit_ti.empty()) {
        for (int d : explicit_ti)
            if (d >= 0 && d < meta.dim) ti[d] = true;
    } else if ((int)meta.axis_estimator.size() == meta.dim) {
        for (int d = 0; d < meta.dim; d++)
            ti[d] = (meta.axis_estimator[d] != "czar");
    } else if ((int)meta.kappa.size() == meta.dim) {
        for (int d = 0; d < meta.dim; d++)
            ti[d] = (std::fabs(meta.kappa[d]) < 1e-12);     // no spring, so a TI axis
    } else {
        fprintf(stderr, "WARNING: no kappa in file and no --ti-dims; treating ALL dims "
                "as CZAR.\n         If an axis is alchemical (lambda), pass --ti-dims.\n");
    }
    return ti;
}

// CZAR free energy gradient on a regular grid over the file's domain.  Returns false if the
// grid is invalid or too large for int indexing.
bool czar_on_grid(
    const Meta &meta,
    const std::vector<Kernel> &kernels,
    const std::vector<int> &grid_sizes,
    double nsigma,
    const std::vector<bool> &ti_dim,     // true for axes integrated by TI (no density term)
    // outputs, sized here:
    std::vector<double> &ptilde,         // density at each grid point
    std::vector<double> &czar_grad,      // dim gradient values per grid point
    // grid geometry, filled in here:
    std::vector<int> &sizes,
    std::vector<double> &gmin,
    std::vector<double> &gmax,
    std::vector<double> &dx,
    std::vector<bool> &allowed_out,
    double minpop,
    double min_weight,
    double support,                      // domain points lie within this many widths of a center
    bool verbose)
{
    const int dim = meta.dim;
    sizes = grid_sizes;
    gmin = meta.domMin;
    gmax = meta.domMax;
    dx.resize(dim);

    // dim values per point are indexed with int, so points * dim must fit in an int.
    const long long MAX_CELLS = (long long)INT_MAX / (dim > 0 ? dim : 1);
    long long gridTotalLL = 1;
    bool gridOverflow = false;
    for (int d = 0; d < dim; d++) {
        if (meta.periodic[d]) {
            // A negative size would slip past the overflow check.
            if (sizes[d] < 1) {
                fprintf(stderr, "ERROR: periodic dim %d needs >= 1 grid point (got %d); "
                        "pass -g >= 2.\n", d, sizes[d]);
                return false;
            }
            dx[d] = (gmax[d] - gmin[d]) / sizes[d];
        }
        else {
            if (sizes[d] < 2) {
                fprintf(stderr, "WARNING: non-periodic dim %d needs >= 2 grid points "
                        "(got %d); using 2. Pass -g >= 2.\n", d, sizes[d]);
                sizes[d] = 2;
            }
            dx[d] = (gmax[d] - gmin[d]) / (sizes[d] - 1);
        }
        if (!gridOverflow) {                       // stop multiplying once over the limit
            gridTotalLL *= (long long)sizes[d];
            if (gridTotalLL > MAX_CELLS) gridOverflow = true;
        }
    }
    if (gridOverflow) {
        fprintf(stderr, "ERROR: czar_on_grid grid too large for dim=%d (exceeds %lld cells) -- the "
                "dense-grid arrays would overflow 32-bit indexing.  Use a coarser -g.\n", dim, MAX_CELLS);
        return false;
    }
    const int gridTotal = (int)gridTotalLL;

    // Period of each periodic axis, zero otherwise
    std::vector<double> period(dim, 0.0);
    for (int d = 0; d < dim; d++)
        if (meta.periodic[d]) period[d] = gmax[d] - gmin[d];

    ptilde.assign(gridTotal, 0.0);
    std::vector<double> sum_wkmu(gridTotal * dim, 0.0);
    czar_grad.assign(gridTotal * dim, 0.0);

    // Row-major strides, last axis fastest
    std::vector<int> strides(dim);
    strides[dim-1] = 1;
    for (int d = dim-2; d >= 0; d--) strides[d] = strides[d+1] * sizes[d+1];

    auto grid_coord = [&](int d, int i) -> double {
        return gmin[d] + i * dx[d];
    };

    // Add every kernel to ptilde and the Nadaraya-Watson numerator.  Each slab of axis-0 lines is
    // filled by one thread in kernel order, so the sums do not depend on the thread count.
    const int nk = (int)kernels.size();
    const double cutoff2 = nsigma * nsigma;
    const double support2 = support * support;
    std::vector<char> near(gridTotal, support > 0.0 ? 0 : 1);
    int nthreads = 1;
#ifdef _OPENMP
    nthreads = omp_get_max_threads();
#endif
    const int nslab = std::max(1, std::min(sizes[0], 8 * nthreads));
    if (verbose) printf("  Adding %d kernels to the grid (%d slabs) ...\n", nk, nslab);
#ifdef _OPENMP
#pragma omp parallel if (nslab > 1)
#endif
    {
    // Per kernel and axis: squared scaled distance and index offset of each line of its box.
    std::vector<std::vector<double> > axis_e(dim);
    std::vector<std::vector<int> > axis_off(dim);
    std::vector<int> lo_idx(dim), hi_idx(dim), cnt(dim), idx(dim);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (int sl = 0; sl < nslab; sl++) {
    const int a0 = (int)((long long)sizes[0] * sl / nslab);
    const int a1 = (int)((long long)sizes[0] * (sl + 1) / nslab);   // axis-0 lines [a0, a1)
    for (int ki = 0; ki < nk; ki++) {
        const Kernel &kern = kernels[ki];

        // KDE normalization alpha_k = prod sigma0 / sigma_k.
        double alpha_k = 1.0;
        for (int d = 0; d < dim; d++)
            alpha_k *= meta.sigma0[d] / (kern.sigma[d] + 1e-300);
        const double Nk_eff = kern.Nk * alpha_k;

        // Box of nsigma widths per axis, wrapped on a periodic axis (a full-length box is one plain
        // scan).  Edges are clamped as doubles: the int conversion is undefined past 2^31.
        bool skip = false;
        for (int d = 0; d < dim; d++) {
            const double hw = nsigma * kern.sigma[d];
            const double lo = std::floor((kern.center[d] - hw - gmin[d]) / dx[d]);
            const double hi = std::ceil((kern.center[d] + hw - gmin[d]) / dx[d]);
            if (meta.periodic[d]) {
                if (hi - lo + 1 < sizes[d]) {
                    // Shift lo into [0, sizes) by whole periods; the wrapped indices do not change.
                    double lo0 = std::fmod(lo, (double)sizes[d]);
                    if (lo0 < 0) lo0 += sizes[d];
                    lo_idx[d] = (int)lo0;
                    hi_idx[d] = (int)lo0 + (int)(hi - lo);
                } else {
                    lo_idx[d] = 0;
                    hi_idx[d] = sizes[d] - 1;
                }
            } else {
                lo_idx[d] = (int)std::max(0.0, std::min(lo, (double)sizes[d]));
                hi_idx[d] = (int)std::min((double)(sizes[d] - 1), std::max(hi, -1.0));
                if (lo_idx[d] > hi_idx[d]) { skip = true; break; }
            }
        }
        for (int d = 0; d < dim && !skip; d++) {
            axis_e[d].clear(); axis_off[d].clear();
            const double inv_sd = 1.0 / (kern.sigma[d] * kern.sigma[d] + 1e-300);
            for (int raw = lo_idx[d]; raw <= hi_idx[d]; raw++) {
                const int idd = meta.periodic[d] ? ((raw % sizes[d]) + sizes[d]) % sizes[d] : raw;
                if (d == 0 && (idd < a0 || idd >= a1)) continue;      // another slab's line
                double dzd = grid_coord(d, idd) - kern.center[d];
                if (meta.periodic[d] && period[d] > 0) dzd = periodic_delta(dzd, period[d]);
                axis_e[d].push_back(dzd * dzd * inv_sd);
                axis_off[d].push_back(idd * strides[d]);
            }
            cnt[d] = (int)axis_e[d].size();
            if (cnt[d] == 0) skip = true;
        }
        if (skip) continue;

        // Spherical cutoff: e sums (dz/sigma)^2 over axes; the box is scanned like an odometer.
        for (int d = 0; d < dim; d++) idx[d] = 0;
        while (true) {
            double e = 0.0;
            int g = 0;
            bool over = false;
            for (int d = 0; d < dim; d++) {
                const int j = idx[d];
                e += axis_e[d][j];
                if (e >= cutoff2) { over = true; break; }   // outside the cutoff, stop early
                g += axis_off[d][j];
            }
            if (!over) {
                const double Gk = std::exp(-0.5 * e);
                if (Gk >= 1e-300) {
                    const double wk = Nk_eff * Gk;
                    ptilde[g] += wk;
                    for (int d = 0; d < dim; d++) sum_wkmu[g * dim + d] += wk * kern.mu[d];
                }
                if (e < support2) near[g] = 1;
            }
            int d = dim - 1;
            for (; d >= 0; --d) {
                if (++idx[d] < cnt[d]) break;
                idx[d] = 0;
            }
            if (d < 0) break;
        }
    }
    }
    }

    // Nadaraya-Watson mean force at every grid point with nonzero density
    std::vector<double> mu_NW(gridTotal * dim, 0.0);
    for (int g = 0; g < gridTotal; g++) {
        if (ptilde[g] > 0) {
            for (int d = 0; d < dim; d++)
                mu_NW[g * dim + d] = sum_wkmu[g * dim + d] / ptilde[g];
        }
    }

    // Integration domain: ptilde > 0, ptilde >= min_weight sample equivalents (drops the fringe
    // reached only by kernel tails), within `support` widths of a kernel center (heavy kernels'
    // tails must not bridge an unsampled gap), and, with minpop > 0, >= minpop times the maximum.
    double pmax = *std::max_element(ptilde.begin(), ptilde.end());
    const double pop_thresh = (minpop > 0.0) ? minpop * pmax : 0.0;
    allowed_out.resize(gridTotal);
    for (int g = 0; g < gridTotal; g++)
        allowed_out[g] = (ptilde[g] > 0.0) && (ptilde[g] >= pop_thresh) &&
                         (ptilde[g] >= min_weight) && near[g];

    // Finite-difference d ln(ptilde): a domain point uses only domain points, with the widest
    // usable stencil (central, then three- or two-point one-sided).  Points outside the domain
    // with ptilde > 0 use neighbors with ptilde > 0 (output only); no neighbor gives zero.
    std::vector<double> ln_p(gridTotal);
    for (int g = 0; g < gridTotal; g++)
        ln_p[g] = (ptilde[g] > 0.0) ? std::log(ptilde[g]) : 0.0;

    std::vector<double> grad_ln_p(gridTotal * dim, 0.0);
    long long fd_central = 0, fd_onesided = 0, fd_isolated = 0;

    for (int d = 0; d < dim; d++) {
        int stride_d = strides[d];
        int N_d = sizes[d];
        double h = dx[d];

        for (int g = 0; g < gridTotal; g++) {
            if (!(ptilde[g] > 0.0)) continue;
            const bool in_domain = allowed_out[g];
            auto usable = [&](int n) -> bool {
                return in_domain ? (bool)allowed_out[n] : (ptilde[n] > 0.0);
            };

            int idx_d = (g / stride_d) % N_d;

            // Nearest neighbors along d; minus one means there is none
            int g_prev = -1, g_next = -1;
            if (meta.periodic[d]) {
                g_next = g + ((idx_d + 1 < N_d) ? stride_d : -(N_d - 1) * stride_d);
                g_prev = g - ((idx_d > 0) ? stride_d : -(N_d - 1) * stride_d);
            } else {
                if (idx_d + 1 < N_d) g_next = g + stride_d;
                if (idx_d > 0)       g_prev = g - stride_d;
            }
            bool has_next = (g_next >= 0) && usable(g_next);
            bool has_prev = (g_prev >= 0) && usable(g_prev);

            if (has_next && has_prev) {
                grad_ln_p[g * dim + d] = (ln_p[g_next] - ln_p[g_prev]) / (2.0 * h);
                if (in_domain) fd_central++;
                continue;
            }

            // One-sided: three-point when its second point is usable (periodic axes need four
            // nodes), else two-point.
            if (has_next) {
                int g2 = -1;
                if (meta.periodic[d]) {
                    if (N_d >= 4) {
                        int i2 = (idx_d + 2) % N_d;
                        g2 = g + (i2 - idx_d) * stride_d;
                    }
                } else if (idx_d + 2 < N_d) {
                    g2 = g + 2 * stride_d;
                }
                if (g2 >= 0 && g2 != g && g2 != g_next && usable(g2)) {
                    grad_ln_p[g * dim + d] =
                        (-3.0 * ln_p[g] + 4.0 * ln_p[g_next] - ln_p[g2]) / (2.0 * h);
                } else {
                    grad_ln_p[g * dim + d] = (ln_p[g_next] - ln_p[g]) / h;
                }
                if (in_domain) fd_onesided++;
            } else if (has_prev) {
                int g2 = -1;
                if (meta.periodic[d]) {
                    if (N_d >= 4) {
                        int i2 = ((idx_d - 2) % N_d + N_d) % N_d;
                        g2 = g + (i2 - idx_d) * stride_d;
                    }
                } else if (idx_d - 2 >= 0) {
                    g2 = g - 2 * stride_d;
                }
                if (g2 >= 0 && g2 != g && g2 != g_prev && usable(g2)) {
                    grad_ln_p[g * dim + d] =
                        (3.0 * ln_p[g] - 4.0 * ln_p[g_prev] + ln_p[g2]) / (2.0 * h);
                } else {
                    grad_ln_p[g * dim + d] = (ln_p[g] - ln_p[g_prev]) / h;
                }
                if (in_domain) fd_onesided++;
            } else {
                grad_ln_p[g * dim + d] = 0.0;
                if (in_domain) fd_isolated++;
            }
        }
    }

    if (fd_isolated > 0) {
        fprintf(stderr,
                "  WARNING: %lld grid point-axes in the domain had no neighbour in the domain;\n"
                "           the CZAR density term is 0 there and those points are integrated\n"
                "           as pure TI.  Use a finer grid (-g) or sample longer.\n",
                fd_isolated);
    }

    // dA/dz = -mu_NW - kT d ln(ptilde) on CZAR axes, -mu_NW on TI axes.
    for (int g = 0; g < gridTotal; g++) {
        for (int d = 0; d < dim; d++) {
            double dens_term = ti_dim[d] ? 0.0 : (meta.kT * grad_ln_p[g * dim + d]);
            czar_grad[g * dim + d] = -mu_NW[g * dim + d] - dens_term;
        }
    }

    if (verbose) {
        int n_pop = 0;
        for (int g = 0; g < gridTotal; g++) if (ptilde[g] > 0) n_pop++;
        int n_allowed = 0;
        for (int g = 0; g < gridTotal; g++) if (allowed_out[g]) n_allowed++;
        printf("  Grid: %d total, %d populated (%.1f%%), %d allowed (%.1f%%)\n",
               gridTotal, n_pop, 100.0 * n_pop / gridTotal,
               n_allowed, 100.0 * n_allowed / gridTotal);
        long long fd_tot = fd_central + fd_onesided + fd_isolated;
        if (fd_tot > 0) {
            printf("  CZAR density FD: %lld central, %lld one-sided (%.1f%%), "
                   "%lld isolated\n", fd_central, fd_onesided,
                   100.0 * (double)fd_onesided / (double)fd_tot, fd_isolated);
        }
    }
    return true;
}

// Label the connected islands of the allowed set (neighbors within +-1 per axis, wrapping on
// periodic axes); offsets between islands are undetermined.  Returns the number of islands.
static int label_components(const std::vector<bool> &allowed,
                            const std::vector<int> &sizes,
                            const std::vector<bool> &periodic,
                            std::vector<int> &comp_of,
                            std::vector<long long> &comp_size)
{
    const int dim = (int)sizes.size();
    const int gridTotal = (int)allowed.size();
    comp_of.assign(gridTotal, -1);
    comp_size.clear();

    std::vector<int> idx(dim), nb(dim), off(dim), stack;
    for (int g0 = 0; g0 < gridTotal; g0++) {
        if (!allowed[g0] || comp_of[g0] >= 0) continue;
        const int c = (int)comp_size.size();
        comp_size.push_back(0);
        comp_of[g0] = c;
        stack.clear();
        stack.push_back(g0);
        while (!stack.empty()) {
            const int g = stack.back();
            stack.pop_back();
            comp_size[c]++;
            int t = g;
            for (int d = dim - 1; d >= 0; d--) { idx[d] = t % sizes[d]; t /= sizes[d]; }
            for (int d = 0; d < dim; d++) off[d] = -1;
            while (true) {
                bool valid = true, self = true;
                for (int d = 0; d < dim; d++) {
                    int v = idx[d] + off[d];
                    if (off[d] != 0) self = false;
                    if (periodic[d]) v = ((v % sizes[d]) + sizes[d]) % sizes[d];
                    else if (v < 0 || v >= sizes[d]) { valid = false; break; }
                    nb[d] = v;
                }
                if (valid && !self) {
                    int gn = 0;
                    for (int d = 0; d < dim; d++) gn = gn * sizes[d] + nb[d];
                    if (allowed[gn] && comp_of[gn] < 0) {
                        comp_of[gn] = c;
                        stack.push_back(gn);
                    }
                }
                int d = dim - 1;
                for (; d >= 0; --d) {
                    if (++off[d] <= 1) break;
                    off[d] = -1;
                }
                if (d < 0) break;
            }
        }
    }
    return (int)comp_size.size();
}

// Summary of one integration.
struct IntegrateInfo {
    int ncomp;                 // number of islands in the allowed set
    long long n_integrated;    // allowed points that received a free energy
    long long n_dropped;       // allowed points left out (smaller islands)
    int cg_iterations;         // Poisson route: conjugate gradient iterations
    double cg_error;           // Poisson route: final relative residual
    bool cg_converged;         // Poisson route: residual reached the tolerance
    std::string cg_precond;    // Poisson route: the preconditioner that was used
};

// Poisson integration (1D to 3D), ported from colvargrid_integrate of Colvars 2026-05-22
// (commit e552ada, as in NAMD 3.0.2; Henin, J. Chem. Theory Comput. 2021, 17, 6789) and equal
// to it on a fully covered grid.  The gradient lives at nb bin centers per axis, the free
// energy at the nodes between them (nb periodic, nb + 1 otherwise); arrays are row-major.
// Colvars from 2026-10-07 on differs and is not reproduced: ghost-point boundary with
// extrapolated edges on non-periodic axes, periodic output one node off.

// Gradient of bin ix, or zero outside a non-periodic edge (Colvars get_grad).
static void poisson_get_grad(const std::vector<double> &grad, const std::vector<int> &nb,
                             const std::vector<bool> &periodic, std::vector<int> ix,
                             double *g)
{
    const int dim = (int)nb.size();
    bool edge = false;
    for (int d = 0; d < dim; d++) {
        if (periodic[d]) ix[d] = (ix[d] + nb[d]) % nb[d];
        else if (ix[d] < 0 || ix[d] >= nb[d]) edge = true;
    }
    if (edge) {
        for (int d = 0; d < dim; d++) g[d] = 0.0;
        return;
    }
    long long off = 0;
    for (int d = 0; d < dim; d++) off = off * nb[d] + ix[d];
    for (int d = 0; d < dim; d++) g[d] = grad[off * dim + d];
}

// Divergence at every node from the 2^dim bins around it (Colvars update_div_local).
static void poisson_divergence(const std::vector<double> &grad, const std::vector<int> &nb,
                               const std::vector<int> &nn, const std::vector<double> &w,
                               const std::vector<bool> &periodic, std::vector<double> &div)
{
    const int dim = (int)nn.size();
    long long nt = 1;
    for (int d = 0; d < dim; d++) nt *= nn[d];
    div.assign(nt, 0.0);
    std::vector<int> ix0(dim), ix(dim);
    for (long long node = 0; node < nt; node++) {
        long long t = node;
        for (int d = dim - 1; d >= 0; d--) { ix0[d] = (int)(t % nn[d]); t /= nn[d]; }
        ix = ix0;
        if (dim == 2) {
            double g00[2] = {0, 0}, g01[2] = {0, 0}, g10[2] = {0, 0}, g11[2] = {0, 0};
            poisson_get_grad(grad, nb, periodic, ix, g11);
            ix[0] = ix0[0] - 1;
            poisson_get_grad(grad, nb, periodic, ix, g01);
            ix[1] = ix0[1] - 1;
            poisson_get_grad(grad, nb, periodic, ix, g00);
            ix[0] = ix0[0];
            poisson_get_grad(grad, nb, periodic, ix, g10);
            div[node] = ((g10[0]-g00[0] + g11[0]-g01[0]) / w[0]
                       + (g01[1]-g00[1] + g11[1]-g10[1]) / w[1]) * 0.5;
        } else if (dim == 3) {
            double gc[24];   // gradients of the 8 bins around the node
            int index = 0;
            ix[0] = ix0[0] - 1;
            for (int i = 0; i < 2; i++) {
                ix[1] = ix0[1] - 1;
                for (int j = 0; j < 2; j++) {
                    ix[2] = ix0[2] - 1;
                    for (int k = 0; k < 2; k++) {
                        poisson_get_grad(grad, nb, periodic, ix, gc + index);
                        index += 3;
                        ix[2]++;
                    }
                    ix[1]++;
                }
                ix[0]++;
            }
            div[node] =
             ((gc[3*4]-gc[0] + gc[3*5]-gc[3*1] + gc[3*6]-gc[3*2] + gc[3*7]-gc[3*3])
              / w[0]
            + (gc[3*2+1]-gc[0+1] + gc[3*3+1]-gc[3*1+1] + gc[3*6+1]-gc[3*4+1] + gc[3*7+1]-gc[3*5+1])
              / w[1]
            + (gc[3*1+2]-gc[0+2] + gc[3*3+2]-gc[3*2+2] + gc[3*5+2]-gc[3*4+2] + gc[3*7+2]-gc[3*6+2])
              / w[2]) * 0.25;
        }
    }
}

// Serial dot product, independent of the thread count.
static double poisson_dot(const std::vector<double> &a, const std::vector<double> &b)
{
    double sum = 0.0;
    for (size_t i = 0; i < a.size(); i++) sum += a[i] * b[i];
    return sum;
}

// Block Jacobi preconditioner (build_slice_preconditioner): the banded Cholesky factor of
// each block's rows of -L, row i holding L[i][i-bw] .. L[i][i].
struct SlicePreconditioner {
    std::vector<long long> start;    // block k holds positions start[k] .. start[k+1]-1
    std::vector<int> order;          // the unknown at each position
    std::vector<int> band;           // half bandwidth of each block
    std::vector<long long> fstart;   // where the factor of each block begins
    std::vector<double> factor;
    std::vector<double> work;        // one value per position

    // z ~ L^-1 r by block solves; the mean is removed, since a constant only makes x drift.
    void apply(const std::vector<double> &r, std::vector<double> &z)
    {
        const long long nblk = (long long)band.size();
        const long long n = (long long)order.size();
        CZAR_PARALLEL_FOR(n, guided)
        for (long long k = 0; k < nblk; k++) {
            const long long s = start[k];
            const int m = (int)(start[k + 1] - s), bw = band[k];
            const double *L = &factor[fstart[k]];
            double *y = &work[s];
            // Forward substitution, L y = r; row[j] is L[i][j].
            for (int i = 0; i < m; i++) {
                const double *row = L + (long long)i * bw + bw;
                double v = r[order[s + i]];
                for (int j = std::max(0, i - bw); j < i; j++) v -= row[j] * y[j];
                y[i] = v / row[i];
            }
            // Back substitution, L^T y = y, taking L one row at a time.
            for (int i = m - 1; i >= 0; i--) {
                const double *row = L + (long long)i * bw + bw;
                const double yi = y[i] / row[i];
                y[i] = yi;
                for (int j = std::max(0, i - bw); j < i; j++) y[j] -= row[j] * yi;
            }
            for (int i = 0; i < m; i++) z[order[s + i]] = -y[i];
        }
        double mean = 0.0;
        for (long long u = 0; u < n; u++) mean += z[u];
        mean /= (double)n;
        CZAR_PARALLEL_FOR(n, static)
        for (long long u = 0; u < n; u++) z[u] -= mean;
    }
};

// CG solve of L x = b from the given x (Colvars nr_linbcg_sym), stopping at |r|/|b| <= tol or
// after itmax iterations.  Without prec the arithmetic matches Colvars operation for operation.
template <class Op>
static void poisson_cg(const std::vector<double> &b, std::vector<double> &x,
                       double tol, int itmax, int &iter, double &err, Op atimes,
                       SlicePreconditioner *prec = NULL)
{
    const double EPS = 1.0e-14;
    const long long nt = (long long)b.size();
    std::vector<double> p(nt), r(nt), z(nt), pr(prec ? nt : 0);
    const std::vector<double> &d = prec ? pr : r;   // what p is built from

    iter = 0;
    err = 0.0;
    atimes(x, r);
    CZAR_PARALLEL_FOR(nt, static)
    for (long long j = 0; j < nt; j++) r[j] = b[j] - r[j];
    const double bnrm = std::sqrt(poisson_dot(b, b));
    if (bnrm < EPS) return;   // zero right-hand side: x is already the solution
    double rr = poisson_dot(r, r);
    double bkden = 1.0;
    while (iter < itmax) {
        ++iter;
        double bknum = rr;
        if (prec) {
            prec->apply(r, pr);
            bknum = poisson_dot(r, pr);
        }
        if (iter == 1) {
            CZAR_PARALLEL_FOR(nt, static)
            for (long long j = 0; j < nt; j++) p[j] = d[j];
        } else {
            const double bk = bknum / bkden;
            CZAR_PARALLEL_FOR(nt, static)
            for (long long j = 0; j < nt; j++) p[j] = bk * p[j] + d[j];
        }
        bkden = bknum;
        atimes(p, z);
        const double ak = bknum / poisson_dot(z, p);
        CZAR_PARALLEL_FOR(nt, static)
        for (long long j = 0; j < nt; j++) {
            x[j] += ak * p[j];
            r[j] -= ak * z[j];
        }
        rr = poisson_dot(r, r);
        err = std::sqrt(rr) / bnrm;
        if (err <= tol) break;
    }
}

// 1D running sum as in Colvars; on a periodic axis the mean gradient is removed first so the
// profile closes.
static void colvars_integrate_1d(const std::vector<double> &grad, int nb, double width,
                                 bool periodic, std::vector<double> &A)
{
    double corr = 0.0;
    if (periodic && nb > 0) {
        double sum = 0.0;
        for (int i = 0; i < nb; i++) sum += grad[i];
        corr = sum / (double)nb;
    }
    A.assign(periodic ? nb : nb + 1, 0.0);
    double sum = 0.0;
    for (int i = 0; i < nb; i++) {
        A[i] = sum;
        sum += (grad[i] - corr) * width;
    }
    if (!periodic) A[nb] = sum;
}


// Laplacian edge weights assembled over the domain bins (each cell adds 0.5^(D-1)/w_d^2 to its
// edges along d): Colvars' operator on a full grid, natural boundary at the domain edge.
static void cell_edge_weights(const std::vector<bool> &cell_in, const std::vector<int> &nb,
                              const std::vector<int> &nn, const std::vector<double> &w,
                              const std::vector<bool> &periodic,
                              std::vector<double> &wminus, std::vector<double> &wplus)
{
    const int dim = (int)nb.size();
    long long nt = 1;
    for (int d = 0; d < dim; d++) nt *= nn[d];
    wminus.assign(nt * dim, 0.0);
    wplus.assign(nt * dim, 0.0);
    const double share = (dim == 3) ? 0.25 : ((dim == 2) ? 0.5 : 1.0);
    std::vector<int> ix(dim), cx(dim), jx(dim), off(dim);
    for (long long node = 0; node < nt; node++) {
        long long t = node;
        for (int d = dim - 1; d >= 0; d--) { ix[d] = (int)(t % nn[d]); t /= nn[d]; }
        for (int d = 0; d < dim; d++) {
            if (!periodic[d] && ix[d] >= nn[d] - 1) continue;
            // Count the domain cells sharing this edge (offset 0 along d, -1 or 0 on other axes).
            int count = 0;
            for (int k = 0; k < dim; k++) off[k] = (k == d) ? 0 : -1;
            while (true) {
                bool valid = true;
                for (int k = 0; k < dim; k++) {
                    int v = ix[k] + off[k];
                    if (periodic[k]) v = (v + nb[k]) % nb[k];
                    else if (v < 0 || v >= nb[k]) { valid = false; break; }
                    cx[k] = v;
                }
                if (valid) {
                    long long c = 0;
                    for (int k = 0; k < dim; k++) c = c * nb[k] + cx[k];
                    if (cell_in[c]) count++;
                }
                int k = dim - 1;
                for (; k >= 0; --k) {
                    if (k == d) continue;
                    if (++off[k] <= 0) break;
                    off[k] = -1;
                }
                if (k < 0) break;
            }
            if (count == 0) continue;
            const double ff = 1.0 / (w[d] * w[d]);
            const double weight = (share * count) * ff;
            jx = ix;
            jx[d] = (ix[d] + 1) % nn[d];
            long long up = 0;
            for (int k = 0; k < dim; k++) up = up * nn[k] + jx[k];
            wplus[node * dim + d] = weight;
            wminus[up * dim + d] = weight;
        }
    }
}

// Unknowns of an island's Poisson problem: nodes with at least one island bin around them.
static void island_node_mask(const std::vector<bool> &in, const std::vector<int> &nb,
                             const std::vector<int> &nn, const std::vector<bool> &periodic,
                             std::vector<bool> &mask)
{
    const int dim = (int)nb.size();
    long long nt = 1;
    for (int d = 0; d < dim; d++) nt *= nn[d];
    mask.assign(nt, false);
    std::vector<int> ix(dim), bx(dim), off(dim);
    for (long long node = 0; node < nt; node++) {
        long long t = node;
        for (int d = dim - 1; d >= 0; d--) { ix[d] = (int)(t % nn[d]); t /= nn[d]; }
        for (int d = 0; d < dim; d++) off[d] = -1;
        bool keep = false;
        while (!keep) {
            bool valid = true;
            for (int d = 0; d < dim; d++) {
                int v = ix[d] + off[d];
                if (periodic[d]) v = (v + nb[d]) % nb[d];
                else if (v < 0 || v >= nb[d]) { valid = false; break; }
                bx[d] = v;
            }
            if (valid) {
                long long b = 0;
                for (int d = 0; d < dim; d++) b = b * nb[d] + bx[d];
                if (in[b]) keep = true;
            }
            int d = dim - 1;
            for (; d >= 0; --d) {
                if (++off[d] <= 0) break;
                off[d] = -1;
            }
            if (d < 0) break;
        }
        mask[node] = keep;
    }
}

// Laplacian of one island restricted to its unknowns: bit for bit the whole-grid solve, in
// which the other nodes stay exactly zero.
struct CompactLaplacian {
    int dim;
    long long n;                   // number of unknowns
    std::vector<long long> node;   // grid node of each unknown
    // Edges at (u*dim+d)*2 (lower) and +1 (upper); nbr is the neighbor unknown, -1 for zero weight.
    std::vector<int> nbr;
    std::vector<double> wgt;
};

// Build the restricted Laplacian from the node mask and edge weights.
static void compact_laplacian(const std::vector<bool> &node_in, const std::vector<int> &nn,
                              const std::vector<bool> &periodic,
                              const std::vector<double> &wminus,
                              const std::vector<double> &wplus, CompactLaplacian &op)
{
    const int dim = (int)nn.size();
    const long long nt = (long long)node_in.size();
    std::vector<long long> stride(dim);
    stride[dim - 1] = 1;
    for (int d = dim - 2; d >= 0; d--) stride[d] = stride[d + 1] * nn[d + 1];
    std::vector<int> unknown(nt, -1);
    op.dim = dim;
    op.node.clear();
    for (long long g = 0; g < nt; g++)
        if (node_in[g]) { unknown[g] = (int)op.node.size(); op.node.push_back(g); }
    op.n = (long long)op.node.size();
    op.nbr.assign(op.n * dim * 2, -1);
    op.wgt.assign(op.n * dim * 2, 0.0);
    for (long long u = 0; u < op.n; u++) {
        const long long g = op.node[u];
        for (int d = 0; d < dim; d++) {
            const long long e = (u * dim + d) * 2;
            op.wgt[e] = wminus[g * dim + d];
            op.wgt[e + 1] = wplus[g * dim + d];
            const int id = (int)((g / stride[d]) % nn[d]);
            long long m = g - stride[d], p = g + stride[d];
            if (periodic[d]) {
                if (id == 0) m = g + (long long)(nn[d] - 1) * stride[d];
                if (id == nn[d] - 1) p = g - (long long)(nn[d] - 1) * stride[d];
            }
            if (op.wgt[e] != 0.0) op.nbr[e] = unknown[m];
            if (op.wgt[e + 1] != 0.0) op.nbr[e + 1] = unknown[p];
        }
    }
}

// L A over the unknowns, term by term as Colvars' atimes.
static void compact_atimes(const CompactLaplacian &op, const std::vector<double> &A,
                           std::vector<double> &LA)
{
    const int dim = op.dim;
    CZAR_PARALLEL_FOR(op.n, static)
    for (long long u = 0; u < op.n; u++) {
        double sum = 0.0;
        for (int d = 0; d < dim; d++) {
            const long long e = (u * dim + d) * 2;
            const double wm = op.wgt[e];
            const double wp = op.wgt[e + 1];
            double term;
            if (wm == 0.0 && wp == 0.0) {
                term = 0.0;
            } else {
                const int m = op.nbr[e], p = op.nbr[e + 1];
                if (wm == wp) term = wm * (A[m] + A[p] - 2.0 * A[u]);
                else if (wm == 0.0) term = wp * (A[p] - A[u]);
                else if (wp == 0.0) term = wm * (A[m] - A[u]);
                else term = wm * (A[m] - A[u]) + wp * (A[p] - A[u]);
            }
            if (d == 0) sum = term;
            else sum += term;
        }
        LA[u] = sum;
    }
}

// --precond auto: slice preconditioner when 1/w^2 differs by this factor between axes.
static const double PRECOND_ANISOTROPY = 100.0;
// Largest slice-preconditioner factor, in bytes; above it, plain CG.
static const double PRECOND_MAX_BYTES = 2.0e9;

// Weak axes of an anisotropic grid (e.g. degrees with Angstrom), where plain CG converges
// slowly: axes sorted by 1/w^2 and split at the largest consecutive ratio.  False if all
// are within PRECOND_ANISOTROPY.
static bool weak_axes(const std::vector<double> &w, std::vector<bool> &weak)
{
    const int dim = (int)w.size();
    std::vector<double> ff(dim);
    std::vector<int> ax(dim);
    for (int d = 0; d < dim; d++) { ff[d] = 1.0 / (w[d] * w[d]); ax[d] = d; }
    std::stable_sort(ax.begin(), ax.end(), [&](int a, int b) { return ff[a] > ff[b]; });
    weak.assign(dim, false);
    if (dim < 2 || !(ff[ax[dim - 1]] * PRECOND_ANISOTROPY <= ff[ax[0]])) return false;
    int split = 1;   // axes ax[split] .. ax[dim-1] are weak
    for (int k = 2; k < dim; k++)
        if (ff[ax[k - 1]] / ff[ax[k]] >= ff[ax[split - 1]] / ff[ax[split]]) split = k;
    for (int k = split; k < dim; k++) weak[ax[k]] = true;
    return true;
}

// Block Jacobi preconditioner: unknowns sharing their weak-axis indices form a block (a line or
// plane) holding its rows of -L exactly, factorized by banded Cholesky; only the weak couplings
// are dropped.  Blocks that are not positive definite fall back to plain CG.  A periodic
// strong axis is folded (0, n-1, 1, n-2, ...) so its cyclic band becomes a plain band.
// Returns false (reason in why) above max_bytes or for a block that is not positive definite.
static bool build_slice_preconditioner(const CompactLaplacian &op, const std::vector<int> &nn,
                                       const std::vector<bool> &periodic,
                                       const std::vector<bool> &weak, double max_bytes,
                                       SlicePreconditioner &P, std::string &why)
{
    const int dim = op.dim;
    const long long n = op.n;
    std::vector<int> strong;
    for (int d = 0; d < dim; d++) if (!weak[d]) strong.push_back(d);

    // Grid index of every unknown, and its slice (row-major index over the weak axes).
    std::vector<int> ix(n * dim);
    std::vector<long long> slice(n, 0);
    for (long long u = 0; u < n; u++) {
        long long t = op.node[u];
        for (int d = dim - 1; d >= 0; d--) { ix[u * dim + d] = (int)(t % nn[d]); t /= nn[d]; }
        for (int d = 0; d < dim; d++)
            if (weak[d]) slice[u] = slice[u] * nn[d] + ix[u * dim + d];
    }

    // Position of index i along an axis of `nodes` nodes, folded on a periodic axis.
    auto fold = [](int i, int nodes, bool per) {
        if (!per) return i;
        return (i < (nodes + 1) / 2) ? 2 * i : 2 * (nodes - 1 - i) + 1;
    };

    // Block layout for one order of the strong axes; returns the factor size in doubles.
    std::vector<long long> place(n);
    std::vector<int> loc(n);
    auto layout = [&](const std::vector<int> &axes) -> long long {
        for (long long u = 0; u < n; u++) {
            long long key = 0;
            for (size_t a = 0; a < axes.size(); a++) {
                const int d = axes[a];
                key = key * nn[d] + fold(ix[u * dim + d], nn[d], periodic[d]);
            }
            place[u] = key;
        }
        P.order.resize(n);
        for (long long u = 0; u < n; u++) P.order[u] = (int)u;
        std::sort(P.order.begin(), P.order.end(), [&](int a, int b) {
            return slice[a] != slice[b] ? slice[a] < slice[b] : place[a] < place[b]; });
        P.start.clear();
        for (long long i = 0; i < n; i++) {
            if (i == 0 || slice[P.order[i]] != slice[P.order[i - 1]]) P.start.push_back(i);
            loc[P.order[i]] = (int)(i - P.start.back());
        }
        P.start.push_back(n);
        const long long nblk = (long long)P.start.size() - 1;
        P.band.assign(nblk, 0);
        P.fstart.assign(nblk + 1, 0);
        for (long long k = 0; k < nblk; k++) {
            int bw = 0;
            for (long long i = P.start[k]; i < P.start[k + 1]; i++) {
                const int u = P.order[i];
                for (size_t a = 0; a < strong.size(); a++)
                    for (int side = 0; side < 2; side++) {
                        const int v = op.nbr[((long long)u * dim + strong[a]) * 2 + side];
                        if (v >= 0) bw = std::max(bw, std::abs(loc[v] - loc[u]));
                    }
            }
            P.band[k] = bw;
            P.fstart[k + 1] = P.fstart[k] + (P.start[k + 1] - P.start[k]) * (bw + 1);
        }
        return P.fstart[nblk];
    };

    std::vector<int> axes = strong, best_axes = strong, last_axes;
    long long best = -1;
    do {
        const long long size = layout(axes);
        last_axes = axes;
        if (best < 0 || size < best) { best = size; best_axes = axes; }
    } while (std::next_permutation(axes.begin(), axes.end()));
    if ((double)best * sizeof(double) > max_bytes) {
        char buf[160];
        snprintf(buf, sizeof(buf), "the slice preconditioner would need %.1f GB (limit %.1f GB)",
                 (double)best * sizeof(double) / 1e9, max_bytes / 1e9);
        why = buf;
        return false;
    }
    if (last_axes != best_axes) layout(best_axes);

    // Assemble every block and factorize it in place.
    const long long nblk = (long long)P.band.size();
    P.factor.assign(best, 0.0);
    P.work.assign(n, 0.0);
    std::vector<char> ok(nblk, 1);
    CZAR_PARALLEL_FOR(n, guided)
    for (long long k = 0; k < nblk; k++) {
        const long long s = P.start[k];
        const int m = (int)(P.start[k + 1] - s), bw = P.band[k];
        double *L = &P.factor[P.fstart[k]];
        // Rows of -L: the diagonal sums all edge weights (self-edges of one-node periodic axes are
        // skipped), the lower band holds minus the in-block ones.
        for (int i = 0; i < m; i++) {
            const int u = P.order[s + i];
            double *row = L + (long long)i * bw + bw;
            for (int d = 0; d < dim; d++)
                for (int side = 0; side < 2; side++) {
                    const long long e = ((long long)u * dim + d) * 2 + side;
                    const int v = op.nbr[e];
                    if (v < 0 || v == u) continue;
                    row[i] += op.wgt[e];
                    if (!weak[d] && loc[v] < i) row[loc[v]] -= op.wgt[e];
                }
        }
        // Banded Cholesky, row by row.
        for (int i = 0; i < m && ok[k]; i++) {
            double *row = L + (long long)i * bw + bw;
            const int j0 = std::max(0, i - bw);
            for (int j = j0; j <= i; j++) {
                const double *rowj = L + (long long)j * bw + bw;
                double sum = row[j];
                for (int c = std::max(j0, j - bw); c < j; c++) sum -= row[c] * rowj[c];
                if (j < i) {
                    row[j] = sum / rowj[j];
                } else if (sum > 0.0) {
                    row[i] = std::sqrt(sum);
                } else {
                    ok[k] = 0;
                    break;
                }
            }
        }
    }
    for (long long k = 0; k < nblk; k++) {
        if (!ok[k]) {
            why = "a block of the slice preconditioner is not positive definite";
            return false;
        }
    }
    return true;
}

// Open running sum over one covered 1D segment; a fully covered periodic axis is closed as
// in Colvars.
static void integrate_1d_segment(const std::vector<double> &grad, const std::vector<bool> &in,
                                 int nb, double width, bool periodic,
                                 std::vector<double> &A, std::vector<bool> &mask)
{
    const int nn = periodic ? nb : nb + 1;
    int n_in = 0;
    for (int i = 0; i < nb; i++) if (in[i]) n_in++;
    if (n_in == nb) {
        colvars_integrate_1d(grad, nb, width, periodic, A);
        mask.assign(nn, true);
        return;
    }
    A.assign(nn, 0.0);
    mask.assign(nn, false);
    if (n_in == 0) return;
    int start = -1;
    for (int i = 0; i < nb && start < 0; i++) {
        const bool prev_in = periodic ? in[(i - 1 + nb) % nb] : (i > 0 && in[i - 1]);
        if (in[i] && !prev_in) start = i;
    }
    double sum = 0.0;
    int node = start;
    A[node] = 0.0;
    mask[node] = true;
    for (int k = 0; k < nb; k++) {
        const int c = periodic ? (start + k) % nb : start + k;
        if (c >= nb || !in[c]) break;
        sum += grad[c] * width;
        node = periodic ? (c + 1) % nn : c + 1;
        A[node] = sum;
        mask[node] = true;
    }
}

// Automatic CG cap: 10 iterations per node, at least 10000 (the Colvars default).
static int auto_cg_iterations(const Meta &meta, const std::vector<int> &nb)
{
    long long nodes = 1;
    for (int d = 0; d < meta.dim; d++) nodes *= meta.periodic[d] ? nb[d] : nb[d] + 1;
    const long long cap = std::max(10000LL, 10 * nodes);
    return (int)std::min(cap, 2000000000LL);
}

// Integrate the bin gradient with Colvars' discretization over the domain bins (natural
// boundary at the domain edge; nodes outside are nan).  Each island has its own constant: only
// the largest is integrated unless all_components (each then zeroed at its own minimum).
// literal: every bin enters (zero gradient outside the domain), with plain CG, as in Colvars.
static IntegrateInfo integrate_colvars(const Meta &meta,
                                       const std::vector<double> &bin_grad,
                                       std::vector<bool> &bin_allowed,
                                       const std::vector<int> &nb,
                                       const std::vector<double> &w,
                                       int cg_maxiter, double cg_tol,
                                       bool all_components, bool literal, bool precond_auto,
                                       bool verbose,
                                       std::vector<double> &A,
                                       std::vector<bool> &node_mask,
                                       std::vector<double> &grad_used)
{
    const int dim = meta.dim;
    if (cg_maxiter <= 0) cg_maxiter = auto_cg_iterations(meta, nb);
    IntegrateInfo info;
    info.ncomp = 0;
    info.n_integrated = 0;
    info.n_dropped = 0;
    info.cg_iterations = 0;
    info.cg_error = 0.0;
    info.cg_converged = true;
    info.cg_precond = "none";

    std::vector<int> nn(dim);
    long long nt = 1, nbins = 1;
    for (int d = 0; d < dim; d++) {
        nn[d] = meta.periodic[d] ? nb[d] : nb[d] + 1;
        nt *= nn[d];
        nbins *= nb[d];
    }
    A.assign(nt, 0.0);
    node_mask.assign(nt, false);
    grad_used.assign(nbins * dim, 0.0);

    long long n_domain = 0;
    for (long long b = 0; b < nbins; b++) if (bin_allowed[b]) n_domain++;
    if (n_domain == 0) {
        fprintf(stderr, "WARNING: no bins in the integration domain; nothing to integrate.\n"
                "         The density is below the threshold everywhere: lower --min-weight or -m.\n");
        return info;
    }
    std::vector<int> comp_of;
    std::vector<long long> comp_size;
    info.ncomp = label_components(bin_allowed, nb, meta.periodic, comp_of, comp_size);

    if (literal) {
        // Every bin of the domain, all islands, zero gradient elsewhere, full grid.
        for (long long b = 0; b < nbins; b++)
            if (bin_allowed[b])
                for (int d = 0; d < dim; d++) grad_used[b * dim + d] = bin_grad[b * dim + d];
        if (dim == 1) {
            colvars_integrate_1d(grad_used, nb[0], w[0], meta.periodic[0], A);
        } else {
            std::vector<double> div;
            poisson_divergence(grad_used, nb, nn, w, meta.periodic, div);
            // Colvars' operator is the compact Laplacian with every bin in.
            const std::vector<bool> all_in(nbins, true);
            std::vector<bool> all_nodes;
            island_node_mask(all_in, nb, nn, meta.periodic, all_nodes);
            CompactLaplacian op;
            {
                std::vector<double> wminus, wplus;
                cell_edge_weights(all_in, nb, nn, w, meta.periodic, wminus, wplus);
                compact_laplacian(all_nodes, nn, meta.periodic, wminus, wplus, op);
            }
            poisson_cg(div, A, cg_tol, cg_maxiter, info.cg_iterations, info.cg_error,
                       [&](const std::vector<double> &x, std::vector<double> &y) {
                           compact_atimes(op, x, y); });
        }
        node_mask.assign(nt, true);
        double amin = 1e300;
        for (long long n = 0; n < nt; n++) if (A[n] < amin) amin = A[n];
        for (long long n = 0; n < nt; n++) A[n] -= amin;
        info.n_integrated = n_domain;
        if (n_domain < nbins) {
            const double pct = 100.0 * (double)(nbins - n_domain) / (double)nbins;
            fprintf(stderr, "  %s: --colvars-literal: %lld of %lld bins (%.1f%%) lie outside "
                    "the integration\n           domain and are integrated with a zero "
                    "gradient over the full grid,\n           as Colvars does for empty bins.\n",
                    pct >= 10.0 ? "WARNING" : "NOTE", nbins - n_domain, nbins, pct);
        }
        info.cg_converged = (dim == 1) || (info.cg_error <= cg_tol);
        if (!info.cg_converged)
            fprintf(stderr, "  WARNING: Poisson integration did not converge to %g in %d "
                    "iterations (error %g), as Colvars would warn; raise --cg-iter.\n",
                    cg_tol, cg_maxiter, info.cg_error);
        return info;
    }

    int largest = 0;
    for (int c = 1; c < info.ncomp; c++)
        if (comp_size[c] > comp_size[largest]) largest = c;
    if (info.ncomp > 1) {
        fprintf(stderr, "  WARNING: the integration domain is split into %d disconnected "
                "islands (bins:", info.ncomp);
        for (int c = 0; c < info.ncomp; c++) fprintf(stderr, " %lld", comp_size[c]);
        fprintf(stderr, ").\n           The gradient field cannot place one island relative to "
                "another, so their\n           free-energy offsets are UNDEFINED.  ");
        if (!all_components)
            fprintf(stderr, "Integrating only the largest island\n"
                    "           (%lld bins); the others are written as nan.  Sample the gap "
                    "to connect\n           them, or pass --all-components to integrate each "
                    "island separately.\n", comp_size[largest]);
        else
            fprintf(stderr, "Integrating each island separately\n"
                    "           (--all-components): every island is shifted to ITS OWN minimum, so\n"
                    "           differences between islands in this output are meaningless.\n");
    }

    // Preconditioner, the same for every island.
    std::vector<bool> weak;
    const bool slices = dim >= 2 && precond_auto && weak_axes(w, weak);
    std::string slice_name;
    if (slices) {
        std::string axes;
        int nstrong = 0;
        for (int d = 0; d < dim; d++)
            if (!weak[d]) axes += (nstrong++ ? ",z" : "z") + std::to_string(d);
        slice_name = "block Jacobi, exact solves on " + axes
                   + (nstrong == 1 ? " lines" : " planes");
    }

    // Solve one island: node values, mask and the preconditioner used.
    auto solve = [&](int island, std::vector<double> &Aout, std::vector<bool> &mask_out,
                     int &iters, double &err, std::string &precond) {
        std::vector<double> g(nbins * dim, 0.0);
        std::vector<bool> in(nbins, false);
        for (long long b = 0; b < nbins; b++) {
            if (comp_of[b] != island) continue;
            in[b] = true;
            for (int d = 0; d < dim; d++) g[b * dim + d] = bin_grad[b * dim + d];
        }
        iters = 0;
        err = 0.0;
        precond = "none";
        if (dim == 1) {
            integrate_1d_segment(g, in, nb[0], w[0], meta.periodic[0], Aout, mask_out);
        } else {
            island_node_mask(in, nb, nn, meta.periodic, mask_out);
            CompactLaplacian op;
            {
                std::vector<double> wminus, wplus;
                cell_edge_weights(in, nb, nn, w, meta.periodic, wminus, wplus);
                compact_laplacian(mask_out, nn, meta.periodic, wminus, wplus, op);
            }
            std::vector<double> bc(op.n), xc(op.n, 0.0);
            {
                std::vector<double> div;
                poisson_divergence(g, nb, nn, w, meta.periodic, div);
                for (long long u = 0; u < op.n; u++) bc[u] = div[op.node[u]];
            }
            SlicePreconditioner P;
            bool use_slices = false;
            if (slices) {
                std::string why;
                use_slices = build_slice_preconditioner(op, nn, meta.periodic, weak,
                                                        PRECOND_MAX_BYTES, P, why);
                if (use_slices) {
                    precond = slice_name;
                    if (verbose) {
                        int bw = 0;
                        for (size_t k = 0; k < P.band.size(); k++) bw = std::max(bw, P.band[k]);
                        printf("  Slice preconditioner: %d blocks, half bandwidth up to %d, "
                               "factor %.0f MB\n", (int)P.band.size(), bw,
                               (double)P.factor.size() * sizeof(double) / 1e6);
                    }
                } else {
                    P = SlicePreconditioner();
                    fprintf(stderr, "  NOTE: %s; using the plain conjugate gradient.\n",
                            why.c_str());
                }
            }
            poisson_cg(bc, xc, cg_tol, cg_maxiter, iters, err,
                       [&](const std::vector<double> &x, std::vector<double> &y) {
                           compact_atimes(op, x, y); },
                       use_slices ? &P : NULL);
            Aout.assign(nt, 0.0);
            for (long long u = 0; u < op.n; u++) Aout[op.node[u]] = xc[u];
        }
        // Shift so the minimum over the nodes of the island is zero.
        double amin = 1e300;
        for (long long n = 0; n < nt; n++) if (mask_out[n] && Aout[n] < amin) amin = Aout[n];
        if (amin < 1e300) for (long long n = 0; n < nt; n++) Aout[n] -= amin;
        for (long long b = 0; b < nbins; b++)
            if (in[b]) for (int d = 0; d < dim; d++) grad_used[b * dim + d] = g[b * dim + d];
    };

    if (!all_components || info.ncomp == 1) {
        int iters = 0;
        double err = 0.0;
        solve(largest, A, node_mask, iters, err, info.cg_precond);
        info.cg_iterations = iters;
        info.cg_error = err;
        info.n_integrated = comp_size[largest];
        info.n_dropped = n_domain - comp_size[largest];
        for (long long b = 0; b < nbins; b++)
            if (bin_allowed[b] && comp_of[b] != largest) bin_allowed[b] = false;
    } else {
        std::vector<double> Ac;
        std::vector<bool> mc;
        std::string precond;
        bool mixed = false;
        for (int c = 0; c < info.ncomp; c++) {
            int iters = 0;
            double err = 0.0;
            solve(c, Ac, mc, iters, err, precond);
            for (long long n = 0; n < nt; n++)
                if (mc[n]) { A[n] = Ac[n]; node_mask[n] = true; }
            if (iters > info.cg_iterations) info.cg_iterations = iters;
            if (err > info.cg_error) info.cg_error = err;
            if (c == 0) info.cg_precond = precond;
            else if (precond != info.cg_precond) mixed = true;
            if (verbose)
                printf("  island %d: %lld bins, %d CG iterations, error %.3g\n",
                       c, comp_size[c], iters, err);
            info.n_integrated += comp_size[c];
        }
        if (mixed) info.cg_precond = slice_name + " (plain on some islands, see NOTE)";
    }
    if (verbose || n_domain < nbins)
        printf("  Integration domain: %lld of %lld bins (%.1f%%)\n", n_domain, nbins,
               100.0 * (double)n_domain / (double)nbins);
    if (info.n_dropped > 0)
        printf("  %lld of those bins belong to smaller islands and are left out (nan)\n",
               info.n_dropped);
    info.cg_converged = (dim == 1) || (info.cg_error <= cg_tol);
    if (!info.cg_converged)
        fprintf(stderr, "  WARNING: Poisson integration did not converge to %g in %d "
                "iterations (error %g), as Colvars would warn; raise --cg-iter.\n",
                cg_tol, cg_maxiter, info.cg_error);
    return info;
}

// Write the integrated bin gradient in Colvars .grad format (zero outside the integrated region).
static bool write_colvars_grad(const char *path, const Meta &meta,
                               const std::vector<int> &nb, const std::vector<double> &w,
                               const std::vector<double> &grad)
{
    FILE *f = fopen(path, "w");
    if (!f) { fprintf(stderr, "ERROR: cannot open %s for writing\n", path); g_write_failures++; return false; }
    const int dim = meta.dim;
    fprintf(f, "# %d\n", dim);
    for (int d = 0; d < dim; d++)
        fprintf(f, "# %.17g %.17g %d %d\n", meta.domMin[d], w[d], nb[d],
                meta.periodic[d] ? 1 : 0);
    long long nbins = 1;
    for (int d = 0; d < dim; d++) nbins *= nb[d];
    std::vector<int> ix(dim);
    for (long long b = 0; b < nbins; b++) {
        long long t = b;
        for (int d = dim - 1; d >= 0; d--) { ix[d] = (int)(t % nb[d]); t /= nb[d]; }
        for (int d = 0; d < dim; d++)
            fprintf(f, " %.17g", meta.domMin[d] + (ix[d] + 0.5) * w[d]);
        for (int d = 0; d < dim; d++) fprintf(f, " %.17g", grad[b * dim + d]);
        fprintf(f, "\n");
        if (dim >= 2 && ix[dim - 1] == nb[dim - 1] - 1) fprintf(f, "\n");
    }
    return close_checked(f, path);
}

// Gradient at the bin centers between the output nodes (czar_on_grid, domain shifted half a bin).
static bool czar_on_bins(const Meta &meta, const std::vector<Kernel> &kernels,
                         const std::vector<int> &node_sizes, double nsigma,
                         const std::vector<bool> &ti_dim, double minpop, double min_weight,
                         double support, bool verbose,
                         std::vector<double> &bin_grad, std::vector<bool> &bin_allowed,
                         std::vector<int> &nb, std::vector<double> &w)
{
    const int dim = meta.dim;
    Meta bm = meta;
    std::vector<int> bin_points(dim);
    for (int d = 0; d < dim; d++) {
        const double range = meta.domMax[d] - meta.domMin[d];
        if (meta.periodic[d]) {
            const double h = range / node_sizes[d];
            bin_points[d] = node_sizes[d];
            bm.domMin[d] = meta.domMin[d] + 0.5 * h;
            bm.domMax[d] = meta.domMax[d] + 0.5 * h;
        } else {
            if (node_sizes[d] < 3) {
                fprintf(stderr, "ERROR: non-periodic axis %d needs at least 3 grid points "
                        "(2 bins) for the Poisson integration; pass -g 3 or more.\n", d);
                return false;
            }
            const double h = range / (node_sizes[d] - 1);
            bin_points[d] = node_sizes[d] - 1;
            bm.domMin[d] = meta.domMin[d] + 0.5 * h;
            bm.domMax[d] = meta.domMax[d] - 0.5 * h;
        }
    }
    std::vector<double> ptilde, gmin, gmax;
    if (!czar_on_grid(bm, kernels, bin_points, nsigma, ti_dim, ptilde, bin_grad, nb,
                      gmin, gmax, w, bin_allowed, minpop, min_weight, support, verbose))
        return false;
    return true;
}



// ===========================================================================
// Neural-network integration (above three axes by default; --method nn from two)
// ===========================================================================
// A(z) is a multilayer perceptron whose gradient is fitted by least squares to CZAR targets at
// the kernel centers: by default each kernel's own mean force plus the density term, weighted by
// Nk, with early stopping (--nn-target nw: the Nadaraya-Watson gradient, equal weights).  Inputs
// are u = 2 pi (z - zmin)/period as (cos u, sin u) on periodic axes, 2 (z - mid)/range otherwise;
// SiLU layers, Adam with a cosine schedule.  Fixed seeds and fixed-order block sums make the
// result independent of the thread count; the AVX2 clone of the hot loops may differ in the
// last bits.

// The automatic route uses the network from NN_AUTO_MIN_DIM axes; --method nn is accepted from NN_MIN_DIM.
static const int NN_AUTO_MIN_DIM = 4;
static const int NN_MIN_DIM = 2;
static const double NN_PI = 3.14159265358979323846;
static const int NN_MIN_POINTS = 50;    // fewer fit points than this: no fit

#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__)
#define CZAR_NN_HOT __attribute__((target_clones("arch=x86-64-v3", "default")))
#else
#define CZAR_NN_HOT
#endif

struct NNConfig {
    int width;                 // units per hidden layer
    int depth;                 // hidden layers
    int steps;                 // Adam steps
    int batch;                 // points per step
    double lr, lr_min;         // cosine schedule from lr to lr_min
    double val_frac;           // held-out fraction
    unsigned long long seed;
    int es_every;              // early stopping: held-out residual every es_every steps, best weights kept (0 = off)
    bool own_mu;               // network: fit each kernel's own mean force (+ the CZAR density term), not the kernel average
    std::vector<std::vector<int> > marg;   // extra marginals (--marg), network route
    // Defaults: 256 x 4, 10000 steps of 4096 points, lr 2e-3, early stopping every 250 steps.
    NNConfig() : width(256), depth(4), steps(10000), batch(4096), lr(2e-3), lr_min(1e-5),
                 val_frac(0.1), seed(1), es_every(250), own_mu(true) {}
};

// ---------------------------------------------------------------------------
// k-d tree over the kernel centers (minimum image on periodic axes).  A node is pruned only
// when every kernel in it is beyond its own cutoff.
struct KernelTree {
    int dim = 0, nk = 0;
    double cut2 = 16.0;
    std::vector<double> c, isg2, w, mu;          // per kernel (dim values, or one for w)
    std::vector<char> periodic;
    std::vector<double> period, reach, lo;         // reach: largest cutoff per axis (tree splits); lo: domain start
    std::vector<int> perm;                        // tree order -> kernel index
    std::vector<double> nreach;                   // per node and axis: largest cutoff of its kernels (pruning)
    std::vector<int> nlo, nhi, nleft, nright;     // node ranges in tree order, children
    std::vector<double> bmin, bmax;               // node boxes, dim per node
    static const int LEAF = 16;

    void build(const Meta &meta, const std::vector<Kernel> &kernels, double nsigma) {
        dim = meta.dim; nk = (int)kernels.size(); cut2 = nsigma * nsigma;
        periodic.assign(dim, 0); period.assign(dim, 0.0); reach.assign(dim, 0.0); lo.assign(dim, 0.0);
        for (int d = 0; d < dim; d++) {
            lo[d] = meta.domMin[d];
            if (meta.periodic[d]) { periodic[d] = 1; period[d] = meta.domMax[d] - meta.domMin[d]; }
        }
        c.resize((size_t)nk * dim); isg2.resize((size_t)nk * dim); mu.resize((size_t)nk * dim);
        w.resize(nk);
        for (int k = 0; k < nk; k++) {
            const Kernel &K = kernels[k];
            double a = 1.0;
            for (int d = 0; d < dim; d++) {
                double x = K.center[d];
                if (periodic[d])   // centers inside the domain, so boxes are intervals of it
                    x = meta.domMin[d] + std::fmod(std::fmod(x - meta.domMin[d], period[d]) + period[d], period[d]);
                c[(size_t)k * dim + d] = x;
                isg2[(size_t)k * dim + d] = 1.0 / (K.sigma[d] * K.sigma[d] + 1e-300);
                mu[(size_t)k * dim + d] = K.mu[d];
                reach[d] = std::max(reach[d], nsigma * K.sigma[d]);
                a *= meta.sigma0[d] / (K.sigma[d] + 1e-300);
            }
            w[k] = K.Nk * a;
        }
        perm.resize(nk);
        for (int k = 0; k < nk; k++) perm[k] = k;
        nlo.clear(); nhi.clear(); nleft.clear(); nright.clear(); bmin.clear(); bmax.clear(); nreach.clear();
        if (nk > 0) build_node(0, nk);
    }

    int build_node(int lo, int hi) {
        const int id = (int)nlo.size();
        nlo.push_back(lo); nhi.push_back(hi); nleft.push_back(-1); nright.push_back(-1);
        bmin.resize(bmin.size() + dim); bmax.resize(bmax.size() + dim); nreach.resize(nreach.size() + dim);
        int split = 0; double spread = -1.0;
        const double sq = std::sqrt(cut2);
        for (int d = 0; d < dim; d++) {
            double a = 1e300, b = -1e300, iv = 1e300;
            for (int i = lo; i < hi; i++) {
                const int k = perm[i];
                const double x = c[(size_t)k * dim + d];
                a = std::min(a, x); b = std::max(b, x); iv = std::min(iv, isg2[(size_t)k * dim + d]);
            }
            bmin[(size_t)id * dim + d] = a; bmax[(size_t)id * dim + d] = b;
            // Largest cutoff of the node's kernels on axis d, rounded outward (conservative).
            nreach[(size_t)id * dim + d] = sq / std::sqrt(iv) * (1.0 + 1e-12);
            const double s = (b - a) / (reach[d] > 0 ? reach[d] : 1.0);
            if (s > spread) { spread = s; split = d; }
        }
        if (hi - lo <= LEAF) return id;
        const int mid = (lo + hi) / 2;
        const int sd = split;
        std::nth_element(perm.begin() + lo, perm.begin() + mid, perm.begin() + hi,
                         [&](int x, int y) { return c[(size_t)x * dim + sd] < c[(size_t)y * dim + sd]; });
        const int l = build_node(lo, mid);
        const int r = build_node(mid, hi);
        nleft[id] = l; nright[id] = r;
        return id;
    }

    // Scaled squared distance from a canonical q to the node box (0 inside).
    double box_dist(int id, const double *q) const {
        double s = 0.0;
        const double *rn = &nreach[(size_t)id * dim];
        for (int d = 0; d < dim; d++) {
            const double a = bmin[(size_t)id * dim + d], b = bmax[(size_t)id * dim + d];
            double gap;
            if (periodic[d]) {
                double t = q[d] - a;
                if (t < 0) t += period[d];
                gap = (t <= b - a) ? 0.0 : std::min(t - (b - a), period[d] - t);
            } else {
                gap = (q[d] < a) ? a - q[d] : (q[d] > b ? q[d] - b : 0.0);
            }
            if (gap > 0) { const double g = gap / rn[d]; s += g * g; if (s >= 1.0) return s; }
        }
        return s;
    }
    // q with periodic coordinates wrapped into [lo, lo + period) (q itself if already there).
    const double *canon(const double *q, double *qc) const {
        bool in = true;
        for (int d = 0; d < dim && in; d++)
            if (periodic[d] && !(q[d] >= lo[d] && q[d] < lo[d] + period[d])) in = false;
        if (in) return q;
        for (int d = 0; d < dim; d++) {
            double x = q[d];
            if (periodic[d]) {
                x = lo[d] + std::fmod(x - lo[d], period[d]);
                if (x < lo[d]) x += period[d];
                if (x >= lo[d] + period[d]) x -= period[d];
            }
            qc[d] = x;
        }
        return qc;
    }
    // Minimum image for canonical q and c, with the half-period ties of t - P round(t/P).
    static inline double min_image(double t, double P) {
        const double r = t / P;
        if (r >= 0.5) return t - P;
        if (r <= -0.5) return t + P;
        return t;
    }

    // True if at least one kernel reaches q within its cutoff.
    bool covered(const double *q0) const {
        if (nk == 0) return false;
        double qc[64]; const double *q = canon(q0, qc);
        int stack[128]; int sp = 0; stack[sp++] = 0;
        while (sp > 0) {
            const int id = stack[--sp];
            if (box_dist(id, q) >= 1.0) continue;
            if (nleft[id] >= 0) { stack[sp++] = nleft[id]; stack[sp++] = nright[id]; continue; }
            for (int i = nlo[id]; i < nhi[id]; i++) {
                const int k = perm[i];
                const double *ck = &c[(size_t)k * dim], *ik = &isg2[(size_t)k * dim];
                double e = 0.0; bool over = false;
                for (int d = 0; d < dim; d++) {
                    double t = q[d] - ck[d];
                    if (periodic[d]) t = min_image(t, period[d]);
                    e += t * t * ik[d];
                    if (e >= cut2) { over = true; break; }
                }
                if (!over) return true;
            }
        }
        return false;
    }

    // f(k) for every kernel whose cutoff contains q, skipping subtrees where skip(id).
    template <class S, class F> void for_covering_skip(const double *q0, S skip, F f) const {
        if (nk == 0) return;
        double qc[64]; const double *q = canon(q0, qc);
        int stack[128]; int sp = 0; stack[sp++] = 0;
        while (sp > 0) {
            const int id = stack[--sp];
            if (box_dist(id, q) >= 1.0 || skip(id)) continue;
            if (nleft[id] >= 0) { stack[sp++] = nleft[id]; stack[sp++] = nright[id]; continue; }
            for (int i = nlo[id]; i < nhi[id]; i++) {
                const int k = perm[i];
                const double *ck = &c[(size_t)k * dim], *ik = &isg2[(size_t)k * dim];
                double e = 0.0; bool over = false;
                for (int d = 0; d < dim; d++) {
                    double t = q[d] - ck[d];
                    if (periodic[d]) t = min_image(t, period[d]);
                    e += t * t * ik[d];
                    if (e >= cut2) { over = true; break; }
                }
                if (!over) f(k);
            }
        }
    }

    // True if the open cutoff ellipsoids (semi-axes a, b; centers dz apart) intersect: they are
    // disjoint iff h(l) = sum dz^2 l(1-l) / (a^2 l + b^2 (1-l)) reaches 1 on (0, 1).  h is concave
    // (golden section); sum dz^2/(a+b)^2 < 1 and h(1/2) >= 1 are exact shortcuts.
    static bool cutoffs_overlap(int dim, const double *dz, const double *a, const double *b) {
        double up = 0.0, half = 0.0;
        for (int d = 0; d < dim; d++) {
            const double s = a[d] + b[d], t2 = dz[d] * dz[d];
            if (t2 >= s * s) return false;            // one axis alone keeps them apart
            up += t2 / (s * s); half += t2 / (2.0 * (a[d] * a[d] + b[d] * b[d]));
        }
        if (up < 1.0) return true;
        if (half >= 1.0) return false;
        auto h = [&](double l) {
            double v = 0.0;
            for (int d = 0; d < dim; d++) v += dz[d] * dz[d] * l * (1.0 - l) / (a[d] * a[d] * l + b[d] * b[d] * (1.0 - l));
            return v;
        };
        const double g = 0.5 * (std::sqrt(5.0) - 1.0);
        double lo_ = 0.0, hi_ = 1.0, x1 = hi_ - g * (hi_ - lo_), x2 = lo_ + g * (hi_ - lo_);
        double f1 = h(x1), f2 = h(x2);
        for (int it = 0; it < 200 && hi_ - lo_ > 1e-15; it++) {
            if (f1 >= 1.0 || f2 >= 1.0) return false;
            if (f1 < f2) { lo_ = x1; x1 = x2; f1 = f2; x2 = lo_ + g * (hi_ - lo_); f2 = h(x2); }
            else         { hi_ = x2; x2 = x1; f2 = f1; x1 = hi_ - g * (hi_ - lo_); f1 = h(x1); }
        }
        return std::max(f1, f2) < 1.0;
    }

    // f(k) for every kernel k != i with want(k) whose cutoff region overlaps that of i.  A node is
    // pruned when a gap reaches a_d + R_d or sum (gap_d/(a_d + R_d))^2 reaches 2, which
    // overlapping regions never do.
    template <class W, class F> void for_overlapping(int i, W want, F f) const {
        if (nk == 0) return;
        const double sq = std::sqrt(cut2);
        double ai[64], ak[64], dz[64];
        const double *ci = &c[(size_t)i * dim];
        for (int d = 0; d < dim; d++) ai[d] = sq / std::sqrt(isg2[(size_t)i * dim + d]);
        int stack[128]; int sp = 0; stack[sp++] = 0;
        while (sp > 0) {
            const int id = stack[--sp];
            bool skip = false; double s = 0.0;
            for (int d = 0; d < dim && !skip; d++) {
                const double a = bmin[(size_t)id * dim + d], b = bmax[(size_t)id * dim + d];
                double gap;
                if (periodic[d]) {
                    double t = ci[d] - a;
                    if (t < 0) t += period[d];
                    gap = (t <= b - a) ? 0.0 : std::min(t - (b - a), period[d] - t);
                } else {
                    gap = (ci[d] < a) ? a - ci[d] : (ci[d] > b ? ci[d] - b : 0.0);
                }
                const double S = ai[d] + nreach[(size_t)id * dim + d];
                if (gap >= S) skip = true;
                else { s += (gap / S) * (gap / S); if (s >= 2.0) skip = true; }
            }
            if (skip) continue;
            if (nleft[id] >= 0) { stack[sp++] = nleft[id]; stack[sp++] = nright[id]; continue; }
            for (int j = nlo[id]; j < nhi[id]; j++) {
                const int k = perm[j];
                if (k == i || !want(k)) continue;
                const double *ck = &c[(size_t)k * dim];
                for (int d = 0; d < dim; d++) {
                    double t = ck[d] - ci[d];
                    if (periodic[d]) t = min_image(t, period[d]);
                    dz[d] = t; ak[d] = sq / std::sqrt(isg2[(size_t)k * dim + d]);
                }
                if (cutoffs_overlap(dim, dz, ai, ak)) f(k);
            }
        }
    }

    // Sums over kernels within their cutoff (use[k] != 0 if given): S = sum w G, Smu = sum w G mu,
    // Sd = sum w G (q - c)/sigma^2; sums_density omits Smu.
    void sums(const double *q, const char *use, double &S, double *Smu, double *Sd) const {
        sums_impl<true>(q, use, S, Smu, Sd);
    }
    void sums_density(const double *q, const char *use, double &S, double *Sd) const {
        sums_impl<false>(q, use, S, NULL, Sd);
    }
    template <bool MU>
    void sums_impl(const double *q0, const char *use, double &S, double *Smu, double *Sd) const {
        S = 0.0;
        for (int d = 0; d < dim; d++) { if (MU) Smu[d] = 0.0; Sd[d] = 0.0; }
        if (nk == 0) return;
        double qc[64]; const double *q = canon(q0, qc);
        int stack[128]; int sp = 0; stack[sp++] = 0;
        double dz[64];
        while (sp > 0) {
            const int id = stack[--sp];
            if (box_dist(id, q) >= 1.0) continue;
            if (nleft[id] >= 0) { stack[sp++] = nleft[id]; stack[sp++] = nright[id]; continue; }
            for (int i = nlo[id]; i < nhi[id]; i++) {
                const int k = perm[i];
                if (use && !use[k]) continue;
                const double *ck = &c[(size_t)k * dim], *ik = &isg2[(size_t)k * dim];
                double e = 0.0; bool over = false;
                for (int d = 0; d < dim; d++) {
                    double t = q[d] - ck[d];
                    if (periodic[d]) t = min_image(t, period[d]);
                    dz[d] = t; e += t * t * ik[d];
                    if (e >= cut2) { over = true; break; }
                }
                if (over) continue;
                const double g = w[k] * std::exp(-0.5 * e);
                S += g;
                if (MU) {
                    const double *mk = &mu[(size_t)k * dim];
                    for (int d = 0; d < dim; d++) { Smu[d] += g * mk[d]; Sd[d] += g * dz[d] * ik[d]; }
                } else {
                    for (int d = 0; d < dim; d++) Sd[d] += g * dz[d] * ik[d];
                }
            }
        }
    }
};

// CZAR gradient and density at points, with analytic d ln ptilde; nan where no kernel reaches.
static void czar_at_points(const KernelTree &tree, const Meta &meta, const std::vector<bool> &ti_dim,
                           const std::vector<double> &pts, const char *use,
                           std::vector<double> &grad, std::vector<double> &ptilde,
                           const double *own_mu = NULL)
{
    const int dim = meta.dim;
    const long long n = (long long)pts.size() / dim;
    grad.assign((size_t)n * dim, 0.0); ptilde.assign(n, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 256)
#endif
    for (long long i = 0; i < n; i++) {
        double S, Smu[64], Sd[64];
        if (own_mu) tree.sums_density(&pts[(size_t)i * dim], use, S, Sd);
        else tree.sums(&pts[(size_t)i * dim], use, S, Smu, Sd);
        ptilde[i] = S;
        for (int d = 0; d < dim; d++)
            grad[(size_t)i * dim + d] = (S > 0)
                ? (own_mu ? -own_mu[(size_t)i * dim + d] : -Smu[d] / S) + (ti_dim[d] ? 0.0 : meta.kT * Sd[d] / S)
                : std::nan("");
    }
}

// ---------------------------------------------------------------------------
// The network.
struct NNModel {
    int dim = 0, F = 0, W = 0, L = 0;
    std::vector<char> periodic;
    std::vector<double> zlo, zscale;    // u = zscale * (z - zlo)
    std::vector<int> fax;               // axis of each input feature
    std::vector<int> off_W, off_b;      // parameter offsets per layer
    int off_wo = 0, off_bo = 0, nparam = 0;
    std::vector<float> P;               // parameters: W_l (out x in), b_l, ..., w_out, b_out
    std::vector<float> Wt;              // transposed W_l (in x out), refreshed from P
    std::vector<int> off_Wt;
    double out_scale = 1.0;             // the network gives A / out_scale

    void init(const Meta &meta, int width, int depth) {
        dim = meta.dim; W = width; L = depth;
        periodic.assign(dim, 0); zlo.assign(dim, 0.0); zscale.assign(dim, 1.0); fax.clear();
        for (int d = 0; d < dim; d++) {
            const double range = meta.domMax[d] - meta.domMin[d];
            if (meta.periodic[d]) {
                periodic[d] = 1; zlo[d] = meta.domMin[d]; zscale[d] = 2.0 * NN_PI / range;
                fax.push_back(d); fax.push_back(d);
            } else {
                zlo[d] = 0.5 * (meta.domMin[d] + meta.domMax[d]); zscale[d] = 2.0 / range;
                fax.push_back(d);
            }
        }
        F = (int)fax.size();
        off_W.resize(L); off_b.resize(L); off_Wt.resize(L);
        int o = 0, ot = 0;
        for (int l = 0; l < L; l++) {
            const int in = (l == 0) ? F : W;
            off_W[l] = o; o += W * in; off_b[l] = o; o += W;
            off_Wt[l] = ot; ot += W * in;
        }
        off_wo = o; o += W; off_bo = o; o += 1; nparam = o;
        P.assign(nparam, 0.0f); Wt.assign(ot, 0.0f);
    }
    // PyTorch's default initialization: uniform in +-1/sqrt(fan_in), weights and biases.
    void randomize(unsigned long long seed) {
        std::mt19937_64 rng(seed);
        for (int l = 0; l <= L; l++) {
            const int in = (l == 0) ? F : W;
            const int out = (l == L) ? 1 : W;
            const double bound = 1.0 / std::sqrt((double)in);
            std::uniform_real_distribution<double> U(-bound, bound);
            const int ow = (l == L) ? off_wo : off_W[l], ob = (l == L) ? off_bo : off_b[l];
            for (int i = 0; i < out * in; i++) P[ow + i] = (float)U(rng);
            for (int i = 0; i < out; i++) P[ob + i] = (float)U(rng);
        }
        refresh();
    }
    void refresh() {
        for (int l = 0; l < L; l++) {
            const int in = (l == 0) ? F : W;
            const float *Wm = &P[off_W[l]]; float *T = &Wt[off_Wt[l]];
            for (int o = 0; o < W; o++)
                for (int i = 0; i < in; i++) T[(size_t)i * W + o] = Wm[(size_t)o * in + i];
        }
    }
    // Normalized coordinates, and input features with their derivatives in u.
    void encode(const double *z, double *u) const {
        for (int d = 0; d < dim; d++) u[d] = zscale[d] * (z[d] - zlo[d]);
    }
    void features(const double *u, float *x, float *J) const {
        int j = 0;
        for (int d = 0; d < dim; d++) {
            if (periodic[d]) {
                const double cs = std::cos(u[d]), sn = std::sin(u[d]);
                x[j] = (float)cs; J[j] = (float)(-sn); j++;
                x[j] = (float)sn; J[j] = (float)cs; j++;
            } else {
                x[j] = (float)u[d]; J[j] = 1.0f; j++;
            }
        }
    }
};

static inline float nn_sig(float z) { return 1.0f / (1.0f + std::exp(-z)); }

// Workspace for one block of up to B points.
struct NNWork {
    int B = 0;
    std::vector<float> X, J, xd, z, h, sp, spp, zd, hd, g1, g2, a1, a2, a3, a4;
    std::vector<double> r;   // residual per point and axis
    void alloc(const NNModel &m, int b) {
        B = b; const size_t bw = (size_t)b * m.W, bl = bw * m.L, bf = (size_t)b * m.F;
        X.resize(bf); J.resize(bf); xd.resize(bf);
        z.resize(bl); h.resize(bl); sp.resize(bl); spp.resize(bl); zd.resize(bl); hd.resize(bl);
        const size_t bm = (size_t)b * std::max(m.W, m.F);
        g1.resize(bm); g2.resize(bm); a1.resize(bm); a2.resize(bm); a3.resize(bm); a4.resize(bm);
        r.resize((size_t)b * m.dim);
    }
};

// C += op(A) B in 4 x 16 register tiles (GCC vector types).  Loads and stores are memcpy
// macros, so no vector value crosses a function boundary in the baseline build.
typedef float nn_v8 __attribute__((vector_size(32)));
#define NN_LD8(v, p) std::memcpy(&(v), (p), sizeof(nn_v8))
#define NN_ST8(p, v) std::memcpy((p), &(v), sizeof(nn_v8))
#define NN_ADD8(p, v) do { nn_v8 t_; NN_LD8(t_, (p)); t_ += (v); NN_ST8((p), t_); } while (0)
template <bool TA>
static inline __attribute__((always_inline))
void nn_gemm_body(int M, int N, int K, const float *A, int lda, const float *B, int ldb, float *C, int ldc)
{
    int n0 = 0;
    for (; n0 + 16 <= N; n0 += 16) {
        int m0 = 0;
        for (; m0 + 4 <= M; m0 += 4) {
            nn_v8 c00 = {}, c01 = {}, c10 = {}, c11 = {}, c20 = {}, c21 = {}, c30 = {}, c31 = {};
            for (int k = 0; k < K; k++) {
                const float *b = B + (size_t)k * ldb + n0;
                nn_v8 b0, b1; NN_LD8(b0, b); NN_LD8(b1, b + 8);
                float a0, a1, a2, a3;
                if (TA) { const float *ap = A + (size_t)k * lda + m0; a0 = ap[0]; a1 = ap[1]; a2 = ap[2]; a3 = ap[3]; }
                else { a0 = A[(size_t)m0 * lda + k]; a1 = A[(size_t)(m0 + 1) * lda + k];
                       a2 = A[(size_t)(m0 + 2) * lda + k]; a3 = A[(size_t)(m0 + 3) * lda + k]; }
                c00 += b0 * a0; c01 += b1 * a0;
                c10 += b0 * a1; c11 += b1 * a1;
                c20 += b0 * a2; c21 += b1 * a2;
                c30 += b0 * a3; c31 += b1 * a3;
            }
            float *c = C + (size_t)m0 * ldc + n0;
            NN_ADD8(c, c00); NN_ADD8(c + 8, c01); c += ldc;
            NN_ADD8(c, c10); NN_ADD8(c + 8, c11); c += ldc;
            NN_ADD8(c, c20); NN_ADD8(c + 8, c21); c += ldc;
            NN_ADD8(c, c30); NN_ADD8(c + 8, c31);
        }
        for (; m0 < M; m0++) {
            nn_v8 c0 = {}, c1 = {};
            for (int k = 0; k < K; k++) {
                const float a = TA ? A[(size_t)k * lda + m0] : A[(size_t)m0 * lda + k];
                const float *b = B + (size_t)k * ldb + n0;
                nn_v8 b0, b1; NN_LD8(b0, b); NN_LD8(b1, b + 8);
                c0 += b0 * a; c1 += b1 * a;
            }
            float *c = C + (size_t)m0 * ldc + n0;
            NN_ADD8(c, c0); NN_ADD8(c + 8, c1);
        }
    }
    if (n0 < N) {
        for (int m = 0; m < M; m++) {
            float *c = C + (size_t)m * ldc;
            for (int k = 0; k < K; k++) {
                const float a = TA ? A[(size_t)k * lda + m] : A[(size_t)m * lda + k];
                const float *b = B + (size_t)k * ldb;
                for (int j = n0; j < N; j++) c[j] += a * b[j];
            }
        }
    }
}
CZAR_NN_HOT
static void nn_gemm(int M, int N, int K, const float *A, int lda, const float *B, int ldb, float *C, int ldc)
{ nn_gemm_body<false>(M, N, K, A, lda, B, ldb, C, ldc); }
CZAR_NN_HOT
static void nn_gemm_t(int M, int N, int K, const float *A, int lda, const float *B, int ldb, float *C, int ldc)
{ nn_gemm_body<true>(M, N, K, A, lda, B, ldb, C, ldc); }

// Forward pass: stores z, h and (with derivs) SiLU', SiLU'' per layer.
static void nn_forward(const NNModel &m, NNWork &wk, int nb, float *out, bool derivs)
{
    const int W = m.W, L = m.L;
    for (int l = 0; l < L; l++) {
        const int in = (l == 0) ? m.F : W;
        const float *Hin = (l == 0) ? wk.X.data() : &wk.h[(size_t)(l - 1) * wk.B * W];
        float *Z = &wk.z[(size_t)l * wk.B * W], *H = &wk.h[(size_t)l * wk.B * W];
        float *S1 = &wk.sp[(size_t)l * wk.B * W], *S2 = &wk.spp[(size_t)l * wk.B * W];
        const float *b = &m.P[m.off_b[l]];
        for (int s = 0; s < nb; s++) std::copy(b, b + W, Z + (size_t)s * W);
        nn_gemm(nb, W, in, Hin, in, &m.Wt[m.off_Wt[l]], W, Z, W);
        const size_t ne = (size_t)nb * W;
        for (size_t e = 0; e < ne; e++) {
            const float zz = Z[e], sg = nn_sig(zz);
            H[e] = zz * sg;
            if (derivs) {
                S1[e] = sg * (1.0f + zz * (1.0f - sg));
                S2[e] = sg * (1.0f - sg) * (2.0f + zz * (1.0f - 2.0f * sg));
            }
        }
    }
    if (out) {
        const float *wo = &m.P[m.off_wo]; const float bo = m.P[m.off_bo];
        const float *H = &wk.h[(size_t)(L - 1) * wk.B * W];
        for (int s = 0; s < nb; s++) {
            float a = bo; const float *hh = H + (size_t)s * W;
            for (int o = 0; o < W; o++) a += wo[o] * hh[o];
            out[s] = a;
        }
    }
}

// Gradient of the output in u (after nn_forward with derivs).
static void nn_input_grad(const NNModel &m, NNWork &wk, int nb, double *gu)
{
    const int W = m.W, L = m.L, F = m.F;
    float *g = wk.g1.data(), *gn = wk.g2.data();
    const float *wo = &m.P[m.off_wo];
    for (int s = 0; s < nb; s++) std::copy(wo, wo + W, g + (size_t)s * W);
    for (int l = L - 1; l >= 0; l--) {
        const int in = (l == 0) ? F : W;
        const float *S1 = &wk.sp[(size_t)l * wk.B * W];
        const size_t ne = (size_t)nb * W;
        for (size_t e = 0; e < ne; e++) g[e] *= S1[e];                 // delta = g * SiLU'(z)
        std::fill(gn, gn + (size_t)nb * in, 0.0f);
        nn_gemm(nb, in, W, g, W, &m.P[m.off_W[l]], in, gn, in);       // W^T delta
        std::swap(g, gn);
    }
    for (int s = 0; s < nb; s++) {
        for (int d = 0; d < m.dim; d++) gu[(size_t)s * m.dim + d] = 0.0;
        for (int j = 0; j < F; j++)
            gu[(size_t)s * m.dim + m.fax[j]] += (double)g[(size_t)s * F + j] * wk.J[(size_t)s * F + j];
    }
}

// Parameter gradient of sum_s v_s . grad_u A(u_s) for fixed v (wk.r): a tangent pass along v,
// then a reverse pass (after nn_forward with derivs).
static void nn_param_grad(const NNModel &m, NNWork &wk, int nb, float *G)
{
    const int W = m.W, L = m.L, F = m.F, B = wk.B;
    const size_t ne = (size_t)nb * W;
    for (int s = 0; s < nb; s++)
        for (int j = 0; j < F; j++)
            wk.xd[(size_t)s * F + j] = wk.J[(size_t)s * F + j] * (float)wk.r[(size_t)s * m.dim + m.fax[j]];
    // tangent forward
    for (int l = 0; l < L; l++) {
        const int in = (l == 0) ? F : W;
        const float *Hd = (l == 0) ? wk.xd.data() : &wk.hd[(size_t)(l - 1) * B * W];
        float *ZD = &wk.zd[(size_t)l * B * W], *HD = &wk.hd[(size_t)l * B * W];
        const float *S1 = &wk.sp[(size_t)l * B * W];
        std::fill(ZD, ZD + ne, 0.0f);
        nn_gemm(nb, W, in, Hd, in, &m.Wt[m.off_Wt[l]], W, ZD, W);
        for (size_t e = 0; e < ne; e++) HD[e] = S1[e] * ZD[e];
    }
    // reverse: adjoints of the tangent (ahd) and primal (ah) activations
    float *ahd = wk.a1.data(), *ah = wk.a2.data(), *nhd = wk.a3.data(), *nh = wk.a4.data();
    const float *wo = &m.P[m.off_wo];
    {
        const float *HD = &wk.hd[(size_t)(L - 1) * B * W];
        float *gwo = G + m.off_wo;
        for (int s = 0; s < nb; s++) {
            const float *hh = HD + (size_t)s * W;
            for (int o = 0; o < W; o++) gwo[o] += hh[o];
            std::copy(wo, wo + W, ahd + (size_t)s * W);
        }
        std::fill(ah, ah + ne, 0.0f);
    }
    for (int l = L - 1; l >= 0; l--) {
        const int in = (l == 0) ? F : W;
        const float *S1 = &wk.sp[(size_t)l * B * W], *S2 = &wk.spp[(size_t)l * B * W];
        const float *ZD = &wk.zd[(size_t)l * B * W];
        const float *Hin = (l == 0) ? wk.X.data() : &wk.h[(size_t)(l - 1) * B * W];
        const float *Hdin = (l == 0) ? wk.xd.data() : &wk.hd[(size_t)(l - 1) * B * W];
        const float *Wm = &m.P[m.off_W[l]];
        float *gW = G + m.off_W[l], *gb = G + m.off_b[l];
        // in place: ahd becomes the adjoint of zd, ah the adjoint of z
        for (size_t e = 0; e < ne; e++) {
            const float a_hd = ahd[e];
            ahd[e] = a_hd * S1[e];
            ah[e] = ah[e] * S1[e] + a_hd * S2[e] * ZD[e];
        }
        nn_gemm_t(W, in, nb, ahd, W, Hdin, in, gW, in);      // dW += adj(zd)^T hd_in
        nn_gemm_t(W, in, nb, ah, W, Hin, in, gW, in);        //     + adj(z)^T h_in
        for (int s = 0; s < nb; s++) {
            const float *aps = ah + (size_t)s * W;
            for (int o = 0; o < W; o++) gb[o] += aps[o];
        }
        if (l > 0) {
            std::fill(nhd, nhd + ne, 0.0f); std::fill(nh, nh + ne, 0.0f);
            nn_gemm(nb, W, W, ahd, W, Wm, W, nhd, W);
            nn_gemm(nb, W, W, ah, W, Wm, W, nh, W);
            std::swap(ahd, nhd); std::swap(ah, nh);
        }
    }
}

// Network outputs (A / out_scale) at n points given in normalized coordinates.
static void nn_eval(const NNModel &m, const std::vector<double> &U, std::vector<float> &out,
                    std::vector<double> *gu = NULL)
{
    const int dim = m.dim; const long long n = (long long)U.size() / dim;
    out.assign(n, 0.0f);
    if (gu) gu->assign((size_t)n * dim, 0.0);
    const int B = 256; const long long nblk = (n + B - 1) / B;
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        NNWork wk; wk.alloc(m, B);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
        for (long long bi = 0; bi < nblk; bi++) {
            const long long s0 = bi * B; const int nb = (int)std::min<long long>(B, n - s0);
            for (int s = 0; s < nb; s++) m.features(&U[(size_t)(s0 + s) * dim], &wk.X[(size_t)s * m.F], &wk.J[(size_t)s * m.F]);
            nn_forward(m, wk, nb, &out[s0], gu != NULL);
            if (gu) nn_input_grad(m, wk, nb, &(*gu)[(size_t)s0 * dim]);
        }
    }
}

struct NNFitInfo {
    long long n_fit = 0, n_val = 0;
    double train_rms = 0, val_rms = 0, noise = -1, seconds = 0;
    int best_step = 0;          // with early stopping, the step whose weights were kept
};

// Fit the network to gradients G = dA/dz at points Z (the fit is in normalized coordinates).
static NNFitInfo nn_fit(NNModel &m, const Meta &meta, const NNConfig &cfg,
                        const std::vector<double> &Z, const std::vector<double> &G, bool verbose,
                        const std::vector<double> *Wpt = NULL, int es_every = 0)
{
    NNFitInfo info; const int dim = meta.dim;
    const long long n = (long long)Z.size() / dim;
    const time_t t0 = time(NULL);
    // Normalized coordinates and targets d A / d u = (d A / d z) / zscale.
    std::vector<double> U((size_t)n * dim), Y((size_t)n * dim);
    double ss = 0.0;
    for (long long i = 0; i < n; i++) {
        m.encode(&Z[(size_t)i * dim], &U[(size_t)i * dim]);
        for (int d = 0; d < dim; d++) {
            const double y = G[(size_t)i * dim + d] / m.zscale[d];
            Y[(size_t)i * dim + d] = y; ss += y * y;
        }
    }
    m.out_scale = std::sqrt(ss / std::max<long long>(1, n * dim));
    if (!(m.out_scale > 0)) m.out_scale = 1.0;
    for (size_t i = 0; i < Y.size(); i++) Y[i] /= m.out_scale;
    // Held-out split and inputs, fixed by the seed.
    std::mt19937_64 rng(czar_splitmix64(cfg.seed ^ 0x6e6e6669ULL));
    std::vector<long long> order(n);
    for (long long i = 0; i < n; i++) order[i] = i;
    std::shuffle(order.begin(), order.end(), rng);
    const long long nv = (long long)(cfg.val_frac * n);
    std::vector<long long> val(order.begin(), order.begin() + nv), trn(order.begin() + nv, order.end());
    info.n_fit = (long long)trn.size(); info.n_val = nv;
    std::vector<float> Xall((size_t)n * m.F), Jall((size_t)n * m.F);
    for (long long i = 0; i < n; i++) m.features(&U[(size_t)i * dim], &Xall[(size_t)i * m.F], &Jall[(size_t)i * m.F]);

    m.randomize(czar_splitmix64(cfg.seed));
    const int np = m.nparam;
    std::vector<double> master(m.P.begin(), m.P.end()), m1(np, 0.0), m2(np, 0.0);
    const int CH = 128;                                   // points per block
    const int nblk = std::max(1, (cfg.batch + CH - 1) / CH);
    const int batch = nblk * CH;
    std::vector<float> Gb((size_t)nblk * np);
    std::vector<double> lossb(nblk);
    std::vector<long long> pick(batch);
    std::uniform_int_distribution<long long> Upick(0, (long long)trn.size() - 1);
    const double b1 = 0.9, b2 = 0.999, eps = 1e-8;
    double b1t = 1.0, b2t = 1.0;
    const int report = std::max(1, cfg.steps / 4);
#ifdef _OPENMP
    const int nthr = omp_get_max_threads();
#else
    const int nthr = 1;
#endif
    std::vector<NNWork> work(nthr);
    for (int t = 0; t < nthr; t++) work[t].alloc(m, CH);
    // Residuals on a set of points (weighted with Wpt when given).
    auto rms_on = [&](const std::vector<long long> &ids) {
        if (ids.empty()) return 0.0;
        std::vector<double> Us(ids.size() * dim);
        for (size_t i = 0; i < ids.size(); i++)
            std::copy(&U[(size_t)ids[i] * dim], &U[(size_t)ids[i] * dim] + dim, &Us[i * dim]);
        std::vector<float> o; std::vector<double> gu;
        nn_eval(m, Us, o, &gu);
        double s = 0.0, ws = 0.0;
        for (size_t i = 0; i < ids.size(); i++) {
            const double wp = Wpt ? (*Wpt)[(size_t)ids[i]] : 1.0;
            for (int d = 0; d < dim; d++) {
                const double r = gu[i * dim + d] - Y[(size_t)ids[i] * dim + d]; s += wp * r * r;
            }
            ws += wp;
        }
        return std::sqrt(s / (ws * dim)) * m.out_scale;
    };
    double best_val = HUGE_VAL;
    std::vector<float> bestP;

    for (int step = 0; step < cfg.steps; step++) {
        for (int i = 0; i < batch; i++) pick[i] = trn[Upick(rng)];
        std::fill(Gb.begin(), Gb.end(), 0.0f);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
        for (int bi = 0; bi < nblk; bi++) {
#ifdef _OPENMP
            NNWork &wk = work[omp_get_thread_num()];
#else
            NNWork &wk = work[0];
#endif
            for (int s = 0; s < CH; s++) {
                const long long p = pick[(size_t)bi * CH + s];
                std::copy(&Xall[(size_t)p * m.F], &Xall[(size_t)p * m.F] + m.F, &wk.X[(size_t)s * m.F]);
                std::copy(&Jall[(size_t)p * m.F], &Jall[(size_t)p * m.F] + m.F, &wk.J[(size_t)s * m.F]);
            }
            nn_forward(m, wk, CH, NULL, true);
            nn_input_grad(m, wk, CH, wk.r.data());
            double l = 0.0;
            for (int s = 0; s < CH; s++) {
                const long long p = pick[(size_t)bi * CH + s];
                if (Wpt) {
                    const double wp = (*Wpt)[(size_t)p];
                    for (int d = 0; d < dim; d++) {
                        const double res = wk.r[(size_t)s * dim + d] - Y[(size_t)p * dim + d];
                        l += wp * res * res;
                        wk.r[(size_t)s * dim + d] = 2.0 * wp * res / batch;
                    }
                } else {
                    for (int d = 0; d < dim; d++) {
                        const double res = wk.r[(size_t)s * dim + d] - Y[(size_t)p * dim + d];
                        l += res * res;
                        wk.r[(size_t)s * dim + d] = 2.0 * res / batch;   // d loss / d grad
                    }
                }
            }
            lossb[bi] = l;
            nn_param_grad(m, wk, CH, &Gb[(size_t)bi * np]);
        }
        // Sum the blocks in order, then one Adam step on the master copy.
        const double lr = cfg.lr_min + 0.5 * (cfg.lr - cfg.lr_min) * (1.0 + std::cos(NN_PI * step / cfg.steps));
        b1t *= b1; b2t *= b2;
        CZAR_PARALLEL_FOR(np, static)
        for (int k = 0; k < np; k++) {
            double g = 0.0;
            for (int bi = 0; bi < nblk; bi++) g += Gb[(size_t)bi * np + k];
            m1[k] = b1 * m1[k] + (1 - b1) * g;
            m2[k] = b2 * m2[k] + (1 - b2) * g * g;
            const double mh = m1[k] / (1 - b1t), vh = m2[k] / (1 - b2t);
            master[k] -= lr * mh / (std::sqrt(vh) + eps);
            m.P[k] = (float)master[k];
        }
        m.refresh();
        if (es_every > 0 && nv > 0 && ((step + 1) % es_every == 0 || step + 1 == cfg.steps)) {
            const double v = rms_on(val);
            if (v < best_val) { best_val = v; bestP = m.P; info.best_step = step + 1; }
        }
        if (verbose && ((step + 1) % report == 0)) {
            double l = 0.0; for (int bi = 0; bi < nblk; bi++) l += lossb[bi];
            printf("    step %d: training rms %.3g (per component, normalized units)\n", step + 1,
                   std::sqrt(l / ((double)batch * dim)) * m.out_scale);
            fflush(stdout);
        }
    }
    if (!bestP.empty()) { m.P = bestP; m.refresh(); }
    else info.best_step = cfg.steps;
    info.train_rms = rms_on(trn); info.val_rms = rms_on(val);
    info.seconds = difftime(time(NULL), t0);
    return info;
}

// Split-half spread of the CZAR gradient at up to 20000 centers: rms difference of two random
// halves, over two, per component in normalized units.
static double czar_noise_floor(const KernelTree &tree, const Meta &meta, const std::vector<bool> &ti_dim,
                               const NNModel &m, unsigned long long seed)
{
    const int dim = meta.dim, nk = tree.nk;
    if (nk < 8) return -1.0;
    std::mt19937_64 rng(czar_splitmix64(seed ^ 0x6e6f697365ULL));
    std::vector<char> half(nk);
    for (int k = 0; k < nk; k++) half[k] = (char)(rng() & 1);
    std::vector<char> other(nk);
    for (int k = 0; k < nk; k++) other[k] = !half[k];
    const int ns = std::min(nk, 20000);
    std::vector<int> ids(nk);
    for (int k = 0; k < nk; k++) ids[k] = k;
    std::shuffle(ids.begin(), ids.end(), rng);
    std::vector<double> pts((size_t)ns * dim);
    for (int i = 0; i < ns; i++)
        std::copy(&tree.c[(size_t)ids[i] * dim], &tree.c[(size_t)ids[i] * dim] + dim, &pts[(size_t)i * dim]);
    std::vector<double> g1, g2, p1, p2;
    czar_at_points(tree, meta, ti_dim, pts, half.data(), g1, p1);
    czar_at_points(tree, meta, ti_dim, pts, other.data(), g2, p2);
    double s = 0.0; long long c = 0;
    for (int i = 0; i < ns; i++) {
        bool ok = true;
        for (int d = 0; d < dim; d++) ok = ok && std::isfinite(g1[(size_t)i * dim + d]) && std::isfinite(g2[(size_t)i * dim + d]);
        if (!ok) continue;
        for (int d = 0; d < dim; d++) {
            const double r = (g1[(size_t)i * dim + d] - g2[(size_t)i * dim + d]) / m.zscale[d];
            s += r * r;
        }
        c++;
    }
    return c ? std::sqrt(s / (4.0 * c * dim)) : -1.0;
}

static void nn_report(const NNFitInfo &fi, const NNConfig &cfg, const char *where)
{
    printf("  Network: %d hidden layers x %d units, %d steps of %d points, learning rate %g, seed %llu\n",
           cfg.depth, cfg.width, cfg.steps, ((cfg.batch + 127) / 128) * 128, cfg.lr, cfg.seed);
    printf("  Fit points: %lld (%s), %lld held out\n", fi.n_fit + fi.n_val, where, fi.n_val);
    if (fi.noise >= 0)
        printf("  Gradient residual (rms per component, normalized units): training %.4g, "
               "held out %.4g; split-half spread of the CZAR gradient %.4g\n", fi.train_rms, fi.val_rms, fi.noise);
    else
        printf("  Gradient residual (rms per component, normalized units): training %.4g, held out %.4g\n",
               fi.train_rms, fi.val_rms);
    if (fi.noise < 0 && fi.val_rms > 1.5 * fi.train_rms)
        fprintf(stderr, "  WARNING: the held-out residual (%.3g) is well above the training residual (%.3g): the network\n"
                "           follows the noise of single kernels.  Use --nn-early-stop or fewer units (--nn-width).\n",
                fi.val_rms, fi.train_rms);
    if (fi.noise > 0 && fi.val_rms > 1.5 * fi.noise && fi.val_rms > 1.2 * fi.train_rms)
        fprintf(stderr, "  WARNING: the held-out residual (%.3g) is well above the training residual "
                "(%.3g) and the split-half spread (%.3g):\n           the network may be interpolating too few "
                "points.  Fewer units (--nn-width) or more data help.\n", fi.val_rms, fi.train_rms, fi.noise);
    else if (fi.noise > 0 && fi.train_rms > 1.5 * fi.noise)
        fprintf(stderr, "  WARNING: the training residual (%.3g) is well above the split-half spread (%.3g):\n"
                "           the network does not follow the gradient (too small or trained too briefly:\n"
                "           --nn-width, --nn-depth, --nn-steps), or the CZAR field has curl.\n",
                fi.train_rms, fi.noise);
    if (!(std::isfinite(fi.train_rms) && std::isfinite(fi.val_rms)))
        fprintf(stderr, "  WARNING: the fit residual is not finite; the network is not usable.\n");
    printf("  Fit time: %.0f s\n", fi.seconds);
}

// Write the network as text, so the surface can be evaluated elsewhere.
static bool nn_write_model(const char *path, const NNModel &m, const Meta &meta, double A_shift)
{
    FILE *f = fopen(path, "w");
    if (!f) { fprintf(stderr, "ERROR: cannot open %s for writing\n", path); g_write_failures++; return false; }
    fprintf(f, "# czar_integrate neural-network free energy  [build %s]\n", CZAR_BUILD_ID);
    fprintf(f, "# A(z) = out_scale * net(x(u)) - A_shift, u_d = zscale_d (z_d - zlo_d); a periodic axis gives the\n");
    fprintf(f, "# inputs cos u_d, sin u_d, a non-periodic one u_d; then per hidden layer h = silu(W h + b), silu(x) = x/(1+exp(-x)),\n");
    fprintf(f, "# and net = w_out . h + b_out.  Matrices are written row by row (out x in).\n");
    fprintf(f, "dim %d\nkT %.10g\nenergy_unit %s\n", meta.dim, meta.kT, meta.energy_unit.empty() ? "input-units" : meta.energy_unit.c_str());
    fprintf(f, "periodic"); for (int d = 0; d < m.dim; d++) fprintf(f, " %d", (int)m.periodic[d]); fprintf(f, "\n");
    fprintf(f, "zlo"); for (int d = 0; d < m.dim; d++) fprintf(f, " %.17g", m.zlo[d]); fprintf(f, "\n");
    fprintf(f, "zscale"); for (int d = 0; d < m.dim; d++) fprintf(f, " %.17g", m.zscale[d]); fprintf(f, "\n");
    fprintf(f, "inputs %d\nwidth %d\ndepth %d\nout_scale %.17g\nA_shift %.17g\n", m.F, m.W, m.L, m.out_scale, A_shift);
    for (int l = 0; l <= m.L; l++) {
        const int in = (l == 0) ? m.F : m.W, out = (l == m.L) ? 1 : m.W;
        const int ow = (l == m.L) ? m.off_wo : m.off_W[l], ob = (l == m.L) ? m.off_bo : m.off_b[l];
        fprintf(f, "layer %d %d %d\n", l, out, in);
        for (int o = 0; o < out; o++) {
            for (int i = 0; i < in; i++) fprintf(f, "%s%.9g", i ? " " : "", m.P[ow + (size_t)o * in + i]);
            fprintf(f, "\n");
        }
        for (int o = 0; o < out; o++) fprintf(f, "%s%.9g", o ? " " : "", m.P[ob + o]);
        fprintf(f, "\n");
    }
    return close_checked(f, path);
}

// Quadrature budget of the network route (see nn_auto_quad).
static const double NN_QUAD_BUDGET = 2.0e8;
// Quadrature grids above this many nodes are refused.
static const double NN_QUAD_MAX = 1.0e11;

// Output stem: <out> without .dat (pairs and --marg groups go to <stem>_z<i>_z<j>.dat, the
// network to <stem>.nn).
static std::string nn_stem(const std::string &out)
{
    if (out.size() > 4 && out.compare(out.size() - 4, 4, ".dat") == 0) return out.substr(0, out.size() - 4);
    return out;
}

// Network route: fit at the kernel centers, then Boltzmann marginals on a trapezoid
// quadrature grid.  Centers count if inside the file's box with at least min_weight (and
// minpop) density; overlapping kernels form islands, and only the one with the most samples
// is kept unless all_components.
static bool nn_integrate_marginals(const Meta &meta, const std::vector<Kernel> &kernels, double nsigma,
                                   const std::vector<bool> &ti_dim, double min_weight, double minpop,
                                   double support, bool all_components, const NNConfig &cfg,
                                   const std::vector<int> &nq, const std::string &out_path, bool verbose,
                                   bool report, NNFitInfo &fi, std::string &files_note)
{
    const int dim = meta.dim;
    // Stage timers (wall clock), reported on one line at the end
    auto now = []() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); };
    const double ts0 = now();
    // Marginal groups: every axis, every pair, then --marg.
    std::vector<std::vector<int> > groups;
    for (int a = 0; a < dim; a++) groups.push_back(std::vector<int>(1, a));
    for (int a = 0; a < dim; a++) for (int b = a + 1; b < dim; b++) { std::vector<int> g; g.push_back(a); g.push_back(b); groups.push_back(g); }
    for (size_t i = 0; i < cfg.marg.size(); i++) {
        // Skip duplicates (every axis and pair is already listed).
        bool dup = false;
        for (size_t k = 0; k < groups.size() && !dup; k++) dup = (groups[k] == cfg.marg[i]);
        if (!dup) groups.push_back(cfg.marg[i]);
    }
    // Sizes in floating point, so an oversized grid is refused before the fit.
    double total_d = 1.0, acc_d = 0.0;
    for (int d = 0; d < dim; d++) total_d *= nq[d];
    for (size_t gi = 0; gi < groups.size(); gi++) {
        double sz = 1.0; for (size_t j = 0; j < groups[gi].size(); j++) sz *= nq[groups[gi][j]];
        acc_d += sz;
    }
    if (total_d > NN_QUAD_MAX || acc_d > 2.5e8) {
        fprintf(stderr, "ERROR: the quadrature grid has %.3g nodes (limit %.3g) and its marginals %.3g values "
                "(limit 2.5e8); use a smaller -g.\n", total_d, NN_QUAD_MAX, acc_d);
        return false;
    }
    if (total_d > NN_QUAD_BUDGET)
        fprintf(stderr, "  WARNING: %.3g quadrature nodes, above the automatic budget of %.3g; this will be slow.\n",
                total_d, NN_QUAD_BUDGET);
    KernelTree tree; tree.build(meta, kernels, nsigma);
    const double ts_tree = now();
    // CZAR gradient at every kernel center
    std::vector<double> C((size_t)tree.nk * dim);
    for (int k = 0; k < tree.nk; k++)
        std::copy(&tree.c[(size_t)k * dim], &tree.c[(size_t)k * dim] + dim, &C[(size_t)k * dim]);
    std::vector<double> Gc, pc;
    // Targets: each kernel's own mean force plus the density term (own_mu), or the
    // Nadaraya-Watson average, which smooths at the kernel width.
    czar_at_points(tree, meta, ti_dim, C, NULL, Gc, pc, cfg.own_mu ? tree.mu.data() : NULL);
    const double ts_targets = now();
    // Domain: centers inside the file's box (wall-region kernels beyond a non-periodic edge would
    // pull the network into spurious wells) with a finite gradient, min_weight and minpop.
    std::vector<char> inside(tree.nk, 0);
    double pcmax = 0.0;
    long long n_out = 0, n_thin = 0, n_low = 0;
    for (int k = 0; k < tree.nk; k++) {
        bool in = true;
        for (int d = 0; d < dim; d++)
            if (!meta.periodic[d] && (C[(size_t)k * dim + d] < meta.domMin[d] || C[(size_t)k * dim + d] > meta.domMax[d]))
                in = false;
        if (!in) { n_out++; continue; }
        bool fin = pc[k] > 0;
        for (int d = 0; d < dim && fin; d++) fin = std::isfinite(Gc[(size_t)k * dim + d]);
        if (!fin) { n_thin++; continue; }
        inside[k] = 1;
        pcmax = std::max(pcmax, pc[k]);
    }
    const double pop_thresh = (minpop > 0.0) ? minpop * pcmax : 0.0;
    std::vector<int> elig;
    for (int k = 0; k < tree.nk; k++) {
        if (!inside[k]) continue;
        if (pc[k] < min_weight) { n_thin++; continue; }
        if (pc[k] < pop_thresh) { n_low++; continue; }
        elig.push_back(k);
    }
    // Islands by union-find: first join kernels whose support region (support widths, else the
    // cutoff) contains another's center.
    std::vector<Kernel> ek; ek.reserve(elig.size());
    for (size_t i = 0; i < elig.size(); i++) ek.push_back(kernels[elig[i]]);
    KernelTree etree; etree.build(meta, ek, support > 0.0 ? std::min(support, nsigma) : nsigma);
    std::vector<int> uf(elig.size());
    for (size_t i = 0; i < uf.size(); i++) uf[i] = (int)i;
    auto root = [&](int x) { while (uf[x] != x) { uf[x] = uf[uf[x]]; x = uf[x]; } return x; };
    // Skip subtrees already in i's island; uni[id] (a kernel of node id if the node lies in one
    // island, else -1) is refreshed every 4096 queries.  The islands equal those of a full scan.
    const int n_nodes = (int)etree.nlo.size();
    std::vector<int> uni(n_nodes, -1);
    auto refresh_uniform = [&]() {
        for (int id = n_nodes - 1; id >= 0; id--) {
            if (etree.nleft[id] < 0) {
                int u = etree.perm[etree.nlo[id]];
                const int r0 = root(u);
                for (int j = etree.nlo[id] + 1; j < etree.nhi[id] && u >= 0; j++)
                    if (root(etree.perm[j]) != r0) u = -1;
                uni[id] = u;
            } else {
                const int a = uni[etree.nleft[id]], b = uni[etree.nright[id]];
                uni[id] = (a >= 0 && b >= 0 && root(a) == root(b)) ? a : -1;
            }
        }
    };
    int n_left = etree.nk;      // islands still separate
    for (int i = 0; i < etree.nk && n_left > 1; i++) {
        if ((i & 4095) == 0) refresh_uniform();
        etree.for_covering_skip(&etree.c[(size_t)i * dim],
            [&](int id) { return uni[id] >= 0 && root(uni[id]) == root(i); },
            [&](int k) {
                const int a = root(i), b = root(k);
                if (a != b) { uf[std::max(a, b)] = std::min(a, b); n_left--; }
            });
    }
    // Second pass, only if several islands remain: join kernels whose support regions overlap.
    {
        int n_roots = 0;
        for (size_t i = 0; i < uf.size(); i++) if (uf[i] == (int)i) n_roots++;
        for (int i = 0; i < etree.nk && n_roots > 1; i++)
            etree.for_overlapping(i, [&](int k) { return root(i) != root(k); }, [&](int k) {
                const int a = root(i), b = root(k);
                if (a != b) { uf[std::max(a, b)] = std::min(a, b); n_roots--; }
            });
    }
    std::vector<double> isl_n(elig.size(), 0.0);
    int n_isl = 0, best = -1;
    for (size_t i = 0; i < elig.size(); i++) {
        const int r = root((int)i);
        if (r == (int)i) n_isl++;
        isl_n[r] += kernels[elig[i]].Nk;
    }
    for (size_t i = 0; i < elig.size(); i++)
        if (uf[i] == (int)i && (best < 0 || isl_n[i] > isl_n[best])) best = (int)i;
    std::vector<Kernel> keep_k;
    std::vector<double> Zfit, Gfit, Wfit;
    double n_keep = 0.0, n_all = 0.0;
    for (size_t i = 0; i < elig.size(); i++) {
        n_all += kernels[elig[i]].Nk;
        if (!all_components && root((int)i) != best) continue;
        const int k = elig[i];
        n_keep += kernels[k].Nk;
        keep_k.push_back(kernels[k]);
        Wfit.push_back(kernels[k].Nk);
        for (int d = 0; d < dim; d++) { Zfit.push_back(C[(size_t)k * dim + d]); Gfit.push_back(Gc[(size_t)k * dim + d]); }
    }
    const double ts_domain = now();
    printf("  CZAR gradient at %d kernel centers in %.0f s: %lld in the domain, %lld outside it, "
           "%lld below %g sample equivalents", tree.nk, ts_targets - ts_tree,
           (long long)elig.size(), n_out, n_thin, min_weight);
    if (minpop > 0) printf(", %lld below -m %g of the largest density", n_low, minpop);
    printf("\n");
    if (n_isl > 1) {
        fprintf(stderr, "  WARNING: the domain is split into %d disconnected islands; the gradient\n"
                "           cannot place one relative to another, so their offsets are UNDEFINED.\n", n_isl);
        if (all_components)
            fprintf(stderr, "           All islands are kept (--all-components): their relative free energies\n"
                    "           are set by the network's extrapolation across the gaps, not by data.\n");
        else
            fprintf(stderr, "           Only the island with the most samples (%.4g of %.4g, %.1f%%) is fitted and\n"
                    "           integrated; pass --all-components to keep every island.\n",
                    n_keep, n_all, n_all > 0 ? 100.0 * n_keep / n_all : 0.0);
    }
    if ((long long)(Zfit.size() / dim) < NN_MIN_POINTS) {
        fprintf(stderr, "ERROR: %lld kernel centers in the domain, too few to fit the network (at least %d).\n",
                (long long)(Zfit.size() / dim), NN_MIN_POINTS);
        return false;
    }
    NNModel m; m.init(meta, cfg.width, cfg.depth);
    if (cfg.own_mu) {
        // single kernels are noisy: weight them by their sample counts and stop at the lowest held-out residual
        double wm = 0.0; for (size_t i = 0; i < Wfit.size(); i++) wm += Wfit[i];
        wm /= (double)Wfit.size(); for (size_t i = 0; i < Wfit.size(); i++) Wfit[i] /= wm;
        fi = nn_fit(m, meta, cfg, Zfit, Gfit, verbose, &Wfit, cfg.es_every);
        fi.noise = -1.0;      // the split-half spread describes the kernel average, not single kernels
    } else {
        fi = nn_fit(m, meta, cfg, Zfit, Gfit, verbose);
        fi.noise = czar_noise_floor(tree, meta, ti_dim, m, cfg.seed);
    }
    if (report) {
        nn_report(fi, cfg, cfg.own_mu ? "kernel centers, each kernel's own mean force, weighted by sample count" : "kernel centers");
        if (cfg.own_mu && cfg.es_every > 0) printf("  Early stopping: weights of step %d kept (held-out residual checked every %d steps)\n", fi.best_step, cfg.es_every);
    }
    if (!(std::isfinite(fi.train_rms) && std::isfinite(fi.val_rms))) {
        fprintf(stderr, "ERROR: the network fit diverged (non-finite residual); try a smaller --nn-lr.\n");
        return false;
    }
    const double ts_fit = now();
    // Quadrature support: the cutoffs of the kept kernels.
    KernelTree qtree; qtree.build(meta, keep_k, nsigma);

    std::vector<double> Ufit(Zfit.size());
    for (size_t i = 0; i < Zfit.size() / dim; i++) m.encode(&Zfit[i * dim], &Ufit[i * dim]);
    std::vector<float> ofit; nn_eval(m, Ufit, ofit);
    // Robust low level of the fit: the 0.1% quantile of the network at the fit points.
    std::vector<double> afit(ofit.size());
    for (size_t i = 0; i < ofit.size(); i++) afit[i] = m.out_scale * (double)ofit[i];
    const size_t iq = (size_t)(0.001 * (afit.size() - 1));
    std::nth_element(afit.begin(), afit.begin() + iq, afit.end());
    const double Aref = afit[iq];

    // Quadrature grid
    std::vector<std::vector<double> > zq(dim), wq(dim);
    for (int d = 0; d < dim; d++) {
        const int n = nq[d];
        zq[d].resize(n); wq[d].assign(n, 1.0);
        const double lo = meta.domMin[d], hi = meta.domMax[d];
        for (int i = 0; i < n; i++)
            zq[d][i] = meta.periodic[d] ? lo + (hi - lo) * i / n : lo + (hi - lo) * i / (n - 1);
        if (!meta.periodic[d]) { wq[d][0] = 0.5; wq[d][n - 1] = 0.5; }
    }
    std::vector<long long> goff(groups.size() + 1, 0);
    for (size_t gi = 0; gi < groups.size(); gi++) {
        long long sz = 1; for (size_t j = 0; j < groups[gi].size(); j++) sz *= nq[groups[gi][j]];
        goff[gi + 1] = goff[gi] + sz;
    }
    const long long acc_size = goff.back();
    long long total = 1;
    for (int d = 0; d < dim; d++) total *= nq[d];
    // Fixed-order blocks (thread independent), fewer when the marginals are large (~200 MB cap).
    const long long nb_mem = std::max<long long>(1, (long long)(2.5e7 / (double)acc_size));
    const int NB = (int)std::min<long long>(std::min<long long>(256, nb_mem), std::max<long long>(1, total / 4096));
    // Input features of every node index on every axis.
    std::vector<std::vector<float> > ftab(dim);
    std::vector<int> fofs(dim, 0), fcnt(dim, 0);
    for (int d = 0, j = 0; d < dim; d++) { fofs[d] = j; fcnt[d] = m.periodic[d] ? 2 : 1; j += fcnt[d]; }
    for (int d = 0; d < dim; d++) {
        ftab[d].resize((size_t)nq[d] * fcnt[d]);
        for (int i = 0; i < nq[d]; i++) {
            const double uu = m.zscale[d] * (zq[d][i] - m.zlo[d]);
            float xf[2];
            if (m.periodic[d]) { xf[0] = (float)std::cos(uu); xf[1] = (float)std::sin(uu); }
            else xf[0] = (float)uu;
            for (int c = 0; c < fcnt[d]; c++) ftab[d][(size_t)i * fcnt[d] + c] = xf[c];
        }
    }
    // Each block sums exp(-(A - ref_b)/kT) at its lowest value so far (rescaled when it drops);
    // blocks are combined at the lowest reference.
    std::vector<double> acc((size_t)NB * acc_size, 0.0);
    std::vector<double> bmin(NB, 1e300);
    std::vector<long long> ncov(NB, 0);
    const double kT = meta.kT;
    std::string qdesc;
    for (int d = 0; d < dim; d++) { char b[16]; snprintf(b, sizeof(b), "%s%d", d ? "x" : "", nq[d]); qdesc += b; }
    printf("  Quadrature: %s = %.3g nodes, marginals over %d groups ...\n", qdesc.c_str(), (double)total, (int)groups.size());
    fflush(stdout);
    const time_t tq = time(NULL);
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        const int SUB = 512;
        NNWork wk; wk.alloc(m, SUB);
        std::vector<float> o(SUB);
        std::vector<int> idx(dim), sidx((size_t)SUB * dim);
        std::vector<double> zz(dim);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (int bi = 0; bi < NB; bi++) {
            const long long g0 = total * bi / NB, g1 = total * (bi + 1) / NB;
            double *A_ = &acc[(size_t)bi * acc_size];
            long long g = g0;
            while (g < g1) {
                // Up to SUB nodes within some kernel's cutoff; the network is not trusted elsewhere.
                int nb = 0;
                for (; g < g1 && nb < SUB; g++) {
                    long long t = g;
                    for (int d = dim - 1; d >= 0; d--) { idx[d] = (int)(t % nq[d]); t /= nq[d]; }
                    for (int d = 0; d < dim; d++) zz[d] = zq[d][idx[d]];
                    if (!qtree.covered(zz.data())) continue;
                    ncov[bi]++;
                    std::copy(idx.begin(), idx.end(), &sidx[(size_t)nb * dim]);
                    float *xs = &wk.X[(size_t)nb * m.F];
                    for (int d = 0; d < dim; d++)
                        for (int c = 0; c < fcnt[d]; c++) xs[fofs[d] + c] = ftab[d][(size_t)idx[d] * fcnt[d] + c];
                    nb++;
                }
                if (nb == 0) continue;
                nn_forward(m, wk, nb, o.data(), false);
                double smin = 1e300;
                for (int s = 0; s < nb; s++) smin = std::min(smin, m.out_scale * (double)o[s]);
                if (smin < bmin[bi]) {
                    if (bmin[bi] < 1e299) {
                        const double f = std::exp(-(bmin[bi] - smin) / kT);
                        for (long long i = 0; i < acc_size; i++) A_[i] *= f;
                    }
                    bmin[bi] = smin;
                }
                for (int s = 0; s < nb; s++) {
                    for (int d = 0; d < dim; d++) idx[d] = sidx[(size_t)s * dim + d];
                    const double a = m.out_scale * (double)o[s];
                    double wgt = std::exp(-(a - bmin[bi]) / kT);
                    for (int d = 0; d < dim; d++) wgt *= wq[d][idx[d]];
                    for (size_t gi = 0; gi < groups.size(); gi++) {
                        long long p = 0;
                        for (size_t j = 0; j < groups[gi].size(); j++) p = p * nq[groups[gi][j]] + idx[groups[gi][j]];
                        A_[goff[gi] + p] += wgt;
                    }
                }
            }
        }
    }
    long long n_cov = 0;
    for (int bi = 0; bi < NB; bi++) n_cov += ncov[bi];
    printf("  Support: %lld of %lld quadrature nodes (%.1f%%) are within the cutoff of a kernel of the domain; the others get zero weight\n",
           n_cov, total, 100.0 * n_cov / total);
    if (n_cov == 0) {
        fprintf(stderr, "ERROR: no quadrature node lies within the cutoff of a kernel of the domain, so every marginal\n"
                "       would be empty; use a finer grid (-g).  Nothing was written.\n");
        return false;
    }
    std::vector<double> tot(acc_size, 0.0);
    double qmin = 1e300;
    for (int bi = 0; bi < NB; bi++) qmin = std::min(qmin, bmin[bi]);
    for (int bi = 0; bi < NB; bi++) {
        const double f = std::exp(-(bmin[bi] - qmin) / kT);
        if (f > 0) for (long long i = 0; i < acc_size; i++) tot[i] += f * acc[(size_t)bi * acc_size + i];
    }
    const char *eu = meta.energy_unit.empty() ? "input-units" : meta.energy_unit.c_str();
    const double ts_quad = now();
    printf("  Quadrature time: %.0f s; lowest grid value %.3g %s from the low end of the fit (0.1%% quantile "
           "at the fit points)\n", difftime(time(NULL), tq), qmin - Aref, eu);
    if (qmin < Aref - 2.0 * kT)
        fprintf(stderr, "  WARNING: the network is %.2g kT below the low end of the fit somewhere on the quadrature\n"
                "           grid: an unsampled region extrapolated low.  Check the marginals there.\n", (Aref - qmin) / kT);
    if (qmin > Aref + 5.0 * kT)
        fprintf(stderr, "  WARNING: no quadrature node comes within %.2g kT of the low end of the fit: the grid misses\n"
                "           the sampled basins.  Use a finer -g.\n", (qmin - Aref) / kT);

    // A = -kT ln P, zero at each marginal's minimum.  The kept axes' quadrature weights are divided
    // out, else non-periodic ends would gain kT ln 2.
    const std::string stem = nn_stem(out_path);
    const char *eunit = meta.energy_unit.empty() ? "input-units" : meta.energy_unit.c_str();
    char note[512];
    if (cfg.own_mu)
        snprintf(note, sizeof(note), "free energy: Boltzmann marginal of a neural network fitted by least squares to each kernel's "
                 "own mean force plus the CZAR density term at the kernel centers (weighted by sample count, early stopping); "
                 "%s quadrature nodes", qdesc.c_str());
    else
        snprintf(note, sizeof(note), "free energy: Boltzmann marginal of a neural network fitted by least squares to the "
                 "CZAR gradient at the kernel centers (each center weighted equally); %s quadrature nodes", qdesc.c_str());
    files_note.clear();
    bool one_axis_open = false;   // the combined one-axis file is truncated once, then appended to
    for (size_t gi = 0; gi < groups.size(); gi++) {
        const std::vector<int> &gr = groups[gi];
        const long long sz = goff[gi + 1] - goff[gi];
        {
            std::vector<int> id(gr.size());
            for (long long i = 0; i < sz; i++) {
                long long t = i;
                double wk = 1.0;
                for (int j = (int)gr.size() - 1; j >= 0; j--) { id[j] = (int)(t % nq[gr[j]]); t /= nq[gr[j]]; wk *= wq[gr[j]][id[j]]; }
                tot[goff[gi] + i] /= wk;
            }
        }
        double pmax = 0.0;
        for (long long i = 0; i < sz; i++) pmax = std::max(pmax, tot[goff[gi] + i]);
        std::string path;
        FILE *f;
        if (gr.size() == 1) {
            path = out_path;
            f = fopen(path.c_str(), one_axis_open ? "a" : "w");
            if (!f) { fprintf(stderr, "ERROR: cannot open %s for writing\n", path.c_str()); g_write_failures++; return false; }
            const bool first_block = !one_axis_open;
            one_axis_open = true;
            if (first_block) {
                fprintf(f, "# axis z A[%s]  (one-axis marginals, one block per axis)\n# kT = %.6f %s\n# %s\n",
                        eunit, kT, eunit, note);
            } else fprintf(f, "\n\n");
        } else {
            path = stem;
            for (size_t j = 0; j < gr.size(); j++) { char b[32]; snprintf(b, sizeof(b), "_z%d", gr[j]); path += b; }
            path += ".dat";
            f = fopen(path.c_str(), "w");
            if (!f) { fprintf(stderr, "ERROR: cannot open %s for writing\n", path.c_str()); g_write_failures++; return false; }
            fprintf(f, "#"); for (size_t j = 0; j < gr.size(); j++) fprintf(f, " z%d", gr[j]);
            fprintf(f, " A[%s]\n# kT = %.6f %s\n# %s\n", eunit, kT, eunit, note);
            if (!files_note.empty()) files_note += ", ";
            const size_t sl = path.rfind('/');
            files_note += (sl == std::string::npos) ? path : path.substr(sl + 1);
        }
        std::vector<int> id(gr.size());
        for (long long i = 0; i < sz; i++) {
            long long t = i;
            for (int j = (int)gr.size() - 1; j >= 0; j--) { id[j] = (int)(t % nq[gr[j]]); t /= nq[gr[j]]; }
            if (gr.size() == 1) fprintf(f, "%d", gr[0]);
            for (size_t j = 0; j < gr.size(); j++) fprintf(f, "%s%.15g", (gr.size() == 1 || j) ? " " : "", zq[gr[j]][id[j]]);
            const double P = tot[goff[gi] + i];
            if (P > 0) fprintf(f, " %.15g\n", -kT * std::log(P / pmax) + 0.0); else fprintf(f, " nan\n");   // + 0.0: no "-0"
            if (gr.size() >= 2 && id[gr.size() - 1] == nq[gr[gr.size() - 1]] - 1) fprintf(f, "\n");
        }
        if (!close_checked(f, path.c_str())) return false;
    }
    const std::string mpath = stem + ".nn";
    if (!nn_write_model(mpath.c_str(), m, meta, Aref)) return false;
    if (!files_note.empty()) files_note += ", ";
    const size_t sl = mpath.rfind('/');
    files_note += (sl == std::string::npos) ? mpath : mpath.substr(sl + 1);
    const double ts_out = now();
    printf("  Stage times: tree %.1f s, gradient targets %.1f s, domain and islands %.1f s, fit %.1f s, "
           "quadrature %.1f s, output %.1f s; total %.1f s\n", ts_tree - ts0, ts_targets - ts_tree, ts_domain - ts_targets,
           ts_fit - ts_domain, ts_quad - ts_fit, ts_out - ts_quad, ts_out - ts0);
    return true;
}

// Quadrature nodes per axis: spacing sigma_min, at least 12, scaled to NN_QUAD_BUDGET;
// 18 without sigma_min.
static std::vector<int> nn_auto_quad(const Meta &meta)
{
    const int dim = meta.dim;
    std::vector<int> nq(dim, 18);
    if ((int)meta.sigma_min.size() != dim) return nq;
    double scale = 1.0;
    for (int pass = 0; pass < 2; pass++) {
        double total = 1.0;
        for (int d = 0; d < dim; d++) {
            const double range = meta.domMax[d] - meta.domMin[d];
            double nodes = std::ceil(range / (meta.sigma_min[d] * scale) - 1e-9);
            if (!meta.periodic[d]) nodes += 1.0;
            nodes = std::max(12.0, std::min(nodes, 1.0e4));
            nq[d] = (int)nodes; total *= nodes;
        }
        if (total <= NN_QUAD_BUDGET) break;
        scale = std::pow(total / NN_QUAD_BUDGET, 1.0 / dim);
    }
    return nq;
}

// Route for dim axes: auto (running sum in 1D, Poisson below NN_AUTO_MIN_DIM, network above),
// poisson or nn; integrate_file refuses the inapplicable ones.
enum Route { ROUTE_RUNSUM, ROUTE_POISSON, ROUTE_NN };
static Route choose_route(int dim, const std::string &method)
{
    if (method == "nn") return ROUTE_NN;
    if (dim == 1) return ROUTE_RUNSUM;
    if (method == "poisson") return ROUTE_POISSON;
    return (dim >= NN_AUTO_MIN_DIM) ? ROUTE_NN : ROUTE_POISSON;
}

// The --ti-dims axes must exist in the file.
static bool check_ti_dims(const std::vector<int> &ti, int dim)
{
    for (int d : ti)
        if (d >= dim) {
            fprintf(stderr, "ERROR: --ti-dims axis %d does not exist; the file has axes 0 to %d.\n", d, dim - 1);
            return false;
        }
    return true;
}

// Check the --marg groups against the number of axes: one to three distinct axes each.
static bool check_marg(const std::vector<std::vector<int> > &marg, int dim)
{
    for (size_t i = 0; i < marg.size(); i++) {
        const std::vector<int> &g = marg[i];
        bool ok = !g.empty() && g.size() <= 3;
        for (size_t j = 0; j < g.size() && ok; j++) {
            ok = g[j] >= 0 && g[j] < dim;
            for (size_t k = 0; k < j && ok; k++) ok = g[k] != g[j];
        }
        if (!ok) {
            fprintf(stderr, "ERROR: --marg needs one to three distinct axes between 0 and %d.\n", dim - 1);
            return false;
        }
    }
    return true;
}

static const char *NOTE_POISSON =
    "free energy: Poisson integration with the Colvars ABF operator assembled over the "
    "bins of the domain (natural boundary at its edge; gradient at the "
    "bin centers between these nodes, conjugate gradient); czar_grad and ptilde are "
    "evaluated at these nodes";
static const char *NOTE_RUNSUM =
    "free energy: running sum of the gradient at the bin centers between these nodes over "
    "each covered segment, closed as in Colvars ABF only when a periodic axis is fully "
    "covered; czar_grad and ptilde are evaluated at these nodes";
static const char *NOTE_LITERAL =
    "free energy: Colvars 2026-05-22 ABF integration taken literally (--colvars-literal): bins outside "
    "the domain enter with a zero gradient over the full grid; czar_grad "
    "and ptilde are evaluated at these nodes";

// Exit status for an empty integration domain (the all-nan file is still written).
static const int EXIT_EMPTY_DOMAIN = 3;
// Exit status for a Poisson solve that missed its tolerance (the result is still written).
static const int EXIT_NOT_CONVERGED = 4;

// The method note followed by the domain rule, for the output header.
static std::string method_line(const char *method, double minpop, double min_weight,
                               double support, double cg_tol = 0.0)
{
    char buf[512];
    snprintf(buf, sizeof(buf), "%s; domain: bins within the cutoff of a kernel whose "
             "unnormalized density (sum of Nk alpha_k times the kernel value) is at least "
             "W = %g sample equivalents", method, min_weight);
    std::string line(buf);
    if (support > 0) {
        snprintf(buf, sizeof(buf), " and within %g widths of a kernel center", support);
        line += buf;
    }
    if (minpop > 0) {
        snprintf(buf, sizeof(buf), " and at least %g of the maximum density", minpop);
        line += buf;
    }
    if (cg_tol > 0) {
        snprintf(buf, sizeof(buf), "; conjugate gradient to a relative residual of %g", cg_tol);
        line += buf;
    }
    return line;
}

// Write the free energy at every node (nan outside); single-file mode adds the CZAR gradient
// and density columns.
static bool write_fel(const char *path, const Meta &meta,
                      const std::vector<int> &sizes,
                      const std::vector<double> &gmin,
                      const std::vector<double> &dx,
                      const std::vector<double> &A,
                      const std::vector<bool> &allowed,
                      const char *method_note,
                      const std::vector<double> *ptilde = NULL,
                      const std::vector<double> *czar_grad = NULL)
{
    FILE *f = fopen(path, "w");
    if (!f) { fprintf(stderr, "ERROR: cannot open %s for writing\n", path); g_write_failures++; return false; }

    const int dim = meta.dim;
    const bool full = ptilde != NULL;
    int gridTotal = 1;
    for (int d = 0; d < dim; d++) gridTotal *= sizes[d];

    const char *eunit = meta.energy_unit.empty() ? "input-units" : meta.energy_unit.c_str();
    fprintf(f, "#");
    for (int d = 0; d < dim; d++) fprintf(f, " z%d", d);
    if (full) {
        for (int d = 0; d < dim; d++) fprintf(f, " czar_grad%d", d);
        fprintf(f, " ptilde A_czar[%s]\n", eunit);
        fprintf(f, "# kT = %.6f %s\n", meta.kT, eunit);
        fprintf(f, "# %s\n", method_note);
    } else {
        fprintf(f, " A(%s)\n", eunit);
        std::string note(method_note);
        const std::string cols = "; czar_grad and ptilde are evaluated at these nodes";
        const size_t at = note.find(cols);
        if (at != std::string::npos) note.erase(at, cols.size());
        fprintf(f, "# %s\n", note.c_str());
    }

    std::vector<int> idx(dim);
    for (int g = 0; g < gridTotal; g++) {
        int tmp = g;
        for (int d = dim-1; d >= 0; d--) {
            idx[d] = tmp % sizes[d];
            tmp /= sizes[d];
        }
        for (int d = 0; d < dim; d++)
            fprintf(f, " %.15g", gmin[d] + idx[d] * dx[d]);
        if (full) {
            for (int d = 0; d < dim; d++) {
                if ((*ptilde)[g] > 0.0)
                    fprintf(f, " %.15g", (*czar_grad)[g * dim + d]);
                else
                    fprintf(f, " nan");
            }
            fprintf(f, " %.15g", (*ptilde)[g]);
        }
        if (!allowed[g]) fprintf(f, " nan");
        else             fprintf(f, " %.15g", A[g]);
        fprintf(f, "\n");

        // Blank line after each run of the last axis, for gnuplot pm3d
        if (dim >= 2 && idx[dim-1] == sizes[dim-1] - 1)
            fprintf(f, "\n");
    }
    return close_checked(f, path);
}

// Settings that apply to every file.
struct RunOptions {
    int grid_pts;               // nodes per axis, 0 for automatic
    double nsigma, minpop, min_weight, support;
    bool verbose, all_components, literal, precond_auto;
    bool allow_partial;         // accept a damaged kernel file or one with fewer kernels than its nkernels line
    int cg_maxiter;
    double cg_tol;
    std::string method;         // auto, poisson or nn (see choose_route)
    NNConfig nncfg;
    const char *write_grad;     // single-file mode: Colvars-format gradient output, or NULL
};

// The outcome of one file.  FILE_FAILED: no usable result was written.
enum FileStatus { FILE_OK, FILE_EMPTY, FILE_UNCONVERGED, FILE_FAILED };

// Integrate one kernel file and write its free energy; full = single-file mode (verbose, extra
// columns), otherwise one batch summary line.
static FileStatus integrate_file(const Meta &meta, const std::vector<Kernel> &kernels,
                                 const std::vector<bool> &ti_dim, const RunOptions &o,
                                 const char *out, bool full, const char *shown)
{
    // A refusal is an error in single-file mode and a skipped snapshot in batch mode.
    auto refuse = [&](const char *why) {
        if (full) fprintf(stderr, "ERROR: %s.\n", why);
        else      printf("skipped (%s)\n", why);
        return FILE_FAILED;
    };
    const Route route = choose_route(meta.dim, o.method);
    if (route == ROUTE_NN && meta.dim < NN_MIN_DIM)
        return refuse("the network route needs at least two axes; in 1D use the default route");
    if (route == ROUTE_POISSON && meta.dim > 3)
        return refuse("--method poisson needs a grid of the whole domain, which is practical up to "
                      "3 axes; use the default (network) route");

    // Network route: marginals, no grid of the whole domain.
    if (route == ROUTE_NN) {
        if (!check_marg(o.nncfg.marg, meta.dim)) {
            if (!full) printf("skipped (--marg)\n");
            return FILE_FAILED;
        }
        const std::vector<int> nq = o.grid_pts ? std::vector<int>(meta.dim, o.grid_pts)
                                               : nn_auto_quad(meta);
        if (full) printf("Integrating by neural network (%dD): fit at the kernel centers, then "
                         "Boltzmann marginals ...\n", meta.dim);
        else      printf("\n");
        NNFitInfo fi;
        std::string files;
        if (!nn_integrate_marginals(meta, kernels, o.nsigma, ti_dim, o.min_weight, o.minpop,
                                    o.support, o.all_components, o.nncfg, nq, out, o.verbose, full, fi, files)) {
            if (!full) printf("  skipped (network route failed)\n");
            return FILE_FAILED;
        }
        if (full && o.write_grad)
            printf("  NOTE: --write-grad applies only to the Poisson and running-sum routes.\n");
        if (full)
            printf("Wrote the one-axis marginals to %s; also %s\n", out, files.c_str());
        else if (fi.noise >= 0)
            printf("  network: training %.4g, held out %.4g, split-half spread %.4g -> %s, %s\n",
                   fi.train_rms, fi.val_rms, fi.noise, shown, files.c_str());
        else
            printf("  network: training %.4g, held out %.4g (best step %d) -> %s, %s\n",
                   fi.train_rms, fi.val_rms, fi.best_step, shown, files.c_str());
        return FILE_OK;
    }

    // Grid size, automatic from sigma_min when grid_pts is zero
    std::vector<int> grid_sizes;
    if (o.grid_pts == 0) {
        grid_sizes = auto_grid_sizes(meta, 100);
        if (full) {
            printf("  Grid auto-sized from sigma_min: (");
            for (int d = 0; d < meta.dim; d++) printf("%s%d", d?",":" ", grid_sizes[d]);
            printf(")\n");
        }
    } else {
        grid_sizes.assign(meta.dim, o.grid_pts);
    }

    // Single-file output also holds the gradient and density at the nodes.
    std::vector<double> ptilde, czar_grad, gmin, gmax, dx;
    std::vector<int> sizes;
    std::vector<bool> allowed;
    if (full) {
        printf("Evaluating gradient on ");
        for (int d = 0; d < meta.dim; d++) printf("%s%d", d?"x":"", grid_sizes[d]);
        printf(" grid nodes ...\n");
        if (!czar_on_grid(meta, kernels, grid_sizes, o.nsigma, ti_dim,
                          ptilde, czar_grad, sizes, gmin, gmax, dx, allowed, o.minpop,
                          o.min_weight, o.support, o.verbose))
            return FILE_FAILED;
        printf("Evaluating gradient at the bin centers ...\n");
    }

    // Gradient at the bin centers, integrated as Colvars integrates ABF free energies.
    std::vector<double> bin_grad, w, A, grad_used;
    std::vector<bool> bin_allowed, node_mask;
    std::vector<int> nb;
    if (!czar_on_bins(meta, kernels, grid_sizes, o.nsigma, ti_dim, o.minpop, o.min_weight,
                      o.support, o.verbose, bin_grad, bin_allowed, nb, w))
        return refuse("invalid or oversized grid");
    if (full) {
        if (meta.dim == 1) printf("Integrating by running sum (1D%s) ...\n",
                                  o.literal ? ", Colvars literal" : "");
        else printf("Integrating by Poisson equation (%dD%s) ...\n", meta.dim,
                    o.literal ? ", Colvars literal" : ", Colvars operator over the domain");
    }
    IntegrateInfo info = integrate_colvars(meta, bin_grad, bin_allowed, nb, w,
                                           o.cg_maxiter, o.cg_tol, o.all_components,
                                           o.literal, o.precond_auto, o.verbose,
                                           A, node_mask, grad_used);
    const bool empty = (info.ncomp == 0);   // no bin reached the density threshold
    // A CG that misses the tolerance warns, as in Colvars, and has its own exit status.
    const bool unconverged = !empty && meta.dim >= 2 && !info.cg_converged;
    const std::string note = method_line(o.literal ? NOTE_LITERAL
                                         : (meta.dim == 1 ? NOTE_RUNSUM : NOTE_POISSON),
                                         o.minpop, o.min_weight, o.support,
                                         meta.dim >= 2 ? o.cg_tol : 0.0);
    if (full) {
        if (meta.dim >= 2)
            printf("  Conjugate gradient (preconditioner: %s): %d iterations, "
                   "relative residual %.3g%s\n", info.cg_precond.c_str(),
                   info.cg_iterations, info.cg_error,
                   info.cg_converged ? "" : " (NOT converged)");
        if (info.ncomp > 1)
            printf("  Allowed region: %d islands; %lld bins integrated, %lld left out\n",
                   info.ncomp, info.n_integrated, info.n_dropped);
        printf("Writing FEL to: %s\n", out);
        write_fel(out, meta, sizes, gmin, dx, A, node_mask, note.c_str(), &ptilde, &czar_grad);
        if (o.write_grad) {
            printf("Writing integrated bin gradient (Colvars format) to: %s\n", o.write_grad);
            if (!write_colvars_grad(o.write_grad, meta, nb, w, grad_used)) return FILE_FAILED;
        }
    } else {
        std::vector<int> nodes(meta.dim);
        for (int d = 0; d < meta.dim; d++) nodes[d] = meta.periodic[d] ? nb[d] : nb[d] + 1;
        write_fel(out, meta, nodes, meta.domMin, w, A, node_mask, note.c_str());
        const char *split_tag = empty ? " [empty domain, all nan]"
                              : (info.ncomp > 1) ? " [split allowed region, see warning]" : "";
        if (meta.dim == 1)
            printf("running sum%s -> %s\n", split_tag, shown);
        else
            printf("Poisson CG (preconditioner: %s) %d iterations, error %.2g%s%s -> %s\n",
                   info.cg_precond.c_str(), info.cg_iterations, info.cg_error, split_tag,
                   unconverged ? " (NOT converged)" : "", shown);
    }
    return empty ? FILE_EMPTY : unconverged ? FILE_UNCONVERGED : FILE_OK;
}

// Batch mode: integrate every kernel file in a directory.

// Step of a PLUMED snapshot ..._<step>.dat or ..._<step>.<replica>.dat (the replica suffix
// goes to *rep); -1 if none.
static long extract_step_from_path(const std::string &path, std::string *rep = NULL) {
    size_t end = path.rfind(".dat");
    if (end == std::string::npos || end == 0) return -1;
    size_t start = end;
    while (start > 0 && isdigit((unsigned char)path[start - 1])) --start;
    if (start == end) return -1;
    std::string r;
    if (path[start - 1] == '.') {   // a replica suffix; the step comes before it
        r = path.substr(start - 1, end - start + 1);
        end = start - 1;
        start = end;
        while (start > 0 && isdigit((unsigned char)path[start - 1])) --start;
        if (start == end) return -1;
    }
    // The digits must follow an underscore
    if (start == 0 || path[start - 1] != '_') return -1;
    if (rep) *rep = r;
    return std::strtol(path.substr(start, end - start).c_str(), NULL, 10);   // saturates on overflow
}

// True for a file name that ends in .czar or .czar.hist (Colvars port output).
static bool is_colvars_czar_name(const std::string &fname) {
    const auto ends = [&](const char *suf) {
        const size_t n = std::strlen(suf);
        return fname.size() > n && fname.compare(fname.size() - n, n, suf) == 0;
    };
    return ends(".czar") || ends(".czar.hist");
}

// Kernel files in a directory: PLUMED *czar_kernels_<step>[.<replica>].dat sorted by step and
// replica, then Colvars .czar and .czar.hist sorted by name.  PLUMED's backups of an earlier
// run (bck.*) are not part of the series.
static std::vector<std::string> scan_for_czar_files(const std::string &dir, bool &opened) {
    std::vector<std::string> results;
    DIR *dp = opendir(dir.c_str());
    opened = (dp != NULL);
    if (!dp) {
        fprintf(stderr, "ERROR: cannot open directory '%s'\n", dir.c_str());
        return results;
    }

    std::vector<std::string> colvars_files;
    struct dirent *entry;
    while ((entry = readdir(dp)) != NULL) {
        std::string fname(entry->d_name);
        if (fname.compare(0, 4, "bck.") == 0) continue;
        if (is_colvars_czar_name(fname)) {
            colvars_files.push_back(dir + "/" + fname);
            continue;
        }
        size_t pos = fname.find("czar_kernels_");
        if (pos == std::string::npos) continue;
        const std::string tail = fname.substr(pos + 12);   // from the '_'
        std::string rep;
        if (tail.size() < 6 || tail.compare(tail.size() - 4, 4, ".dat") != 0) continue;
        if (extract_step_from_path(tail, &rep) < 0) continue;
        if (tail.find_first_not_of("0123456789", 1) != tail.size() - 4 - rep.size()) continue;
        results.push_back(dir + "/" + fname);
    }
    closedir(dp);

    // Sort by step number (a text sort would put 1000000 before 600000), then replica.
    std::sort(results.begin(), results.end(),
        [](const std::string &a, const std::string &b) {
            std::string ra, rb;
            const long sa = extract_step_from_path(a, &ra), sb = extract_step_from_path(b, &rb);
            return (sa != sb) ? sa < sb : ra.size() != rb.size() ? ra.size() < rb.size() : ra < rb;
        });
    std::sort(colvars_files.begin(), colvars_files.end());
    results.insert(results.end(), colvars_files.begin(), colvars_files.end());
    return results;
}

// Returns the number of snapshots with an empty domain; counts failures and unconverged solves.
int process_batch(const std::string &scan_dir, const std::string &out_dir,
                  const RunOptions &opt, long start_step,
                  const std::vector<int> &explicit_ti, bool all_czar, double kT_override,
                  int &n_failed, int &n_unconverged)
{
    n_failed = 0; n_unconverged = 0;
    printf("Scanning '%s' for *czar_kernels_*.dat, *.czar and *.czar.hist ...\n",
           scan_dir.c_str());
    bool opened = false;
    std::vector<std::string> snapshots = scan_for_czar_files(scan_dir, opened);
    if (!opened) { n_failed = 1; return 0; }   // a scan directory that cannot be read is an input error

    if (snapshots.empty()) {
        printf("  No kernel files found.\n");
        return 0;
    }
    printf("  Found %d snapshots (sorted by step number)\n", (int)snapshots.size());

    if (start_step > 0) {
        std::vector<std::string> filtered;
        // Colvars files carry their step inside; they are filtered after parsing.
        for (const auto &f : snapshots) {
            const size_t slash = f.rfind('/');
            const std::string base = (slash == std::string::npos) ? f : f.substr(slash + 1);
            if (is_colvars_czar_name(base) || extract_step_from_path(f) >= start_step)
                filtered.push_back(f);
        }
        printf("  After --start %ld filter: %d snapshots\n",
               start_step, (int)filtered.size());
        snapshots = std::move(filtered);
    }

    if (snapshots.empty()) {
        printf("  No snapshots remaining after filter.\n");
        return 0;
    }

    // PLUMED outputs are named FEL_<step>[.<replica>].dat whatever the prefix, so a batch in which
    // two files map to the same name is refused before anything is written.
    auto plumed_out_name = [](const std::string &f) {
        std::string rep;
        const long step = extract_step_from_path(f, &rep);
        char num[32];
        snprintf(num, sizeof(num), "%08ld", step);
        return "FEL_" + std::string(num) + rep + ".dat";   // a fixed buffer would cut a long suffix
    };
    {
        std::map<std::string, std::vector<std::string> > by_name;
        for (const auto &f : snapshots) {
            const size_t slash = f.rfind('/');
            const std::string base = (slash == std::string::npos) ? f : f.substr(slash + 1);
            if (!is_colvars_czar_name(base)) by_name[plumed_out_name(f)].push_back(base);
        }
        for (const auto &kv : by_name) {
            if (kv.second.size() < 2) continue;
            fprintf(stderr, "ERROR: %d kernel files would all be written as %s:",
                    (int)kv.second.size(), kv.first.c_str());
            for (const auto &b : kv.second) fprintf(stderr, " %s", b.c_str());
            fprintf(stderr, "\n");
            n_failed += (int)kv.second.size();
        }
        if (n_failed > 0) {
            fprintf(stderr, "ERROR: nothing was written; put the snapshots of different runs in separate directories.\n");
            return 0;
        }
    }

    // Create the output directory; an existing one is fine
    mkdir(out_dir.c_str(), 0755);
    if (kT_override > 0)
        printf("  kT override: %.6g (applied to every snapshot)\n", kT_override);
    printf("  Output -> %s/\n\n", out_dir.c_str());

    int written = 0;
    int n_empty = 0;
    for (size_t si = 0; si < snapshots.size(); si++) {
        const std::string &fpath = snapshots[si];
        const size_t slash = fpath.rfind('/');
        const std::string base = (slash == std::string::npos) ? fpath : fpath.substr(slash + 1);
        const bool colvars_file = is_colvars_czar_name(base);
        long step = extract_step_from_path(fpath);

        Meta meta;
        std::vector<Kernel> kernels;
        if (!parse_czar_file(fpath.c_str(), meta, kernels, opt.allow_partial)) {
            printf("  Skipping %s: parse error\n", fpath.c_str());
            n_failed++;
            continue;
        }
        if (colvars_file) {
            step = meta.step;
            if (start_step > 0 && step >= 0 && step < start_step) continue;
        }
        if (kT_override > 0) meta.kT = kT_override;
        if (!kT_usable(meta, fpath.c_str())) {
            printf("  Skipping %s: no kT\n", fpath.c_str());
            n_failed++;
            continue;
        }

        printf("  [%d/%d] step %ld  (%d kernels, %dD) ... ",
               (int)(si+1), (int)snapshots.size(), step,
               (int)kernels.size(), meta.dim);
        fflush(stdout);

        if (!check_ti_dims(explicit_ti, meta.dim)) { printf("skipped (--ti-dims)\n"); n_failed++; continue; }
        std::vector<bool> ti_dim = resolve_ti_dims(meta, explicit_ti, all_czar);

        // Colvars files are named after themselves, so a .czar and a .czar.hist do not collide.
        const std::string shortname = colvars_file ? "FEL_" + base + ".dat" : plumed_out_name(fpath);
        const std::string outname = out_dir + "/" + shortname;

        switch (integrate_file(meta, kernels, ti_dim, opt, outname.c_str(), false, shortname.c_str())) {
        case FILE_FAILED:      n_failed++; break;
        case FILE_EMPTY:       n_empty++; written++; break;
        case FILE_UNCONVERGED: n_unconverged++; written++; break;
        case FILE_OK:          written++; break;
        }
    }

    if (g_write_failures)
        printf("\n%d output file(s) could not be written (see the errors above).\n", g_write_failures);
    printf("\nDone. %d FEL files written to %s/", written, out_dir.c_str());
    if (n_failed) printf("; %d snapshot(s) FAILED (see above)", n_failed);
    if (n_unconverged) printf("; %d Poisson solve(s) NOT converged", n_unconverged);
    printf("\n");
    if (n_empty > 0)
        fprintf(stderr, "WARNING: %d snapshot(s) had an empty integration domain (all nan).\n",
                n_empty);
    return n_empty;
}

static void print_help(const char *prog) {
    printf("czar_integrate - integration of the CZAR free energy gradient of FK-eABF\n");
    printf("  1D: running sum.  2D and 3D: Poisson equation by conjugate gradient, with the\n");
    printf("  Colvars ABF discretization restricted to the integration domain; on a fully\n");
    printf("  covered grid this is identical to Colvars up to 2026-05-22 (NAMD 3.0.2), not to\n");
    printf("  the rewritten integrator of later versions.  Above 3D, or from 2D with --method\n");
    printf("  nn: a neural network whose gradient is fitted by least squares to the CZAR\n");
    printf("  gradient at the kernel centers (a least-squares projection weighted by the\n");
    printf("  kernel centers); the free energy is written as Boltzmann marginals:\n");
    printf("  one-axis marginals in the output file, pairs in\n");
    printf("  <stem>_z<i>_z<j>.dat, the network in <stem>.nn (<stem> is the output name\n");
    printf("  without .dat).\n");
    printf("  Domain: bins whose center is within the cutoff of at least one kernel and whose\n");
    printf("  unnormalized density (sum of Nk alpha_k times the kernel value, about the\n");
    printf("  number of samples within one width) is at least W sample equivalents\n");
    printf("  (--min-weight, default 1), and within --support-sigma widths of a kernel\n");
    printf("  center (default 3).  Other bins are written as nan.\n\n");
    printf("Usage:\n");
    printf("  %s <output_dir> [options]   Integrate every kernel file in a directory\n", prog);
    printf("                                  (PLUMED *czar_kernels_*.dat snapshots and\n");
    printf("                                  Colvars *.czar / *.czar.hist files)\n");
    printf("  %s -i <file> [options]      Integrate a single kernel file\n", prog);
    printf("  %s --help                   Show this text\n\n", prog);
    printf("Options:\n");
    printf("  -i <file>         Single-file mode (a .czar.hist uses its last complete frame)\n");
    printf("  -o <file>         Output file for single-file mode       [FEL_czar.dat]\n");
    printf("                    (in batch mode, the output directory if none is given\n");
    printf("                    as the first argument)\n");
    printf("  -g <pts>          Grid nodes per axis (0 = auto: spacing sigma_min/2 up to\n");
    printf("                    3D, at least 72 nodes per axis; on the network route the\n");
    printf("                    quadrature grid, spacing sigma_min, at least 12)  [0]\n");
    printf("  -s <nsigma>       Kernel cutoff in sigma units           [4.0]\n");
    printf("  --min-weight <W>  Minimum unnormalized density of a domain bin, in sample\n");
    printf("                    equivalents; 0 keeps the whole kernel support   [1]\n");
    printf("  --support-sigma <r>  A domain bin must also lie within r widths of a kernel\n");
    printf("                    center, so heavy kernels cannot join regions across an\n");
    printf("                    unsampled gap by their tails; 0 drops the test  [3]\n");
    printf("  -m <minpop>       Also leave out bins whose density is below this fraction\n");
    printf("                    of the maximum (opt-in)                        [0]\n");
    printf("  -t <kT>           Override kT from file (in the energy unit of the file); needed if it is 0\n");
    printf("  -d <dir>          Directory to scan in batch mode        [.]\n");
    printf("  -S <step>         Skip snapshots before this step        [0]\n");
    printf("  -v                Verbose output\n");
    printf("  --cg-tol <t>      Conjugate gradient tolerance, relative residual   [1e-12]\n");
    printf("                    (Colvars integrateTol is 1e-6, which can stop early on stiff\n");
    printf("                    fields)\n");
    printf("  --cg-iter <n>     Conjugate gradient iteration cap [auto: 10 per node, at least\n");
    printf("                    10000; Colvars integrateMaxIterations is 10000]\n");
    printf("  --precond <p>     Conjugate gradient preconditioner, auto or none    [auto]\n");
    printf("                    auto: when the axes have very different bin widths w (1/w^2\n");
    printf("                    a factor 100 or more apart, as with degrees and Angstrom),\n");
    printf("                    block Jacobi over slices of the grid, each slice solved\n");
    printf("                    exactly: far fewer iterations, the same free energy to\n");
    printf("                    within the tolerance.  Otherwise, and with none, the plain\n");
    printf("                    conjugate gradient of Colvars\n");
    printf("  --write-grad <f>  Single-file mode: also write the integrated bin gradient\n");
    printf("                    in the Colvars .grad format\n");
    printf("  --colvars-literal Integrate as Colvars up to 2026-05-22 (NAMD 3.0.2) does\n");
    printf("                    literally: bins outside the domain enter with a zero gradient\n");
    printf("                    over the full grid, every node is written (for comparison\n");
    printf("                    with the output of that Colvars);\n");
    printf("                    also uses Colvars' solver settings (1e-6, 10000 iterations)\n");
    printf("                    unless --cg-tol or --cg-iter is given, and always the plain\n");
    printf("                    conjugate gradient\n");
    printf("  --ti-dims <l>     Comma-separated axes integrated by TI (no CZAR density term),\n");
    printf("                    for example --ti-dims 0 for alchemical lambda\n");
    printf("                    [auto: the axis_estimator line of the file, else kappa==0 axes]\n");
    printf("  --all-czar        Apply the CZAR density term on every axis\n");
    printf("  --all-components  If the allowed region splits into disconnected islands,\n");
    printf("                    integrate every island instead of only the largest.  Up to\n");
    printf("                    3D each island is shifted to its own minimum; on the network\n");
    printf("                    route one network is fitted across all islands, so their\n");
    printf("                    relative free energies come from its extrapolation across the gaps,\n");
    printf("                    not from data   [largest only; others nan]\n");
    printf("  --allow-partial   Use the usable lines of a kernel file that has malformed kernel\n");
    printf("                    lines or fewer kernels than its nkernels line (otherwise\n");
    printf("                    refused as truncated or damaged)\n");
    printf("  --method <m>      auto, poisson or nn.  auto: running sum in 1D, Poisson in\n");
    printf("                    2D and 3D, network above.  poisson (up to 3D) and nn (two\n");
    printf("                    or more axes) force that route         [auto]\n");
    printf("Network options (above 3D, or with --method nn):\n");
    printf("  --nn-width <n>    Units per hidden layer                 [256]\n");
    printf("  --nn-depth <n>    Hidden layers                          [4]\n");
    printf("  --nn-steps <n>    Adam steps                             [10000]\n");
    printf("  --nn-batch <n>    Points per step (rounded up to a multiple of 128)  [4096]\n");
    printf("  --nn-lr <r>       Initial learning rate (cosine schedule to 1e-5)  [2e-3]\n");
    printf("  --nn-target <t>   What the network is fitted to at the kernel centers:\n");
    printf("                    own: each kernel's own mean force plus the CZAR density term,\n");
    printf("                    weighted by sample count, with early stopping; nw: the kernel-\n");
    printf("                    averaged (Nadaraya-Watson) CZAR gradient, each center equally\n");
    printf("                    (it smooths at the kernel width)                           [own]\n");
    printf("                    The own target is biased where the sampled density is sharper\n");
    printf("                    than Boltzmann: walls, restraints, the edges of the sampled\n");
    printf("                    region and basins not yet flattened\n");
    printf("  --nn-early-stop <n> With --nn-target own: check the held-out residual every n steps\n");
    printf("                    and keep the best weights (0 = off)              [250]\n");
    printf("  --marg <l>        On the network route, also write the marginal over these axes\n");
    printf("                    (one to three, comma-separated, for example 0,2,4; all three\n");
    printf("                    axes of a 3D file give the whole surface); repeatable\n");
    printf("  --seed <n>        Also seeds the network (initial weights, held-out points,\n");
    printf("                    minibatches)\n");
    printf("Monte Carlo integration has been removed: --mc and --method mc stop with\n");
    printf("an error; -n, -h <h>, -f, --hill and --hill-factor are accepted and ignored.\n\n");
    printf("Examples:\n");
    printf("  %s -i run.fk1.czar -o FEL.dat           # single file\n", prog);
    printf("  %s -i run.fk1.czar.hist -o FEL.dat      # last frame of a history\n", prog);
    printf("  %s FEL_snapshots -d /path/to/run       # every kernel file in a directory\n", prog);
    printf("\nExit status: 0 on success; 1 on usage or input errors and when a result could\n");
    printf("not be made (no usable network, no covered quadrature node, colliding batch\n");
    printf("output names); 3 when the integration domain is empty (no bin reaches the\n");
    printf("density threshold; the all-nan file is still written); 4 when a Poisson solve\n");
    printf("missed its tolerance (the result is still written, with a warning, as Colvars\n");
    printf("does).  In batch mode every snapshot is still processed and the status is the\n");
    printf("most serious one met: 1, then 3, then 4.\n");
    printf("\nCompile: g++ -O3 -fopenmp -o czar_integrate czar_integrate.cpp -lm\n");
    printf("  (OpenMP runs large Poisson solves and the network on OMP_NUM_THREADS threads;\n");
    printf("  the result does not depend on the number of threads)\n");
}

int main(int argc, char *argv[]) {
    // Defaults
    int grid_pts = 0;
    double nsigma = 4.0;
    // Options of the removed Monte Carlo route (-n, -h <h>, -f, --hill, --hill-factor):
    // still parsed strictly and ignored, so older scripts keep working.
    bool mc_option_given = false;
    double mc_hill = 0.01, mc_hill_factor = 0.5;
    double minpop = 0.0;      // opt-in relative threshold, 0 for none
    double min_weight = 1.0;  // minimum density in sample equivalents, 0 for the whole support
    double support = 3.0;     // domain bins lie within this many widths of a kernel center
    bool allow_partial = false;
    double kT_override = 0.0;
    const char *output = "FEL_czar.dat";
    bool output_given = false;            // -o given (batch mode: the output directory)
    const char *single_input = NULL;
    const char *scan_dir = ".";
    const char *out_dir = NULL;
    bool verbose = false;
    long start_step = 0;
    std::vector<int> explicit_ti;   // axes forced to TI (no density term)
    bool all_czar = false;          // CZAR density term on every axis
    bool all_components = false;    // integrate every island, each to its own minimum
    unsigned long long master_seed = 1;   // fixed default, so network runs repeat
    bool seed_given = false;
    std::string method = "auto";          // auto, poisson or nn (see choose_route)
    NNConfig nncfg;                       // network route settings
    // Converged by default; --colvars-literal restores Colvars' 1e-6 and 10000 iterations.
    int cg_maxiter = 0;                   // 0: automatic, see auto_cg_iterations
    double cg_tol = 1e-12;                // relative residual
    bool cg_tol_given = false, cg_iter_given = false;
    const char *write_grad = NULL;        // optional Colvars-format gradient output
    bool literal = false;                 // Colvars taken literally (empty bins as zero)
    bool precond_auto = true;             // slice preconditioner on anisotropic grids
    bool precond_given = false;

    print_build_banner();

    if (argc < 2) {
        print_help(argv[0]);
        return 0;
    }

    // A value that parses completely as a number.
    auto is_number = [](const char *v) {
        char *end = NULL;
        std::strtod(v, &end);
        return end != v && *end == '\0';
    };
    // Option that needs a value; reports a missing one.
    auto need_value = [&](int i) {
        if (i + 1 >= argc) {
            fprintf(stderr, "ERROR: %s requires a value.\n", argv[i]);
            return false;
        }
        return true;
    };
    // Numbers must parse completely (a typo must not read as 0); counts may use exponent notation.
    auto real_arg = [&](int i, double &x) {
        char *end = NULL;
        errno = 0;
        x = std::strtod(argv[i], &end);
        if (end != argv[i] && *end == '\0' && errno != ERANGE && std::isfinite(x)) return true;
        fprintf(stderr, "ERROR: %s needs a finite number (got '%s').\n", argv[i - 1], argv[i]);
        return false;
    };
    auto count_arg = [&](int i, long long lo, long long hi, long long &n) {
        double x;
        if (!real_arg(i, x)) return false;
        if (x == std::floor(x) && x >= (double)lo && x <= (double)hi) { n = (long long)x; return true; }
        fprintf(stderr, "ERROR: %s needs a whole number from %lld to %lld (got '%s').\n",
                argv[i - 1], lo, hi, argv[i]);
        return false;
    };
    auto range_error = [&](int i, const char *what) {
        fprintf(stderr, "ERROR: %s must be %s (got '%s').\n", argv[i - 1], what, argv[i]);
        return 1;
    };
    // Comma-separated axis numbers, at least one.
    auto axes_arg = [&](int i, std::vector<int> &axes) {
        std::stringstream ss(argv[i]); std::string tok;
        const size_t n0 = axes.size();
        while (std::getline(ss, tok, ',')) {
            if (tok.empty()) continue;
            char *end = NULL;
            errno = 0;
            const long v = std::strtol(tok.c_str(), &end, 10);
            if (end == tok.c_str() || *end != '\0' || errno == ERANGE || v < 0 || v > INT_MAX) {
                axes.resize(n0);
                break;
            }
            axes.push_back((int)v);
        }
        if (axes.size() > n0) return true;
        fprintf(stderr, "ERROR: %s needs comma-separated axis numbers from 0 (got '%s').\n",
                argv[i - 1], argv[i]);
        return false;
    };

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-help") == 0) {
            print_help(argv[0]);
            return 0;
        }
        // -h is the (ignored) Monte Carlo hill height when a number follows, help otherwise.
        if (strcmp(argv[i], "-h") == 0) {
            if (i + 1 < argc && is_number(argv[i + 1])) {
                if (!real_arg(++i, mc_hill)) return 1;
                if (!(mc_hill > 0)) return range_error(i, "> 0");
                mc_option_given = true;
                continue;
            }
            print_help(argv[0]);
            return 0;
        }
        if (strcmp(argv[i], "--hill") == 0) {
            if (!need_value(i) || !real_arg(++i, mc_hill)) return 1;
            if (!(mc_hill > 0)) return range_error(i, "> 0");
            mc_option_given = true;
            continue;
        }
        if (strcmp(argv[i], "--hill-factor") == 0) {
            if (!need_value(i) || !real_arg(++i, mc_hill_factor)) return 1;
            if (!(mc_hill_factor >= 0 && mc_hill_factor <= 1)) return range_error(i, "between 0 and 1");
            mc_option_given = true;
            continue;
        }
        if (strcmp(argv[i], "--mc") == 0 ||
            (strcmp(argv[i], "--method") == 0 && i + 1 < argc && strcmp(argv[i + 1], "mc") == 0)) {
            fprintf(stderr, "ERROR: Monte Carlo integration has been removed; drop %s to use "
                    "the default route.\n", strcmp(argv[i], "--mc") == 0 ? "--mc" : "--method mc");
            return 1;
        }
        if (strcmp(argv[i], "--method") == 0) {
            if (!need_value(i)) return 1;
            method = argv[++i];
            if (method != "auto" && method != "poisson" && method != "nn") {
                fprintf(stderr, "ERROR: --method must be auto, poisson or nn (got '%s').\n",
                        method.c_str());
                return 1;
            }
            continue;
        }
        if (strcmp(argv[i], "--nn-width") == 0 || strcmp(argv[i], "--nn-depth") == 0 ||
            strcmp(argv[i], "--nn-steps") == 0 || strcmp(argv[i], "--nn-batch") == 0) {
            const char *opt = argv[i];
            long long v;
            // The batch is rounded up to a multiple of 128 in int.
            const long long hi = strcmp(opt, "--nn-batch") == 0 ? INT_MAX - 127 : INT_MAX;
            if (!need_value(i) || !count_arg(++i, 1, hi, v)) return 1;
            if (strcmp(opt, "--nn-width") == 0) nncfg.width = (int)v;
            else if (strcmp(opt, "--nn-depth") == 0) nncfg.depth = (int)v;
            else if (strcmp(opt, "--nn-steps") == 0) nncfg.steps = (int)v;
            else nncfg.batch = (int)v;
            continue;
        }
        if (strcmp(argv[i], "--nn-target") == 0) {
            if (!need_value(i)) return 1;
            const char *v = argv[++i];
            if (strcmp(v, "own") == 0) nncfg.own_mu = true;
            else if (strcmp(v, "nw") == 0) nncfg.own_mu = false;
            else { fprintf(stderr, "ERROR: --nn-target must be own or nw (got '%s').\n", v); return 1; }
            continue;
        }
        if (strcmp(argv[i], "--nn-early-stop") == 0) {
            long long v;
            if (!need_value(i) || !count_arg(++i, 0, INT_MAX, v)) return 1;
            nncfg.es_every = (int)v;
            continue;
        }
        if (strcmp(argv[i], "--nn-lr") == 0) {
            if (!need_value(i) || !real_arg(++i, nncfg.lr)) return 1;
            if (!(nncfg.lr > 0)) return range_error(i, "> 0");
            if (nncfg.lr_min > nncfg.lr) nncfg.lr_min = nncfg.lr;
            continue;
        }
        if (strcmp(argv[i], "--marg") == 0) {
            std::vector<int> g;
            if (!need_value(i) || !axes_arg(++i, g)) return 1;
            nncfg.marg.push_back(g);
            continue;
        }
        if (strcmp(argv[i], "--colvars-literal") == 0) {
            literal = true;
            continue;
        }
        if (strcmp(argv[i], "--precond") == 0) {
            if (!need_value(i)) return 1;
            const char *v = argv[++i];
            if (strcmp(v, "auto") == 0) precond_auto = true;
            else if (strcmp(v, "none") == 0) precond_auto = false;
            else {
                fprintf(stderr, "ERROR: --precond must be auto or none (got '%s').\n", v);
                return 1;
            }
            precond_given = true;
            continue;
        }
        if (strcmp(argv[i], "--min-weight") == 0) {
            if (!need_value(i) || !real_arg(++i, min_weight)) return 1;
            if (!(min_weight >= 0)) return range_error(i, ">= 0");
            continue;
        }
        if (strcmp(argv[i], "--support-sigma") == 0) {
            if (!need_value(i) || !real_arg(++i, support)) return 1;
            if (!(support >= 0)) return range_error(i, ">= 0");
            continue;
        }
        if (strcmp(argv[i], "--cg-tol") == 0) {
            if (!need_value(i) || !real_arg(++i, cg_tol)) return 1;
            cg_tol_given = true;
            if (!(cg_tol > 0)) return range_error(i, "> 0");
            continue;
        }
        if (strcmp(argv[i], "--cg-iter") == 0) {
            long long v;
            if (!need_value(i) || !count_arg(++i, 1, INT_MAX, v)) return 1;
            cg_maxiter = (int)v;
            cg_iter_given = true;
            continue;
        }
        if (strcmp(argv[i], "--write-grad") == 0) {
            if (!need_value(i)) return 1;
            write_grad = argv[++i];
            continue;
        }
        if (strcmp(argv[i], "--legacy") == 0) {
            fprintf(stderr, "ERROR: --legacy was removed: kernel files without sigma0 or kernel_form, written\n"
                    "  by older FK versions, are not read.\n");
            return 1;
        }
        if (strcmp(argv[i], "--allow-partial") == 0) {
            allow_partial = true;
            continue;
        }
        if (strcmp(argv[i], "--all-czar") == 0) {
            all_czar = true;
            continue;
        }
        if (strcmp(argv[i], "--all-components") == 0) {
            all_components = true;
            continue;
        }
        if (strcmp(argv[i], "--seed") == 0) {
            if (!need_value(i)) return 1;
            const char *v = argv[++i];
            char *end = NULL;
            errno = 0;
            master_seed = strtoull(v, &end, 10);
            if (!(v[0] >= '0' && v[0] <= '9') || *end != '\0' || errno == ERANGE) {
                fprintf(stderr, "ERROR: --seed needs a non-negative integer (got '%s').\n", v);
                return 1;
            }
            seed_given = true;
            continue;
        }
        if (strcmp(argv[i], "--ti-dims") == 0) {
            if (i + 1 >= argc) {
                fprintf(stderr, "ERROR: --ti-dims requires a comma-separated list of axes.\n");
                return 1;
            }
            if (!axes_arg(++i, explicit_ti)) return 1;
            continue;
        }
        if (argv[i][0] == '-' && argv[i][1] != '\0') {
            const char opt = argv[i][1];
            // Short options match exactly, so -seed is refused rather than read as -s.
            if (argv[i][2] != '\0' || !strchr("nftgsmiodSv", opt)) {
                fprintf(stderr, "ERROR: unknown option %s (see --help).\n", argv[i]);
                return 1;
            }
            if (opt != 'v' && !need_value(i)) return 1;
            long long n;
            switch (opt) {
            case 'n':
                if (!count_arg(++i, 0, 1000000000000000LL, n)) return 1;
                mc_option_given = true;
                break;
            case 'f':
                if (!real_arg(++i, mc_hill_factor)) return 1;
                if (!(mc_hill_factor >= 0 && mc_hill_factor <= 1)) return range_error(i, "between 0 and 1");
                mc_option_given = true;
                break;
            case 't':
                if (!real_arg(++i, kT_override)) return 1;
                if (!(kT_override > 0)) return range_error(i, "> 0");
                break;
            case 'g':
                // 0 means automatic; 1 is refused.
                if (!count_arg(++i, 0, INT_MAX, n)) return 1;
                if (n == 1) return range_error(i, "0 (auto) or >= 2");
                grid_pts = (int)n;
                break;
            case 's':
                if (!real_arg(++i, nsigma)) return 1;
                if (!(nsigma > 0)) return range_error(i, "> 0");
                break;
            case 'm':
                if (!real_arg(++i, minpop)) return 1;
                if (!(minpop >= 0 && minpop < 1)) return range_error(i, "at least 0 and below 1");
                break;
            case 'i': single_input = argv[++i]; break;
            case 'o': output = argv[++i]; output_given = true; break;
            case 'd': scan_dir = argv[++i]; break;
            case 'S':
                if (!count_arg(++i, 0, 1000000000000000LL, n)) return 1;
                start_step = (long)n;
                break;
            case 'v': verbose = true; break;
            }
        } else {
            // A positional argument is the output directory
            out_dir = argv[i];
        }
    }

    // The network's parameter count (at most 128 inputs) must fit in an int.
    {
        const double W = nncfg.width, L = nncfg.depth;
        if (W * 128 + W + (L - 1) * (W * W + W) + W + 1 > INT_MAX) {
            fprintf(stderr, "ERROR: --nn-width %d with --nn-depth %d needs more than %d network "
                    "parameters.\n", nncfg.width, nncfg.depth, INT_MAX);
            return 1;
        }
    }

    // --colvars-literal: Colvars' solver settings unless given, and always plain CG.
    if (literal) {
        if (!cg_tol_given) cg_tol = 1e-6;
        if (!cg_iter_given) cg_maxiter = 10000;
        if (precond_given && precond_auto)
            printf("NOTE: --colvars-literal uses the plain conjugate gradient of Colvars; "
                   "--precond auto is ignored.\n");
        precond_auto = false;
    }

    if (mc_option_given)
        printf("NOTE: -h, -n, -f, --hill and --hill-factor steered Monte Carlo integration, which "
               "has been removed; they are ignored.\n");

    // Fixed seed unless --seed, so network runs repeat exactly.
    nncfg.seed = master_seed;
    printf("Seed: %llu%s (used by the network route)\n", master_seed,
           seed_given ? " (--seed)" : " (default)");

    RunOptions opt;
    opt.grid_pts = grid_pts;
    opt.nsigma = nsigma;
    opt.minpop = minpop;
    opt.min_weight = min_weight;
    opt.support = support;
    opt.allow_partial = allow_partial;
    opt.verbose = verbose;
    opt.all_components = all_components;
    opt.literal = literal;
    opt.precond_auto = precond_auto;
    opt.cg_maxiter = cg_maxiter;
    opt.cg_tol = cg_tol;
    opt.method = method;
    opt.nncfg = nncfg;
    opt.write_grad = write_grad;

    // Single-file mode
    if (single_input) {
        Meta meta;
        std::vector<Kernel> kernels;
        printf("Reading CZAR kernels from: %s\n", single_input);
        if (!parse_czar_file(single_input, meta, kernels, opt.allow_partial)) return 1;

        if (kT_override > 0) meta.kT = kT_override;
        if (!kT_usable(meta, single_input)) return 1;

        printf("  dim=%d  kT=%.5f %s  kernels=%d\n", meta.dim, meta.kT,
               meta.energy_unit.empty() ? "input-units" : meta.energy_unit.c_str(),
               (int)kernels.size());
        printf("  periodic: ");
        for (int d = 0; d < meta.dim; d++) printf("%s%s", d?",":"", meta.periodic[d]?"true":"false");
        printf("\n");
        printf("  sigma0: ");
        for (int d = 0; d < meta.dim; d++) printf("%s%.6f", d?",":"", meta.sigma0[d]);
        printf("  (KDE normalization active)\n");
        if ((int)meta.sigma_min.size() == meta.dim) {
            printf("  sigma_min: ");
            for (int d = 0; d < meta.dim; d++) printf("%s%.6f", d?",":"", meta.sigma_min[d]);
            printf("\n");
        }

        // CZAR or TI per axis, see resolve_ti_dims
        if (!check_ti_dims(explicit_ti, meta.dim)) return 1;
        std::vector<bool> ti_dim = resolve_ti_dims(meta, explicit_ti, all_czar);
        printf("  axis treatment: ");
        for (int d = 0; d < meta.dim; d++)
            printf("%sz%d=%s", d?", ":"", d,
                   ti_dim[d] ? (!explicit_ti.empty() ? "TI(--ti-dims)"
                                : ((int)meta.axis_estimator.size() == meta.dim)
                                ? "TI(estimator)" : "TI(kappa=0)")
                             : "CZAR");
        printf("\n");

        const FileStatus st = integrate_file(meta, kernels, ti_dim, opt, output, true, output);
        if (st == FILE_FAILED || g_write_failures) return 1;
        printf("Done.\n");
        if (st == FILE_EMPTY) return EXIT_EMPTY_DOMAIN;
        return st == FILE_UNCONVERGED ? EXIT_NOT_CONVERGED : 0;
    }

    // Batch mode, the default.  The output directory is the positional argument or -o.
    if (!out_dir && output_given) out_dir = output;
    if (!out_dir) {
        fprintf(stderr, "ERROR: batch mode needs an output directory, given as the first "
                        "argument or with -o.\n");
        fprintf(stderr, "  Usage: %s <output_dir> [-d <scan_dir>] [options]\n", argv[0]);
        fprintf(stderr, "     or: %s -d <scan_dir> -o <output_dir> [options]\n", argv[0]);
        fprintf(stderr, "  For a single file use -i <file> [-o <output_file>].  "
                        "Run '%s --help' for full help.\n", argv[0]);
        return 1;
    }

    int n_failed = 0, n_unconverged = 0;
    const int n_empty = process_batch(std::string(scan_dir), std::string(out_dir), opt,
                                      start_step, explicit_ti, all_czar,
                                      kT_override, n_failed, n_unconverged);

    if (g_write_failures) {
        fprintf(stderr, "ERROR: %d output file(s) could not be written.\n", g_write_failures);
        return 1;
    }
    if (n_failed > 0) {
        fprintf(stderr, "ERROR: %d snapshot(s) gave no result (see above).\n", n_failed);
        return 1;
    }
    if (n_empty > 0) return EXIT_EMPTY_DOMAIN;
    return n_unconverged > 0 ? EXIT_NOT_CONVERGED : 0;
}
