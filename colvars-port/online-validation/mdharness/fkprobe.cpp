// fkprobe.cpp -- evaluate the frozen FK field of a saved state at chosen lambda.
//
// A test tool built with the harness (build.sh): it reuses fkmd.cpp's proxy, loads a
// state written by "fkmd ... save", and calls colvarbias_fk's own neighbor-list and
// Nadaraya-Watson code, which are private, so it is compiled with -fno-access-control.
//
// Usage: fkprobe <config.in> <statefile> <bin|txt> <check>
//   antipode    on each periodic axis, the widest frozen kernel's support radius
//               (nsigmaCut x sigma) against half the period, and the jump of grad Z and
//               of the exploration force across that kernel's antipode.  Passes only if
//               every support ends at or before the antipode and no jump is found.
//   nlist-order the field (Z, ghat, grad Z) at lambda_c summed over neighbor lists built
//               at two points within nlistSkin of lambda_c, scanned over the domain; any
//               bitwise difference means the list order depends on where it was built.
//               Reports "not tested" unless the dense cell list is in use and a periodic
//               axis has at most 2 x reach cells (the stencil wraps onto itself).
//   values      calc_forces() with given coordinates returns the force of the frozen field
//               there (as the bias gives when it is itself at those coordinates) and leaves
//               the applied force, the counters and the call count of the MD step unchanged.
// Env: FKMD_T (300), as fkmd.

#include "colvarbias_fk.h"
#define main fkmd_main
#include "fkmd.cpp"
#undef main

#include <cstring>
#include <iomanip>

static colvarbias_fk *find_fk(colvarmodule *m)
{
  for (colvarbias *b : m->biases)
    if (colvarbias_fk *f = dynamic_cast<colvarbias_fk *>(b)) return f;
  return nullptr;
}

static bool same_bits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

int main(int argc, char **argv)
{
  if (argc < 5) { std::cerr << "usage: fkprobe config state bin|txt antipode|nlist-order|values\n"; return 2; }
  Runner R;
  { std::ifstream f(argv[1]); std::stringstream ss; ss << f.rdbuf(); R.conf = ss.str(); }
  R.tsf = 1;
  R.T = env_dbl("FKMD_T", 300.0);
  R.prefix = "fkprobe";
  R.eng.init(7, R.T);
  R.new_module();
  colvarmodule *m = R.P->cvmodule;
  std::string const kind = argv[3], check = argv[4];
  if (kind == "bin") {
    std::ifstream b(argv[2], std::ios::binary);
    std::vector<unsigned char> buf((std::istreambuf_iterator<char>(b)), std::istreambuf_iterator<char>());
    m->set_input_state_buffer(buf);
    m->setup_input();
  } else {
    std::ifstream t(argv[2]); std::stringstream ss; ss << t.rdbuf();
    std::istringstream is(ss.str()); m->read_state(is);
  }
  if (m->get_error()) { std::cerr << "state load failed\n"; return 4; }
  colvarbias_fk *fk = find_fk(m);
  if (!fk || fk->f_count_ == 0) { std::cerr << "no FK bias or empty frozen field\n"; return 4; }
  size_t const d = fk->num_variables();
  std::cout << std::setprecision(17);
  std::cout << "frozen kernels " << fk->f_count_ << ", nsigmaCut " << fk->fk_nsigmacut_ << "\n";

  if (check == "antipode") {
    double const kT = m->proxy->boltzmann() * m->proxy->target_temperature();
    double const c_ex = kT * (fk->fk_biasfactor_ - 1.0);
    int worst = 0;
    for (size_t i = 0; i < d; ++i) {
      double const L = fk->fk_period_[i];
      if (!(L > 0.0)) continue;
      size_t kmax = 0;
      for (size_t k = 0; k < fk->f_count_; ++k)
        if (fk->frozen_[k].sigma[i] > fk->frozen_[kmax].sigma[i]) kmax = k;
      auto const &K = fk->frozen_[kmax];
      double const s = K.sigma[i], R = fk->fk_nsigmacut_ * s;
      std::cout << "axis " << i << ": period " << L << ", widest frozen sigma " << s
                << ", support radius " << R << " vs half period " << 0.5 * L
                << (R > 0.5 * L ? "  -> support reaches past the antipode\n" : "  -> support ends at or before the antipode\n");
      // Approach the antipode of the widest kernel from both sides; other axes at its center.
      double const eps = 1e-7 * L;
      std::vector<double> lo(K.center), hi(K.center);
      lo[i] = fk->wrap_val_(i, K.center[i] + 0.5 * L - eps);
      hi[i] = fk->wrap_val_(i, K.center[i] + 0.5 * L + eps);
      std::vector<double> g, dzl, dzh; double Zl = 0, Zh = 0;
      fk->evaluate_nw_force_(lo, g, Zl, &dzl);
      fk->evaluate_nw_force_(hi, g, Zh, &dzh);
      double const jdz = dzh[i] - dzl[i];
      double const fl = -c_ex * dzl[i] / (fk->fk_z0_ + Zl), fh = -c_ex * dzh[i] / (fk->fk_z0_ + Zh);
      // One kernel's contribution: grad of its shifted weight flips sign with the
      // minimum-image difference, a jump of 2 Nk alpha (w(L/2) - w(R)) (L/2) / sigma^2.
      double expect = 0.0;
      if (R > 0.5 * L) {
        double const u = 0.25 * L * L / (s * s);
        expect = 2.0 * K.Nk * K.alpha * (std::exp(-0.5 * u) - fk->fk_val_at_cutoff_) * 0.5 * L / (s * s);
      }
      // Smooth background: the same 2 eps step half a width to either side, so that one
      // side outside every kernel does not leave it at zero.
      double bg = 0.0;
      for (double sh : {0.5 * s, -0.5 * s}) {
        std::vector<double> lo2(lo), hi2(hi), dz2l, dz2h; double t1, t2;
        lo2[i] = fk->wrap_val_(i, lo[i] + sh); hi2[i] = fk->wrap_val_(i, hi[i] + sh);
        fk->evaluate_nw_force_(lo2, g, t1, &dz2l); fk->evaluate_nw_force_(hi2, g, t2, &dz2h);
        bg = std::max(bg, std::fabs(dz2h[i] - dz2l[i]));
      }
      std::cout << "  grad Z on the two sides " << dzl[i] << " | " << dzh[i] << "  jump " << jdz
                << "  (one-kernel prediction " << expect << "; same step half a width away "
                << bg << ")\n"
                << "  exploration force on the two sides " << fl << " | " << fh << "  jump " << fh - fl << "\n";
      if (std::fabs(jdz) > 1e3 * bg + 1e-300) worst |= 1;
      if (R > 0.5 * L * (1.0 + 1e-12)) worst |= 2;
    }
    std::cout << (worst & 1 ? "RESULT: the exploration force jumps at an antipode\n"
                : worst & 2 ? "RESULT: a kernel reaches past the antipode (no jump resolved)\n"
                            : "RESULT: no jump at any antipode\n");
    return 0;
  }

  if (check == "nlist-order") {
    bool const dense = fk->fk_frozen_cell_list_valid_ && !fk->fk_frozen_cell_sparse_ &&
                       fk->fk_frozen_tree_.empty();
    // The stencil reach, as rebuild_frozen_nlist_ computes it.
    double const broad = (fk->fk_nsigmacut_ + fk->fk_nlist_skin_) * (1.0 + 1.0e-9);
    int const reach = static_cast<int>(std::ceil(broad / fk->fk_nsigmacut_));
    bool wraps = false;
    for (size_t i = 0; i < d; ++i) {
      bool const w = dense && fk->fk_period_[i] > 0.0 && fk->fk_frozen_cell_count_.size() == d &&
                     fk->fk_frozen_cell_count_[i] <= 2 * reach;
      wraps = wraps || w;
      std::cout << "axis " << i << ": " << (fk->fk_frozen_cell_count_.size() == d ? fk->fk_frozen_cell_count_[i] : 0)
                << " cells, period " << fk->fk_period_[i] << (w ? " (the stencil wraps onto itself)" : "") << "\n";
    }
    std::cout << "dense cell list " << (dense ? "in use" : "NOT in use") << ", reach " << reach << "\n";
    // Smallest frozen width per axis: the build points stay within nlistSkin of it.
    std::vector<double> smin(d, 1e300);
    for (size_t k = 0; k < fk->f_count_; ++k)
      for (size_t i = 0; i < d; ++i) smin[i] = std::min(smin[i], fk->frozen_[k].sigma[i]);
    int const n = 2000;
    long ndiff = 0, nfull = 0; double maxd = 0.0;
    std::vector<double> ga, gb, gf, da, db; double Za, Zb, Zf;
    for (int s = 0; s < n; ++s) {
      std::vector<double> c(d), a(d), b(d);
      for (size_t i = 0; i < d; ++i) {
        double const lo = fk->fk_period_[i] > 0.0 ? fk->fk_dom_lo_[i] : fk->fk_dom_lo_[i];
        double const len = fk->fk_period_[i] > 0.0 ? fk->fk_period_[i] : fk->fk_dom_len_[i];
        c[i] = lo + (s + 0.5) / n * len;
        double const h = 0.45 * fk->fk_nlist_skin_ * smin[i] / std::sqrt(double(d));
        a[i] = fk->wrap_val_(i, c[i] - h); b[i] = fk->wrap_val_(i, c[i] + h);
      }
      fk->rebuild_frozen_nlist_(a); std::vector<size_t> la = fk->fk_nlist_;
      fk->evaluate_nw_force_(c, ga, Za, &da, &la);
      fk->rebuild_frozen_nlist_(b); std::vector<size_t> lb = fk->fk_nlist_;
      fk->evaluate_nw_force_(c, gb, Zb, &db, &lb);
      fk->evaluate_nw_force_(c, gf, Zf, nullptr, nullptr);
      bool diff = !same_bits(Za, Zb);
      for (size_t i = 0; i < d; ++i) diff = diff || !same_bits(ga[i], gb[i]) || !same_bits(da[i], db[i]);
      if (diff) { ++ndiff; maxd = std::max(maxd, std::fabs(Za - Zb) / std::max(1e-300, std::fabs(Za))); }
      if (!same_bits(Za, Zf)) ++nfull;
    }
    std::cout << "points " << n << ": lists built at the two points give bitwise different sums at "
              << ndiff << " (max relative difference in Z " << maxd << "); list sum differs from the "
              << "full scan in the last bits at " << nfull << "\n";
    if (!dense || !wraps)
      std::cout << "RESULT: not tested (the dense cell list is not in use, or no periodic axis "
                   "has at most 2 x reach cells)\n";
    else
      std::cout << "RESULT: " << (ndiff ? "the summation order depends on where the list was built\n"
                                        : "the summation order does not depend on where the list was built\n");
    return 0;
  }
  if (check == "values") {
    // The bias sits on a frozen kernel; the probe is half a width away on every axis.
    std::vector<colvarvalue> home = fk->colvar_values, away = fk->colvar_values;
    for (size_t i = 0; i < d; ++i) {
      home[i].real_value = fk->frozen_[0].center[i];
      away[i].real_value = fk->wrap_val_(i, fk->frozen_[0].center[i] + 0.5 * fk->frozen_[0].sigma[i]);
    }
    auto forces = [&]() { std::vector<double> f(d); for (size_t i = 0; i < d; ++i) f[i] = fk->colvar_forces[i].real_value; return f; };
    fk->colvar_values = home;
    fk->calc_forces(nullptr);
    std::vector<double> const f_home = forces();
    std::vector<cvm::real> const applied = fk->fk_prev_applied_;
    unsigned long long const calls = fk->fk_calls_, capped = fk->fk_maxforce_total_;
    fk->calc_forces(&away);
    std::vector<double> const f_probe = forces();
    bool const untouched = fk->fk_prev_applied_ == applied && fk->fk_calls_ == calls && fk->fk_maxforce_total_ == capped;
    fk->colvar_values = away;
    fk->calc_forces(nullptr);
    std::vector<double> const f_there = forces();
    double err = 0.0, moved = 0.0, scale = 1e-300;
    for (size_t i = 0; i < d; ++i) {
      err = std::max(err, std::fabs(f_probe[i] - f_there[i]));
      moved = std::max(moved, std::fabs(f_there[i] - f_home[i]));
      scale = std::max(scale, std::fabs(f_there[i]));
    }
    std::cout << "force at the probe point against the bias placed there: largest difference " << err
              << " (force scale " << scale << "); the force differs from that at the bias's own point by " << moved
              << "; records of the MD step " << (untouched ? "unchanged" : "CHANGED") << "\n";
    bool const ok = moved > 1e-9 * scale && err <= 1e-10 * scale && untouched;
    std::cout << "RESULT: " << (ok ? "given values are used and the step records are left alone\n"
                                   : "calc_forces(values) does not behave as its interface says\n");
    return 0;
  }
  std::cerr << "unknown check\n";
  return 2;
}
