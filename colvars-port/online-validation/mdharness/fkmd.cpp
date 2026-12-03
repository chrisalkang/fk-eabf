// fkmd.cpp -- deterministic CPU mini-MD proxy for validating colvarbias_fk.
//
// Emulates the NAMD/Colvars contract that matters to FK:
//   * total forces are from the PREVIOUS Colvars call (total_forces_same_step = false)
//   * Colvars runs every `tsf` MD steps (globalMasterFrequency); its forces are applied
//     impulse-style on the call step only, and total forces are saved on call steps only
//   * a new "run" statement re-evaluates its first step without incrementing the step
//     counter and with simulation_continuing() = true
//   * a new process starts at firstTimestep S with step_relative 0
//
// Usage: fkmd <config.in> <out.traj> <mode> [args]
//   mode "cont N"                 one segment of N steps
//   mode "split N1 N2"            two run statements in one process
//   mode "restart N1 N2 bin|txt"  segment 1, save state, NEW module, segment 2
// Options (env): FKMD_TSF (default 1), FKMD_SEED (default 7), FKMD_T (300), FKMD_NAN_STEP (none),
//   FKMD_T_SPLIT (split mode: the target temperature for the second run statement, set
//   before it as NAMD does after "langevinTemp"; none)

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvar.h"
#include "colvarbias.h"
#include "colvars_version.h"

static int env_int(char const *k, int d) { char const *v = std::getenv(k); return v ? std::atoi(v) : d; }
static double env_dbl(char const *k, double d) { char const *v = std::getenv(k); return v ? std::atof(v) : d; }

struct Engine {
  static constexpr int NA = 6;
  std::vector<cvm::rvector> x, v, fsys, fcv, ftot_report;
  std::vector<bool> mobile;
  double mass = 12.0, dt = 1.0, gamma = 0.01, kT = 0.0;
  std::mt19937_64 rng;
  std::normal_distribution<double> nd{0.0, 1.0};
  // potential parameters (kcal/mol, A, rad)
  double R = 1.5, Z = 2.0, kr = 40.0, kz = 40.0, A = 2.5, B = 0.6;
  double h = 3.0, r0 = 4.0, w = 1.0;
  static constexpr double conv = 4.184e-4;  // (kcal/mol/A)/amu -> A/fs^2

  void init(unsigned long long seed, double T) {
    kT = 0.001987191 * T;
    rng.seed(seed);
    x.assign(NA, cvm::rvector(0, 0, 0)); v = x; fsys = x; fcv = x; ftot_report = x;
    mobile.assign(NA, false);
    x[0] = cvm::rvector(1.5, 0.0, -0.5);
    x[1] = cvm::rvector(0.0, 0.0, 0.0);
    x[2] = cvm::rvector(0.0, 0.0, 1.5);
    double const p0 = 60.0 * M_PI / 180.0;
    x[3] = cvm::rvector(R * std::cos(p0), R * std::sin(p0), Z); mobile[3] = true;
    x[4] = cvm::rvector(20.0, 0.0, 0.0);
    x[5] = cvm::rvector(23.0, 0.0, 0.0); mobile[5] = true;
  }

  void compute_fsys() {
    for (auto &f : fsys) f = cvm::rvector(0, 0, 0);
    {  // torsion atom
      cvm::rvector const &p = x[3];
      double const rho = std::sqrt(p.x * p.x + p.y * p.y);
      double const ph = std::atan2(p.y, p.x);
      double const dUdph = -3.0 * A * std::sin(3.0 * ph) - B * std::sin(ph);
      double const dUdrho = 2.0 * kr * (rho - R);
      fsys[3].x = -(dUdrho * p.x / rho + dUdph * (-p.y / (rho * rho)));
      fsys[3].y = -(dUdrho * p.y / rho + dUdph * (p.x / (rho * rho)));
      fsys[3].z = -(2.0 * kz * (p.z - Z));
      // Reaction on the fixed atom 1 (azimuth 0, rho 1.5): a torsion acts on all four atoms, and Colvars'
      // dihedral total force averages the projections from atoms 1 and 4.  Atom 1 does not move.
      fsys[0].y += dUdph / 1.5;
    }
    {  // distance atom about anchor
      cvm::rvector const d = x[5] - x[4];
      double const r = d.norm();
      double const s = (r - r0) / w;
      double const dUdr = 2.0 * h * (s * s - 1.0) * 2.0 * (r - r0) / (w * w);
      cvm::rvector const f = (-dUdr / r) * d;
      fsys[5] += f;
      fsys[4] -= f;
    }
  }

  void half_kick(std::vector<cvm::rvector> const &F) {
    for (int i = 0; i < NA; ++i) if (mobile[i]) v[i] += (0.5 * dt * conv / mass) * F[i];
  }
  void drift_half() {
    for (int i = 0; i < NA; ++i) if (mobile[i]) x[i] += (0.5 * dt) * v[i];
  }
  void ou() {
    double const c1 = std::exp(-gamma * dt), c2 = std::sqrt(1.0 - c1 * c1);
    double const sv = std::sqrt(kT * conv / mass);
    for (int i = 0; i < NA; ++i) if (mobile[i]) {
      v[i].x = c1 * v[i].x + c2 * sv * nd(rng);
      v[i].y = c1 * v[i].y + c2 * sv * nd(rng);
      v[i].z = c1 * v[i].z + c2 * sv * nd(rng);
    }
  }

  std::string save() const {
    std::ostringstream os; os.precision(17);
    for (int i = 0; i < NA; ++i) os << x[i].x << " " << x[i].y << " " << x[i].z << " "
                                    << v[i].x << " " << v[i].y << " " << v[i].z << "\n";
    os << rng << "\n" << nd << "\n";
    return os.str();
  }
  void load(std::string const &s) {
    std::istringstream is(s);
    for (int i = 0; i < NA; ++i) is >> x[i].x >> x[i].y >> x[i].z >> v[i].x >> v[i].y >> v[i].z;
    is >> rng >> nd;
  }
};


class fkmd_proxy : public colvarproxy {
public:
  Engine *eng;
  std::ofstream logf;
  std::mt19937_64 rng_cv;
  std::normal_distribution<double> nd_cv{0.0, 1.0};
  bool first_call = true;
  long long prev_md_step = -1;

  fkmd_proxy(Engine *e, int tsf, double T, std::string const &prefix) : eng(e), rng_cv(4242) {
    version_int = get_version_from_string(COLVARS_VERSION);
    b_simulation_running = true;
    b_simulation_continuing = false;
    updated_masses_ = updated_charges_ = true;
    boltzmann_ = 0.001987191;
    set_target_temperature(T);
    set_integration_timestep(1.0);
    set_time_step_factor(tsf);
    logf.open(prefix + ".log", std::ios::app);
    cvmodule = new colvarmodule(this);
    cvmodule->cv_traj_freq = 0;
    cvmodule->restart_out_freq = 0;
    set_output_prefix(prefix);
    set_nonperiodic_<fkmd_proxy>(0);
  }
  ~fkmd_proxy() override {}

  // No periodic boundaries, through either the older boundaries_type API or the newer
  // boundaries_ object, whichever this Colvars has.
  template <typename P>
  auto set_nonperiodic_(int) -> decltype(std::declval<P &>().boundaries_.reset(), void()) {
    static_cast<P *>(this)->boundaries_.reset();
  }
  template <typename P>
  void set_nonperiodic_(long) {
    static_cast<P *>(this)->boundaries_type = P::boundaries_non_periodic;
    static_cast<P *>(this)->reset_pbc_lattice();
  }

  int setup() override { set_nonperiodic_<fkmd_proxy>(0); return COLVARS_OK; }
  void request_total_force(bool yesno) override { total_force_requested = yesno; }
  bool total_forces_enabled() const override { return total_force_requested; }
  bool total_forces_same_step() const override { return false; }
  void log(std::string const &m) override { logf << m; logf.flush(); }
  void error(std::string const &m) override { add_error_msg(m); logf << "ERROR: " << m; logf.flush(); std::cerr << "colvars error: " << m; }
  int check_atom_id(int n) override { return (n >= 1 && n <= Engine::NA) ? n - 1 : COLVARS_INPUT_ERROR; }
  int init_atom(int n) override {
    int aid = n - 1;
    for (size_t i = 0; i < atoms_ids.size(); i++)
      if (atoms_ids[i] == aid) { atoms_refcount[i] += 1; return i; }
    aid = check_atom_id(n);
    if (aid < 0) return COLVARS_INPUT_ERROR;
    int const idx = add_atom_slot(aid);
    atoms_masses[idx] = eng->mass;
    return idx;
  }
  cvm::real rand_gaussian() override { return nd_cv(rng_cv); }

  // One Colvars call at MD step md_step; fills eng->fcv.  Mirrors colvarproxy_namd::calculate.
  int colvars_call(long long md_step, int tsf) {
    if (first_call) {
      first_call = false;
      b_simulation_continuing = false;
    } else if (md_step - prev_md_step == tsf) {
      cvmodule->it += tsf;
      b_simulation_continuing = false;
    } else {
      b_simulation_continuing = true;   // new run statement: same step re-evaluated
    }
    prev_md_step = md_step;
    for (size_t i = 0; i < atoms_ids.size(); i++) {
      atoms_positions[i] = eng->x[atoms_ids[i]];
      atoms_new_colvar_forces[i] = cvm::rvector(0, 0, 0);
    }
    // FKMD_TF_INVALID_STEP: no total forces on that step, as at a LAMMPS run setup.
    static long long const tf_invalid_step = env_int("FKMD_TF_INVALID_STEP", -1);
    if (total_force_requested && cvmodule->step_relative() > 0 && md_step != tf_invalid_step) {
      for (size_t i = 0; i < atoms_ids.size(); i++) atoms_total_forces[i] = eng->ftot_report[atoms_ids[i]];
      set_total_forces_valid();
    } else {
      set_total_forces_invalid();
    }
    // FKMD_NAN_STEP: the last atom's x is NaN for the Colvars call of that step only, and
    // the forces of that call are dropped, so the dynamics stay finite.
    static long long const nan_step = env_int("FKMD_NAN_STEP", -1);
    bool const inject = (md_step == nan_step);
    if (inject) atoms_positions.back().x = std::numeric_limits<double>::quiet_NaN();
    int err = cvmodule->calc();
    if (inject) for (auto &f : atoms_new_colvar_forces) f = cvm::rvector(0, 0, 0);
    for (auto &f : eng->fcv) f = cvm::rvector(0, 0, 0);
    for (size_t i = 0; i < atoms_ids.size(); i++) eng->fcv[atoms_ids[i]] += atoms_new_colvar_forces[i];
    return err;
  }
};


struct Runner {
  Engine eng;
  int tsf;
  double T;
  std::string conf, prefix;
  std::ofstream traj;
  fkmd_proxy *P = nullptr;

  void new_module() {
    P = new fkmd_proxy(&eng, tsf, T, prefix);
    if (P->cvmodule->read_config_string(conf) != COLVARS_OK) { std::cerr << "config failed\n"; std::exit(3); }
    P->cvmodule->setup_output();
    P->log(std::string("\n") + P->cvmodule->feature_report(0) + "\n");  // as colvarproxy_namd::setup()
  }
  void finish_module() { delete P; P = nullptr; }

  void record(long long md_step) {
    colvarmodule *cvm_ = P->cvmodule;
    traj.precision(17);
    traj << md_step << " " << cvm_->step_absolute() << " " << (P->simulation_continuing() ? 1 : 0);
    for (size_t i = 0; i < cvm_->variables()->size(); ++i) {
      colvar *cv = (*cvm_->variables())[i];
      traj << " " << cv->value().real_value << " " << cv->actual_value().real_value;
    }
    for (int a : {3, 5}) traj << " " << eng.x[a].x << " " << eng.x[a].y << " " << eng.x[a].z
                              << " " << eng.fcv[a].x << " " << eng.fcv[a].y << " " << eng.fcv[a].z;
    traj << "\n";
  }

  // NAMD-like segment: forces at S..S+N, integrate S -> S+N
  int segment(long long S, long long N) {
    for (long long t = S; t <= S + N; ++t) {
      eng.compute_fsys();
      bool const call = (t % tsf) == 0;
      if (call) {
        if (P->colvars_call(t, tsf) != COLVARS_OK || P->cvmodule->get_error()) return 1;
        for (int i = 0; i < Engine::NA; ++i) eng.ftot_report[i] = eng.fsys[i] + eng.fcv[i];
        record(t);
      } else {
        for (auto &f : eng.fcv) f = cvm::rvector(0, 0, 0);
      }
      std::vector<cvm::rvector> F(Engine::NA);
      for (int i = 0; i < Engine::NA; ++i) F[i] = eng.fsys[i] + eng.fcv[i];
      if (t > S) eng.half_kick(F);
      if (t < S + N) { eng.half_kick(F); eng.drift_half(); eng.ou(); eng.drift_half(); }
    }
    P->post_run();
    return 0;
  }
};


int main(int argc, char **argv)
{
  if (argc < 5) { std::cerr << "usage\n"; return 2; }
  Runner R;
  {
    std::ifstream f(argv[1]); std::stringstream ss; ss << f.rdbuf(); R.conf = ss.str();
  }
  R.tsf = env_int("FKMD_TSF", 1);
  R.T = env_dbl("FKMD_T", 300.0);
  std::string const out = argv[2];
  R.prefix = out.substr(0, out.rfind('.'));
  R.traj.open(out);
  R.eng.init(env_int("FKMD_SEED", 7), R.T);
  std::string const mode = argv[3];
  int rc = 0;
  if (mode == "cont") {
    R.new_module();
    rc = R.segment(0, std::atoll(argv[4]));
    R.finish_module();
  } else if (mode == "split") {
    long long const N1 = std::atoll(argv[4]), N2 = std::atoll(argv[5]);
    R.new_module();
    rc = R.segment(0, N1);
    if (char const *t2 = std::getenv("FKMD_T_SPLIT")) {
      R.eng.kT = 0.001987191 * std::atof(t2);
      R.P->set_target_temperature(std::atof(t2));
      R.P->cvmodule->update_engine_parameters();
    }
    if (!rc) rc = R.segment(N1, N2);
    R.finish_module();
  } else if (mode == "restart") {
    long long const N1 = std::atoll(argv[4]), N2 = std::atoll(argv[5]);
    std::string const kind = argv[6];
    R.new_module();
    rc = R.segment(0, N1);
    std::string eng_state = R.eng.save();
    std::string txt; std::vector<unsigned char> bin;
    if (kind == "bin") R.P->cvmodule->write_state_buffer(bin);
    else R.P->cvmodule->write_restart_string(txt);
    R.finish_module();
    if (!rc) {
      R.eng.load(eng_state);
      R.new_module();
      colvarmodule *m = R.P->cvmodule;
      if (kind == "bin") {
        m->set_input_state_buffer(bin);
        m->setup_input();
      } else {
        std::istringstream is(txt);
        m->read_state(is);
      }
      m->setup_output();
      m->set_initial_step(N1);
      if (m->get_error()) { std::cerr << "state load failed\n"; return 4; }
      rc = R.segment(N1, N2);
      R.finish_module();
    }
  } else if (mode == "save") {          // save N statefile bin|txt
    long long const N = std::atoll(argv[4]);
    std::string const sf = argv[5], kind = argv[6];
    R.new_module();
    rc = R.segment(0, N);
    { std::ofstream e(sf + ".eng"); e << N << "\n" << R.eng.save(); }
    if (kind == "bin") {
      std::vector<unsigned char> bin; R.P->cvmodule->write_state_buffer(bin);
      std::ofstream b(sf, std::ios::binary); b.write(reinterpret_cast<char const *>(bin.data()), bin.size());
    } else {
      std::string txt; R.P->cvmodule->write_restart_string(txt);
      std::ofstream t(sf); t << txt;
    }
    R.finish_module();
  } else if (mode == "load") {          // load statefile bin|txt N2
    std::string const sf = argv[4], kind = argv[5];
    long long const N2 = std::atoll(argv[6]);
    long long N = 0;
    { std::ifstream e(sf + ".eng"); std::string line; std::getline(e, line); N = std::atoll(line.c_str());
      std::stringstream rest; rest << e.rdbuf(); R.eng.load(rest.str()); }
    R.new_module();
    colvarmodule *m = R.P->cvmodule;
    if (kind == "bin") {
      std::ifstream b(sf, std::ios::binary);
      std::vector<unsigned char> bin((std::istreambuf_iterator<char>(b)), std::istreambuf_iterator<char>());
      m->set_input_state_buffer(bin);
      m->setup_input();
    } else {
      std::ifstream t(sf); std::stringstream ss; ss << t.rdbuf();
      std::istringstream is(ss.str()); m->read_state(is);
    }
    m->setup_output();
    m->set_initial_step(N);
    if (m->get_error()) { std::cerr << "state load failed\n"; return 4; }
    rc = R.segment(N, N2);
    R.finish_module();
  } else {
    std::cerr << "bad mode\n"; return 2;
  }
  return rc;
}
