#include "pair_magnetic_dipole_spatial.h"

#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "memory.h"
#include "neigh_list.h"
#include "neighbor.h"
#include "update.h"
#include "utils.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;
namespace {
constexpr double C = 1.0e-7;  // mu_0/(4*pi), SI
constexpr double PI = 3.1415926535897932384626433832795;
constexpr double MU0 = 4.0 * PI * C;
}

PairMagneticDipoleSpatial::PairMagneticDipoleSpatial(LAMMPS *lmp) : Pair(lmp),
    type_factor_(nullptr), factors_defined_(false), enabled_(true)
{
  single_enable = 0;
  restartinfo = 0;
  no_virial_fdotr_compute = 1;
}

PairMagneticDipoleSpatial::~PairMagneticDipoleSpatial()
{
  if (allocated) {
    memory->destroy(setflag);
    memory->destroy(cutsq);
    memory->destroy(type_factor_);
  }
}

void PairMagneticDipoleSpatial::settings(int narg, char **arg)
{
  if (narg != 6) error->all(FLERR, "magnetic/dipole/spatial needs Bo G cutoff d m g");
  bo_ = utils::numeric(FLERR, arg[0], false, lmp);
  gradient_ = utils::numeric(FLERR, arg[1], false, lmp);
  cutoff_ = utils::numeric(FLERR, arg[2], false, lmp);
  diameter_ = utils::numeric(FLERR, arg[3], false, lmp);
  mass_ = utils::numeric(FLERR, arg[4], false, lmp);
  gravity_ = utils::numeric(FLERR, arg[5], false, lmp);
  if (!std::isfinite(bo_) || !std::isfinite(gradient_) || !std::isfinite(cutoff_) ||
      !std::isfinite(diameter_) || !std::isfinite(mass_) || !std::isfinite(gravity_) ||
      bo_ < 0 || cutoff_ <= 0 || diameter_ <= 0 || mass_ <= 0 || gravity_ <= 0)
    error->all(FLERR, "Invalid magnetic/dipole/spatial parameters");
  if (std::strcmp(update->unit_style, "si") != 0)
    error->all(FLERR, "magnetic/dipole/spatial requires units si");
  alpha_ = 3.0 * (PI * diameter_*diameter_*diameter_ / 6.0) / MU0;
  const double cm = 0.5 * bo_ * mass_ * gravity_ * std::pow(diameter_, 4);
  b0_ = std::sqrt(cm / (3.0 * C * alpha_*alpha_));
  cutforce = cutoff_;
}

void PairMagneticDipoleSpatial::allocate()
{
  allocated = 1;
  const int n = atom->ntypes;
  memory->create(setflag, n+1, n+1, "magnetic_spatial:setflag");
  memory->create(cutsq, n+1, n+1, "magnetic_spatial:cutsq");
  memory->create(type_factor_, n+1, "magnetic_spatial:type_factor");
  for (int i=1; i<=n; ++i) {
    type_factor_[i] = 1.0;
    for (int j=1; j<=n; ++j) setflag[i][j] = 0;
  }
}

void PairMagneticDipoleSpatial::coeff(int narg, char **arg)
{
  if (narg == 3 && !std::strcmp(arg[0], "*") && !std::strcmp(arg[1], "*")) {
    if (!std::strcmp(arg[2], "activate")) enabled_ = true;
    else if (!std::strcmp(arg[2], "deactivate")) enabled_ = false;
    else error->all(FLERR, "magnetic/dipole/spatial option must be activate or deactivate");
    return;
  }
  if (!allocated) allocate();
  if (narg == 2 && !std::strcmp(arg[0], "*") && !std::strcmp(arg[1], "*")) {
    for (int i=1; i<=atom->ntypes; ++i) type_factor_[i] = 1.0;
  } else if (narg == atom->ntypes+2 && !std::strcmp(arg[0], "*") && !std::strcmp(arg[1], "*")) {
    for (int i=1; i<=atom->ntypes; ++i) {
      type_factor_[i] = utils::numeric(FLERR, arg[i+1], false, lmp);
      if (!std::isfinite(type_factor_[i]) || type_factor_[i] < 0 || type_factor_[i] > 1)
        error->all(FLERR, "magnetic/dipole/spatial factors must be in [0,1]");
    }
  } else error->all(FLERR, "magnetic/dipole/spatial pair_coeff syntax: * * [factors]");
  for (int i=1; i<=atom->ntypes; ++i)
    for (int j=i; j<=atom->ntypes; ++j) setflag[i][j] = 1;
  factors_defined_ = true;
}

void PairMagneticDipoleSpatial::init_style()
{
  if (std::strcmp(update->unit_style, "si") || domain->dimension != 2 ||
      !atom->radius_flag || !atom->omega_flag || !atom->torque_flag)
    error->all(FLERR, "magnetic/dipole/spatial needs SI, dimension 2, sphere atoms");
  if (force->newton_pair)
    error->all(FLERR, "magnetic/dipole/spatial requires newton pair off");
  if (comm->nprocs != 1)
    error->all(FLERR, "magnetic/dipole/spatial currently supports one MPI rank only");
  if (!factors_defined_)
    error->all(FLERR, "magnetic/dipole/spatial requires pair_coeff factors");
  neighbor->add_request(this);  // default half list, as in validated mix plugin
}

double PairMagneticDipoleSpatial::init_one(int i, int j)
{
  if (!setflag[i][j]) error->all(FLERR, "Missing spatial magnetic pair_coeff");
  setflag[j][i] = setflag[i][j];
  return cutoff_;
}

void PairMagneticDipoleSpatial::compute(int eflag, int vflag)
{
  ev_init(eflag, vflag);
  if (!enabled_) return;
  // LAMMPS requests a virial even for ordinary run 0/thermo. For G != 0 we
  // tally an origin-referenced symmetric diagnostic including the one-body
  // field and both non-reciprocal pair forces. It is NOT a bulk pressure.
  double **x = atom->x;
  double **f = atom->f;
  int *type = atom->type;
  const int nlocal = atom->nlocal;
  const int newton_pair = force->newton_pair;
  const double g = gradient_;

  // One-body force and external induction energy: exactly once per local atom.
  for (int i=0; i<nlocal; ++i) {
    const double a = type_factor_[type[i]];
    if (a == 0) continue;
    const double bx = b0_ + g*x[i][1];
    const double by = g*x[i][0];
    f[i][0] += a*alpha_*g*by;
    f[i][1] += a*alpha_*g*bx;
    if (g != 0 && vflag_global) {
      virial[0] += x[i][0]*a*alpha_*g*by;
      virial[1] += x[i][1]*a*alpha_*g*bx;
      virial[3] += 0.5*(x[i][0]*a*alpha_*g*bx+x[i][1]*a*alpha_*g*by);
    }
    if (g != 0 && vflag_atom) {
      vatom[i][0] += x[i][0]*a*alpha_*g*by;
      vatom[i][1] += x[i][1]*a*alpha_*g*bx;
      vatom[i][3] += 0.5*(x[i][0]*a*alpha_*g*bx+x[i][1]*a*alpha_*g*by);
    }
    const double u = -0.5*a*alpha_*(bx*bx + by*by);
    if (eflag_global) eng_vdwl += u;
    if (eflag_atom) eatom[i] += u;
  }

  for (int ii=0; ii<list->inum; ++ii) {
    const int i = list->ilist[ii];
    const double ai = type_factor_[type[i]];
    if (ai == 0) continue;
    const double mi[3] = {ai*alpha_*(b0_ + g*x[i][1]), ai*alpha_*g*x[i][0], 0};
    for (int jj=0; jj<list->numneigh[i]; ++jj) {
      const int encoded = list->firstneigh[i][jj];
      const int j = encoded & NEIGHMASK;
      const double aj = type_factor_[type[j]];
      const double special = force->special_lj[sbmask(encoded)];
      if (aj == 0 || special == 0) continue;
      const double r[3] = {x[i][0]-x[j][0], x[i][1]-x[j][1], x[i][2]-x[j][2]};
      const double rsq = r[0]*r[0]+r[1]*r[1]+r[2]*r[2];
      if (rsq >= cutoff_*cutoff_) continue;
      if (!(rsq > 0) || !std::isfinite(rsq))
        error->all(FLERR, "Coincident or invalid spatial dipole centers");
      const double mj[3] = {aj*alpha_*(b0_ + g*x[j][1]), aj*alpha_*g*x[j][0], 0};
      const double invr = 1.0/std::sqrt(rsq);
      const double invr2 = invr*invr, invr3 = invr2*invr, invr5 = invr3*invr2;
      const double qi = mi[0]*r[0]+mi[1]*r[1]+mi[2]*r[2];
      const double qj = mj[0]*r[0]+mj[1]*r[1]+mj[2]*r[2];
      const double dot = mi[0]*mj[0]+mi[1]*mj[1]+mi[2]*mj[2];
      const double common = dot-5.0*qi*qj*invr2;
      const double scale = 3.0*C*special*invr5;
      double fs[3], fi[3], fj[3];
      for (int k=0; k<3; ++k) {
        fs[k] = scale*(common*r[k]+qj*mi[k]+qi*mj[k]);
        fi[k] = fs[k]; fj[k] = -fs[k];
      }
      if (g != 0) {
        // dU/dmu_i and dU/dmu_j; J=alpha*a*[[0,G],[G,0]].
        const double hi[2] = {C*special*invr3*(mj[0]-3*qj*invr2*r[0]),
                              C*special*invr3*(mj[1]-3*qj*invr2*r[1])};
        const double hj[2] = {C*special*invr3*(mi[0]-3*qi*invr2*r[0]),
                              C*special*invr3*(mi[1]-3*qi*invr2*r[1])};
        fi[0] -= ai*alpha_*g*hi[1]; fi[1] -= ai*alpha_*g*hi[0];
        fj[0] -= aj*alpha_*g*hj[1]; fj[1] -= aj*alpha_*g*hj[0];
      }
      for (int k=0; k<3; ++k) {
        f[i][k] += fi[k];
        if (newton_pair || j<nlocal) f[j][k] += fj[k];
      }
      const double energy = eflag ? C*special*invr3*(dot-3*qi*qj*invr2) : 0;
      if (evflag) ev_tally_xyz(i,j,nlocal,newton_pair,energy,0,
                              g == 0 ? fs[0] : 0, g == 0 ? fs[1] : 0,
                              g == 0 ? fs[2] : 0,r[0],r[1],r[2]);
      if (g != 0 && (vflag_global || vflag_atom)) {
        const double vi[4] = {x[i][0]*fi[0], x[i][1]*fi[1], x[i][2]*fi[2],
                              0.5*(x[i][0]*fi[1]+x[i][1]*fi[0])};
        const double vj[4] = {x[j][0]*fj[0], x[j][1]*fj[1], x[j][2]*fj[2],
                              0.5*(x[j][0]*fj[1]+x[j][1]*fj[0])};
        // Single-process production; no MPI ghost accounting is claimed.
        if (vflag_global) {
          virial[0] += vi[0]+vj[0]; virial[1] += vi[1]+vj[1];
          virial[2] += vi[2]+vj[2]; virial[3] += vi[3]+vj[3];
          virial[4] += x[i][0]*fi[2]+x[j][0]*fj[2];
          virial[5] += x[i][1]*fi[2]+x[j][1]*fj[2];
        }
        if (vflag_atom) {
          for (int k=0; k<4; ++k) { vatom[i][k] += vi[k]; vatom[j][k] += vj[k]; }
          vatom[i][4] += x[i][0]*fi[2]; vatom[j][4] += x[j][0]*fj[2];
          vatom[i][5] += x[i][1]*fi[2]; vatom[j][5] += x[j][1]*fj[2];
        }
      }
    }
  }
  if (vflag_fdotr) virial_fdotr_compute();
}
