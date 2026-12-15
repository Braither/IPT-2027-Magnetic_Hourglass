#include "pair_magnetic_dipole_mix_time.h"

#include "atom.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "memory.h"
#include "neigh_list.h"
#include "neighbor.h"
#include "update.h"
#include "utils.h"

#include <algorithm>
#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;

PairMagneticDipoleMixTime::PairMagneticDipoleMixTime(LAMMPS *lmp) : Pair(lmp), type_factor_(nullptr),
    factors_defined_(false), enabled_(true), periodic_(false), frequency_(0.0), phase_(0.0), time_origin_(0.0)
{
  single_enable = 0;
  restartinfo = 0;
}

PairMagneticDipoleMixTime::~PairMagneticDipoleMixTime()
{
  if (allocated) {
    memory->destroy(setflag);
    memory->destroy(cutsq);
    memory->destroy(type_factor_);
  }
}

void PairMagneticDipoleMixTime::settings(int narg, char **arg)
{
  if (narg != 6) error->all(FLERR, "magnetic/dipole/mix needs Bo theta_rad cutoff d m g");
  bo_ = utils::numeric(FLERR, arg[0], false, lmp);
  theta_ = utils::numeric(FLERR, arg[1], false, lmp);
  cutoff_ = utils::numeric(FLERR, arg[2], false, lmp);
  diameter_ = utils::numeric(FLERR, arg[3], false, lmp);
  mass_ = utils::numeric(FLERR, arg[4], false, lmp);
  gravity_ = utils::numeric(FLERR, arg[5], false, lmp);
  if (!std::isfinite(bo_) || !std::isfinite(theta_) || !std::isfinite(cutoff_) ||
      !std::isfinite(diameter_) || !std::isfinite(mass_) || !std::isfinite(gravity_) ||
      bo_ < 0 || cutoff_ <= 0 || diameter_ <= 0 || mass_ <= 0 || gravity_ <= 0)
    error->all(FLERR, "Invalid magnetic/dipole/mix parameters");
  if (std::strcmp(update->unit_style, "si") != 0)
    error->all(FLERR, "magnetic/dipole/mix requires units si");
  cm_ = 0.5 * bo_ * mass_ * gravity_ * std::pow(diameter_, 4);
  bx_ = std::sin(theta_);
  by_ = -std::cos(theta_);
  cutforce = cutoff_;
}

void PairMagneticDipoleMixTime::allocate()
{
  allocated = 1;
  const int n = atom->ntypes;
  memory->create(setflag, n+1, n+1, "magnetic_mix:setflag");
  memory->create(cutsq, n+1, n+1, "magnetic_mix:cutsq");
  memory->create(type_factor_, n+1, "magnetic_mix:type_factor");
  for (int i = 1; i <= n; ++i) {
    type_factor_[i] = 1.0;
    for (int j = 1; j <= n; ++j) setflag[i][j] = 0;
  }
}

void PairMagneticDipoleMixTime::coeff(int narg, char **arg)
{
  if (narg == 6 && !std::strcmp(arg[0], "*") && !std::strcmp(arg[1], "*") && !std::strcmp(arg[2], "periodic")) {
    frequency_ = utils::numeric(FLERR, arg[3], false, lmp);
    phase_ = utils::numeric(FLERR, arg[4], false, lmp);
    time_origin_ = utils::numeric(FLERR, arg[5], false, lmp);
    if (!(frequency_ > 0.0) || !std::isfinite(frequency_) || !std::isfinite(phase_) || !std::isfinite(time_origin_))
      error->all(FLERR, "Invalid periodic magnetic parameters");
    periodic_ = true;
    return;
  }
  if (narg == 3 && !std::strcmp(arg[0], "*") && !std::strcmp(arg[1], "*") && !std::strcmp(arg[2], "static")) {
    periodic_ = false;
    return;
  }
  if (narg == 3 && !std::strcmp(arg[0], "*") && !std::strcmp(arg[1], "*")) {
    if (!std::strcmp(arg[2], "activate")) enabled_ = true;
    else if (!std::strcmp(arg[2], "deactivate")) enabled_ = false;
    else error->all(FLERR, "magnetic/dipole/mix option must be activate or deactivate");
    return;
  }
  if (!allocated) allocate();
  if (narg == 2 && !std::strcmp(arg[0], "*") && !std::strcmp(arg[1], "*")) {
    // Backward-compatible all-magnetic shorthand, matching the fixed plugin.
    for (int i = 1; i <= atom->ntypes; ++i) type_factor_[i] = 1.0;
  } else if (narg == atom->ntypes + 2 && !std::strcmp(arg[0], "*") &&
             !std::strcmp(arg[1], "*")) {
    for (int i = 1; i <= atom->ntypes; ++i) {
      type_factor_[i] = utils::numeric(FLERR, arg[i+1], false, lmp);
      if (!std::isfinite(type_factor_[i]) || type_factor_[i] < 0.0 || type_factor_[i] > 1.0)
        error->all(FLERR, "magnetic/dipole/mix type factors must be finite and in [0,1]");
    }
  } else {
    error->all(FLERR, "magnetic/dipole/mix pair_coeff syntax: * * [factor_per_type ...]");
  }
  for (int i = 1; i <= atom->ntypes; ++i)
    for (int j = i; j <= atom->ntypes; ++j) setflag[i][j] = 1;
  factors_defined_ = true;
}

void PairMagneticDipoleMixTime::init_style()
{
  if (std::strcmp(update->unit_style, "si") != 0 || domain->dimension != 2 ||
      !atom->radius_flag || !atom->omega_flag || !atom->torque_flag)
    error->all(FLERR, "magnetic/dipole/mix requires units si, dimension 2, atom_style sphere");
  if (force->newton_pair)
    error->all(FLERR, "magnetic/dipole/mix currently requires newton pair off");
  if (!factors_defined_)
    error->all(FLERR, "magnetic/dipole/mix requires pair_coeff * * factors before run");
  neighbor->add_request(this);
}

double PairMagneticDipoleMixTime::init_one(int i, int j)
{
  if (!setflag[i][j]) error->all(FLERR, "Missing magnetic/dipole/mix pair_coeff");
  setflag[j][i] = setflag[i][j];
  return cutoff_;
}

void PairMagneticDipoleMixTime::compute(int eflag, int vflag)
{
  ev_init(eflag, vflag);
  if (!enabled_ || cm_ == 0.0) return;
  const double physical_time = update->atime + (update->ntimestep - update->atimestep) * update->dt;
  const double wave = periodic_ ? std::cos(2.0 * std::acos(-1.0) * frequency_ * (physical_time - time_origin_) + phase_) : 1.0;
  const double cm_now = cm_ * wave * wave;
  double **x = atom->x;
  double **f = atom->f;
  int *type = atom->type;
  const int nlocal = atom->nlocal;
  const int newton_pair = force->newton_pair;
  const double cutsq_local = cutoff_ * cutoff_;
  for (int ii = 0; ii < list->inum; ++ii) {
    const int i = list->ilist[ii];
    for (int jj = 0; jj < list->numneigh[i]; ++jj) {
      const int encoded = list->firstneigh[i][jj];
      const double special = force->special_lj[sbmask(encoded)];
      const int j = encoded & NEIGHMASK;
      const double factor = type_factor_[type[i]] * type_factor_[type[j]] * special;
      if (factor == 0.0) continue;  // Skip nonmagnetic pairs before distance/kernel work.
      const double dx = x[i][0] - x[j][0];
      const double dy = x[i][1] - x[j][1];
      const double dz = x[i][2] - x[j][2];
      const double rsq = dx*dx + dy*dy + dz*dz;
      if (rsq >= cutsq_local) continue;
      if (!(rsq > 0.0) || !std::isfinite(rsq))
        error->all(FLERR, "Coincident or invalid magnetic dipole centers");
      const double invr = 1.0 / std::sqrt(rsq);
      const double q = bx_*dx + by_*dy;
      const double a = 1.0 - 5.0*q*q/rsq;
      const double scale = factor * cm_now * invr*invr*invr*invr*invr;
      const double fx = scale * (a*dx + 2.0*q*bx_);
      const double fy = scale * (a*dy + 2.0*q*by_);
      const double fz = scale * a*dz;
      f[i][0] += fx; f[i][1] += fy; f[i][2] += fz;
      if (newton_pair || j < nlocal) {
        f[j][0] -= fx; f[j][1] -= fy; f[j][2] -= fz;
      }
      const double energy = eflag ? factor * cm_now * invr*invr*invr *
          (1.0 - 3.0*q*q/rsq) / 3.0 : 0.0;
      if (evflag) ev_tally_xyz(i,j,nlocal,newton_pair,energy,0.0,fx,fy,fz,dx,dy,dz);
    }
  }
  if (vflag_fdotr) virial_fdotr_compute();
}
