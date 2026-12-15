#include "pair_magnetic_dipole_fixed.h"

#include "atom.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "memory.h"
#include "neigh_list.h"
#include "neighbor.h"
#include "update.h"
#include "utils.h"

#include <cmath>
#include <algorithm>
#include <cstring>

using namespace LAMMPS_NS;

PairMagneticDipoleFixed::PairMagneticDipoleFixed(LAMMPS *lmp) : Pair(lmp), enabled_(true)
{
  single_enable = 0;  // The force is noncentral; Pair::single cannot represent it.
  restartinfo = 0;    // Reissue pair_style/pair_coeff after reading a restart.
}

PairMagneticDipoleFixed::~PairMagneticDipoleFixed()
{
  if (allocated) {
    memory->destroy(setflag);
    memory->destroy(cutsq);
  }
}

void PairMagneticDipoleFixed::settings(int narg, char **arg)
{
  if (narg != 6) error->all(FLERR, "magnetic/dipole/fixed needs Bo theta_rad cutoff d m g");
  bo_ = utils::numeric(FLERR, arg[0], false, lmp);
  theta_ = utils::numeric(FLERR, arg[1], false, lmp);
  cutoff_ = utils::numeric(FLERR, arg[2], false, lmp);
  diameter_ = utils::numeric(FLERR, arg[3], false, lmp);
  mass_ = utils::numeric(FLERR, arg[4], false, lmp);
  gravity_ = utils::numeric(FLERR, arg[5], false, lmp);
  if (!std::isfinite(bo_) || !std::isfinite(theta_) || !std::isfinite(cutoff_) ||
      !std::isfinite(diameter_) || !std::isfinite(mass_) || !std::isfinite(gravity_) ||
      bo_ < 0 || cutoff_ <= 0 || diameter_ <= 0 || mass_ <= 0 || gravity_ <= 0)
    error->all(FLERR, "Invalid magnetic/dipole/fixed parameters");
  if (std::strcmp(update->unit_style, "si") != 0) error->all(FLERR, "magnetic/dipole/fixed requires units si");
  cm_ = 0.5 * bo_ * mass_ * gravity_ * std::pow(diameter_, 4);
  bx_ = std::sin(theta_);
  by_ = -std::cos(theta_);
  cutforce = cutoff_;
}

void PairMagneticDipoleFixed::allocate()
{
  allocated = 1;
  const int n = atom->ntypes;
  memory->create(setflag, n+1, n+1, "magnetic:setflag");
  memory->create(cutsq, n+1, n+1, "magnetic:cutsq");
  for (int i = 1; i <= n; ++i)
    for (int j = 1; j <= n; ++j) setflag[i][j] = 0;
}

void PairMagneticDipoleFixed::coeff(int narg, char **arg)
{
  // Runtime activation only changes this sub-style's force gate. It deliberately
  // leaves the granular sub-style, its contact list, and its history untouched.
  if (narg == 3) {
    if (std::strcmp(arg[0], "*") || std::strcmp(arg[1], "*"))
      error->all(FLERR, "magnetic/dipole/fixed activation requires pair_coeff * *");
    if (std::strcmp(arg[2], "activate") == 0) enabled_ = true;
    else if (std::strcmp(arg[2], "deactivate") == 0) enabled_ = false;
    else error->all(FLERR, "magnetic/dipole/fixed pair_coeff option must be activate or deactivate");
    return;
  }
  if (narg != 2) error->all(FLERR, "magnetic/dipole/fixed pair_coeff needs two types and optional activate/deactivate");
  if (!allocated) allocate();
  int ilo, ihi, jlo, jhi;
  utils::bounds(FLERR, arg[0], 1, atom->ntypes, ilo, ihi, error);
  utils::bounds(FLERR, arg[1], 1, atom->ntypes, jlo, jhi, error);
  int count = 0;
  for (int i = ilo; i <= ihi; ++i)
    for (int j = std::max(jlo, i); j <= jhi; ++j) {
      setflag[i][j] = 1;
      ++count;
    }
  if (!count) error->all(FLERR, "No magnetic/dipole/fixed pairs selected");
}

void PairMagneticDipoleFixed::init_style()
{
  if (std::strcmp(update->unit_style, "si") != 0 || domain->dimension != 2 ||
      !atom->radius_flag || !atom->omega_flag || !atom->torque_flag)
    error->all(FLERR, "magnetic/dipole/fixed requires units si, dimension 2, atom_style sphere");
  if (force->newton_pair)
    error->all(FLERR, "magnetic/dipole/fixed currently requires newton pair off");
  neighbor->add_request(this);
}

double PairMagneticDipoleFixed::init_one(int i, int j)
{
  if (!setflag[i][j]) error->all(FLERR, "Missing magnetic/dipole/fixed pair_coeff");
  setflag[j][i] = setflag[i][j];
  return cutoff_;
}

void PairMagneticDipoleFixed::compute(int eflag, int vflag)
{
  ev_init(eflag, vflag);
  if (!enabled_ || cm_ == 0) return;
  double **x = atom->x;
  double **f = atom->f;
  int *type = atom->type;
  const int nlocal = atom->nlocal;
  const int newton_pair = force->newton_pair;
  for (int ii = 0; ii < list->inum; ++ii) {
    const int i = list->ilist[ii];
    for (int jj = 0; jj < list->numneigh[i]; ++jj) {
      const int encoded = list->firstneigh[i][jj];
      const double factor = force->special_lj[sbmask(encoded)];
      const int j = encoded & NEIGHMASK;
      if (!setflag[type[i]][type[j]] || factor == 0) continue;
      const double dx = x[i][0] - x[j][0];
      const double dy = x[i][1] - x[j][1];
      const double dz = x[i][2] - x[j][2];
      const double rsq = dx*dx + dy*dy + dz*dz;
      if (rsq >= cutoff_*cutoff_) continue;
      if (!(rsq > 0) || !std::isfinite(rsq))
        error->all(FLERR, "Coincident or invalid magnetic dipole centers");
      const double invr = 1.0/std::sqrt(rsq);
      const double q = bx_*dx + by_*dy;
      const double a = 1.0 - 5.0*q*q/rsq;
      const double scale = factor*cm_*invr*invr*invr*invr*invr;
      const double fx = scale*(a*dx + 2.0*q*bx_);
      const double fy = scale*(a*dy + 2.0*q*by_);
      const double fz = scale*a*dz;
      f[i][0] += fx; f[i][1] += fy; f[i][2] += fz;
      if (newton_pair || j < nlocal) {
        f[j][0] -= fx; f[j][1] -= fy; f[j][2] -= fz;
      }
      double energy = 0;
      if (eflag) energy = factor*cm_*invr*invr*invr*(1.0-3.0*q*q/rsq)/3.0;
      if (evflag) ev_tally_xyz(i,j,nlocal,newton_pair,energy,0.0,fx,fy,fz,dx,dy,dz);
    }
  }
  if (vflag_fdotr) virial_fdotr_compute();
}
