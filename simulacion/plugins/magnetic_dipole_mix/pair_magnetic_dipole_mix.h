#ifndef LMP_PAIR_MAGNETIC_DIPOLE_MIX_H
#define LMP_PAIR_MAGNETIC_DIPOLE_MIX_H

#include "pair.h"

namespace LAMMPS_NS {
class PairMagneticDipoleMix : public Pair {
 public:
  explicit PairMagneticDipoleMix(class LAMMPS *);
  ~PairMagneticDipoleMix() override;
  void compute(int, int) override;
  void settings(int, char **) override;
  void coeff(int, char **) override;
  void init_style() override;
  double init_one(int, int) override;

 private:
  double bo_, theta_, cutoff_, diameter_, mass_, gravity_, cm_, bx_, by_;
  double *type_factor_;
  bool factors_defined_;
  bool enabled_;
  void allocate();
};
}  // namespace LAMMPS_NS
#endif
