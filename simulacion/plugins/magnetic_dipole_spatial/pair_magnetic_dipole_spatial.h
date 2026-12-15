#ifndef LMP_PAIR_MAGNETIC_DIPOLE_SPATIAL_H
#define LMP_PAIR_MAGNETIC_DIPOLE_SPATIAL_H
#include "pair.h"

namespace LAMMPS_NS {
class PairMagneticDipoleSpatial : public Pair {
 public:
  explicit PairMagneticDipoleSpatial(class LAMMPS *);
  ~PairMagneticDipoleSpatial() override;
  void compute(int, int) override;
  void settings(int, char **) override;
  void coeff(int, char **) override;
  void init_style() override;
  double init_one(int, int) override;

 private:
  double bo_, gradient_, cutoff_, diameter_, mass_, gravity_, alpha_, b0_;
  double *type_factor_;
  bool factors_defined_, enabled_;
  void allocate();
};
}
#endif
