#include "lammpsplugin.h"
#include "version.h"
#include "pair_magnetic_dipole_mix.h"

using namespace LAMMPS_NS;

static Pair *creator(LAMMPS *lmp) { return new PairMagneticDipoleMix(lmp); }

extern "C" void lammpsplugin_init(void *lmp, void *handle, void *regfunc)
{
  lammpsplugin_t plugin;
  plugin.version = LAMMPS_VERSION;
  plugin.style = "pair";
  plugin.name = "magnetic/dipole/mix";
  plugin.info = "Fixed parallel dipoles with type-dependent magnetic factors";
  plugin.author = "HourglassSimulation";
  plugin.creator.v1 = (lammpsplugin_factory1 *) &creator;
  plugin.handle = handle;
  ((lammpsplugin_regfunc) regfunc)(&plugin, lmp);
}
