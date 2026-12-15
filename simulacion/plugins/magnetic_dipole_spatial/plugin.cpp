#include "lammpsplugin.h"
#include "version.h"
#include "pair_magnetic_dipole_spatial.h"

using namespace LAMMPS_NS;
static Pair *creator(LAMMPS *lmp) { return new PairMagneticDipoleSpatial(lmp); }
extern "C" void lammpsplugin_init(void *lmp, void *handle, void *regfunc)
{
  lammpsplugin_t plugin;
  plugin.version = LAMMPS_VERSION;
  plugin.style = "pair";
  plugin.name = "magnetic/dipole/spatial";
  plugin.info = "Externally induced spatial dipoles with analytic moment-gradient forces";
  plugin.author = "HourglassSimulation";
  plugin.creator.v1 = (lammpsplugin_factory1 *) &creator;
  plugin.handle = handle;
  ((lammpsplugin_regfunc) regfunc)(&plugin, lmp);
}
