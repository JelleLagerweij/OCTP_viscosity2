/* -*- c++ -*- ----------------------------------------------------------
   OCTP - On-the-fly Calculation of Transport Properties
   plugin for LAMMPS (https://www.lammps.org/)

   This file is distributed under the GNU Lesser General Public License,
   version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
   directory.

   Contributing authors:
     V. Jelle Lagerweij, Othonas A. Moultos, Thijs J. H. Vlugt
     (Delft University of Technology)
------------------------------------------------------------------------- */

#ifdef COMPUTE_CLASS
// clang-format off
ComputeStyle(dipole/charge,ComputeDipoleCharge);
// clang-format on
#else

#ifndef LMP_COMPUTE_DIPOLE_CHARGE_H
#define LMP_COMPUTE_DIPOLE_CHARGE_H

#include "compute.h"

namespace LAMMPS_NS {

class ComputeDipoleCharge : public Compute {
 public:
  ComputeDipoleCharge(class LAMMPS *, int, char **);
  ~ComputeDipoleCharge() override;
  void init() override;
  void compute_vector() override;
  double compute_scalar() override;
  std::string charges_summary() const;

 private:
  bool use_custom_charges;    // true when custom per-type charges were given via "charges"
  int dynamic_flag;           // 1 = live q/mu & per-step neutrality check, 0 = fixed static charges
  int ntypes_allocated;       // atom->ntypes at construction time
  double *qtype;              // custom per-type charges [1..ntypes]

  bool need_com_fixed;        // true when static net charge exceeds neutrality tolerance
  double chrgtotal_fixed;     // static group net charge
  double masstotal_fixed;     // static group total mass
};

}    // namespace LAMMPS_NS

#endif
#endif
