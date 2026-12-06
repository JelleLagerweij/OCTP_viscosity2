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

 private:
  bool use_custom_charges;
  int dynamic_flag;
  int ntypes_allocated;
  double *qtype;

  bool need_com_fixed;
  double chrgtotal_fixed;
  double masstotal_fixed;
};

}    // namespace LAMMPS_NS

#endif
#endif
