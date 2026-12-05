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

#ifdef FIX_CLASS
// clang-format off
FixStyle(ordern/electrical/conductivity,FixOrderNElectricalConductivity);
// clang-format on
#else

#ifndef LMP_FIX_ORDERN_ELECTRICAL_CONDUCTIVITY_H
#define LMP_FIX_ORDERN_ELECTRICAL_CONDUCTIVITY_H

#include "fix_ordern.h"

namespace LAMMPS_NS {

class Compute;

class FixOrderNElectricalConductivity : public FixOrderN {
 public:
  FixOrderNElectricalConductivity(class LAMMPS *, int, char **);
  ~FixOrderNElectricalConductivity() override;
  void init() override;

 protected:
  void sample_step() override;
  void reset_zero_buffers() override;
  void accumulate_correlation(int, int) override;
  void write_output() override;
  void write_header_metadata() override;

  bigint child_restart_size() const override;
  void pack_child_restart(double *, bigint &) override;
  void unpack_child_restart(double *, bigint &) override;
  double child_memory_usage() const override;

 private:
  Compute *dcompute;
  int sampsize;
  double ***samp;
};

}    // namespace LAMMPS_NS

#endif
#endif
