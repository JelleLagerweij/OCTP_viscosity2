/* -*- c++ -*- ----------------------------------------------------------
   OCTP - On-the-fly Calculation of Transport Properties
   plugin for LAMMPS (https://www.lammps.org/)

   This file is distributed under the GNU Lesser General Public License,
   version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
   directory.

   Contributing authors:
     Seyed Hossein Jamali, Othonas A. Moultos, Thijs J. H. Vlugt,
     V. Jelle Lagerweij (Delft University of Technology)
------------------------------------------------------------------------- */

#ifdef FIX_CLASS
// clang-format off
FixStyle(ordern/thermal/conductivity,FixOrderNThermalConductivity);
// clang-format on
#else

#ifndef LMP_FIX_ORDERN_THERMAL_CONDUCTIVITY_H
#define LMP_FIX_ORDERN_THERMAL_CONDUCTIVITY_H

#include "fix_ordern.h"

namespace LAMMPS_NS {

class Compute;

class FixOrderNThermalConductivity : public FixOrderN {
 public:
  FixOrderNThermalConductivity(class LAMMPS *, int, char **);
  ~FixOrderNThermalConductivity() override;
  void init() override;

 protected:
  void sample_step() override;
  void prepare_simpson_data() override;
  void reset_zero_buffers() override;
  void accumulate_correlation(int, int) override;
  void write_output() override;
  void write_header_metadata() override;

  bigint child_restart_size() const override;
  void pack_child_restart(double *, bigint &) override;
  void unpack_child_restart(double *, bigint &) override;
  double child_memory_usage() const override;

 private:
  Compute *vcompute;
  int nrows;
  int sampsize;
  int flag_TCconv;
  bool kspace_warn_in_hdr;
  bool warned_kspace_log;
  double *recdata;
  double ***samp;
};

}    // namespace LAMMPS_NS

#endif
#endif
