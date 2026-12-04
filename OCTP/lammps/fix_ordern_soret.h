/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.

   Contributing authors:
     V. Jelle Lagerweij, Othonas A. Moultos, Thijs J. H. Vlugt
     (Delft University of Technology)
------------------------------------------------------------------------- */

#ifdef FIX_CLASS
// clang-format off
FixStyle(ordern/soret,FixOrderNSoret);
// clang-format on
#else

#ifndef LMP_FIX_ORDERN_SORET_H
#define LMP_FIX_ORDERN_SORET_H

#include "fix_ordern.h"

namespace LAMMPS_NS {

class Compute;
class ComputeChunkAtom;

class FixOrderNSoret : public FixOrderN {
 public:
  FixOrderNSoret(class LAMMPS *, int, char **);
  ~FixOrderNSoret() override;
  void init() override;
  void setup(int) override;
  void write_restart(FILE *) override;

 protected:
  int simpson_vecsize() const override { return 6; }
  void sample_step() override;
  void prepare_simpson_data() override;
  void reset_zero_buffers() override;
  void accumulate_correlation(int, int) override;
  void write_output() override;

  bigint child_restart_size() const override;
  void pack_child_restart(double *, bigint &) override;
  void unpack_child_restart(double *, bigint &) override;
  double child_memory_usage() const override;

 private:
  Compute *vcompute;
  int nrows;
  double *recdata;

  int flag_Dxyz;
  int flag_TCconv;
  bool kspace_warn_in_hdr;
  bool warned_kspace_log;

  int nspecies;
  char **species_names;
  ComputeChunkAtom **cchunks;
  int chunks_initialized;
  int restarted_state;
  int *nchunk_species;
  bigint *nmol_species;

  double *species_masstotal;
  double *species_wpos_local;
  double *species_wpos_global;
  double ***Cross_iq, ***Cross_iqx, ***Cross_iqy, ***Cross_iqz;
  double ***CrossConv_iq, ***CrossConv_iqx, ***CrossConv_iqy, ***CrossConv_iqz;

  void setup_chunks_once();
};

}    // namespace LAMMPS_NS

#endif
#endif
