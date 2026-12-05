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
FixStyle(ordern/diffusivity,FixOrderNDiffusivity);
// clang-format on
#else

#ifndef LMP_FIX_ORDERN_DIFFUSIVITY_H
#define LMP_FIX_ORDERN_DIFFUSIVITY_H

#include "fix_ordern.h"

namespace LAMMPS_NS {

class ComputeChunkAtom;

class FixOrderNDiffusivity : public FixOrderN {
 public:
  FixOrderNDiffusivity(class LAMMPS *, int, char **);
  ~FixOrderNDiffusivity() override;
  void init() override;
  void setup(int) override;
  void write_restart(FILE *) override;

 protected:
  int tracked_vecsize() const override;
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
  int flag_Dxyz;
  int nspecies;
  char **species_names;
  ComputeChunkAtom **cchunks;
  int chunks_initialized;
  int restarted_state;
  int *nchunk_species;
  bigint *nmol_species;

  int max_nchunk;
  int **recvcounts3;
  int *my_nchunk;
  int *my_chunk_start;
  int *my_species_offset;
  int my_total_chunks;
  double **my_masstotal;
  double *wpos_proc;
  double ***PosC_ii_local, ***PosC_iix_local, ***PosC_iiy_local, ***PosC_iiz_local;
  double ***PosC_ii_global, ***PosC_iix_global, ***PosC_iiy_global, ***PosC_iiz_global;

  void partition_chunks();
  void setup_chunks_once();
};

}    // namespace LAMMPS_NS

#endif
#endif
