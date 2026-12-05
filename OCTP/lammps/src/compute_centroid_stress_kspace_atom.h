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
ComputeStyle(centroid/stress/kspace/atom,ComputeCentroidStressKspaceAtom);
// clang-format on
#else

#ifndef LMP_COMPUTE_CENTROID_STRESS_KSPACE_ATOM_H
#define LMP_COMPUTE_CENTROID_STRESS_KSPACE_ATOM_H

#include "compute.h"

#include <string>

namespace LAMMPS_NS {

class ComputeCentroidStressKspaceAtom : public Compute {
 public:
  ComputeCentroidStressKspaceAtom(class LAMMPS *, int, char **);
  ~ComputeCentroidStressKspaceAtom() override;
  void post_constructor() override;
  void init() override;
  void compute_peratom() override;
  double memory_usage() override;

  bool kspace_enabled() const { return kspaceflag != 0; }

 private:
  int keflag, pairflag, bondflag, angleflag, dihedralflag, improperflag;
  int kspaceflag, fixflag;
  bool warned_kspace;

  char *id_temp_arg;
  std::string id_centroid;
  std::string id_kspace;
  Compute *c_centroid;
  Compute *c_kspace;

  int nmax;
  double **stress;
};

}    // namespace LAMMPS_NS

#endif
#endif
