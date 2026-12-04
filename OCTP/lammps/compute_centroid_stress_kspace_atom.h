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
