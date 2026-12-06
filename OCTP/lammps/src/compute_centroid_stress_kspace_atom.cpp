/* ----------------------------------------------------------------------
   OCTP - On-the-fly Calculation of Transport Properties
   plugin for LAMMPS (https://www.lammps.org/)

   This file is distributed under the GNU Lesser General Public License,
   version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
   directory.

   Contributing authors:
     V. Jelle Lagerweij, Othonas A. Moultos, Thijs J. H. Vlugt
     (Delft University of Technology)
------------------------------------------------------------------------- */

#include "compute_centroid_stress_kspace_atom.h"

#include "angle.h"
#include "atom.h"
#include "atom_masks.h"
#include "comm.h"
#include "dihedral.h"
#include "error.h"
#include "fix.h"
#include "force.h"
#include "group.h"
#include "improper.h"
#include "kspace.h"
#include "memory.h"
#include "modify.h"
#include "pair.h"
#include "update.h"

#include <cstring>
#include <vector>

using namespace LAMMPS_NS;

/* ---------------------------------------------------------------------- */

ComputeCentroidStressKspaceAtom::ComputeCentroidStressKspaceAtom(LAMMPS *lmp, int narg,
                                                                 char **arg) :
    Compute(lmp, narg, arg), id_temp_arg(nullptr), c_centroid(nullptr), c_kspace(nullptr),
    stress(nullptr)
{
  if (narg < 4) error->all(FLERR, "Illegal compute centroid/stress/kspace/atom command");

  peratom_flag = 1;
  size_peratom_cols = 9;
  pressatomflag = 2;
  timeflag = 1;
  warned_kspace = false;
  nmax = 0;
  datamask_modify = EMPTY_MASK;

  if (strcmp(arg[3], "NULL") != 0) {
    auto *tcompute = modify->get_compute_by_id(arg[3]);
    if (!tcompute)
      error->all(FLERR, "Could not find compute centroid/stress/kspace/atom temperature ID {}",
                 arg[3]);
    if (tcompute->tempflag == 0)
      error->all(FLERR,
                 "Compute centroid/stress/kspace/atom temperature ID does not compute temperature");
  }
  id_temp_arg = utils::strdup(arg[3]);

  if (narg == 4) {
    keflag = 1;
    pairflag = 1;
    bondflag = angleflag = dihedralflag = improperflag = 1;
    kspaceflag = 1;
    fixflag = 1;
  } else {
    keflag = 0;
    pairflag = 0;
    bondflag = angleflag = dihedralflag = improperflag = 0;
    kspaceflag = 0;
    fixflag = 0;
    int iarg = 4;
    while (iarg < narg) {
      if (strcmp(arg[iarg], "ke") == 0)
        keflag = 1;
      else if (strcmp(arg[iarg], "pair") == 0)
        pairflag = 1;
      else if (strcmp(arg[iarg], "bond") == 0)
        bondflag = 1;
      else if (strcmp(arg[iarg], "angle") == 0)
        angleflag = 1;
      else if (strcmp(arg[iarg], "dihedral") == 0)
        dihedralflag = 1;
      else if (strcmp(arg[iarg], "improper") == 0)
        improperflag = 1;
      else if (strcmp(arg[iarg], "kspace") == 0)
        kspaceflag = 1;
      else if (strcmp(arg[iarg], "fix") == 0)
        fixflag = 1;
      else if (strcmp(arg[iarg], "virial") == 0) {
        pairflag = 1;
        bondflag = angleflag = dihedralflag = improperflag = 1;
        kspaceflag = fixflag = 1;
      } else
        error->all(FLERR, "Illegal compute centroid/stress/kspace/atom command");
      iarg++;
    }
  }
}

/* ---------------------------------------------------------------------- */

ComputeCentroidStressKspaceAtom::~ComputeCentroidStressKspaceAtom()
{
  if (copymode) return;

  if (!id_centroid.empty() && modify->get_compute_by_id(id_centroid))
    modify->delete_compute(id_centroid);
  if (!id_kspace.empty() && modify->get_compute_by_id(id_kspace)) modify->delete_compute(id_kspace);

  delete[] id_temp_arg;
  memory->destroy(stress);
}

/* ---------------------------------------------------------------------- */

void ComputeCentroidStressKspaceAtom::post_constructor()
{
  const bool has_centroid =
      (keflag || pairflag || bondflag || angleflag || dihedralflag || improperflag || fixflag);

  if (has_centroid) {
    id_centroid = std::string(id) + "_octp_centroid";
    std::string cmd = fmt::format("{} {} centroid/stress/atom {}", id_centroid,
                                  group->names[igroup], id_temp_arg);
    if (keflag) cmd += " ke";
    if (pairflag) cmd += " pair";
    if (bondflag) cmd += " bond";
    if (angleflag) cmd += " angle";
    if (dihedralflag) cmd += " dihedral";
    if (improperflag) cmd += " improper";
    if (fixflag) cmd += " fix";
    c_centroid = modify->add_compute(cmd, 0);
  }

  if (kspaceflag) {
    id_kspace = std::string(id) + "_octp_kspace";
    std::string cmd = fmt::format("{} {} stress/atom NULL kspace", id_kspace, group->names[igroup]);
    c_kspace = modify->add_compute(cmd, 0);
  }
}

/* ---------------------------------------------------------------------- */

void ComputeCentroidStressKspaceAtom::init()
{
  if (!id_centroid.empty()) {
    c_centroid = modify->get_compute_by_id(id_centroid);
    if (!c_centroid)
      error->all(FLERR, "Internal centroid stress compute {} not found", id_centroid);
  } else {
    c_centroid = nullptr;
  }

  if (!id_kspace.empty()) {
    c_kspace = modify->get_compute_by_id(id_kspace);
    if (!c_kspace) error->all(FLERR, "Internal kspace stress compute {} not found", id_kspace);
  } else {
    c_kspace = nullptr;
  }

  if (c_centroid) {
    std::vector<std::string> unsupported;
    if (pairflag && force->pair && force->pair->centroidstressflag == CENTROID_NOTAVAIL)
      unsupported.push_back(fmt::format("pair_style {}", force->pair_style));
    if (angleflag && force->angle && force->angle->centroidstressflag == CENTROID_NOTAVAIL)
      unsupported.push_back(fmt::format("angle_style {}", force->angle_style));
    if (dihedralflag && force->dihedral && force->dihedral->centroidstressflag == CENTROID_NOTAVAIL)
      unsupported.push_back(fmt::format("dihedral_style {}", force->dihedral_style));
    if (improperflag && force->improper && force->improper->centroidstressflag == CENTROID_NOTAVAIL)
      unsupported.push_back(fmt::format("improper_style {}", force->improper_style));
    if (fixflag) {
      for (const auto &ifix : modify->get_fix_list()) {
        if (ifix->virial_peratom_flag && (ifix->centroidstressflag == CENTROID_NOTAVAIL))
          unsupported.push_back(fmt::format("fix {} ({})", ifix->id, ifix->style));
      }
    }
    if (!unsupported.empty()) {
      error->all(FLERR,
                 "Compute centroid/stress/kspace/atom cannot compute 9-component centroid atomic "
                 "stress with: {}. Accelerated styles such as KOKKOS bonded/shake (/kk), "
                 "fix rigid/small/omp, or pair_style snap/intel do not implement centroid virials. "
                 "Either disable the accelerated suffix on those styles (e.g. wrap them with "
                 "'suffix off' / 'suffix on' or use their CPU styles), or pass standard "
                 "6-component 'compute stress/atom' directly to 'compute heat/flux' if approximate "
                 "symmetric per-atom virials are acceptable.",
                 utils::join(unsupported, ", "));
    }
  }

  for (int i = 0; i < ntime; i++) {
    if (c_centroid) c_centroid->addstep(tlist[i]);
    if (c_kspace) c_kspace->addstep(tlist[i]);
  }

  if (kspaceflag && force->kspace && !warned_kspace && comm->me == 0) {
    error->warning(FLERR,
                   "Compute centroid/stress/kspace/atom applies full centroid atomic stress to "
                   "molecular/short-range interactions, NOT to KSpace (PPPM/Ewald) long-range "
                   "electrostatics");
    warned_kspace = true;
  }
}

/* ---------------------------------------------------------------------- */

void ComputeCentroidStressKspaceAtom::compute_peratom()
{
  invoked_peratom = update->ntimestep;
  if (update->vflag_atom != invoked_peratom)
    error->all(FLERR, Error::NOLASTLINE, "Per-atom virial was not tallied on needed timestep{}",
               utils::errorurl(22));

  if (atom->nmax > nmax) {
    memory->destroy(stress);
    nmax = atom->nmax;
    memory->create(stress, nmax, 9, "centroid/stress/kspace/atom:stress");
    array_atom = stress;
  }

  if (c_centroid && !(c_centroid->invoked_flag & Compute::INVOKED_PERATOM)) {
    c_centroid->compute_peratom();
    c_centroid->invoked_flag |= Compute::INVOKED_PERATOM;
  }

  const bool use_kspace = (c_kspace && force->kspace && force->kspace->compute_flag);
  if (use_kspace && !(c_kspace->invoked_flag & Compute::INVOKED_PERATOM)) {
    c_kspace->compute_peratom();
    c_kspace->invoked_flag |= Compute::INVOKED_PERATOM;
  }

  const int nlocal = atom->nlocal;
  if (c_centroid) {
    double **cs = c_centroid->array_atom;
    for (int i = 0; i < nlocal; i++)
      for (int j = 0; j < 9; j++) stress[i][j] = cs[i][j];
  } else {
    for (int i = 0; i < nlocal; i++)
      for (int j = 0; j < 9; j++) stress[i][j] = 0.0;
  }

  if (use_kspace) {
    // Symmetric 6-component KSpace virial (xx, yy, zz, xy, xz, yz) mapped to 9 components
    double **ks = c_kspace->array_atom;
    for (int i = 0; i < nlocal; i++) {
      stress[i][0] += ks[i][0];
      stress[i][1] += ks[i][1];
      stress[i][2] += ks[i][2];
      stress[i][3] += ks[i][3];
      stress[i][4] += ks[i][4];
      stress[i][5] += ks[i][5];
      stress[i][6] += ks[i][3];
      stress[i][7] += ks[i][4];
      stress[i][8] += ks[i][5];
    }
  }
}

/* ---------------------------------------------------------------------- */

double ComputeCentroidStressKspaceAtom::memory_usage()
{ return static_cast<double>(nmax) * 9.0 * sizeof(double); }
