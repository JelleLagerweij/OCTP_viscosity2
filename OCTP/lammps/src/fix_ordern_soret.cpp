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

#include "fix_ordern_soret.h"

#include "atom.h"
#include "compute.h"
#include "compute_chunk_atom.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "group.h"
#include "memory.h"
#include "modify.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;

static constexpr int STYLE_TAG_SORET = 6;

static const char KSPACE_NONCENTROID_WARN[] =
    "#WARNING: KSpace (PPPM/Ewald) long-range electrostatics uses standard non-centroid per-atom "
    "virial; full centroid atomic stress is applied only to molecular/short-range interactions.\n";

/* ---------------------------------------------------------------------- */

FixOrderNSoret::FixOrderNSoret(LAMMPS *lmp, int narg, char **arg) :
    FixOrderN(lmp, narg, arg), vcompute(nullptr), recdata(nullptr), species_names(nullptr),
    cchunks(nullptr), nchunk_species(nullptr), nmol_species(nullptr), species_masstotal(nullptr),
    species_wpos_local(nullptr), species_wpos_global(nullptr), Cross_iq(nullptr),
    Cross_iqx(nullptr), Cross_iqy(nullptr), Cross_iqz(nullptr), CrossConv_iq(nullptr),
    CrossConv_iqx(nullptr), CrossConv_iqy(nullptr), CrossConv_iqz(nullptr)
{
  style_tag = STYLE_TAG_SORET;
  use_simpson = true;
  all_ranks_ordern = false;

  flag_Dxyz = 0;
  flag_TCconv = 0;
  kspace_warn_in_hdr = false;
  warned_kspace_log = false;
  chunks_initialized = 0;
  restarted_state = 0;

  if (nvalues < 2)
    error->all(FLERR,
               "Fix ordern/soret requires one compute heat/flux ID followed by at least one "
               "compute chunk/atom ID");

  vcompute = modify->get_compute_by_id(id_inputs[0]);
  if (!vcompute)
    error->all(FLERR, "Compute ID {} for fix ordern/soret does not exist", id_inputs[0]);
  if (vcompute->vector_flag == 0 || vcompute->size_vector_variable || vcompute->size_vector < 6)
    error->all(FLERR, "Compute {} for fix ordern/soret must provide a fixed 6-component vector",
               id_inputs[0]);
  nrows = vcompute->size_vector;

  nspecies = nvalues - 1;
  if (6 + static_cast<bigint>(nspecies) * 3 > MAXSMALLINT)
    error->all(FLERR, "Too many species in fix ordern/soret");

  species_names = new char *[nspecies];
  cchunks = new ComputeChunkAtom *[nspecies];
  for (int s = 0; s < nspecies; s++) {
    Compute *c = modify->get_compute_by_id(id_inputs[s + 1]);
    cchunks[s] = dynamic_cast<ComputeChunkAtom *>(c);
    if (!cchunks[s])
      error->all(FLERR, "Compute {} for fix ordern/soret does not exist or is not chunk/atom",
                 id_inputs[s + 1]);
  }

  for (int s = 0; s < nspecies; s++) {
    int ig = cchunks[s]->igroup;
    bool unique_group = (ig != 0);
    for (int t = 0; t < nspecies && unique_group; t++) {
      if (t != s && cchunks[t]->igroup == ig) unique_group = false;
    }
    if (unique_group)
      species_names[s] = utils::strdup(group->names[ig]);
    else
      species_names[s] = utils::strdup(id_inputs[s + 1]);
  }

  int iarg = iarg_options;
  while (iarg < narg) {
    if (parse_common_keyword(narg, arg, iarg)) continue;
    if (strcmp(arg[iarg], "Dxyz") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix ordern/soret Dxyz", error);
      flag_Dxyz = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "TCconvective") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix ordern/soret TCconvective", error);
      flag_TCconv = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else {
      error->all(FLERR, "Unknown fix ordern/soret keyword: {}", arg[iarg]);
    }
  }

  std::string hdr;
  if (force->kspace) {
    hdr += KSPACE_NONCENTROID_WARN;
    kspace_warn_in_hdr = true;
  }
  if (physical_units)
    hdr += fmt::format("#NOTE: Time is in {0}; slopes d(MSD)/dt yield unprimed heat-mass Onsager "
                       "coefficients L_iq in K/({1}*{0}) (multiply by {2:.6g} for K/(m*s)); "
                       "subtract sum_j h_j * L_ij using partial molar enthalpies h_j for reduced "
                       "L'_iq.\n",
                       unit_time, unit_length, 1.0 / (si_length * si_time));
  else
    hdr += "#NOTE: Time is in lj reduced units; slopes d(MSD)/dt yield unprimed heat-mass Onsager "
           "coefficients L_iq (subtract sum_j h_j * L_ij using partial molar enthalpies h_j for "
           "reduced L'_iq).\n";
  hdr +=
      "#NOTE: Cross-MSDs have been divided by (6 * V * k_B) (or 2 * V * k_B per axis x, y, z).\n";

  init_ordern_base("soret.dat", hdr);
  allocate_ordern_vectors(6 + 3 * nspecies);

  memory->create(recdata, nrows, "ordern/soret:recdata");
  memory->create(nchunk_species, nspecies, "ordern/soret:nchunk_species");
  memory->create(nmol_species, nspecies, "ordern/soret:nmol_species");
  memory->create(species_masstotal, nspecies, "ordern/soret:species_masstotal");
  memory->create(species_wpos_local, 3 * nspecies, "ordern/soret:species_wpos_local");
  memory->create(species_wpos_global, 3 * nspecies, "ordern/soret:species_wpos_global");
  memory->create(Cross_iq, tnb, tnbe, nspecies, "ordern/soret:Cross_iq");
  memory->create(Cross_iqx, tnb, tnbe, nspecies, "ordern/soret:Cross_iqx");
  memory->create(Cross_iqy, tnb, tnbe, nspecies, "ordern/soret:Cross_iqy");
  memory->create(Cross_iqz, tnb, tnbe, nspecies, "ordern/soret:Cross_iqz");
  memory->create(CrossConv_iq, tnb, tnbe, nspecies, "ordern/soret:CrossConv_iq");
  memory->create(CrossConv_iqx, tnb, tnbe, nspecies, "ordern/soret:CrossConv_iqx");
  memory->create(CrossConv_iqy, tnb, tnbe, nspecies, "ordern/soret:CrossConv_iqy");
  memory->create(CrossConv_iqz, tnb, tnbe, nspecies, "ordern/soret:CrossConv_iqz");
  reset_zero_buffers();

  modify->addstep_compute_all(nvalid);
}

/* ---------------------------------------------------------------------- */

FixOrderNSoret::~FixOrderNSoret()
{
  if (species_names) {
    for (int s = 0; s < nspecies; s++) delete[] species_names[s];
    delete[] species_names;
  }
  delete[] cchunks;

  memory->destroy(recdata);
  memory->destroy(nchunk_species);
  memory->destroy(nmol_species);
  memory->destroy(species_masstotal);
  memory->destroy(species_wpos_local);
  memory->destroy(species_wpos_global);
  memory->destroy(Cross_iq);
  memory->destroy(Cross_iqx);
  memory->destroy(Cross_iqy);
  memory->destroy(Cross_iqz);
  memory->destroy(CrossConv_iq);
  memory->destroy(CrossConv_iqx);
  memory->destroy(CrossConv_iqy);
  memory->destroy(CrossConv_iqz);
}

/* ---------------------------------------------------------------------- */

void FixOrderNSoret::init()
{
  FixOrderN::init();
  vcompute = modify->get_compute_by_id(id_inputs[0]);
  if (!vcompute)
    error->all(FLERR, "Compute ID {} for fix ordern/soret does not exist", id_inputs[0]);
  for (int s = 0; s < nspecies; s++) {
    cchunks[s] = dynamic_cast<ComputeChunkAtom *>(modify->get_compute_by_id(id_inputs[s + 1]));
    if (!cchunks[s])
      error->all(FLERR, "Compute {} for fix ordern/soret does not exist or is not chunk/atom",
                 id_inputs[s + 1]);
  }
  if (force->kspace && !warned_kspace_log && me == 0) {
    error->warning(FLERR,
                   "Fix ordern/soret: KSpace (PPPM/Ewald) uses standard non-centroid per-atom "
                   "virial; full centroid atomic stress is applied only to molecular/short-range "
                   "interactions");
    warned_kspace_log = true;
  }
  modify->addstep_compute_all(nvalid);
}

/* ---------------------------------------------------------------------- */

void FixOrderNSoret::setup(int vflag)
{
  if (!chunks_initialized) {
    setup_chunks_once();
  } else {
    for (int s = 0; s < nspecies; s++) {
      if (cchunks[s]->setup_chunks() != nchunk_species[s])
        error->all(FLERR, "Fix ordern/soret chunk count for {} is not static", id_inputs[s + 1]);
    }
  }
  FixOrderN::setup(vflag);
}

/* ---------------------------------------------------------------------- */

void FixOrderNSoret::write_restart(FILE *fp)
{
  if (!chunks_initialized) setup_chunks_once();
  FixOrderN::write_restart(fp);
}

/* ---------------------------------------------------------------------- */

void FixOrderNSoret::setup_chunks_once()
{
  for (int s = 0; s < nspecies; s++) {
    int nc = cchunks[s]->setup_chunks();
    cchunks[s]->compute_ichunk();
    if (nc <= 0)
      error->all(FLERR, "Chunk compute {} in fix ordern/soret has zero chunks", id_inputs[s + 1]);
    if (restarted_state && nc != nchunk_species[s])
      error->all(FLERR, "Fix ordern/soret restart error: change in chunk count for {}",
                 id_inputs[s + 1]);
    nchunk_species[s] = nc;
  }

  const int nlocal = atom->nlocal;
  const int *const mask = atom->mask;
  const int *const type = atom->type;
  const double *const mass = atom->mass;
  const double *const rmass = atom->rmass;

  if (nspecies > 1) {
    int local_overlap = 0;
    for (int a = 0; a < nlocal; a++) {
      if (!(mask[a] & groupbit)) continue;
      int assigned = 0;
      for (int s = 0; s < nspecies; s++) {
        if (cchunks[s]->ichunk[a] > 0) assigned++;
      }
      if (assigned > 1) {
        local_overlap = 1;
        break;
      }
    }
    int global_overlap = 0;
    MPI_Allreduce(&local_overlap, &global_overlap, 1, MPI_INT, MPI_MAX, world);
    if (global_overlap)
      error->all(FLERR, "Atoms must not belong to multiple chunk computes in fix ordern/soret");
  }

  for (int s = 0; s < nspecies; s++) {
    int nc = nchunk_species[s];
    double *massproc = nullptr;
    double *masstotal_all = nullptr;
    memory->create(massproc, nc, "ordern/soret:massproc");
    memory->create(masstotal_all, nc, "ordern/soret:masstotal_all");
    for (int m = 0; m < nc; m++) massproc[m] = 0.0;

    const int *const ichunk = cchunks[s]->ichunk;
    for (int a = 0; a < nlocal; a++) {
      if (!(mask[a] & groupbit)) continue;
      int idx = ichunk[a] - 1;
      if (idx < 0 || idx >= nc) continue;
      double massone = rmass ? rmass[a] : mass[type[a]];
      massproc[idx] += massone;
    }
    MPI_Allreduce(massproc, masstotal_all, nc, MPI_DOUBLE, MPI_SUM, world);

    bigint populated = 0;
    double sum_mass = 0.0;
    double ref_mass = -1.0;
    int unequal_mass = 0;
    for (int m = 0; m < nc; m++) {
      if (masstotal_all[m] > 0.0) {
        populated++;
        sum_mass += masstotal_all[m];
        if (ref_mass < 0.0)
          ref_mass = masstotal_all[m];
        else if (fabs(masstotal_all[m] - ref_mass) > 1e-5 * ref_mass)
          unequal_mass = 1;
      }
    }

    if (populated == 0)
      error->all(FLERR, "Chunk compute {} in fix ordern/soret has zero populated chunks",
                 id_inputs[s + 1]);
    if (restarted_state && populated != nmol_species[s])
      error->all(FLERR, "Fix ordern/soret restart error: change in populated molecules for {}",
                 id_inputs[s + 1]);
    if (populated < nc && me == 0)
      error->warning(FLERR,
                     "Chunk compute {} has {} empty chunks; adding 'compress yes' to compute "
                     "chunk/atom is recommended",
                     id_inputs[s + 1], static_cast<bigint>(nc) - populated);
    if (unequal_mass)
      error->all(FLERR,
                 "Fix ordern/soret requires all molecules in chunk compute {} to have equal mass",
                 id_inputs[s + 1]);

    nmol_species[s] = populated;
    species_masstotal[s] = sum_mass;

    memory->destroy(massproc);
    memory->destroy(masstotal_all);
  }

  chunks_initialized = 1;
}

/* ---------------------------------------------------------------------- */

void FixOrderNSoret::sample_step()
{
  if (!chunks_initialized) setup_chunks_once();

  modify->clearstep_compute();
  bool already_invoked = (vcompute->invoked_flag & Compute::INVOKED_VECTOR) != 0;
  if (!already_invoked) {
    vcompute->compute_vector();
    vcompute->invoked_flag |= Compute::INVOKED_VECTOR;
  }
  const double *const cvector = vcompute->vector;
  for (int i = 0; i < nrows; i++) recdata[i] = cvector[i];

  advance_nvalid();
  if (already_invoked)
    modify->addstep_compute_all(nvalid);
  else
    modify->addstep_compute(nvalid);

  if (restart_continue) return;
  if (count >= 0 && (icount == MAXBIGINT || count == MAXBIGINT)) return;

  // Unwrapped species COM sums are needed only at Simpson endpoints (even upcoming icount)
  const bool need_species_pos = (count < 0) || (((icount + 1) % 2) == 0);
  if (!need_species_pos) return;

  double **x = atom->x;
  const int *const mask = atom->mask;
  const int *const type = atom->type;
  const imageint *const image = atom->image;
  const double *const mass = atom->mass;
  const double *const rmass = atom->rmass;
  const int nlocal = atom->nlocal;
  double unwrap[3];

  for (int s = 0; s < nspecies; s++) {
    if (cchunks[s]->setup_chunks() != nchunk_species[s])
      error->all(FLERR, "Fix ordern/soret chunk count for {} is not static", id_inputs[s + 1]);
    cchunks[s]->compute_ichunk();
  }

  memset(species_wpos_local, 0, sizeof(double) * 3 * nspecies);
  for (int a = 0; a < nlocal; a++) {
    if (!(mask[a] & groupbit)) continue;
    for (int s = 0; s < nspecies; s++) {
      int idx = cchunks[s]->ichunk[a] - 1;
      if (idx >= 0 && idx < nchunk_species[s]) {
        double massone = rmass ? rmass[a] : mass[type[a]];
        domain->unmap(x[a], image[a], unwrap);
        species_wpos_local[3 * s] += unwrap[0] * massone;
        species_wpos_local[3 * s + 1] += unwrap[1] * massone;
        species_wpos_local[3 * s + 2] += unwrap[2] * massone;
        break;
      }
    }
  }

  MPI_Reduce(species_wpos_local, species_wpos_global, 3 * nspecies, MPI_DOUBLE, MPI_SUM, 0, world);
  if (me == 0) {
    for (int s = 0; s < nspecies; s++) {
      // N_s * R_COM,s equals sum_{k=1}^{N_s} r_{k,s} when molecules in species s share equal mass
      double scale = static_cast<double>(nmol_species[s]) / species_masstotal[s];
      rint[6 + 3 * s] = species_wpos_global[3 * s] * scale;
      rint[6 + 3 * s + 1] = species_wpos_global[3 * s + 1] * scale;
      rint[6 + 3 * s + 2] = species_wpos_global[3 * s + 2] * scale;
    }
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderNSoret::prepare_simpson_data()
{
  for (int i = 0; i < 6; i++) data[i] = recdata[i];
}

/* ---------------------------------------------------------------------- */

void FixOrderNSoret::reset_zero_buffers()
{
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int s = 0; s < nspecies; s++) {
        Cross_iq[i][j][s] = 0.0;
        Cross_iqx[i][j][s] = 0.0;
        Cross_iqy[i][j][s] = 0.0;
        Cross_iqz[i][j][s] = 0.0;
        CrossConv_iq[i][j][s] = 0.0;
        CrossConv_iqx[i][j][s] = 0.0;
        CrossConv_iqy[i][j][s] = 0.0;
        CrossConv_iqz[i][j][s] = 0.0;
      }
}

/* ---------------------------------------------------------------------- */

void FixOrderNSoret::accumulate_correlation(int iblock, int ielem)
{
  const double dqx = rint[0] - oldint[iblock][ielem][0];
  const double dqy = rint[1] - oldint[iblock][ielem][1];
  const double dqz = rint[2] - oldint[iblock][ielem][2];
  const double dqcx = rint[3] - oldint[iblock][ielem][3];
  const double dqcy = rint[4] - oldint[iblock][ielem][4];
  const double dqcz = rint[5] - oldint[iblock][ielem][5];

  for (int s = 0; s < nspecies; s++) {
    const int base = 6 + 3 * s;
    const double drx = rint[base] - oldint[iblock][ielem][base];
    const double dry = rint[base + 1] - oldint[iblock][ielem][base + 1];
    const double drz = rint[base + 2] - oldint[iblock][ielem][base + 2];

    const double cx = drx * dqx;
    const double cy = dry * dqy;
    const double cz = drz * dqz;
    Cross_iqx[iblock][ielem][s] += cx;
    Cross_iqy[iblock][ielem][s] += cy;
    Cross_iqz[iblock][ielem][s] += cz;
    Cross_iq[iblock][ielem][s] += cx + cy + cz;

    const double ccx = drx * dqcx;
    const double ccy = dry * dqcy;
    const double ccz = drz * dqcz;
    CrossConv_iqx[iblock][ielem][s] += ccx;
    CrossConv_iqy[iblock][ielem][s] += ccy;
    CrossConv_iqz[iblock][ielem][s] += ccz;
    CrossConv_iq[iblock][ielem][s] += ccx + ccy + ccz;
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderNSoret::write_header_metadata()
{
  // KSpace defined only after this fix was created: warn in the rewritten header
  if (force->kspace && !kspace_warn_in_hdr) fputs(KSPACE_NONCENTROID_WARN, fp1);
  write_volume_line();
  write_species_line(nspecies, species_names, nmol_species);
}

/* ---------------------------------------------------------------------- */

void FixOrderNSoret::write_output()
{
  if (me != 0) return;

  begin_file_rewrite();

  fprintf(fp1, "#Time\t");
  for (int s = 0; s < nspecies; s++) {
    if (flag_Dxyz) {
      fprintf(fp1, "MSD__%s_q_x\t", species_names[s]);
      fprintf(fp1, "MSD__%s_q_y\t", species_names[s]);
      fprintf(fp1, "MSD__%s_q_z\t", species_names[s]);
    }
    fprintf(fp1, "MSD__%s_q\t", species_names[s]);
  }
  if (flag_TCconv) {
    for (int s = 0; s < nspecies; s++) {
      if (flag_Dxyz) {
        fprintf(fp1, "MSDconvect__%s_q_x\t", species_names[s]);
        fprintf(fp1, "MSDconvect__%s_q_y\t", species_names[s]);
        fprintf(fp1, "MSDconvect__%s_q_z\t", species_names[s]);
      }
      fprintf(fp1, "MSDconvect__%s_q\t", species_names[s]);
    }
  }
  fprintf(fp1, "\n");

  const double volume = domain->xprd * domain->yprd * domain->zprd;
  const double coef_axis = 1.0 / (2.0 * volume * boltz);
  const double coef_iso = coef_axis / 3.0;

  const int max_block = MIN(tnb, cnb);
  for (int i = 0; i < max_block; i++) {
    const int cnbe = active_block_elements(i);
    const int j_start = (i == 0) ? 1 : 2;
    for (int j = j_start; j <= cnbe; j++) {
      const int idx = tnbe - j;
      if (nsamp[i][idx] <= 0.0) continue;
      double time = static_cast<double>(j) * deltat * static_cast<double>(block_stride[i]);
      fprintf(fp1, format, time);

      for (int s = 0; s < nspecies; s++) {
        if (flag_Dxyz) {
          fprintf(fp1, format, coef_axis * Cross_iqx[i][idx][s] / nsamp[i][idx]);
          fprintf(fp1, format, coef_axis * Cross_iqy[i][idx][s] / nsamp[i][idx]);
          fprintf(fp1, format, coef_axis * Cross_iqz[i][idx][s] / nsamp[i][idx]);
        }
        fprintf(fp1, format, coef_iso * Cross_iq[i][idx][s] / nsamp[i][idx]);
      }

      if (flag_TCconv) {
        for (int s = 0; s < nspecies; s++) {
          if (flag_Dxyz) {
            fprintf(fp1, format, coef_axis * CrossConv_iqx[i][idx][s] / nsamp[i][idx]);
            fprintf(fp1, format, coef_axis * CrossConv_iqy[i][idx][s] / nsamp[i][idx]);
            fprintf(fp1, format, coef_axis * CrossConv_iqz[i][idx][s] / nsamp[i][idx]);
          }
          fprintf(fp1, format, coef_iso * CrossConv_iq[i][idx][s] / nsamp[i][idx]);
        }
      }
      fprintf(fp1, "\n");
    }
  }
  finish_file_rewrite();
}

/* ---------------------------------------------------------------------- */

bigint FixOrderNSoret::child_restart_size() const
{
  bigint nsize = 1 + static_cast<bigint>(2) * nspecies;
  nsize += static_cast<bigint>(8) * tnb * tnbe * nspecies;
  return nsize;
}

/* ---------------------------------------------------------------------- */

void FixOrderNSoret::pack_child_restart(double *list, bigint &n)
{
  if (me != 0) return;
  list[n++] = ubuf(nspecies).d;
  for (int s = 0; s < nspecies; s++) {
    list[n++] = ubuf(nchunk_species[s]).d;
    list[n++] = ubuf(nmol_species[s]).d;
  }
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int s = 0; s < nspecies; s++) {
        list[n++] = Cross_iq[i][j][s];
        list[n++] = Cross_iqx[i][j][s];
        list[n++] = Cross_iqy[i][j][s];
        list[n++] = Cross_iqz[i][j][s];
        list[n++] = CrossConv_iq[i][j][s];
        list[n++] = CrossConv_iqx[i][j][s];
        list[n++] = CrossConv_iqy[i][j][s];
        list[n++] = CrossConv_iqz[i][j][s];
      }
}

/* ---------------------------------------------------------------------- */

void FixOrderNSoret::unpack_child_restart(double *list, bigint &n)
{
  int re_nspecies = static_cast<int>(ubuf(list[n++]).i);
  if (re_nspecies != nspecies)
    error->all(FLERR, "Fix ordern/soret: restart error: change in the number of species");
  for (int s = 0; s < nspecies; s++) {
    nchunk_species[s] = static_cast<int>(ubuf(list[n++]).i);
    nmol_species[s] = static_cast<bigint>(ubuf(list[n++]).i);
  }
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int s = 0; s < nspecies; s++) {
        Cross_iq[i][j][s] = list[n++];
        Cross_iqx[i][j][s] = list[n++];
        Cross_iqy[i][j][s] = list[n++];
        Cross_iqz[i][j][s] = list[n++];
        CrossConv_iq[i][j][s] = list[n++];
        CrossConv_iqx[i][j][s] = list[n++];
        CrossConv_iqy[i][j][s] = list[n++];
        CrossConv_iqz[i][j][s] = list[n++];
      }
  restarted_state = 1;
}

/* ---------------------------------------------------------------------- */

double FixOrderNSoret::child_memory_usage() const
{
  double bytes = 0.0;
  bytes += static_cast<double>(nrows + 7 * nspecies) * sizeof(double);
  bytes += static_cast<double>(8) * tnb * tnbe * nspecies * sizeof(double);
  return bytes;
}
