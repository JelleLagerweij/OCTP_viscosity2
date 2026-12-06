/* ----------------------------------------------------------------------
   OCTP - On-the-fly Calculation of Transport Properties
   plugin for LAMMPS (https://www.lammps.org/)

   This file is distributed under the GNU Lesser General Public License,
   version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
   directory.

   Contributing authors:
     Seyed Hossein Jamali, Othonas A. Moultos, Thijs J. H. Vlugt,
     V. Jelle Lagerweij (Delft University of Technology)
------------------------------------------------------------------------- */

#include "fix_ordern_viscosity.h"

#include "atom_masks.h"
#include "compute.h"
#include "domain.h"
#include "error.h"
#include "memory.h"
#include "modify.h"

using namespace LAMMPS_NS;

static constexpr int STYLE_TAG_VISCOSITY = 1;

/* ---------------------------------------------------------------------- */

FixOrderNViscosity::FixOrderNViscosity(LAMMPS *lmp, int narg, char **arg) :
    FixOrderN(lmp, narg, arg), vcompute(nullptr), recdata(nullptr), samp(nullptr)
{
  style_tag = STYLE_TAG_VISCOSITY;
  use_simpson = true;
  all_ranks_ordern = false;
  sampsize = 11;
  sumP = 0.0;
  numP = 0.0;

  if (nvalues != 1)
    error->all(FLERR, "Fix ordern/viscosity requires exactly one compute pressure ID");

  vcompute = modify->get_compute_by_id(id_inputs[0]);
  if (!vcompute)
    error->all(FLERR, "Compute ID {} for fix ordern/viscosity does not exist", id_inputs[0]);
  if (vcompute->vector_flag == 0 || vcompute->size_vector_variable || vcompute->size_vector < 6)
    error->all(FLERR, "Compute {} for fix ordern/viscosity must provide a fixed 6-component vector",
               id_inputs[0]);
  nrows = vcompute->size_vector;
  datamask_read = vcompute->datamask_read;
  datamask_modify = EMPTY_MASK;

  int iarg = iarg_options;
  while (iarg < narg) {
    if (!parse_common_keyword(narg, arg, iarg))
      error->all(FLERR, "Unknown fix ordern/viscosity keyword: {}", arg[iarg]);
  }

  std::string hdr;
  if (physical_units)
    hdr = fmt::format("#NOTE: Time is in {}; divide slope d(MSD)/dt by temperature T (K) and "
                      "multiply by {:.6g} to obtain viscosity in Pa*s.\n",
                      unit_time, si_pressure * si_time);
  else
    hdr = "#NOTE: Time is in lj reduced units; divide slope d(MSD)/dt by temperature T to obtain "
          "viscosity in lj reduced units.\n";
  hdr += "#NOTE: MSDs have been divided by 2, 6, or 10 for direct component/isotropic averaging.\n";
  const std::string columns =
      "#Time\tMSD_xx\tMSD_yy\tMSD_zz\tMSD_xy\tMSD_xz\tMSD_yz\tMSD_off\tMSD_all\tMSD_all2\t"
      "MSD_bulkvisc\n";

  const std::string msd_u = physical_units
      ? fmt::format("{}*{}^2*K", unit_pressure, unit_time)
      : fmt::format("({})*{}^2*T*", unit_pressure, unit_time);
  init_ordern_base("viscosity.dat", "viscosity", msd_u, hdr, columns);
  allocate_ordern_vectors(10);

  memory->create(recdata, nrows, "ordern/viscosity:recdata");
  memory->create(samp, tnb, tnbe, sampsize, "ordern/viscosity:samp");
  reset_zero_buffers();

  modify->addstep_compute_all(nvalid);
}

/* ---------------------------------------------------------------------- */

FixOrderNViscosity::~FixOrderNViscosity()
{
  memory->destroy(recdata);
  memory->destroy(samp);
}

/* ---------------------------------------------------------------------- */

void FixOrderNViscosity::init()
{
  FixOrderN::init();
  vcompute = modify->get_compute_by_id(id_inputs[0]);
  if (!vcompute)
    error->all(FLERR, "Compute ID {} for fix ordern/viscosity does not exist", id_inputs[0]);

  datamask_modify = EMPTY_MASK;
  if (vcompute->datamask_read == EMPTY_MASK) {
    // Keep KOKKOS GPU runs device-resident when compute pressure uses a Kokkos temperature
    // compute; otherwise sync only velocity/mass/type/mask for host temperature computes.
    bool all_temp_kokkos = true;
    for (const auto &c : modify->get_compute_list()) {
      if (c->tempflag && !c->kokkosable) {
        all_temp_kokkos = false;
        break;
      }
    }
    if (all_temp_kokkos) {
      datamask_read = EMPTY_MASK;
      kokkosable = 1;
    } else {
      datamask_read = V_MASK | MASK_MASK | TYPE_MASK | MASS_MASK | RMASS_MASK;
      kokkosable = 0;
    }
  } else {
    datamask_read = vcompute->datamask_read;
    kokkosable = 0;
  }

  modify->addstep_compute_all(nvalid);
}

/* ---------------------------------------------------------------------- */

void FixOrderNViscosity::sample_step()
{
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
}

/* ---------------------------------------------------------------------- */

void FixOrderNViscosity::prepare_simpson_data()
{
  double avgP_local = (recdata[0] + recdata[1] + recdata[2]) / 3.0;
  for (int i = 0; i < 3; i++) data[i] = recdata[i] - avgP_local;
  for (int i = 3; i < 6; i++) data[i] = recdata[i];

  // Franco & Firoozabadi (2023) Method 2 pairwise diagonal differences
  data[6] = (recdata[0] - recdata[1]) / 2.0;
  data[7] = (recdata[1] - recdata[2]) / 2.0;
  data[8] = (recdata[2] - recdata[0]) / 2.0;

  data[9] = avgP_local;
  sumP += data[9];
  numP += 1.0;
}

/* ---------------------------------------------------------------------- */

void FixOrderNViscosity::reset_zero_buffers()
{
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int k = 0; k < sampsize; k++) samp[i][j][k] = 0.0;
}

/* ---------------------------------------------------------------------- */

void FixOrderNViscosity::accumulate_correlation(int iblock, int ielem)
{
  for (int k = 0; k < vecsize; k++) {
    double dist = rint[k] - oldint[iblock][ielem][k];
    samp[iblock][ielem][k] += dist * dist;
    if (k == vecsize - 1) samp[iblock][ielem][vecsize] += dist;
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderNViscosity::write_header_metadata()
{
  write_volume_line();
  if (numP <= 0.0) return;
  const double avgP = sumP / numP;
  if (physical_units)
    fmt::print(fp1, "#MEAN_PRESSURE_BAR: {:.10g}\n", avgP * si_pressure / 1.0e5);
  else
    fmt::print(fp1, "#MEAN_PRESSURE_LJ: {:.10g}\n", avgP);
}

/* ---------------------------------------------------------------------- */

void FixOrderNViscosity::write_output()
{
  if (me != 0) return;

  begin_file_rewrite();

  double volume = domain->xprd * domain->yprd * domain->zprd;
  double coef = (volume / 2.0 / boltz) * (1.0 / nktv2p);
  double avgP = sumP / numP;

  const int max_block = MIN(tnb, cnb);
  for (int i = 0; i < max_block; i++) {
    const int cnbe = active_block_elements(i);
    const int j_start = (i == 0) ? 1 : 2;
    for (int j = j_start; j <= cnbe; j++) {
      const int idx = tnbe - j;
      if (nsamp[i][idx] <= 0.0) continue;
      double time = static_cast<double>(j) * deltat * static_cast<double>(block_stride[i]);
      fprintf(fp1, format, time);

      double totalall = 0.0;
      double totaloff = 0.0;
      double totalall2 = 0.0;
      for (int k = 0; k < 6; k++) {
        double stresscomp = coef * samp[i][idx][k] / nsamp[i][idx];
        if (k < 3) {
          fprintf(fp1, format, stresscomp * 3.0 / 4.0);
          totalall += stresscomp / 10.0;
        } else {
          fprintf(fp1, format, stresscomp);
          totalall += 2.0 * stresscomp / 10.0;
          totaloff += stresscomp / 3.0;
          totalall2 += stresscomp / 6.0;
        }
      }
      for (int k = 6; k < 9; k++) {
        double stresscomp = coef * samp[i][idx][k] / nsamp[i][idx];
        totalall2 += stresscomp / 6.0;
      }
      fprintf(fp1, format, totaloff);
      fprintf(fp1, format, totalall);
      fprintf(fp1, format, totalall2);

      double intp2 = samp[i][idx][vecsize - 1] / nsamp[i][idx];
      double intp = samp[i][idx][vecsize] / nsamp[i][idx];
      double avgPt = avgP * time;
      double bulkvis = coef * (intp2 - 2.0 * intp * avgPt + avgPt * avgPt);
      fprintf(fp1, format, bulkvis);
      fprintf(fp1, "\n");
    }
  }
  finish_file_rewrite();
}

/* ---------------------------------------------------------------------- */

bigint FixOrderNViscosity::child_restart_size() const
{ return 2 + static_cast<bigint>(tnb) * tnbe * sampsize; }

/* ---------------------------------------------------------------------- */

void FixOrderNViscosity::pack_child_restart(double *list, bigint &n)
{
  if (me != 0) return;
  list[n++] = sumP;
  list[n++] = numP;
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int k = 0; k < sampsize; k++) list[n++] = samp[i][j][k];
}

/* ---------------------------------------------------------------------- */

void FixOrderNViscosity::unpack_child_restart(double *list, bigint &n)
{
  sumP = list[n++];
  numP = list[n++];
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int k = 0; k < sampsize; k++) samp[i][j][k] = list[n++];
}

/* ---------------------------------------------------------------------- */

double FixOrderNViscosity::child_memory_usage() const
{ return static_cast<double>(nrows + tnb * tnbe * sampsize) * sizeof(double); }
