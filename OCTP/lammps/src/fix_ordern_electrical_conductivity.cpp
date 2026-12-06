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

#include "fix_ordern_electrical_conductivity.h"

#include "compute.h"
#include "compute_dipole_charge.h"
#include "error.h"
#include "force.h"
#include "memory.h"
#include "modify.h"

using namespace LAMMPS_NS;

static constexpr int STYLE_TAG_ELECCOND = 5;

/* ---------------------------------------------------------------------- */

FixOrderNElectricalConductivity::FixOrderNElectricalConductivity(LAMMPS *lmp, int narg,
                                                                 char **arg) :
    FixOrderN(lmp, narg, arg), dcompute(nullptr), samp(nullptr)
{
  style_tag = STYLE_TAG_ELECCOND;
  use_simpson = false;
  all_ranks_ordern = false;
  sampsize = 3;

  if (nvalues != 1)
    error->all(FLERR,
               "Fix ordern/electrical/conductivity requires exactly one 3-component dipole "
               "compute ID");

  dcompute = modify->get_compute_by_id(id_inputs[0]);
  if (!dcompute)
    error->all(FLERR, "Compute ID {} for fix ordern/electrical/conductivity does not exist",
               id_inputs[0]);
  if (dcompute->vector_flag == 0 || dcompute->size_vector_variable || dcompute->size_vector != 3)
    error->all(FLERR,
               "Compute {} for fix ordern/electrical/conductivity must provide a fixed 3-component "
               "dipole vector",
               id_inputs[0]);
  datamask_read = dcompute->datamask_read;

  int iarg = iarg_options;
  while (iarg < narg) {
    if (!parse_common_keyword(narg, arg, iarg))
      error->all(FLERR, "Unknown fix ordern/electrical/conductivity keyword: {}", arg[iarg]);
  }

  std::string hdr;
  if (physical_units) {
    // sigma [S/m] = slope * q^2 L^2 / t / (V k_B T); V given in nm^3 as in #MEAN_VOLUME_NM3
    const double kb_si = si_energy * force->boltz;
    const double sigma_factor =
        si_charge * si_charge * si_length * si_length / (si_time * kb_si) / 1.0e-27;
    hdr = fmt::format("#NOTE: Time is in {} and dipole MSDs are in ({} * {})^2.\n", unit_time,
                      unit_charge, unit_length);
    hdr += fmt::format("#NOTE: MSDs have been divided by 6 (MSD_all) or 2 (MSD_x, MSD_y, MSD_z). "
                       "Multiply slope d(MSD)/dt by {:.10g} / (V_nm3 * T_K) to obtain sigma in "
                       "S/m.\n",
                       sigma_factor);
  } else {
    hdr = "#NOTE: Time and dipole MSDs are in LAMMPS lj reduced units (no SI conversion).\n"
          "#NOTE: MSDs have been divided by 6 (MSD_all) or 2 (MSD_x, MSD_y, MSD_z). Divide slope "
          "d(MSD)/dt by (V * k_B * T) to obtain sigma in lj reduced units.\n";
  }
  const std::string columns = "#Time\tMSD_x\tMSD_y\tMSD_z\tMSD_all\n";

  const std::string msd_u = fmt::format("({}*{})^2", unit_charge, unit_length);
  init_ordern_base("electricalconductivity.dat", "electrical_conductivity", msd_u, hdr, columns);
  allocate_ordern_vectors(3);

  memory->create(samp, tnb, tnbe, sampsize, "ordern/electrical/conductivity:samp");
  reset_zero_buffers();

  modify->addstep_compute_all(nvalid);
}

/* ---------------------------------------------------------------------- */

FixOrderNElectricalConductivity::~FixOrderNElectricalConductivity()
{ memory->destroy(samp); }

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::init()
{
  FixOrderN::init();
  dcompute = modify->get_compute_by_id(id_inputs[0]);
  if (!dcompute)
    error->all(FLERR, "Compute ID {} for fix ordern/electrical/conductivity does not exist",
               id_inputs[0]);
  datamask_read = dcompute->datamask_read;
  modify->addstep_compute_all(nvalid);
}

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::sample_step()
{
  modify->clearstep_compute();
  bool already_invoked = (dcompute->invoked_flag & Compute::INVOKED_VECTOR) != 0;
  if (!already_invoked) {
    dcompute->compute_vector();
    dcompute->invoked_flag |= Compute::INVOKED_VECTOR;
  }
  const double *const dvec = dcompute->vector;
  rint[0] = dvec[0];
  rint[1] = dvec[1];
  rint[2] = dvec[2];

  advance_nvalid();
  if (already_invoked)
    modify->addstep_compute_all(nvalid);
  else
    modify->addstep_compute(nvalid);
}

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::reset_zero_buffers()
{
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int k = 0; k < sampsize; k++) samp[i][j][k] = 0.0;
}

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::accumulate_correlation(int iblock, int ielem)
{
  for (int k = 0; k < 3; k++) {
    double dist = oldint[iblock][ielem][k] - rint[k];
    samp[iblock][ielem][k] += dist * dist;
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::write_header_metadata()
{
  write_volume_line();
  if (auto *dc = dynamic_cast<ComputeDipoleCharge *>(dcompute))
    fmt::print(fp1, "#ELEC_CHARGES: {}\n", dc->charges_summary());
}

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::write_output()
{
  if (me != 0) return;

  begin_file_rewrite();

  const int max_block = MIN(tnb, cnb);
  for (int i = 0; i < max_block; i++) {
    const int cnbe = active_block_elements(i);
    const int j_start = (i == 0) ? 1 : 2;
    for (int j = j_start; j <= cnbe; j++) {
      const int idx = tnbe - j;
      if (nsamp[i][idx] <= 0.0) continue;
      double time = static_cast<double>(j) * deltat * static_cast<double>(block_stride[i]);
      fprintf(fp1, format, time);

      // TODO: Dividing by (volume * boltz) with unit conversion can also be applied directly here once postprocessing is updated.
      double msd_x = samp[i][idx][0] / nsamp[i][idx] / 2.0;
      double msd_y = samp[i][idx][1] / nsamp[i][idx] / 2.0;
      double msd_z = samp[i][idx][2] / nsamp[i][idx] / 2.0;
      double msd_all = (msd_x + msd_y + msd_z) / 3.0;

      fprintf(fp1, format, msd_x);
      fprintf(fp1, format, msd_y);
      fprintf(fp1, format, msd_z);
      fprintf(fp1, format, msd_all);
      fprintf(fp1, "\n");
    }
  }
  finish_file_rewrite();
}

/* ---------------------------------------------------------------------- */

bigint FixOrderNElectricalConductivity::child_restart_size() const
{ return static_cast<bigint>(tnb) * tnbe * sampsize; }

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::pack_child_restart(double *list, bigint &n)
{
  if (me != 0) return;
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int k = 0; k < sampsize; k++) list[n++] = samp[i][j][k];
}

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::unpack_child_restart(double *list, bigint &n)
{
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int k = 0; k < sampsize; k++) samp[i][j][k] = list[n++];
}

/* ---------------------------------------------------------------------- */

double FixOrderNElectricalConductivity::child_memory_usage() const
{ return static_cast<double>(tnb * tnbe * sampsize) * sizeof(double); }
