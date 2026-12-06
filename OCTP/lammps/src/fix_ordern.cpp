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

#include "fix_ordern.h"

#include "atom.h"
#include "atom_masks.h"
#include "citeme.h"
#include "compute_chunk_atom.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "group.h"
#include "memory.h"
#include "modify.h"
#include "platform.h"
#include "update.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;
using namespace FixConst;

static constexpr bigint RESTART_BYTE_LIMIT = (static_cast<bigint>(1) << 30);
static constexpr double KB_SI = 1.380649e-23;       // J/K (exact, SI 2019)
static constexpr double QE_SI = 1.602176634e-19;    // C (exact, SI 2019)
static constexpr double VOLUME_RELTOL = 1.0e-10;    // allowed relative box volume drift

namespace {

// Validate a single printf floating-point specifier (%[flags][width][.prec][eEfFgGaA]).
bool is_valid_float_format(const char *s)
{
  if (!s || s[0] != '%') return false;
  const char *p = s + 1;
  while (*p && strchr("-+ #0", *p)) p++;
  while (*p >= '0' && *p <= '9') p++;
  if (*p == '.') {
    p++;
    while (*p >= '0' && *p <= '9') p++;
  }
  return (*p && strchr("eEfFgGaA", *p) != nullptr && p[1] == '\0');
}

}    // namespace

static const char cite_fix_ordern[] =
    "fix ordern/* commands: https://doi.org/10.1021/acs.jcim.8b00939\n\n"
    "@Article{Jamali2019,\n"
    " author = {Jamali, Seyed Hossein and Wolff, Ludger and Becker, Tim M. and de Groen, "
    "Mari{\\\"e}tte and Ramdin, Mahinder and Hartkamp, Remco and Bardow, Andr{\\'e} and "
    "Vlugt, Thijs J. H. and Moultos, Othonas A.},\n"
    " title = {{OCTP}: A Tool for On-the-Fly Calculation of Transport Properties of Fluids with "
    "the Order-$n$ Algorithm in {LAMMPS}},\n"
    " journal = {J. Chem. Inf. Model.},\n"
    " year = {2019},\n"
    " volume = {59},\n"
    " number = {4},\n"
    " pages = {1290--1294},\n"
    " doi = {10.1021/acs.jcim.8b00939}\n"
    "}\n\n";

/* ---------------------------------------------------------------------- */

FixOrderN::FixOrderN(LAMMPS *lmp, int narg, char **arg) :
    Fix(lmp, narg, arg), id_inputs(nullptr), filename1(nullptr), format(nullptr),
    format_user(nullptr), title(nullptr), fp1(nullptr), nbe(nullptr), block_stride(nullptr),
    nsamp(nullptr), oldint(nullptr), rint(nullptr), data(nullptr), simpf0(nullptr), simpf1(nullptr)
{
  if (lmp->citeme) lmp->citeme->add(cite_fix_ordern);
  if (narg < 6) utils::missing_cmd_args(FLERR, std::string("fix ") + style, error);

  MPI_Comm_rank(world, &me);
  MPI_Comm_size(world, &nprocs);

  restart_global = 1;
  dynamic_group_allow = 0;
  scalar_flag = 1;
  vector_flag = 0;
  extscalar = 0;

  // Order-n fixes are read-only observers and never modify per-atom arrays
  datamask_modify = EMPTY_MASK;

  style_tag = 0;
  use_simpson = false;
  all_ranks_ordern = false;
  startstep = 0;
  tnb = ORDERN_NB;
  tnbe = ORDERN_NBE;
  vecsize = 0;
  restart_continue = 0;
  nvalid = 0;
  nvalid_last = -1;
  deltat = 0.0;
  boltz = force->boltz;
  nktv2p = force->nktv2p;
  reference_volume = 0.0;
  format = (char *) " %g";
  count = -1;
  icount = 0;
  cnb = 1;

  nevery = utils::inumeric(FLERR, arg[3], false, lmp);
  nfreq = utils::bnumeric(FLERR, arg[4], false, lmp);
  global_freq = nevery;

  // Collect leading c_ID compute inputs starting at arg[5]
  nvalues = 0;
  int iarg = 5;
  while (iarg < narg && strncmp(arg[iarg], "c_", 2) == 0) {
    if (strchr(arg[iarg], '['))
      error->all(FLERR, "All components of compute {} are required for fix {}", arg[iarg], style);
    nvalues++;
    iarg++;
  }
  if (nvalues == 0) error->all(FLERR, "Incorrect number of compute inputs for fix {}", style);

  id_inputs = new char *[nvalues];
  for (int i = 0; i < nvalues; i++) id_inputs[i] = utils::strdup(&arg[5 + i][2]);
  iarg_options = iarg;

  setup_unit_info();
}

/* ---------------------------------------------------------------------- */

FixOrderN::~FixOrderN()
{
  if (fp1 && me == 0) fclose(fp1);

  if (id_inputs) {
    for (int i = 0; i < nvalues; i++) delete[] id_inputs[i];
    delete[] id_inputs;
  }

  delete[] filename1;
  delete[] format_user;
  delete[] title;

  memory->destroy(data);
  memory->destroy(simpf0);
  memory->destroy(simpf1);
  memory->destroy(nsamp);
  memory->destroy(oldint);
  memory->destroy(rint);
  memory->destroy(nbe);
  memory->destroy(block_stride);
}

/* ---------------------------------------------------------------------- */

bool FixOrderN::parse_common_keyword(int narg, char **arg, int &iarg)
{
  if (strcmp(arg[iarg], "file") == 0) {
    if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, fmt::format("fix {} file", style), error);
    delete[] filename1;
    filename1 = utils::strdup(arg[iarg + 1]);
    iarg += 2;
    return true;
  }
  if (strcmp(arg[iarg], "start") == 0) {
    if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, fmt::format("fix {} start", style), error);
    startstep = utils::bnumeric(FLERR, arg[iarg + 1], false, lmp);
    iarg += 2;
    return true;
  }
  if (strcmp(arg[iarg], "format") == 0) {
    if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, fmt::format("fix {} format", style), error);
    if (!is_valid_float_format(arg[iarg + 1]))
      error->all(FLERR,
                 "Invalid format '{}' in fix {}; expected a single floating-point specifier "
                 "(e.g. %g, %.10g, %.6e)",
                 arg[iarg + 1], style);
    delete[] format_user;
    format_user = utils::strdup(std::string(" ") + arg[iarg + 1]);
    format = format_user;
    iarg += 2;
    return true;
  }
  if (strcmp(arg[iarg], "title") == 0) {
    if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, fmt::format("fix {} title", style), error);
    delete[] title;
    title = utils::strdup(arg[iarg + 1]);
    iarg += 2;
    return true;
  }
  return false;
}

/* ---------------------------------------------------------------------- */

void FixOrderN::init_ordern_base(const char *default_file, const std::string &prop_name,
                                 const std::string &msd_unit_str, const std::string &notes,
                                 const std::string &columns)
{
  property_name = prop_name;
  msd_unit = msd_unit_str;
  header_notes = notes;
  column_header = columns;

  if (!filename1) filename1 = utils::strdup(default_file);

  if (nevery <= 0 || nfreq <= 0 || startstep < 0 || tnb < 1 || tnbe < 2)
    error->all(FLERR, "Illegal numeric parameter in fix {}", style);

  bigint sample_period = use_simpson ? (static_cast<bigint>(2) * nevery) : nevery;
  if (nfreq % sample_period != 0)
    error->all(FLERR, "Fix {} requires {} to be a factor of nfreq", style,
               use_simpson ? "2*nevery" : "nevery");
  if (startstep % sample_period != 0)
    error->all(FLERR, "Fix {} requires {} to be a factor of start", style,
               use_simpson ? "2*nevery" : "nevery");

  deltat = static_cast<double>(sample_period) * update->dt;
  boltz = force->boltz;
  nktv2p = force->nktv2p;

  // Precompute exact 64-bit integer block strides tnbe^i (0 marks strides above MAXBIGINT)
  memory->create(block_stride, tnb, "ordern:block_stride");
  block_stride[0] = 1;
  for (int i = 1; i < tnb; i++) {
    if (block_stride[i - 1] > 0 && block_stride[i - 1] <= MAXBIGINT / tnbe)
      block_stride[i] = block_stride[i - 1] * tnbe;
    else
      block_stride[i] = 0;
  }

  memory->create(nsamp, tnb, tnbe, "ordern:nsamp");
  memory->create(nbe, tnb, "ordern:nbe");
  for (int i = 0; i < tnb; i++) {
    nbe[i] = 1;
    for (int j = 0; j < tnbe; j++) nsamp[i][j] = 0.0;
  }

  nvalid_last = -1;
  nvalid = nextvalid();

  if (me == 0) {
    fp1 = fopen(filename1, "w");
    if (fp1 == nullptr)
      error->one(FLERR, "Cannot open fix {} file {}: {}", style, filename1, utils::getsyserror());

    clearerr(fp1);
    write_file_header(false);
    if (ferror(fp1))
      error->one(FLERR, "Error writing file header for fix {}: {}", style, utils::getsyserror());
    fflush(fp1);
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderN::allocate_ordern_vectors(int vsize)
{
  vecsize = vsize;
  memory->destroy(oldint);
  memory->destroy(rint);
  memory->create(oldint, tnb, tnbe, vecsize, "ordern:oldint");
  memory->create(rint, vecsize, "ordern:rint");
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int k = 0; k < vecsize; k++) oldint[i][j][k] = 0.0;
  for (int k = 0; k < vecsize; k++) rint[k] = 0.0;

  if (use_simpson) {
    const int nsimp = MIN(MAX(simpson_vecsize(), 0), vecsize);
    memory->destroy(data);
    memory->destroy(simpf0);
    memory->destroy(simpf1);
    memory->create(data, nsimp, "ordern:data");
    memory->create(simpf0, nsimp, "ordern:simpf0");
    memory->create(simpf1, nsimp, "ordern:simpf1");
    for (int k = 0; k < nsimp; k++) {
      data[k] = 0.0;
      simpf0[k] = 0.0;
      simpf1[k] = 0.0;
    }
  }
}

/* ---------------------------------------------------------------------- */

int FixOrderN::setmask()
{
  int mask = 0;
  mask |= END_OF_STEP;
  return mask;
}

/* ---------------------------------------------------------------------- */

double FixOrderN::compute_scalar()
{ return static_cast<double>(nvalid_last >= 0 ? nvalid_last : update->ntimestep); }

/* ---------------------------------------------------------------------- */

void FixOrderN::init()
{
  bigint sample_period = use_simpson ? (static_cast<bigint>(2) * nevery) : nevery;
  deltat = static_cast<double>(sample_period) * update->dt;
  boltz = force->boltz;
  nktv2p = force->nktv2p;

  // Einstein-Helfand MSDs of the order-n correlator assume a fixed box (NVE or NVT):
  // reject box size changes during the run and between consecutive runs

  if (domain->box_change_size)
    error->all(FLERR,
               "Fix {} requires a constant box volume (NVE or NVT ensemble); box size changes "
               "(e.g. fix npt, nph, press/berendsen, deform, box/relax, or shrink-wrapped "
               "boundaries) are not supported",
               style);
  const double volume = current_volume();
  if (reference_volume <= 0.0)
    reference_volume = volume;
  else if (fabs(volume - reference_volume) > VOLUME_RELTOL * reference_volume)
    error->all(FLERR,
               "Box volume changed from {} to {} since fix {} started sampling; the fix requires "
               "a constant box volume (NVE or NVT ensemble)",
               reference_volume, volume, style);

  if (nvalid < update->ntimestep) nvalid = nextvalid();
}

/* ---------------------------------------------------------------------- */

void FixOrderN::setup(int /*vflag*/)
{ end_of_step(); }

/* ---------------------------------------------------------------------- */

void FixOrderN::end_of_step()
{
  bigint ntimestep = update->ntimestep;
  if (ntimestep < nvalid_last || ntimestep > nvalid)
    error->all(FLERR, "Invalid timestep reset for fix {}", style);
  if (ntimestep != nvalid) return;
  nvalid_last = nvalid;
  invoke_sample(ntimestep);
}

/* ---------------------------------------------------------------------- */

void FixOrderN::post_run()
{
  // Flush accumulated statistics on final timestep if the run did not end on an Nfreq multiple
  if (count > 0 && nvalid_last >= 0 && (nvalid_last % nfreq) != 0) write_output();
}

/* ---------------------------------------------------------------------- */

void FixOrderN::resolve_species_names(int nspecies, int input_offset, ComputeChunkAtom **cchunks,
                                      char **species_names)
{
  for (int s = 0; s < nspecies; s++) {
    int ig = cchunks[s]->igroup;
    bool unique_group = (ig != 0);
    for (int t = 0; t < nspecies && unique_group; t++) {
      if (t != s && cchunks[t]->igroup == ig) unique_group = false;
    }
    if (unique_group)
      species_names[s] = utils::strdup(group->names[ig]);
    else
      species_names[s] = utils::strdup(id_inputs[input_offset + s]);
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderN::check_species_overlap(int nspecies, ComputeChunkAtom **cchunks)
{
  if (nspecies <= 1) return;
  const int nlocal = atom->nlocal;
  const int *const mask = atom->mask;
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
    error->all(FLERR, "Atoms must not belong to multiple chunk computes in fix {}", style);
}

/* ---------------------------------------------------------------------- */

void FixOrderN::invoke_sample(bigint ntimestep)
{
  sample_step();

  if (restart_continue) {
    restart_continue = 0;
    return;
  }

  if (count < 0) {
    count = 0;
    icount = 0;
  } else {
    if (icount == MAXBIGINT || count == MAXBIGINT) return;
    icount++;
    if (!use_simpson || (icount % 2 == 0)) count++;
  }

  if (!all_ranks_ordern && me != 0) return;

  if (use_simpson) {
    if (count == 0 && icount == 0) {
      for (int i = 0; i < tnb; i++)
        for (int j = 0; j < tnbe; j++) {
          nsamp[i][j] = 0.0;
          for (int k = 0; k < vecsize; k++) oldint[i][j][k] = 0.0;
        }
      reset_zero_buffers();
    }
    prepare_simpson_data();
    integrate();
    if ((icount % 2) == 1) return;
    if (count == 0) {
      const int ntracked = MIN(MAX(tracked_vecsize(), 0), vecsize);
      for (int i = 0; i < tnb; i++)
        for (int k = 0; k < ntracked; k++) oldint[i][tnbe - 1][k] = rint[k];
      return;
    }
  } else {
    if (count == 0) {
      const int ntracked = MIN(MAX(tracked_vecsize(), 0), vecsize);
      for (int i = 0; i < tnb; i++) {
        for (int k = 0; k < ntracked; k++) oldint[i][tnbe - 1][k] = rint[k];
        for (int j = 0; j < tnbe; j++) nsamp[i][j] = 0.0;
      }
      reset_zero_buffers();
      return;
    }
  }

  while (cnb < tnb && block_stride[cnb] > 0 && count >= block_stride[cnb]) cnb++;

  const int max_block = MIN(cnb, tnb);
  const int ntracked = MIN(MAX(tracked_vecsize(), 0), vecsize);
  for (int i = 0; i < max_block; i++) {
    if (block_stride[i] > 0 && (count % block_stride[i]) == 0) {
      const int cnbe =
          static_cast<int>(MIN(MAX(nbe[i], static_cast<bigint>(0)), static_cast<bigint>(tnbe)));
      for (int j = tnbe - 1; j >= tnbe - cnbe; j--) {
        nsamp[i][j] += 1.0;
        accumulate_correlation(i, j);
      }
      if (nbe[i] <= tnbe) nbe[i]++;
      for (int j = 1; j < tnbe; j++)
        for (int k = 0; k < ntracked; k++) oldint[i][j - 1][k] = oldint[i][j][k];
      for (int k = 0; k < ntracked; k++) oldint[i][tnbe - 1][k] = rint[k];
    }
  }

  if (ntimestep % nfreq == 0) write_output();
}

/* ---------------------------------------------------------------------- */

bigint FixOrderN::nextvalid() const
{
  bigint nv = update->ntimestep;
  if (startstep > nv) nv = startstep;
  bigint rem = nv % nevery;
  if (rem != 0) {
    bigint delta = nevery - rem;
    if (nv > MAXBIGINT - delta) return MAXBIGINT;
    nv += delta;
  }
  return nv;
}

/* ---------------------------------------------------------------------- */

void FixOrderN::advance_nvalid()
{ nvalid = (nvalid <= MAXBIGINT - nevery) ? (nvalid + nevery) : MAXBIGINT; }

/* ---------------------------------------------------------------------- */

int FixOrderN::active_block_elements(int iblock) const
{
  if (iblock < 0 || iblock >= tnb || block_stride[iblock] <= 0) return 0;
  bigint active = nbe[iblock] - 1;
  if (active <= 0) return 0;
  return static_cast<int>(MIN(active, static_cast<bigint>(tnbe)));
}

/* ---------------------------------------------------------------------- */

void FixOrderN::integrate()
{
  const int nsimp = MIN(MAX(simpson_vecsize(), 0), vecsize);
  if (icount == 0) {
    for (int i = 0; i < nsimp; i++) {
      rint[i] = 0.0;
      simpf0[i] = data[i];
    }
  } else if ((icount % 2) == 1) {
    for (int i = 0; i < nsimp; i++) simpf1[i] = data[i];
  } else {
    for (int i = 0; i < nsimp; i++) {
      rint[i] += deltat * (simpf0[i] + 4.0 * simpf1[i] + data[i]) / 6.0;
      simpf0[i] = data[i];
      simpf1[i] = 0.0;
    }
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderN::begin_file_rewrite()
{
  clearerr(fp1);
  (void) platform::fseek(fp1, 0);
  write_file_header(true);
}

/* ----------------------------------------------------------------------
   machine-readable header shared with the OCTP GROMACS module:
   #TITLE: (optional), #OCTP_VERSION:, #ENGINE:, #PROPERTY:, #UNITS:,
   #TIME_UNIT:, #MSD_UNIT:, property metadata, #WARNING/#NOTE, #Time columns
------------------------------------------------------------------------- */

void FixOrderN::write_file_header(bool with_metadata)
{
  if (title) fmt::print(fp1, "#TITLE: {}\n", title);
  fmt::print(fp1, "#OCTP_VERSION: {}\n", OCTP_VERSION);
  fputs("#ENGINE: lammps\n", fp1);
  fmt::print(fp1, "#PROPERTY: {}\n", property_name);
  fmt::print(fp1, "#UNITS: {}\n", update->unit_style);
  fmt::print(fp1, "#TIME_UNIT: {}\n", unit_time);
  fmt::print(fp1, "#MSD_UNIT: {}\n", msd_unit);
  if (with_metadata)
    write_header_metadata();
  else
    write_volume_line();
  fputs(header_notes.c_str(), fp1);
  fputs(column_header.c_str(), fp1);
}

/* ---------------------------------------------------------------------- */

void FixOrderN::write_volume_line()
{
  const double volume = current_volume();
  if (physical_units)
    fmt::print(fp1, "#MEAN_VOLUME_NM3: {:.10g}\n", volume * pow(si_length / 1.0e-9, 3.0));
  else
    fmt::print(fp1, "#MEAN_VOLUME_SIGMA3: {:.10g}\n", volume);
}

/* ---------------------------------------------------------------------- */

void FixOrderN::write_species_line(int nspecies, char **names, const bigint *counts)
{
  if (!names || !counts) return;
  std::string line = "#SPECIES_MOLECULES:";
  for (int s = 0; s < nspecies; s++) line += fmt::format(" {}={}", names[s], counts[s]);
  fmt::print(fp1, "{}\n", line);
}

/* ---------------------------------------------------------------------- */

double FixOrderN::current_volume() const
{
  // the order-n MSD prefactors assume 3d periodic boxes (xprd*yprd*zprd)
  return domain->xprd * domain->yprd * domain->zprd;
}

/* ----------------------------------------------------------------------
   "#NOTE: Time is in <t> and <what> are in <L>^2 ..." line for the header
------------------------------------------------------------------------- */

std::string FixOrderN::units_note(const std::string &what) const
{
  if (!physical_units)
    return fmt::format("#NOTE: Time and {} are in LAMMPS lj reduced units (no SI conversion).\n",
                       what);
  return fmt::format("#NOTE: Time is in {} and {} are in {}^2 (1 {}^2/{} = {:.6g} m^2/s).\n",
                     unit_time, what, unit_length, unit_length, unit_time,
                     si_length * si_length / si_time);
}

/* ----------------------------------------------------------------------
   names and SI values of the native LAMMPS units (from the units command)
------------------------------------------------------------------------- */

void FixOrderN::setup_unit_info()
{
  struct UnitNames {
    const char *style, *time, *length, *energy, *pressure, *charge;
  };
  static const UnitNames table[] = {
      {"real", "fs", "Angstrom", "kcal/mol", "atm", "e"},
      {"metal", "ps", "Angstrom", "eV", "bar", "e"},
      {"si", "s", "m", "J", "Pa", "C"},
      {"cgs", "s", "cm", "erg", "dyne/cm^2", "statC"},
      {"electron", "fs", "Bohr", "Hartree", "Pa", "e"},
      {"micro", "us", "um", "pg*um^2/us^2", "pg/(um*us^2)", "pC"},
      {"nano", "ns", "nm", "ag*nm^2/ns^2", "ag/(nm*ns^2)", "e"},
      {"lj", "tau", "sigma", "epsilon", "epsilon/sigma^3", "q*"},
  };

  unit_time = "time_unit";
  unit_length = "length_unit";
  unit_energy = "energy_unit";
  unit_pressure = "pressure_unit";
  unit_charge = "charge_unit";
  for (const auto &u : table) {
    if (strcmp(update->unit_style, u.style) == 0) {
      unit_time = u.time;
      unit_length = u.length;
      unit_energy = u.energy;
      unit_pressure = u.pressure;
      unit_charge = u.charge;
    }
  }

  physical_units = (strcmp(update->unit_style, "lj") != 0);
  if (physical_units) {
    si_length = 1.0e-10 / force->angstrom;
    si_time = 1.0e-15 / force->femtosecond;
    si_energy = KB_SI / force->boltz;
    si_pressure = si_energy / (si_length * si_length * si_length * force->nktv2p);
    si_charge = QE_SI / force->qelectron;
  } else {
    si_length = si_time = si_energy = si_pressure = si_charge = 1.0;
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderN::finish_file_rewrite()
{
  fflush(fp1);
  bigint fileend1 = platform::ftell(fp1);
  if (fileend1 > 0) (void) platform::ftruncate(fp1, fileend1);
}

/* ---------------------------------------------------------------------- */

void FixOrderN::write_restart(FILE *fp)
{
  const int nsimp = MIN(MAX(simpson_vecsize(), 0), vecsize);
  bigint nsize = 6 + static_cast<bigint>(tnb) + static_cast<bigint>(tnb) * tnbe;
  if (!all_ranks_ordern) {
    nsize += 1 + static_cast<bigint>(tnb) * tnbe * vecsize + vecsize;
    if (use_simpson) nsize += static_cast<bigint>(3) * nsimp;
  }
  nsize += child_restart_size();

  bigint byte_size = nsize * static_cast<bigint>(sizeof(double));
  if (byte_size > RESTART_BYTE_LIMIT)
    error->all(FLERR, "Fix {} restart state exceeds LAMMPS 1 GB global fix restart limit", style);

  double *list = nullptr;
  if (me == 0) memory->create(list, static_cast<int>(nsize), "ordern:restart_list");

  bigint n = 0;
  if (me == 0) {
    list[n++] = ubuf(style_tag).d;
    list[n++] = ubuf(tnb).d;
    list[n++] = ubuf(tnbe).d;
    list[n++] = ubuf(count).d;
    list[n++] = ubuf(icount).d;
    list[n++] = ubuf(cnb).d;
    for (int i = 0; i < tnb; i++) {
      list[n++] = ubuf(nbe[i]).d;
      for (int j = 0; j < tnbe; j++) list[n++] = nsamp[i][j];
    }
    if (!all_ranks_ordern) {
      list[n++] = ubuf(vecsize).d;
      for (int i = 0; i < tnb; i++)
        for (int j = 0; j < tnbe; j++)
          for (int k = 0; k < vecsize; k++) list[n++] = oldint[i][j][k];
      for (int k = 0; k < vecsize; k++) list[n++] = rint[k];
      if (use_simpson) {
        for (int k = 0; k < nsimp; k++) {
          list[n++] = data[k];
          list[n++] = simpf0[k];
          list[n++] = simpf1[k];
        }
      }
    }
  }

  pack_child_restart(list, n);

  if (me == 0) {
    int size = static_cast<int>(n * sizeof(double));
    fwrite(&size, sizeof(int), 1, fp);
    fwrite(list, sizeof(double), static_cast<size_t>(n), fp);
    memory->destroy(list);
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderN::restart(char *buf)
{
  bigint n = 0;
  auto *list = reinterpret_cast<double *>(buf);

  int re_tag = static_cast<int>(ubuf(list[n++]).i);
  int re_tnb = static_cast<int>(ubuf(list[n++]).i);
  int re_tnbe = static_cast<int>(ubuf(list[n++]).i);
  if (re_tag != style_tag || re_tnb != tnb || re_tnbe != tnbe)
    error->all(FLERR, "Fix {}: restart is not possible with different parameters", style);

  count = static_cast<bigint>(ubuf(list[n++]).i);
  icount = static_cast<bigint>(ubuf(list[n++]).i);
  cnb = static_cast<int>(ubuf(list[n++]).i);
  if (count < -1 || icount < 0 || cnb < 1 || cnb > tnb)
    error->all(FLERR, "Fix {}: corrupted Order-n counter in restart file", style);

  for (int i = 0; i < tnb; i++) {
    nbe[i] = static_cast<bigint>(ubuf(list[n++]).i);
    if (nbe[i] < 1) error->all(FLERR, "Fix {}: corrupted block element count in restart", style);
    if (nbe[i] > tnbe + 1) nbe[i] = tnbe + 1;
    for (int j = 0; j < tnbe; j++) nsamp[i][j] = list[n++];
  }

  if (!all_ranks_ordern) {
    int re_vecsize = static_cast<int>(ubuf(list[n++]).i);
    if (re_vecsize != vecsize) error->all(FLERR, "Fix {}: restart vector size mismatch", style);
    for (int i = 0; i < tnb; i++)
      for (int j = 0; j < tnbe; j++)
        for (int k = 0; k < vecsize; k++) oldint[i][j][k] = list[n++];
    for (int k = 0; k < vecsize; k++) rint[k] = list[n++];
    if (use_simpson) {
      const int nsimp = MIN(MAX(simpson_vecsize(), 0), vecsize);
      for (int k = 0; k < nsimp; k++) {
        data[k] = list[n++];
        simpf0[k] = list[n++];
        simpf1[k] = list[n++];
      }
    }
  }

  unpack_child_restart(list, n);

  if (count >= 0 && (update->ntimestep % nevery) == 0) restart_continue = 1;
}

/* ---------------------------------------------------------------------- */

double FixOrderN::memory_usage()
{
  double bytes = 0.0;
  bytes += static_cast<double>(tnb) * 2.0 * sizeof(bigint);
  bytes += static_cast<double>(tnb) * tnbe * sizeof(double);
  if (oldint) bytes += static_cast<double>(tnb) * tnbe * vecsize * sizeof(double);
  if (rint) bytes += static_cast<double>(vecsize) * sizeof(double);
  if (use_simpson && data) {
    const int nsimp = MIN(MAX(simpson_vecsize(), 0), vecsize);
    bytes += static_cast<double>(3 * nsimp) * sizeof(double);
  }
  bytes += child_memory_usage();
  return bytes;
}
