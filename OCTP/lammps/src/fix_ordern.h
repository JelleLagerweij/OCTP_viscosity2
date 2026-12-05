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

#ifndef LMP_FIX_ORDERN_H
#define LMP_FIX_ORDERN_H

#include "fix.h"

namespace LAMMPS_NS {

class ComputeChunkAtom;

class FixOrderN : public Fix {
 public:
  FixOrderN(class LAMMPS *, int, char **);
  ~FixOrderN() override;
  int setmask() override;
  void init() override;
  void setup(int) override;
  void end_of_step() override;
  void post_run() override;
  double compute_scalar() override;

  void write_restart(FILE *) override;
  void restart(char *) override;
  double memory_usage() override;

 protected:
  // OCTP output format version, written as "#OCTP_VERSION:" in every output file header
  static constexpr char OCTP_VERSION[] = "2.0.0";
  static constexpr int ORDERN_NB = 15;
  static constexpr int ORDERN_NBE = 20;
  static constexpr char KSPACE_NONCENTROID_WARN[] =
      "#WARNING: KSpace (PPPM/Ewald) long-range electrostatics uses standard non-centroid per-atom "
      "virial; full centroid atomic stress is applied only to molecular/short-range interactions.\n";

  int me, nprocs;             // MPI rank and communicator size
  int style_tag;              // unique numeric tag per ordern/* fix style for restart validation
  bool use_simpson;           // true when inputs are Simpson-integrated over 2*nevery panels
  bool all_ranks_ordern;      // true when every rank runs Order-n on a local shard (diffusivity)

  int nvalues;                // number of leading c_ID compute inputs
  char **id_inputs;           // compute IDs stripped of leading "c_"
  int iarg_options;           // index of first optional keyword argument

  bigint nfreq;               // output rewrite period (timesteps)
  bigint startstep;           // first sampled timestep (multiple of nevery or 2*nevery)
  int tnb;                    // number of Order-n hierarchy blocks (ORDERN_NB)
  int tnbe;                   // lag elements per block (ORDERN_NBE)
  int vecsize;                // length of tracked vector rint[]
  int restart_continue;       // 1 on first sample after restart to avoid double-counting

  bigint nvalid;              // next scheduled sample timestep
  bigint nvalid_last;         // last sampled timestep

  double deltat;              // base Order-n lag time (nevery*dt or 2*nevery*dt)
  double boltz;               // Boltzmann constant in active LAMMPS units
  double nktv2p;              // pressure conversion factor in active LAMMPS units

  char *filename1;            // output file path
  char *format;               // active printf format string with leading space
  char *format_user;          // owned user format string (nullptr if default)
  char *title;                // optional #TITLE: header text
  FILE *fp1;                  // output file handle (rank 0 only)

  // self-describing output header shared with the OCTP GROMACS module:
  // optional #TITLE:, #OCTP_VERSION:, #ENGINE:, #PROPERTY:, #UNITS:, #TIME_UNIT:, #MSD_UNIT:,
  // property metadata (#MEAN_VOLUME_NM3:, ...), #WARNING:/#NOTE: lines, and #Time columns
  std::string property_name;    // machine-readable #PROPERTY: identifier
  std::string msd_unit;         // machine-readable #MSD_UNIT: string
  std::string header_notes;     // static #NOTE/#WARNING lines
  std::string column_header;    // fixed "#Time ..." line (empty if the style writes its own)
  bool physical_units;          // false for lj (no SI conversion possible)
  std::string unit_time, unit_length, unit_energy, unit_pressure, unit_charge;
  double si_length, si_time, si_energy, si_pressure, si_charge;    // SI value of one native unit
  double reference_volume;    // box volume at the first run; must stay constant (NVE/NVT only)

  // 64-bit Order-n multi-block correlator state
  bigint count;               // completed base Order-n samples (-1 before first sample)
  bigint icount;              // raw sample invocations (2 per base sample when use_simpson)
  bigint *nbe;                // next active lag count per block
  bigint *block_stride;       // exact block strides tnbe^b (0 on 64-bit overflow)
  int cnb;                    // number of currently active hierarchy blocks
  double **nsamp;             // accumulated sample counts [block][slot]
  double ***oldint;           // history ring buffers [block][slot][channel]
  double *rint;               // current tracked vector (or running Simpson integral)

  // Simpson's rule integration buffers (allocated only when use_simpson is true)
  double *data;               // current integrand sample
  double *simpf0;             // left endpoint of active Simpson panel
  double *simpf1;             // midpoint of active Simpson panel

  bool parse_common_keyword(int, char **, int &);
  void init_ordern_base(const char *, const std::string &, const std::string &, const std::string &,
                        const std::string & = std::string());
  void resolve_species_names(int, int, ComputeChunkAtom **, char **);
  void check_species_overlap(int, ComputeChunkAtom **);
  double current_volume() const;
  std::string units_note(const std::string &) const;
  void write_volume_line();
  void write_species_line(int, char **, const bigint *);
  virtual void write_header_metadata() { write_volume_line(); }
  void allocate_ordern_vectors(int);
  bigint nextvalid() const;
  void advance_nvalid();
  int active_block_elements(int) const;
  void begin_file_rewrite();
  void finish_file_rewrite();

  virtual int tracked_vecsize() const { return vecsize; }
  virtual int simpson_vecsize() const { return vecsize; }
  virtual void sample_step() = 0;
  virtual void prepare_simpson_data() {}
  virtual void reset_zero_buffers() = 0;
  virtual void accumulate_correlation(int, int) = 0;
  virtual void write_output() = 0;

  virtual bigint child_restart_size() const { return 0; }
  virtual void pack_child_restart(double *, bigint &) {}
  virtual void unpack_child_restart(double *, bigint &) {}
  virtual double child_memory_usage() const { return 0.0; }

 private:
  void invoke_sample(bigint);
  void integrate();
  void setup_unit_info();
  void write_file_header(bool);
};

}    // namespace LAMMPS_NS

#endif
