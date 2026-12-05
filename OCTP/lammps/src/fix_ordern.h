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

class FixOrderN : public Fix {
 public:
  FixOrderN(class LAMMPS *, int, char **);
  ~FixOrderN() override;
  int setmask() override;
  void init() override;
  void setup(int) override;
  void end_of_step() override;
  double compute_scalar() override;

  void write_restart(FILE *) override;
  void restart(char *) override;
  double memory_usage() override;

 protected:
  // OCTP output format version, written as "#OCTP_VERSION:" in every output file header
  static constexpr char OCTP_VERSION[] = "2.0.0";
  static constexpr int ORDERN_NB = 15;
  static constexpr int ORDERN_NBE = 20;

  int me, nprocs;
  int style_tag;
  bool use_simpson;
  bool all_ranks_ordern;

  int nvalues;
  char **id_inputs;
  int iarg_options;

  bigint nfreq;
  bigint startstep;
  int tnb;
  int tnbe;
  int vecsize;
  int restart_continue;

  bigint nvalid;
  bigint nvalid_last;

  double deltat;
  double boltz;
  double nktv2p;

  char *filename1;
  char *format;
  char *format_user;
  char *title;
  FILE *fp1;

  // self-describing output header (same layout as the OCTP GROMACS module):
  // optional #TITLE line, #NOTE/#WARNING lines, #KEY: value metadata lines, #Time column line
  std::string header_notes;     // static #NOTE/#WARNING lines
  std::string column_header;    // fixed "#Time ..." line (empty if the style writes its own)
  bool physical_units;          // false for lj (no SI conversion possible)
  std::string unit_time, unit_length, unit_energy, unit_charge;
  double si_length, si_time, si_energy, si_pressure, si_charge;    // SI value of one native unit
  double reference_volume;    // box volume at the first run; must stay constant (NVE/NVT only)

  // 64-bit Order-n multi-block correlator state
  bigint count;
  bigint icount;
  bigint *nbe;
  bigint *block_stride;
  int cnb;
  double **nsamp;
  double ***oldint;
  double *rint;

  // Simpson's rule integration buffers (allocated only when use_simpson is true)
  double *data;
  double *simpf0;
  double *simpf1;

  bool parse_common_keyword(int, char **, int &);
  void init_ordern_base(const char *, const std::string &, const std::string & = std::string());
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
