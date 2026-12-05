/*
 * OCTP - On-the-fly Calculation of Transport Properties
 * Order-n module for GROMACS (https://www.gromacs.org/)
 *
 * This file is distributed under the GNU Lesser General Public License,
 * version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
 * directory.
 */
/*
 * Decoupled observable interface for on-the-fly Order-n / multi-tau sampling in GROMACS.
 *
 * Colleagues adding a new property (e.g., box-strain elastic moduli, nematic director
 * correlations, or custom collective vectors) implement IOrderNObservable and register
 * it in createBuiltinOrderNObservables() without modifying the OrderNSampler core or mdrun.
 */
#ifndef OCTP_GROMACS_ORDERN_OBSERVABLE_H
#define OCTP_GROMACS_ORDERN_OBSERVABLE_H

#include <cstdint>
#include <string>

#include "gromacs/math/arrayrefwithpadding.h"
#include "gromacs/utility/arrayref.h"
#include "gromacs/utility/mpicomm.h"
#include "gromacs/utility/real.h"
#include "gromacs/utility/vectypes.h"

enum class PbcType : int;
struct gmx_domdec_t;
struct gmx_enerdata_t;
struct gmx_mtop_t;
struct t_commrec;

namespace gmx
{

//! OCTP output format version, written as "#OCTP_VERSION:" in every output file header.
constexpr char c_octpVersion[] = "2.0.0";
class KeyValueTreeObject;
class KeyValueTreeObjectBuilder;
class MDAtoms;

class MoleculeTracker;

struct OrderNSetupContext
{
    const gmx_mtop_t&    mtop;
    PbcType              pbcType;
    double               dt; // MD integration time step (ps)
    real                 ensembleTemp;
    int                  numBlocks;
    int                  blockElements;
    const std::string&   numberFormat;
    const gmx::MpiComm&  simComm;
    MoleculeTracker*     moleculeTracker; // Non-null when any active observable needs unwrapped molecules
};

struct OrderNStepContext
{
    int64_t                               step;
    double                                time; // Simulation time (ps)
    const matrix&                         box;  // Triclinic box vectors (nm)
    const tensor&                         pres; // Full 3x3 pressure tensor (bar), valid when needsVirial()
    const tensor&                         totalVirial;
    gmx::ArrayRef<const gmx::RVec>        x; // Local home coordinates (nm), valid when needsHostCoordinates()
    const gmx::MDAtoms&                   mdAtoms;
    const t_commrec*                      cr;
    const gmx::MpiComm&                   ppComm; // PP-rank communicator
    const MoleculeTracker*                moleculeTracker;
};

class IOrderNObservable
{
public:
    virtual ~IOrderNObservable() = default;

    // Short unique identifier used for checkpoint namespaces and logging.
    virtual std::string id() const = 0;

    // Sampling period in MD steps, and output file rewrite period in MD steps.
    virtual int64_t sampleEverySteps() const = 0;
    virtual int64_t outputEverySteps() const = 0;
    virtual int64_t startStep() const { return 0; }

    // Workload flags queried by mdrun before force/update execution on each step:
    // - needsVirial(): requests full pressure tensor (force + PME + constraint + kinetic virial).
    // - needsHostCoordinates(): ensures GPU coordinates are copied to state->x on sample steps.
    // - needsMoleculeTracker(): requests whole-molecule unwrapped COMs (+ dipoles if needsDipoles()).
    virtual bool needsVirial() const { return false; }
    virtual bool needsHostCoordinates() const { return false; }
    virtual bool needsMoleculeTracker() const { return false; }
    virtual bool needsMolecularDipoles() const { return false; }

    virtual void setup(const OrderNSetupContext& ctx) = 0;
    virtual void sample(const OrderNStepContext& ctx) = 0;
    virtual void writeOutput(const OrderNStepContext* ctx) = 0;

    // Collective across PP ranks before Rank 0 serializes checkpoint data into the .cpt file.
    virtual void prepareCheckpoint(const gmx::MpiComm& /*ppComm*/) {}
    virtual void writeCheckpoint(gmx::KeyValueTreeObjectBuilder builder) const = 0;
    virtual void readCheckpointOnMain(const gmx::KeyValueTreeObject& tree) = 0;
    virtual void broadcastCheckpoint(const gmx::MpiComm& ppComm) = 0;
};

} // namespace gmx

#endif // OCTP_GROMACS_ORDERN_OBSERVABLE_H
