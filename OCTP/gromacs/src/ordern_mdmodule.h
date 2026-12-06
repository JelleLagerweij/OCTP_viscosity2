/*
 * OCTP - On-the-fly Calculation of Transport Properties
 * Order-n module for GROMACS (https://www.gromacs.org/)
 *
 * This file is distributed under the GNU Lesser General Public License,
 * version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
 * directory.
 */
/*! \internal \file
 * \brief Declares GROMACS IMDModule registration and step-loop notifier signals for Order-n.
 *
 * \ingroup module_applied_forces
 */
#ifndef GMX_APPLIED_FORCES_ORDERN_ORDERN_MDMODULE_H
#define GMX_APPLIED_FORCES_ORDERN_ORDERN_MDMODULE_H

#include <cstdint>
#include <memory>
#include <string_view>

#include "gromacs/utility/arrayref.h"
#include "gromacs/utility/vectypes.h"

struct t_commrec;

namespace gmx
{
class IMDModule;
class KeyValueTreeObject;
class MDAtoms;

//! Pre-step workload query allowing subscribed modules to request virials or host coordinates.
struct MDModulesStepWorkSignal
{
    int64_t step       = 0;
    bool*   needVirial = nullptr;
    bool*   needHostX  = nullptr;
};

//! Collective pre-checkpoint signal across all PP ranks before Rank 0 serializes checkpoint data.
struct MDModulesPrepareCheckpointSignal
{
    const t_commrec* cr = nullptr;
};

//! Signal emitted at step time t (after trajectory/checkpoint I/O, before coordinate integration)
//! when state->x holds synchronized coordinates r(t) on both CPU and GPU runs.
struct MDModulesCoordinatesReadySignal
{
    int64_t                 step       = 0;
    double                  time       = 0.0;
    bool                    isLastStep = false;
    const matrix&           box;
    ArrayRef<const RVec>    x;
    const MDAtoms&          mdAtoms;
    const t_commrec*        cr = nullptr;
};

//! Signal emitted at end of step after pressure and virials are finalized.
//! When pressureIsGlobal is false, pres and totalVirial hold this PP rank's unreduced local
//! contribution and must be summed across PP ranks before nonlinear correlation; canFlush is true
//! on synchronized bGStat / last steps where deferred MPI reductions can piggyback cheaply.
struct MDModulesEndOfStepSignal
{
    int64_t              step             = 0;
    double               time             = 0.0;
    bool                 isLastStep       = false;
    bool                 pressureIsGlobal = true;
    bool                 canFlush         = true;
    const matrix&        box;
    const tensor&        pres;
    const tensor&        totalVirial;
    ArrayRef<const RVec> x;
    const MDAtoms&       mdAtoms;
    const t_commrec*     cr = nullptr;
};

//! Computes the unreduced local kinetic-energy tensor (0.5 * sum_i m_i v_i x v_i) on this PP rank,
//! skipping temperature-coupling groups with zero degrees of freedom (matching GROMACS sum_ekin).
void computeOrderNLocalKineticEnergy(ArrayRef<const RVec> v,
                                     const MDAtoms&       mdAtoms,
                                     ArrayRef<const real> tcGroupNrdf,
                                     tensor               outEkin);

//! Returns true when any ordern-* observable is enabled in inputrec->params.
bool orderNModuleIsActive(const KeyValueTreeObject* params);

struct OrderNModuleInfo
{
    static constexpr std::string_view sc_name = "ordern";
    static std::unique_ptr<IMDModule> create();
};

} // namespace gmx

#endif // GMX_APPLIED_FORCES_ORDERN_ORDERN_MDMODULE_H
