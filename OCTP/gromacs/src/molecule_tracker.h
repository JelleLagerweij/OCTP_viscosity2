/*
 * OCTP - On-the-fly Calculation of Transport Properties
 * Order-n module for GROMACS (https://www.gromacs.org/)
 *
 * This file is distributed under the GNU Lesser General Public License,
 * version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
 * directory.
 */
/*! \internal \file
 * \brief Declares MoleculeTracker for whole-molecule reconstruction, MPI sharding, and PBC unwrapping.
 *
 * \ingroup module_applied_forces
 */
#ifndef GMX_APPLIED_FORCES_ORDERN_MOLECULE_TRACKER_H
#define GMX_APPLIED_FORCES_ORDERN_MOLECULE_TRACKER_H

#include <cstdint>
#include <string>
#include <vector>

#include "gromacs/pbcutil/pbc.h"
#include "gromacs/utility/arrayref.h"
#include "gromacs/utility/mpicomm.h"
#include "gromacs/utility/real.h"
#include "gromacs/utility/vectypes.h"

struct gmx_mtop_t;
struct t_commrec;

namespace gmx
{
class KeyValueTreeObject;
class KeyValueTreeObjectBuilder;
class MDAtoms;

struct SpeciesInfo
{
    std::string name;
    int         moltypeIndex = 0;
    int         numMolecules = 0;
    int         atomsPerMol  = 0;
    double      moleculeMass = 0.0;
    double      moleculeCharge = 0.0;
};

class MoleculeTracker
{
public:
    void init(const gmx_mtop_t&   mtop,
              PbcType             pbcType,
              const gmx::MpiComm& ppComm,
              bool                trackDipoles);

    // Reconstructs whole molecules and updates unwrapped COMs on the current step (idempotent per step).
    void updateAtStep(int64_t                        step,
                      const matrix                   box,
                      gmx::ArrayRef<const gmx::RVec> xLocal,
                      const gmx::MDAtoms&            mdAtoms,
                      const t_commrec*               cr,
                      const gmx::MpiComm&            ppComm);

    int                              numSpecies() const { return static_cast<int>(species_.size()); }
    int                              totalMolecules() const { return totalMolecules_; }
    double                           totalSystemMass() const { return totalSystemMass_; }
    double                           totalSystemCharge() const { return totalSystemCharge_; }
    const std::vector<SpeciesInfo>&  species() const { return species_; }

    // Shard layout owned by this PP rank:
    int shardMoleculeCount(int s) const { return myMolCount_[s]; }
    int shardSpeciesOffset(int s) const { return mySpeciesOffset_[s]; }
    int totalShardMolecules() const { return myTotalMolecules_; }

    // Owned unwrapped molecular COMs: size = 3 * myTotalMolecules_ (nm).
    const std::vector<double>& shardUnwrappedCom() const { return unwrappedCom_; }

    // Owned intramolecular dipoles sum_{k in m} q_k (x_k^whole - R_m^whole): size = 3 * myTotalMolecules_ (e * nm).
    const std::vector<double>& shardIntramolecularDipole() const { return shardIntraDipole_; }

    // Owned net molecular charges sum_{k in m} q_k at the current step, from the current atom
    // charges (not the topology), so charge moving between molecules is followed: size = myTotalMolecules_ (e).
    const std::vector<double>& shardMoleculeCharge() const { return shardCharge_; }

    // Total barycentric system COM displacement since first sample: size = 3 (nm).
    const double* systemComDisplacement() const { return sysComDisp_; }

    void prepareCheckpoint(const gmx::MpiComm& ppComm);
    void writeCheckpoint(gmx::KeyValueTreeObjectBuilder builder) const;
    void readCheckpointOnMain(const gmx::KeyValueTreeObject& tree);
    void broadcastCheckpoint(const gmx::MpiComm& ppComm);

private:
    void partitionMolecules(int rank, int numRanks);

    PbcType      pbcType_           = PbcType::Xyz;
    bool         trackDipoles_      = false;
    bool         hasReferenceFrame_ = false;
    int64_t      lastUpdatedStep_   = -1;

    int    totalMolecules_    = 0;
    double totalSystemMass_   = 0.0;
    double totalSystemCharge_ = 0.0;

    std::vector<SpeciesInfo> species_;
    // Species-ordered global molecule index [0, totalMolecules_):
    std::vector<int>    speciesMolOffset_;
    std::vector<int>    molSpecies_;
    std::vector<int>    molAtomCount_;
    std::vector<int>    molGlobalAtomStart_;
    std::vector<double> molInvMass_;
    std::vector<double> molMass_;

    // Global atom [0, natoms) -> (species-ordered mol index, intra-molecule atom index)
    std::vector<int> atomToMol_;
    std::vector<int> atomInMol_;

    // MPI shard bookkeeping across PP ranks:
    int                           myTotalMolecules_ = 0;
    std::vector<int>              myMolCount_;
    std::vector<int>              myMolStart_;
    std::vector<int>              mySpeciesOffset_;
    std::vector<std::vector<int>> recvCounts3_;
    std::vector<std::vector<int>> recvCounts1_;

    //Owned shard state:
    std::vector<double> prevWrappedCom_;
    std::vector<double> unwrappedCom_;
    std::vector<double> initUnwrappedCom_;
    std::vector<double> shardIntraDipole_;
    std::vector<double> shardCharge_;
    double              sysComDisp_[3] = { 0.0, 0.0, 0.0 };

    // Scratch buffers reused across sample steps:
    std::vector<int>    localMolAtomHits_;
    std::vector<int>    molAtomLocalIdx_;
    std::vector<double> sendComBuf_;
    std::vector<double> sendDipBuf_;
    std::vector<double> sendChargeBuf_;
    std::vector<double> recvComStage_;

    // Checkpoint staging on main rank:
    bool                hasPendingCheckpoint_ = false;
    int64_t             ckptHasRef_           = 0;
    std::vector<double> ckptGlobalPrevWrap_;
    std::vector<double> ckptGlobalUnwrap_;
    std::vector<double> ckptGlobalInitUnwrap_;
    std::vector<double> stagedPrevWrap_;
    std::vector<double> stagedUnwrap_;
    std::vector<double> stagedInitUnwrap_;
};

} // namespace gmx

#endif // GMX_APPLIED_FORCES_ORDERN_MOLECULE_TRACKER_H
