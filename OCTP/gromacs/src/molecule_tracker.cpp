/*
 * OCTP - On-the-fly Calculation of Transport Properties
 * Order-n module for GROMACS (https://www.gromacs.org/)
 *
 * This file is distributed under the GNU Lesser General Public License,
 * version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
 * directory.
 */
/*! \internal \file
 * \brief Implements MoleculeTracker.
 *
 * \ingroup module_applied_forces
 */
#include "gmxpre.h"

#include "molecule_tracker.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <stdexcept>

#include "gromacs/domdec/domdec.h"
#include "gromacs/domdec/domdec_struct.h"
#include "gromacs/mdtypes/commrec.h"
#include "gromacs/mdtypes/mdatoms.h"
#include "gromacs/topology/topology.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/gmxmpi.h"
#include "gromacs/utility/keyvaluetree.h"
#include "gromacs/utility/keyvaluetreebuilder.h"
#include "gromacs/utility/vec.h"

namespace gmx
{

namespace
{

std::string sanitizeSpeciesName(const char* rawName, int fallbackIdx)
{
    std::string s = (rawName != nullptr && rawName[0] != '\0') ? rawName : ("species_" + std::to_string(fallbackIdx));
    for (char& c : s)
    {
        if (c == ' ' || c == '\t' || c == '\n' || c == '\r')
        {
            c = '_';
        }
    }
    return s;
}

void wrapIntoTriclinicCell(const matrix box, double r[3])
{
    for (int d = DIM - 1; d >= 0; --d)
    {
        const double diag = static_cast<double>(box[d][d]);
        if (diag <= 0.0)
        {
            continue;
        }
        const double shift = std::floor(r[d] / diag);
        if (shift != 0.0)
        {
            r[XX] -= shift * static_cast<double>(box[d][XX]);
            r[YY] -= shift * static_cast<double>(box[d][YY]);
            r[ZZ] -= shift * static_cast<double>(box[d][ZZ]);
        }
    }
}

#if GMX_MPI
void reduceScatterDouble(const double* sendBuf, double* recvBuf, const int* recvCounts, const gmx::MpiComm& comm)
{
#    if GMX_LIB_MPI
    MPI_Reduce_scatter(sendBuf, recvBuf, recvCounts, MPI_DOUBLE, MPI_SUM, comm.comm());
#    else
    int disp = 0;
    for (int p = 0; p < comm.size(); ++p)
    {
        if (recvCounts[p] > 0)
        {
            MPI_Reduce(sendBuf + disp,
                       (p == comm.rank()) ? recvBuf : nullptr,
                       recvCounts[p],
                       MPI_DOUBLE,
                       MPI_SUM,
                       p,
                       comm.comm());
        }
        disp += recvCounts[p];
    }
#    endif
}
#endif

} // namespace

void MoleculeTracker::init(const gmx_mtop_t&   mtop,
                           PbcType             pbcType,
                           const gmx::MpiComm& ppComm,
                           bool                trackDipoles)
{
    pbcType_           = pbcType;
    trackDipoles_      = trackDipoles;
    hasReferenceFrame_ = false;
    lastUpdatedStep_   = -1;

    species_.clear();
    std::map<int, int> moltypeToSpecies;

    // First pass: group molblocks by moltype so repeated blocks of the same molecule type merge cleanly.
    for (const gmx_molblock_t& mb : mtop.molblock)
    {
        if (mb.nmol <= 0)
        {
            continue;
        }
        const gmx_moltype_t& mt = mtop.moltype[mb.type];
        double               mSum = 0.0;
        double               qSum = 0.0;
        for (int a = 0; a < mt.atoms.nr; ++a)
        {
            mSum += static_cast<double>(mt.atoms.atom[a].m);
            qSum += static_cast<double>(mt.atoms.atom[a].q);
        }
        if (mSum <= 0.0)
        {
            continue;
        }

        auto it = moltypeToSpecies.find(mb.type);
        if (it == moltypeToSpecies.end())
        {
            const int sIdx = static_cast<int>(species_.size());
            moltypeToSpecies[mb.type] = sIdx;
            SpeciesInfo info;
            info.name           = sanitizeSpeciesName(mt.name ? *mt.name : nullptr, sIdx);
            info.moltypeIndex   = mb.type;
            info.numMolecules   = mb.nmol;
            info.atomsPerMol    = mt.atoms.nr;
            info.moleculeMass   = mSum;
            info.moleculeCharge = qSum;
            species_.push_back(std::move(info));
        }
        else
        {
            species_[it->second].numMolecules += mb.nmol;
        }
    }

    if (species_.empty())
    {
        GMX_THROW(gmx::InconsistentInputError("Order-n MoleculeTracker found zero massive molecules in topology."));
    }

    const int nspec = static_cast<int>(species_.size());
    speciesMolOffset_.assign(nspec + 1, 0);
    for (int s = 0; s < nspec; ++s)
    {
        speciesMolOffset_[s + 1] = speciesMolOffset_[s] + species_[s].numMolecules;
    }
    totalMolecules_ = speciesMolOffset_[nspec];

    molSpecies_.assign(totalMolecules_, 0);
    molAtomCount_.assign(totalMolecules_, 0);
    molGlobalAtomStart_.assign(totalMolecules_ + 1, 0);
    molInvMass_.assign(totalMolecules_, 0.0);
    molMass_.assign(totalMolecules_, 0.0);

    atomToMol_.assign(mtop.natoms, -1);
    atomInMol_.assign(mtop.natoms, -1);

    totalSystemMass_   = 0.0;
    totalSystemCharge_ = 0.0;

    std::vector<int> nextMolInSpecies = speciesMolOffset_;
    int              globalAtomCursor = 0;

    // Assign species-contiguous molecule IDs so species shards stay contiguous in MPI_Reduce_scatter.
    for (const gmx_molblock_t& mb : mtop.molblock)
    {
        const gmx_moltype_t& mt   = mtop.moltype[mb.type];
        const int            nAtm = mt.atoms.nr;
        auto                 it   = moltypeToSpecies.find(mb.type);
        if (it == moltypeToSpecies.end())
        {
            globalAtomCursor += mb.nmol * nAtm;
            continue;
        }
        const int    sIdx = it->second;
        const double mMol = species_[sIdx].moleculeMass;

        for (int m = 0; m < mb.nmol; ++m)
        {
            const int molId          = nextMolInSpecies[sIdx]++;
            molSpecies_[molId]       = sIdx;
            molAtomCount_[molId]     = nAtm;
            molMass_[molId]          = mMol;
            molInvMass_[molId]       = 1.0 / mMol;
            totalSystemMass_ += mMol;
            totalSystemCharge_ += species_[sIdx].moleculeCharge;

            for (int a = 0; a < nAtm; ++a)
            {
                const int gAtom   = globalAtomCursor++;
                atomToMol_[gAtom] = molId;
                atomInMol_[gAtom] = a;
            }
        }
    }

    // Build species-ordered compact slot offsets for intra-molecule atom lookup.
    molGlobalAtomStart_[0] = 0;
    for (int m = 0; m < totalMolecules_; ++m)
    {
        molGlobalAtomStart_[m + 1] = molGlobalAtomStart_[m] + molAtomCount_[m];
    }

    partitionMolecules(ppComm.rank(), ppComm.size());

    localMolAtomHits_.assign(totalMolecules_, 0);
    molAtomLocalIdx_.assign(molGlobalAtomStart_[totalMolecules_], -1);
    sendComBuf_.assign(static_cast<std::size_t>(3) * totalMolecules_, 0.0);
    if (trackDipoles_)
    {
        sendDipBuf_.assign(static_cast<std::size_t>(3) * totalMolecules_, 0.0);
        sendChargeBuf_.assign(totalMolecules_, 0.0);
    }
}

void MoleculeTracker::partitionMolecules(int rank, int numRanks)
{
    const int nspec = static_cast<int>(species_.size());
    myMolCount_.assign(nspec, 0);
    myMolStart_.assign(nspec, 0);
    mySpeciesOffset_.assign(nspec, 0);
    recvCounts3_.assign(nspec, std::vector<int>(numRanks, 0));
    recvCounts1_.assign(nspec, std::vector<int>(numRanks, 0));

    myTotalMolecules_ = 0;
    int maxSpeciesSlice = 0;
    for (int s = 0; s < nspec; ++s)
    {
        const int nm   = species_[s].numMolecules;
        const int base = nm / numRanks;
        const int rem  = nm % numRanks;
        for (int p = 0; p < numRanks; ++p)
        {
            const int cnt       = base + (p < rem ? 1 : 0);
            recvCounts3_[s][p] = 3 * cnt;
            recvCounts1_[s][p] = cnt;
        }
        myMolCount_[s]      = base + (rank < rem ? 1 : 0);
        myMolStart_[s]      = rank * base + std::min(rank, rem);
        mySpeciesOffset_[s] = myTotalMolecules_;
        myTotalMolecules_ += myMolCount_[s];
        maxSpeciesSlice = std::max(maxSpeciesSlice, myMolCount_[s]);
    }

    const std::size_t shardSize3 = static_cast<std::size_t>(3) * std::max(1, myTotalMolecules_);
    prevWrappedCom_.assign(shardSize3, 0.0);
    unwrappedCom_.assign(shardSize3, 0.0);
    initUnwrappedCom_.assign(shardSize3, 0.0);
    if (trackDipoles_)
    {
        shardIntraDipole_.assign(shardSize3, 0.0);
        shardCharge_.assign(std::max(1, myTotalMolecules_), 0.0);
    }
    recvComStage_.assign(static_cast<std::size_t>(3) * std::max(1, maxSpeciesSlice), 0.0);
    sysComDisp_[0] = sysComDisp_[1] = sysComDisp_[2] = 0.0;
}

void MoleculeTracker::updateAtStep(int64_t                        step,
                                   const matrix                   box,
                                   gmx::ArrayRef<const gmx::RVec> xLocal,
                                   const gmx::MDAtoms&            mdAtoms,
                                   const t_commrec*               cr,
                                   const gmx::MpiComm&            ppComm)
{
    if (lastUpdatedStep_ == step)
    {
        return;
    }
    lastUpdatedStep_ = step;

    t_pbc pbc;
    set_pbc(&pbc, pbcType_, box);

    std::fill(sendComBuf_.begin(), sendComBuf_.end(), 0.0);
    if (trackDipoles_)
    {
        std::fill(sendDipBuf_.begin(), sendDipBuf_.end(), 0.0);
        std::fill(sendChargeBuf_.begin(), sendChargeBuf_.end(), 0.0);
    }

    const bool       haveDD   = (cr != nullptr && haveDDAtomOrdering(*cr));
    const int        nHome    = mdAtoms.numHomeAtoms;
    std::vector<int> touchedMols;
    touchedMols.reserve(nHome);

    for (int i = 0; i < nHome; ++i)
    {
        const int gAtom = haveDD ? cr->dd->globalAtomIndices[i] : i;
        if (gAtom < 0 || gAtom >= static_cast<int>(atomToMol_.size()))
        {
            continue;
        }
        const int molId = atomToMol_[gAtom];
        if (molId < 0)
        {
            continue;
        }
        const int kAtom = atomInMol_[gAtom];
        molAtomLocalIdx_[molGlobalAtomStart_[molId] + kAtom] = i;
        if (localMolAtomHits_[molId]++ == 0)
        {
            touchedMols.push_back(molId);
        }
    }

    int localSplitCount = 0;
    for (int molId : touchedMols)
    {
        const int nAtm = molAtomCount_[molId];
        if (localMolAtomHits_[molId] < nAtm)
        {
            ++localSplitCount;
            continue;
        }

        const int slotBase = molGlobalAtomStart_[molId];
        if (nAtm == 1)
        {
            const int    i0  = molAtomLocalIdx_[slotBase];
            double*      com = sendComBuf_.data() + static_cast<std::size_t>(3) * molId;
            com[XX]          = static_cast<double>(xLocal[i0][XX]);
            com[YY]          = static_cast<double>(xLocal[i0][YY]);
            com[ZZ]          = static_cast<double>(xLocal[i0][ZZ]);
            wrapIntoTriclinicCell(box, com);
            if (trackDipoles_)
            {
                sendChargeBuf_[molId] = static_cast<double>(mdAtoms.chargeA[i0]);
            }
        }
        else
        {
            const int i0 = molAtomLocalIdx_[slotBase];
            rvec      prevX;
            copy_rvec(xLocal[i0], prevX);

            double curWhole[3] = { static_cast<double>(prevX[XX]),
                                   static_cast<double>(prevX[YY]),
                                   static_cast<double>(prevX[ZZ]) };
            const double m0 = static_cast<double>(mdAtoms.massT[i0]);
            double       wx = m0 * curWhole[XX];
            double       wy = m0 * curWhole[YY];
            double       wz = m0 * curWhole[ZZ];
            double       qx = 0.0, qy = 0.0, qz = 0.0, qTot = 0.0;
            if (trackDipoles_)
            {
                const double q0 = static_cast<double>(mdAtoms.chargeA[i0]);
                qx              = q0 * curWhole[XX];
                qy              = q0 * curWhole[YY];
                qz              = q0 * curWhole[ZZ];
                qTot            = q0;
            }

            for (int k = 1; k < nAtm; ++k)
            {
                const int ik = molAtomLocalIdx_[slotBase + k];
                rvec      dx;
                pbc_dx(&pbc, xLocal[ik], prevX, dx);
                curWhole[XX] += static_cast<double>(dx[XX]);
                curWhole[YY] += static_cast<double>(dx[YY]);
                curWhole[ZZ] += static_cast<double>(dx[ZZ]);
                copy_rvec(xLocal[ik], prevX);

                const double mk = static_cast<double>(mdAtoms.massT[ik]);
                wx += mk * curWhole[XX];
                wy += mk * curWhole[YY];
                wz += mk * curWhole[ZZ];

                if (trackDipoles_)
                {
                    const double qk = static_cast<double>(mdAtoms.chargeA[ik]);
                    qx += qk * curWhole[XX];
                    qy += qk * curWhole[YY];
                    qz += qk * curWhole[ZZ];
                    qTot += qk;
                }
            }

            const double invM       = molInvMass_[molId];
            double       comWhole[3] = { wx * invM, wy * invM, wz * invM };
            if (trackDipoles_)
            {
                double* dip = sendDipBuf_.data() + static_cast<std::size_t>(3) * molId;
                dip[XX]     = qx - qTot * comWhole[XX];
                dip[YY]     = qy - qTot * comWhole[YY];
                dip[ZZ]     = qz - qTot * comWhole[ZZ];
                sendChargeBuf_[molId] = qTot;
            }
            wrapIntoTriclinicCell(box, comWhole);
            double* com = sendComBuf_.data() + static_cast<std::size_t>(3) * molId;
            com[XX]     = comWhole[XX];
            com[YY]     = comWhole[YY];
            com[ZZ]     = comWhole[ZZ];
        }
    }

#if GMX_MPI
    // Fallback for macromolecules spanning multiple DD domains.
    if (ppComm.size() > 1)
    {
        int globalSplit = 0;
        MPI_Allreduce(&localSplitCount, &globalSplit, 1, MPI_INT, MPI_MAX, ppComm.comm());
        if (globalSplit > 0)
        {
            std::vector<int> splitMask(totalMolecules_, 0);
            for (int molId : touchedMols)
            {
                if (localMolAtomHits_[molId] < molAtomCount_[molId])
                {
                    splitMask[molId] = 1;
                }
            }
            MPI_Allreduce(MPI_IN_PLACE, splitMask.data(), totalMolecules_, MPI_INT, MPI_MAX, ppComm.comm());

            std::vector<int> splitMols;
            int              totalSplitAtoms = 0;
            for (int m = 0; m < totalMolecules_; ++m)
            {
                if (splitMask[m])
                {
                    splitMols.push_back(m);
                    totalSplitAtoms += molAtomCount_[m];
                }
            }

            // Pack coordinates, masses, and charges (5 doubles/atom) for split molecules only.
            std::vector<double> splitBuf(static_cast<std::size_t>(5) * totalSplitAtoms, 0.0);
            int                 cursor = 0;
            for (int molId : splitMols)
            {
                const int slotBase = molGlobalAtomStart_[molId];
                const int nAtm     = molAtomCount_[molId];
                for (int k = 0; k < nAtm; ++k, ++cursor)
                {
                    const int iloc = molAtomLocalIdx_[slotBase + k];
                    if (iloc >= 0)
                    {
                        splitBuf[5 * cursor + 0] = static_cast<double>(xLocal[iloc][XX]);
                        splitBuf[5 * cursor + 1] = static_cast<double>(xLocal[iloc][YY]);
                        splitBuf[5 * cursor + 2] = static_cast<double>(xLocal[iloc][ZZ]);
                        splitBuf[5 * cursor + 3] = static_cast<double>(mdAtoms.massT[iloc]);
                        splitBuf[5 * cursor + 4] = static_cast<double>(mdAtoms.chargeA[iloc]);
                    }
                }
            }
            MPI_Reduce(ppComm.isMainRank() ? MPI_IN_PLACE : splitBuf.data(),
                       ppComm.isMainRank() ? splitBuf.data() : nullptr,
                       5 * totalSplitAtoms,
                       MPI_DOUBLE,
                       MPI_SUM,
                       0,
                       ppComm.comm());

            if (ppComm.isMainRank())
            {
                cursor = 0;
                for (int molId : splitMols)
                {
                    const int nAtm = molAtomCount_[molId];
                    rvec      prevX = { static_cast<real>(splitBuf[5 * cursor + 0]),
                                        static_cast<real>(splitBuf[5 * cursor + 1]),
                                        static_cast<real>(splitBuf[5 * cursor + 2]) };
                    double    curWhole[3] = { splitBuf[5 * cursor + 0],
                                              splitBuf[5 * cursor + 1],
                                              splitBuf[5 * cursor + 2] };
                    double    wx          = splitBuf[5 * cursor + 3] * curWhole[XX];
                    double    wy          = splitBuf[5 * cursor + 3] * curWhole[YY];
                    double    wz          = splitBuf[5 * cursor + 3] * curWhole[ZZ];
                    double    qx          = splitBuf[5 * cursor + 4] * curWhole[XX];
                    double    qy          = splitBuf[5 * cursor + 4] * curWhole[YY];
                    double    qz          = splitBuf[5 * cursor + 4] * curWhole[ZZ];
                    double    qTot        = splitBuf[5 * cursor + 4];
                    ++cursor;

                    for (int k = 1; k < nAtm; ++k, ++cursor)
                    {
                        rvec curRaw = { static_cast<real>(splitBuf[5 * cursor + 0]),
                                        static_cast<real>(splitBuf[5 * cursor + 1]),
                                        static_cast<real>(splitBuf[5 * cursor + 2]) };
                        rvec dx;
                        pbc_dx(&pbc, curRaw, prevX, dx);
                        curWhole[XX] += static_cast<double>(dx[XX]);
                        curWhole[YY] += static_cast<double>(dx[YY]);
                        curWhole[ZZ] += static_cast<double>(dx[ZZ]);
                        copy_rvec(curRaw, prevX);

                        const double mk = splitBuf[5 * cursor + 3];
                        const double qk = splitBuf[5 * cursor + 4];
                        wx += mk * curWhole[XX];
                        wy += mk * curWhole[YY];
                        wz += mk * curWhole[ZZ];
                        qx += qk * curWhole[XX];
                        qy += qk * curWhole[YY];
                        qz += qk * curWhole[ZZ];
                        qTot += qk;
                    }

                    const double invM        = molInvMass_[molId];
                    double       comWhole[3] = { wx * invM, wy * invM, wz * invM };
                    if (trackDipoles_)
                    {
                        double* dip = sendDipBuf_.data() + static_cast<std::size_t>(3) * molId;
                        dip[XX]     = qx - qTot * comWhole[XX];
                        dip[YY]     = qy - qTot * comWhole[YY];
                        dip[ZZ]     = qz - qTot * comWhole[ZZ];
                        sendChargeBuf_[molId] = qTot;
                    }
                    wrapIntoTriclinicCell(box, comWhole);
                    double* com = sendComBuf_.data() + static_cast<std::size_t>(3) * molId;
                    com[XX]     = comWhole[XX];
                    com[YY]     = comWhole[YY];
                    com[ZZ]     = comWhole[ZZ];
                }
            }
        }
    }
#endif

    // Clear touched per-molecule hit counts in O(numHomeAtoms).
    for (int molId : touchedMols)
    {
        const int slotBase = molGlobalAtomStart_[molId];
        const int nAtm     = molAtomCount_[molId];
        std::fill_n(molAtomLocalIdx_.begin() + slotBase, nAtm, -1);
        localMolAtomHits_[molId] = 0;
    }

    // Shard wrapped COMs (and intramolecular dipoles) across PP ranks.
    const int nspec = static_cast<int>(species_.size());
    for (int s = 0; s < nspec; ++s)
    {
        const double* srcCom  = sendComBuf_.data() + static_cast<std::size_t>(3) * speciesMolOffset_[s];
        const int     myCnt3  = 3 * myMolCount_[s];
        const int     myOff3  = 3 * mySpeciesOffset_[s];
        double*       dstWrap = recvComStage_.data();

#if GMX_MPI
        if (ppComm.size() > 1)
        {
            reduceScatterDouble(srcCom, dstWrap, recvCounts3_[s].data(), ppComm);
            if (trackDipoles_)
            {
                const double* srcDip = sendDipBuf_.data() + static_cast<std::size_t>(3) * speciesMolOffset_[s];
                reduceScatterDouble(srcDip, shardIntraDipole_.data() + myOff3, recvCounts3_[s].data(), ppComm);
                reduceScatterDouble(sendChargeBuf_.data() + speciesMolOffset_[s],
                                    shardCharge_.data() + mySpeciesOffset_[s],
                                    recvCounts1_[s].data(),
                                    ppComm);
            }
        }
        else
#endif
        {
            std::copy_n(srcCom, myCnt3, dstWrap);
            if (trackDipoles_)
            {
                const double* srcDip = sendDipBuf_.data() + static_cast<std::size_t>(3) * speciesMolOffset_[s];
                std::copy_n(srcDip, myCnt3, shardIntraDipole_.data() + myOff3);
                std::copy_n(sendChargeBuf_.data() + speciesMolOffset_[s],
                            myMolCount_[s],
                            shardCharge_.data() + mySpeciesOffset_[s]);
            }
        }

        // Incremental live-box PBC unwrapping on this rank's owned shard.
        for (int m = 0; m < myMolCount_[s]; ++m)
        {
            const int idx3 = myOff3 + 3 * m;
            const double* wNow = dstWrap + 3 * m;
            if (!hasReferenceFrame_)
            {
                prevWrappedCom_[idx3 + XX]   = wNow[XX];
                prevWrappedCom_[idx3 + YY]   = wNow[YY];
                prevWrappedCom_[idx3 + ZZ]   = wNow[ZZ];
                unwrappedCom_[idx3 + XX]     = wNow[XX];
                unwrappedCom_[idx3 + YY]     = wNow[YY];
                unwrappedCom_[idx3 + ZZ]     = wNow[ZZ];
                initUnwrappedCom_[idx3 + XX] = wNow[XX];
                initUnwrappedCom_[idx3 + YY] = wNow[YY];
                initUnwrappedCom_[idx3 + ZZ] = wNow[ZZ];
            }
            else
            {
                const rvec rNow  = { static_cast<real>(wNow[XX]),
                                     static_cast<real>(wNow[YY]),
                                     static_cast<real>(wNow[ZZ]) };
                const rvec rPrev = { static_cast<real>(prevWrappedCom_[idx3 + XX]),
                                     static_cast<real>(prevWrappedCom_[idx3 + YY]),
                                     static_cast<real>(prevWrappedCom_[idx3 + ZZ]) };
                rvec       dR;
                pbc_dx(&pbc, rNow, rPrev, dR);
                unwrappedCom_[idx3 + XX] += static_cast<double>(dR[XX]);
                unwrappedCom_[idx3 + YY] += static_cast<double>(dR[YY]);
                unwrappedCom_[idx3 + ZZ] += static_cast<double>(dR[ZZ]);
                prevWrappedCom_[idx3 + XX] = wNow[XX];
                prevWrappedCom_[idx3 + YY] = wNow[YY];
                prevWrappedCom_[idx3 + ZZ] = wNow[ZZ];
            }
        }
    }

    hasReferenceFrame_ = true;

    // Compute exact barycentric system COM displacement since initial sample.
    double localMassDisp[3] = { 0.0, 0.0, 0.0 };
    for (int s = 0; s < nspec; ++s)
    {
        const double mMol   = species_[s].moleculeMass;
        const int    myOff3 = 3 * mySpeciesOffset_[s];
        for (int m = 0; m < myMolCount_[s]; ++m)
        {
            const int idx3 = myOff3 + 3 * m;
            localMassDisp[XX] += mMol * (unwrappedCom_[idx3 + XX] - initUnwrappedCom_[idx3 + XX]);
            localMassDisp[YY] += mMol * (unwrappedCom_[idx3 + YY] - initUnwrappedCom_[idx3 + YY]);
            localMassDisp[ZZ] += mMol * (unwrappedCom_[idx3 + ZZ] - initUnwrappedCom_[idx3 + ZZ]);
        }
    }
#if GMX_MPI
    if (ppComm.size() > 1)
    {
        MPI_Allreduce(MPI_IN_PLACE, localMassDisp, 3, MPI_DOUBLE, MPI_SUM, ppComm.comm());
    }
#endif
    sysComDisp_[XX] = localMassDisp[XX] / totalSystemMass_;
    sysComDisp_[YY] = localMassDisp[YY] / totalSystemMass_;
    sysComDisp_[ZZ] = localMassDisp[ZZ] / totalSystemMass_;
}

void MoleculeTracker::prepareCheckpoint(const gmx::MpiComm& ppComm)
{
    const int nspec = static_cast<int>(species_.size());
    if (ppComm.isMainRank())
    {
        stagedPrevWrap_.assign(static_cast<std::size_t>(3) * totalMolecules_, 0.0);
        stagedUnwrap_.assign(static_cast<std::size_t>(3) * totalMolecules_, 0.0);
        stagedInitUnwrap_.assign(static_cast<std::size_t>(3) * totalMolecules_, 0.0);
    }

    for (int s = 0; s < nspec; ++s)
    {
        const int myCnt3 = 3 * myMolCount_[s];
        const int myOff3 = 3 * mySpeciesOffset_[s];
        const int gOff3  = 3 * speciesMolOffset_[s];
#if GMX_MPI
        if (ppComm.size() > 1)
        {
            std::vector<int> displs(ppComm.size(), 0);
            for (int p = 1; p < ppComm.size(); ++p)
            {
                displs[p] = displs[p - 1] + recvCounts3_[s][p - 1];
            }
            MPI_Gatherv(prevWrappedCom_.data() + myOff3,
                        myCnt3,
                        MPI_DOUBLE,
                        ppComm.isMainRank() ? stagedPrevWrap_.data() + gOff3 : nullptr,
                        recvCounts3_[s].data(),
                        displs.data(),
                        MPI_DOUBLE,
                        0,
                        ppComm.comm());
            MPI_Gatherv(unwrappedCom_.data() + myOff3,
                        myCnt3,
                        MPI_DOUBLE,
                        ppComm.isMainRank() ? stagedUnwrap_.data() + gOff3 : nullptr,
                        recvCounts3_[s].data(),
                        displs.data(),
                        MPI_DOUBLE,
                        0,
                        ppComm.comm());
            MPI_Gatherv(initUnwrappedCom_.data() + myOff3,
                        myCnt3,
                        MPI_DOUBLE,
                        ppComm.isMainRank() ? stagedInitUnwrap_.data() + gOff3 : nullptr,
                        recvCounts3_[s].data(),
                        displs.data(),
                        MPI_DOUBLE,
                        0,
                        ppComm.comm());
        }
        else
#endif
        {
            std::copy_n(prevWrappedCom_.data() + myOff3, myCnt3, stagedPrevWrap_.data() + gOff3);
            std::copy_n(unwrappedCom_.data() + myOff3, myCnt3, stagedUnwrap_.data() + gOff3);
            std::copy_n(initUnwrappedCom_.data() + myOff3, myCnt3, stagedInitUnwrap_.data() + gOff3);
        }
    }
}

void MoleculeTracker::writeCheckpoint(gmx::KeyValueTreeObjectBuilder builder) const
{
    auto writeArr = [&builder](const char* key, const std::vector<double>& vals)
    {
        auto arr = builder.addUniformArray<double>(key);
        for (double v : vals)
        {
            arr.addValue(v);
        }
    };
    builder.addValue<int64_t>("hasRef", hasReferenceFrame_ ? 1 : 0);
    writeArr("prevWrap", stagedPrevWrap_);
    writeArr("unwrap", stagedUnwrap_);
    writeArr("initUnwrap", stagedInitUnwrap_);
}

void MoleculeTracker::readCheckpointOnMain(const gmx::KeyValueTreeObject& tree)
{
    if (!tree.keyExists("hasRef"))
    {
        return;
    }
    hasPendingCheckpoint_ = true;
    ckptHasRef_           = tree["hasRef"].cast<int64_t>();

    auto readArr = [&tree](const char* key, std::vector<double>& out)
    {
        const auto& arr = tree[key].asArray().values();
        out.resize(arr.size());
        for (std::size_t i = 0; i < arr.size(); ++i)
        {
            out[i] = arr[i].cast<double>();
        }
    };
    readArr("prevWrap", ckptGlobalPrevWrap_);
    readArr("unwrap", ckptGlobalUnwrap_);
    readArr("initUnwrap", ckptGlobalInitUnwrap_);
}

void MoleculeTracker::broadcastCheckpoint(const gmx::MpiComm& ppComm)
{
    int hasCkpt = hasPendingCheckpoint_ ? 1 : 0;
#if GMX_MPI
    if (ppComm.size() > 1)
    {
        MPI_Bcast(&hasCkpt, 1, MPI_INT, 0, ppComm.comm());
    }
#endif
    if (!hasCkpt)
    {
        return;
    }

#if GMX_MPI
    if (ppComm.size() > 1)
    {
        MPI_Bcast(&ckptHasRef_, 1, MPI_INT64_T, 0, ppComm.comm());
    }
#endif
    hasReferenceFrame_ = (ckptHasRef_ != 0);

    const std::size_t expectedSize = static_cast<std::size_t>(3) * totalMolecules_;
    if (ppComm.isMainRank() && ckptGlobalUnwrap_.size() != expectedSize)
    {
        GMX_THROW(gmx::InconsistentInputError("Order-n MoleculeTracker checkpoint molecule count mismatch."));
    }

    const int nspec = static_cast<int>(species_.size());
    for (int s = 0; s < nspec; ++s)
    {
        const int myCnt3 = 3 * myMolCount_[s];
        const int myOff3 = 3 * mySpeciesOffset_[s];
        const int gOff3  = 3 * speciesMolOffset_[s];
#if GMX_MPI
        if (ppComm.size() > 1)
        {
            std::vector<int> displs(ppComm.size(), 0);
            for (int p = 1; p < ppComm.size(); ++p)
            {
                displs[p] = displs[p - 1] + recvCounts3_[s][p - 1];
            }
            MPI_Scatterv(ppComm.isMainRank() ? ckptGlobalPrevWrap_.data() + gOff3 : nullptr,
                         recvCounts3_[s].data(),
                         displs.data(),
                         MPI_DOUBLE,
                         prevWrappedCom_.data() + myOff3,
                         myCnt3,
                         MPI_DOUBLE,
                         0,
                         ppComm.comm());
            MPI_Scatterv(ppComm.isMainRank() ? ckptGlobalUnwrap_.data() + gOff3 : nullptr,
                         recvCounts3_[s].data(),
                         displs.data(),
                         MPI_DOUBLE,
                         unwrappedCom_.data() + myOff3,
                         myCnt3,
                         MPI_DOUBLE,
                         0,
                         ppComm.comm());
            MPI_Scatterv(ppComm.isMainRank() ? ckptGlobalInitUnwrap_.data() + gOff3 : nullptr,
                         recvCounts3_[s].data(),
                         displs.data(),
                         MPI_DOUBLE,
                         initUnwrappedCom_.data() + myOff3,
                         myCnt3,
                         MPI_DOUBLE,
                         0,
                         ppComm.comm());
        }
        else
#endif
        {
            std::copy_n(ckptGlobalPrevWrap_.data() + gOff3, myCnt3, prevWrappedCom_.data() + myOff3);
            std::copy_n(ckptGlobalUnwrap_.data() + gOff3, myCnt3, unwrappedCom_.data() + myOff3);
            std::copy_n(ckptGlobalInitUnwrap_.data() + gOff3, myCnt3, initUnwrappedCom_.data() + myOff3);
        }
    }

    ckptGlobalPrevWrap_.clear();
    ckptGlobalUnwrap_.clear();
    ckptGlobalInitUnwrap_.clear();
    hasPendingCheckpoint_ = false;
}

} // namespace gmx
