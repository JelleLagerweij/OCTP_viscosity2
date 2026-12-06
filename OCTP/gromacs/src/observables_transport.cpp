/*
 * OCTP - On-the-fly Calculation of Transport Properties
 * Order-n module for GROMACS (https://www.gromacs.org/)
 *
 * This file is distributed under the GNU Lesser General Public License,
 * version 2.1 (LGPL-2.1). See the LICENSE file in the top-level OCTP
 * directory.
 */
#include "observables_transport.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>

#include "gromacs/math/boxmatrix.h"
#include "gromacs/math/units.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/gmxmpi.h"
#include "gromacs/utility/keyvaluetree.h"
#include "gromacs/utility/keyvaluetreebuilder.h"

#include "molecule_tracker.h"

namespace gmx
{

namespace
{

void writeInt64Vec(gmx::KeyValueTreeObjectBuilder& builder, const char* key, const std::vector<int64_t>& vals)
{
    auto arr = builder.addUniformArray<int64_t>(key);
    for (int64_t v : vals)
    {
        arr.addValue(v);
    }
}

void writeDoubleVec(gmx::KeyValueTreeObjectBuilder& builder, const char* key, const std::vector<double>& vals)
{
    auto arr = builder.addUniformArray<double>(key);
    for (double v : vals)
    {
        arr.addValue(v);
    }
}

std::vector<int64_t> readInt64Vec(const gmx::KeyValueTreeObject& tree, const char* key)
{
    const auto&          arr = tree[key].asArray().values();
    std::vector<int64_t> out(arr.size());
    for (std::size_t i = 0; i < arr.size(); ++i)
    {
        out[i] = arr[i].cast<int64_t>();
    }
    return out;
}

std::vector<double> readDoubleVec(const gmx::KeyValueTreeObject& tree, const char* key)
{
    const auto&         arr = tree[key].asArray().values();
    std::vector<double> out(arr.size());
    for (std::size_t i = 0; i < arr.size(); ++i)
    {
        out[i] = arr[i].cast<double>();
    }
    return out;
}

FILE* openAtomicTempFile(const std::string& targetPath, std::string* tmpPathOut)
{
    *tmpPathOut = targetPath + ".tmp";
    FILE* fp    = std::fopen(tmpPathOut->c_str(), "w");
    if (fp == nullptr)
    {
        GMX_THROW(gmx::FileIOError("Order-n failed to open output file: " + *tmpPathOut));
    }
    return fp;
}

void commitAtomicTempFile(FILE* fp, const std::string& tmpPath, const std::string& targetPath)
{
    if (std::fflush(fp) != 0 || std::ferror(fp))
    {
        std::fclose(fp);
        GMX_THROW(gmx::FileIOError("Order-n failed while flushing output file: " + tmpPath));
    }
    std::fclose(fp);
    std::filesystem::rename(tmpPath, targetPath);
}

double boxVolumeNm3(const matrix box)
{
    return static_cast<double>(det(box));
}

} // namespace

// ============================================================================
// DiffusivityObservable
// ============================================================================

DiffusivityObservable::DiffusivityObservable(int64_t     sampleEvery,
                                             int64_t     outputEvery,
                                             std::string filename,
                                             bool        writeXyz) :
    sampleEvery_(sampleEvery),
    outputEvery_(outputEvery),
    filename_(std::move(filename)),
    writeXyz_(writeXyz)
{
}

void DiffusivityObservable::setup(const OrderNSetupContext& ctx)
{
    tracker_   = ctx.moleculeTracker;
    numFormat_ = " " + ctx.numberFormat;
    sampler_   = std::make_unique<OrderNSampler>(ctx.numBlocks,
                                               ctx.blockElements,
                                               static_cast<double>(sampleEvery_) * ctx.dt,
                                               OrderNCorrelationMode::AutoMSD,
                                               tracker_->totalShardMolecules(),
                                               3);
}

void DiffusivityObservable::sample(const OrderNStepContext& ctx)
{
    const auto& unwrapped = ctx.moleculeTracker->shardUnwrappedCom();
    sampler_->push(unwrapped.data(), static_cast<std::size_t>(3) * ctx.moleculeTracker->totalShardMolecules());
}

void DiffusivityObservable::writeOutput(const OrderNStepContext* ctx)
{
    if (sampler_ == nullptr || tracker_ == nullptr || ctx == nullptr)
    {
        return;
    }

    const int         tnb    = sampler_->numBlocks();
    const int         tnbe   = sampler_->blockElements();
    const int         nspec  = tracker_->numSpecies();
    const std::size_t nSlots = static_cast<std::size_t>(tnb) * tnbe;
    const int         nCh    = std::max(1, sampler_->numChannels());

    // Sum per-molecule MSDs within each species on this PP rank, then reduce O(tnb * tnbe * nspec) scalars.
    std::vector<double> localXyz(nSlots * nspec, 0.0);
    std::vector<double> localX, localY, localZ;
    if (writeXyz_)
    {
        localX.assign(nSlots * nspec, 0.0);
        localY.assign(nSlots * nspec, 0.0);
        localZ.assign(nSlots * nspec, 0.0);
    }

    const auto& rawSums = sampler_->rawCorrelationSums();
    for (std::size_t slot = 0; slot < nSlots; ++slot)
    {
        const double* slotSums = rawSums.data() + slot * nCh;
        for (int s = 0; s < nspec; ++s)
        {
            const int mOff  = tracker_->shardSpeciesOffset(s);
            const int mCnt  = tracker_->shardMoleculeCount(s);
            double    sx = 0.0, sy = 0.0, sz = 0.0;
            for (int m = 0; m < mCnt; ++m)
            {
                const int base = 3 * (mOff + m);
                sx += slotSums[base + 0];
                sy += slotSums[base + 1];
                sz += slotSums[base + 2];
            }
            localXyz[slot * nspec + s] = sx + sy + sz;
            if (writeXyz_)
            {
                localX[slot * nspec + s] = sx;
                localY[slot * nspec + s] = sy;
                localZ[slot * nspec + s] = sz;
            }
        }
    }

    const gmx::MpiComm& ppComm = ctx->ppComm;
    std::vector<double> globalXyz, globalX, globalY, globalZ;
    if (ppComm.isMainRank())
    {
        globalXyz.assign(nSlots * nspec, 0.0);
        if (writeXyz_)
        {
            globalX.assign(nSlots * nspec, 0.0);
            globalY.assign(nSlots * nspec, 0.0);
            globalZ.assign(nSlots * nspec, 0.0);
        }
    }

#if GMX_MPI
    if (ppComm.size() > 1)
    {
        const int count = static_cast<int>(nSlots * nspec);
        MPI_Reduce(localXyz.data(),
                   ppComm.isMainRank() ? globalXyz.data() : nullptr,
                   count,
                   MPI_DOUBLE,
                   MPI_SUM,
                   0,
                   ppComm.comm());
        if (writeXyz_)
        {
            MPI_Reduce(localX.data(),
                       ppComm.isMainRank() ? globalX.data() : nullptr,
                       count,
                       MPI_DOUBLE,
                       MPI_SUM,
                       0,
                       ppComm.comm());
            MPI_Reduce(localY.data(),
                       ppComm.isMainRank() ? globalY.data() : nullptr,
                       count,
                       MPI_DOUBLE,
                       MPI_SUM,
                       0,
                       ppComm.comm());
            MPI_Reduce(localZ.data(),
                       ppComm.isMainRank() ? globalZ.data() : nullptr,
                       count,
                       MPI_DOUBLE,
                       MPI_SUM,
                       0,
                       ppComm.comm());
        }
    }
    else
#endif
    {
        globalXyz = std::move(localXyz);
        if (writeXyz_)
        {
            globalX = std::move(localX);
            globalY = std::move(localY);
            globalZ = std::move(localZ);
        }
    }

    if (!ppComm.isMainRank())
    {
        return;
    }

    std::string tmpPath;
    FILE*       fp = openAtomicTempFile(filename_, &tmpPath);

    std::fprintf(fp, "#OCTP_VERSION: %s\n", c_octpVersion);
    std::fprintf(fp, "#NOTE: Time is in ps and MSDs are in nm^2 (1 nm^2/ps = 1e-6 m^2/s).\n");
    std::fprintf(fp,
                 "#NOTE: MSDs are per molecule: divided by N_i (molecules of species i, see "
                 "#SPECIES_MOLECULES) and by 6 (all) or 2 (x, y, z); the slope d(MSD)/dt is the "
                 "self-diffusivity D_i.\n");
    std::fprintf(fp, "#SPECIES_MOLECULES:");
    for (const auto& sp : tracker_->species())
    {
        std::fprintf(fp, " %s=%d", sp.name.c_str(), sp.numMolecules);
    }
    std::fprintf(fp, "\n#MSD_DIVIDED_BY: N_i\n#Time\t");
    for (const auto& sp : tracker_->species())
    {
        if (writeXyz_)
        {
            std::fprintf(fp, "MSD__%s_x\tMSD__%s_y\tMSD__%s_z\t", sp.name.c_str(), sp.name.c_str(), sp.name.c_str());
        }
        std::fprintf(fp, "MSD__%s\t", sp.name.c_str());
    }
    std::fprintf(fp, "\n");

    const int    maxBlock = sampler_->activeBlockLimit();
    const double baseDt   = sampler_->baseLagDt();
    for (int i = 0; i < maxBlock; ++i)
    {
        const int cnbe   = sampler_->activeElementsInBlock(i);
        const int jStart = (i == 0) ? 1 : 2;
        for (int j = jStart; j <= cnbe; ++j)
        {
            const int    slotIdx = tnbe - j;
            const double w       = sampler_->sampleWeight(i, slotIdx);
            if (w <= 0.0)
            {
                continue;
            }
            const double      tLag = static_cast<double>(j) * baseDt * static_cast<double>(sampler_->blockStride(i));
            const std::size_t flat = static_cast<std::size_t>(i) * tnbe + slotIdx;
            std::fprintf(fp, numFormat_.c_str(), tLag);
            for (int s = 0; s < nspec; ++s)
            {
                // per-molecule MSD: divide by the number of molecules N_i of species s
                const double norm =
                        w * static_cast<double>(std::max(tracker_->species()[s].numMolecules, 1));
                if (writeXyz_)
                {
                    std::fprintf(fp, numFormat_.c_str(), globalX[flat * nspec + s] / norm / 2.0);
                    std::fprintf(fp, numFormat_.c_str(), globalY[flat * nspec + s] / norm / 2.0);
                    std::fprintf(fp, numFormat_.c_str(), globalZ[flat * nspec + s] / norm / 2.0);
                }
                std::fprintf(fp, numFormat_.c_str(), globalXyz[flat * nspec + s] / norm / 6.0);
            }
            std::fprintf(fp, "\n");
        }
    }

    commitAtomicTempFile(fp, tmpPath, filename_);
}

void DiffusivityObservable::prepareCheckpoint(const gmx::MpiComm& ppComm)
{
    // Gather per-molecule sampler arrays onto Rank 0 in global molecule order
    // so restarts remain valid even if the MPI PP rank count changes.
    const OrderNSamplerState localState = sampler_->packState();
    const int                tnb        = sampler_->numBlocks();
    const int                tnbe       = sampler_->blockElements();
    const std::size_t        nSlots     = static_cast<std::size_t>(tnb) * tnbe;
    const int                nspec      = tracker_->numSpecies();
    const int                totMol     = tracker_->totalMolecules();
    const int                myMol      = tracker_->totalShardMolecules();
    const int                myCh       = std::max(1, 3 * myMol);

    std::size_t pos = 2;
    stagedNsamp_.assign(localState.reals.begin() + pos, localState.reals.begin() + pos + nSlots);
    pos += nSlots;
    const double* localOldint = localState.reals.data() + pos;
    pos += nSlots * myCh;
    const double* localRint = localState.reals.data() + pos;
    pos += myCh;
    const double* localSamp = localState.reals.data() + pos;
    pos += nSlots * myCh;
    const double* localZeroSum = localState.reals.data() + pos;

    const int perMolStride = static_cast<int>(nSlots * 3);
    if (ppComm.isMainRank())
    {
        stagedInts_          = localState.ints;
        stagedGlobalOldint_.assign(static_cast<std::size_t>(totMol) * perMolStride, 0.0);
        stagedGlobalSamp_.assign(static_cast<std::size_t>(totMol) * perMolStride, 0.0);
        stagedGlobalRint_.assign(static_cast<std::size_t>(totMol) * 3, 0.0);
        stagedGlobalZeroSum_.assign(static_cast<std::size_t>(totMol) * 3, 0.0);
    }

    int globalMolOffset = 0;
    for (int s = 0; s < nspec; ++s)
    {
        const int           sMol  = tracker_->species()[s].numMolecules;
        const int           myCnt = tracker_->shardMoleculeCount(s);
        const int           myOff = tracker_->shardSpeciesOffset(s);
        std::vector<double> sendOld(static_cast<std::size_t>(std::max(1, myCnt)) * perMolStride, 0.0);
        std::vector<double> sendSmp(static_cast<std::size_t>(std::max(1, myCnt)) * perMolStride, 0.0);
        std::vector<double> sendR(static_cast<std::size_t>(std::max(1, myCnt)) * 3, 0.0);
        std::vector<double> sendZ(static_cast<std::size_t>(std::max(1, myCnt)) * 3, 0.0);

        for (int m = 0; m < myCnt; ++m)
        {
            const int chBase = 3 * (myOff + m);
            for (int d = 0; d < 3; ++d)
            {
                sendR[3 * m + d] = localRint[chBase + d];
                sendZ[3 * m + d] = localZeroSum[chBase + d];
            }
            for (std::size_t sl = 0; sl < nSlots; ++sl)
            {
                for (int d = 0; d < 3; ++d)
                {
                    sendOld[(static_cast<std::size_t>(m) * nSlots + sl) * 3 + d] =
                            localOldint[sl * myCh + chBase + d];
                    sendSmp[(static_cast<std::size_t>(m) * nSlots + sl) * 3 + d] =
                            localSamp[sl * myCh + chBase + d];
                }
            }
        }

#if GMX_MPI
        if (ppComm.size() > 1)
        {
            const int        nRanks = ppComm.size();
            const int        base   = sMol / nRanks;
            const int        rem    = sMol % nRanks;
            std::vector<int> countsBig(nRanks, 0), displsBig(nRanks, 0);
            std::vector<int> counts3(nRanks, 0), displs3(nRanks, 0);
            for (int p = 0; p < nRanks; ++p)
            {
                const int c  = base + (p < rem ? 1 : 0);
                countsBig[p] = c * perMolStride;
                counts3[p]   = c * 3;
                if (p > 0)
                {
                    displsBig[p] = displsBig[p - 1] + countsBig[p - 1];
                    displs3[p]   = displs3[p - 1] + counts3[p - 1];
                }
            }
            MPI_Gatherv(sendOld.data(),
                        myCnt * perMolStride,
                        MPI_DOUBLE,
                        ppComm.isMainRank() ? stagedGlobalOldint_.data() + static_cast<std::size_t>(globalMolOffset) * perMolStride
                                            : nullptr,
                        countsBig.data(),
                        displsBig.data(),
                        MPI_DOUBLE,
                        0,
                        ppComm.comm());
            MPI_Gatherv(sendSmp.data(),
                        myCnt * perMolStride,
                        MPI_DOUBLE,
                        ppComm.isMainRank() ? stagedGlobalSamp_.data() + static_cast<std::size_t>(globalMolOffset) * perMolStride
                                            : nullptr,
                        countsBig.data(),
                        displsBig.data(),
                        MPI_DOUBLE,
                        0,
                        ppComm.comm());
            MPI_Gatherv(sendR.data(),
                        myCnt * 3,
                        MPI_DOUBLE,
                        ppComm.isMainRank() ? stagedGlobalRint_.data() + static_cast<std::size_t>(globalMolOffset) * 3
                                            : nullptr,
                        counts3.data(),
                        displs3.data(),
                        MPI_DOUBLE,
                        0,
                        ppComm.comm());
            MPI_Gatherv(sendZ.data(),
                        myCnt * 3,
                        MPI_DOUBLE,
                        ppComm.isMainRank() ? stagedGlobalZeroSum_.data() + static_cast<std::size_t>(globalMolOffset) * 3
                                            : nullptr,
                        counts3.data(),
                        displs3.data(),
                        MPI_DOUBLE,
                        0,
                        ppComm.comm());
        }
        else
#endif
        {
            std::copy_n(sendOld.data(),
                        static_cast<std::size_t>(myCnt) * perMolStride,
                        stagedGlobalOldint_.data() + static_cast<std::size_t>(globalMolOffset) * perMolStride);
            std::copy_n(sendSmp.data(),
                        static_cast<std::size_t>(myCnt) * perMolStride,
                        stagedGlobalSamp_.data() + static_cast<std::size_t>(globalMolOffset) * perMolStride);
            std::copy_n(sendR.data(),
                        static_cast<std::size_t>(myCnt) * 3,
                        stagedGlobalRint_.data() + static_cast<std::size_t>(globalMolOffset) * 3);
            std::copy_n(sendZ.data(),
                        static_cast<std::size_t>(myCnt) * 3,
                        stagedGlobalZeroSum_.data() + static_cast<std::size_t>(globalMolOffset) * 3);
        }
        globalMolOffset += sMol;
    }
}

void DiffusivityObservable::writeCheckpoint(gmx::KeyValueTreeObjectBuilder builder) const
{
    writeInt64Vec(builder, "ints", stagedInts_);
    writeDoubleVec(builder, "nsamp", stagedNsamp_);
    writeDoubleVec(builder, "oldint", stagedGlobalOldint_);
    writeDoubleVec(builder, "rint", stagedGlobalRint_);
    writeDoubleVec(builder, "samp", stagedGlobalSamp_);
    writeDoubleVec(builder, "zeroSum", stagedGlobalZeroSum_);
}

void DiffusivityObservable::readCheckpointOnMain(const gmx::KeyValueTreeObject& tree)
{
    if (!tree.keyExists("ints"))
    {
        return;
    }
    hasPendingCkpt_       = true;
    pendingBaseCkpt_.ints = readInt64Vec(tree, "ints");
    pendingBaseCkpt_.reals = readDoubleVec(tree, "nsamp");
    pendingGlobalOldint_  = readDoubleVec(tree, "oldint");
    pendingGlobalRint_    = readDoubleVec(tree, "rint");
    pendingGlobalSamp_    = readDoubleVec(tree, "samp");
    pendingGlobalZeroSum_ = readDoubleVec(tree, "zeroSum");
}

void DiffusivityObservable::broadcastCheckpoint(const gmx::MpiComm& ppComm)
{
    int hasCkpt = hasPendingCkpt_ ? 1 : 0;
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

    int intsLen = ppComm.isMainRank() ? static_cast<int>(pendingBaseCkpt_.ints.size()) : 0;
#if GMX_MPI
    if (ppComm.size() > 1)
    {
        MPI_Bcast(&intsLen, 1, MPI_INT, 0, ppComm.comm());
    }
#endif
    pendingBaseCkpt_.ints.resize(intsLen);
    const int         tnb          = sampler_->numBlocks();
    const int         tnbe         = sampler_->blockElements();
    const std::size_t nSlots       = static_cast<std::size_t>(tnb) * tnbe;
    const int         perMolStride = static_cast<int>(nSlots * 3);
    pendingBaseCkpt_.reals.resize(nSlots);

#if GMX_MPI
    if (ppComm.size() > 1)
    {
        MPI_Bcast(pendingBaseCkpt_.ints.data(), intsLen, MPI_INT64_T, 0, ppComm.comm());
        MPI_Bcast(pendingBaseCkpt_.reals.data(), static_cast<int>(nSlots), MPI_DOUBLE, 0, ppComm.comm());
    }
#endif

    const int           nspec = tracker_->numSpecies();
    const int           myMol = tracker_->totalShardMolecules();
    const int           myCh  = std::max(1, 3 * myMol);
    std::vector<double> localOldint(nSlots * myCh, 0.0);
    std::vector<double> localSamp(nSlots * myCh, 0.0);
    std::vector<double> localRint(myCh, 0.0);
    std::vector<double> localZeroSum(myCh, 0.0);

    int globalMolOffset = 0;
    for (int s = 0; s < nspec; ++s)
    {
        const int           sMol  = tracker_->species()[s].numMolecules;
        const int           myCnt = tracker_->shardMoleculeCount(s);
        const int           myOff = tracker_->shardSpeciesOffset(s);
        std::vector<double> recvOld(static_cast<std::size_t>(std::max(1, myCnt)) * perMolStride, 0.0);
        std::vector<double> recvSmp(static_cast<std::size_t>(std::max(1, myCnt)) * perMolStride, 0.0);
        std::vector<double> recvR(static_cast<std::size_t>(std::max(1, myCnt)) * 3, 0.0);
        std::vector<double> recvZ(static_cast<std::size_t>(std::max(1, myCnt)) * 3, 0.0);

#if GMX_MPI
        if (ppComm.size() > 1)
        {
            const int        nRanks = ppComm.size();
            const int        base   = sMol / nRanks;
            const int        rem    = sMol % nRanks;
            std::vector<int> countsBig(nRanks, 0), displsBig(nRanks, 0);
            std::vector<int> counts3(nRanks, 0), displs3(nRanks, 0);
            for (int p = 0; p < nRanks; ++p)
            {
                const int c  = base + (p < rem ? 1 : 0);
                countsBig[p] = c * perMolStride;
                counts3[p]   = c * 3;
                if (p > 0)
                {
                    displsBig[p] = displsBig[p - 1] + countsBig[p - 1];
                    displs3[p]   = displs3[p - 1] + counts3[p - 1];
                }
            }
            MPI_Scatterv(ppComm.isMainRank() ? pendingGlobalOldint_.data()
                                                       + static_cast<std::size_t>(globalMolOffset) * perMolStride
                                             : nullptr,
                         countsBig.data(),
                         displsBig.data(),
                         MPI_DOUBLE,
                         recvOld.data(),
                         myCnt * perMolStride,
                         MPI_DOUBLE,
                         0,
                         ppComm.comm());
            MPI_Scatterv(ppComm.isMainRank() ? pendingGlobalSamp_.data()
                                                       + static_cast<std::size_t>(globalMolOffset) * perMolStride
                                             : nullptr,
                         countsBig.data(),
                         displsBig.data(),
                         MPI_DOUBLE,
                         recvSmp.data(),
                         myCnt * perMolStride,
                         MPI_DOUBLE,
                         0,
                         ppComm.comm());
            MPI_Scatterv(ppComm.isMainRank() ? pendingGlobalRint_.data() + static_cast<std::size_t>(globalMolOffset) * 3
                                             : nullptr,
                         counts3.data(),
                         displs3.data(),
                         MPI_DOUBLE,
                         recvR.data(),
                         myCnt * 3,
                         MPI_DOUBLE,
                         0,
                         ppComm.comm());
            MPI_Scatterv(ppComm.isMainRank() ? pendingGlobalZeroSum_.data() + static_cast<std::size_t>(globalMolOffset) * 3
                                             : nullptr,
                         counts3.data(),
                         displs3.data(),
                         MPI_DOUBLE,
                         recvZ.data(),
                         myCnt * 3,
                         MPI_DOUBLE,
                         0,
                         ppComm.comm());
        }
        else
#endif
        {
            std::copy_n(pendingGlobalOldint_.data() + static_cast<std::size_t>(globalMolOffset) * perMolStride,
                        static_cast<std::size_t>(myCnt) * perMolStride,
                        recvOld.data());
            std::copy_n(pendingGlobalSamp_.data() + static_cast<std::size_t>(globalMolOffset) * perMolStride,
                        static_cast<std::size_t>(myCnt) * perMolStride,
                        recvSmp.data());
            std::copy_n(pendingGlobalRint_.data() + static_cast<std::size_t>(globalMolOffset) * 3,
                        static_cast<std::size_t>(myCnt) * 3,
                        recvR.data());
            std::copy_n(pendingGlobalZeroSum_.data() + static_cast<std::size_t>(globalMolOffset) * 3,
                        static_cast<std::size_t>(myCnt) * 3,
                        recvZ.data());
        }

        for (int m = 0; m < myCnt; ++m)
        {
            const int chBase = 3 * (myOff + m);
            for (int d = 0; d < 3; ++d)
            {
                localRint[chBase + d]    = recvR[3 * m + d];
                localZeroSum[chBase + d] = recvZ[3 * m + d];
            }
            for (std::size_t sl = 0; sl < nSlots; ++sl)
            {
                for (int d = 0; d < 3; ++d)
                {
                    localOldint[sl * myCh + chBase + d] =
                            recvOld[(static_cast<std::size_t>(m) * nSlots + sl) * 3 + d];
                    localSamp[sl * myCh + chBase + d] =
                            recvSmp[(static_cast<std::size_t>(m) * nSlots + sl) * 3 + d];
                }
            }
        }
        globalMolOffset += sMol;
    }

    OrderNSamplerState full;
    full.ints    = pendingBaseCkpt_.ints;
    full.ints[3] = myMol; // Update numVectors to this rank's shard size
    full.reals.push_back(0.0);
    full.reals.push_back(0.0);
    full.reals.insert(full.reals.end(), pendingBaseCkpt_.reals.begin(), pendingBaseCkpt_.reals.end());
    full.reals.insert(full.reals.end(), localOldint.begin(), localOldint.end());
    full.reals.insert(full.reals.end(), localRint.begin(), localRint.end());
    full.reals.insert(full.reals.end(), localSamp.begin(), localSamp.end());
    full.reals.insert(full.reals.end(), localZeroSum.begin(), localZeroSum.end());
    sampler_->unpackState(full);

    pendingGlobalOldint_.clear();
    pendingGlobalRint_.clear();
    pendingGlobalSamp_.clear();
    pendingGlobalZeroSum_.clear();
    hasPendingCkpt_ = false;
}

// ============================================================================
// OnsagerObservable
// ============================================================================

OnsagerObservable::OnsagerObservable(int64_t     sampleEvery,
                                     int64_t     outputEvery,
                                     std::string filename,
                                     bool        writeXyz) :
    sampleEvery_(sampleEvery),
    outputEvery_(outputEvery),
    filename_(std::move(filename)),
    writeXyz_(writeXyz)
{
}

void OnsagerObservable::setup(const OrderNSetupContext& ctx)
{
    tracker_   = ctx.moleculeTracker;
    numFormat_ = " " + ctx.numberFormat;
    sumVolume_ = 0.0;
    numVolume_ = 0;

    const int nspec = tracker_->numSpecies();
    localSpeciesCom_.assign(3 * nspec, 0.0);
    if (ctx.simComm.isMainRank())
    {
        globalSpeciesCom_.assign(3 * nspec, 0.0);
        sampler_ = std::make_unique<OrderNSampler>(ctx.numBlocks,
                                                   ctx.blockElements,
                                                   static_cast<double>(sampleEvery_) * ctx.dt,
                                                   OrderNCorrelationMode::SymmetricCrossMSD,
                                                   nspec,
                                                   3);
    }
}

void OnsagerObservable::sample(const OrderNStepContext& ctx)
{
    const int     nspec     = tracker_->numSpecies();
    const auto&   unwrapped = tracker_->shardUnwrappedCom();
    const double* sysShift  = tracker_->systemComDisplacement();

    std::fill(localSpeciesCom_.begin(), localSpeciesCom_.end(), 0.0);
    for (int s = 0; s < nspec; ++s)
    {
        const int mOff = tracker_->shardSpeciesOffset(s);
        const int mCnt = tracker_->shardMoleculeCount(s);
        double    sx = 0.0, sy = 0.0, sz = 0.0;
        for (int m = 0; m < mCnt; ++m)
        {
            const int base = 3 * (mOff + m);
            sx += unwrapped[base + 0] - sysShift[0];
            sy += unwrapped[base + 1] - sysShift[1];
            sz += unwrapped[base + 2] - sysShift[2];
        }
        localSpeciesCom_[3 * s + 0] = sx;
        localSpeciesCom_[3 * s + 1] = sy;
        localSpeciesCom_[3 * s + 2] = sz;
    }

#if GMX_MPI
    if (ctx.ppComm.size() > 1)
    {
        MPI_Reduce(localSpeciesCom_.data(),
                   ctx.ppComm.isMainRank() ? globalSpeciesCom_.data() : nullptr,
                   3 * nspec,
                   MPI_DOUBLE,
                   MPI_SUM,
                   0,
                   ctx.ppComm.comm());
    }
    else
#endif
    {
        globalSpeciesCom_ = localSpeciesCom_;
    }

    if (ctx.ppComm.isMainRank())
    {
        sumVolume_ += boxVolumeNm3(ctx.box);
        ++numVolume_;
        sampler_->push(globalSpeciesCom_);
    }
}

void OnsagerObservable::writeOutput(const OrderNStepContext* ctx)
{
    if (ctx == nullptr || !ctx->ppComm.isMainRank() || sampler_ == nullptr)
    {
        return;
    }

    std::string tmpPath;
    FILE*       fp = openAtomicTempFile(filename_, &tmpPath);

    const double meanV = (numVolume_ > 0) ? (sumVolume_ / static_cast<double>(numVolume_)) : 0.0;
    std::fprintf(fp, "#OCTP_VERSION: %s\n", c_octpVersion);
    std::fprintf(fp, "#NOTE: Time is in ps and Onsager MSDs are in nm^2.\n");
    std::fprintf(fp,
                 "#NOTE: MSDs have been divided by N_total (%d, sum of #SPECIES_MOLECULES) and by 6 "
                 "(all) or 2 (x, y, z); the slope d(MSD)/dt is Lambda_ij (nm^2/ps). Multiply "
                 "Lambda_ij by N_total / (V * k_B) for number-flux L_ij (forces -grad(mu_j/T), as in the "
                 "OCTP LAMMPS plugin).\n",
                 tracker_->totalMolecules());
    std::fprintf(fp, "#MEAN_VOLUME_NM3: %.10g\n", meanV);
    std::fprintf(fp, "#SPECIES_MOLECULES:");
    for (const auto& sp : tracker_->species())
    {
        std::fprintf(fp, " %s=%d", sp.name.c_str(), sp.numMolecules);
    }
    std::fprintf(fp, "\n#MSD_DIVIDED_BY: N_total\n#Time\t");

    const int   nspec = tracker_->numSpecies();
    const auto& specs = tracker_->species();
    for (int s1 = 0; s1 < nspec; ++s1)
    {
        for (int s2 = s1; s2 < nspec; ++s2)
        {
            if (writeXyz_)
            {
                std::fprintf(fp,
                             "MSD__%s_%s_x\tMSD__%s_%s_y\tMSD__%s_%s_z\t",
                             specs[s1].name.c_str(),
                             specs[s2].name.c_str(),
                             specs[s1].name.c_str(),
                             specs[s2].name.c_str(),
                             specs[s1].name.c_str(),
                             specs[s2].name.c_str());
            }
            std::fprintf(fp, "MSD__%s_%s\t", specs[s1].name.c_str(), specs[s2].name.c_str());
        }
    }
    std::fprintf(fp, "\n");

    // Lambda_ij MSD: divide by the total number of tracked molecules N_total
    const double invTotMol = 1.0 / static_cast<double>(std::max(tracker_->totalMolecules(), 1));
    const auto   rows      = sampler_->collectRows();
    for (const auto& row : rows)
    {
        std::fprintf(fp, numFormat_.c_str(), row.time);
        int pIdx = 0;
        for (int s1 = 0; s1 < nspec; ++s1)
        {
            for (int s2 = s1; s2 < nspec; ++s2, ++pIdx)
            {
                const double cx = row.values[3 * pIdx + 0] * invTotMol;
                const double cy = row.values[3 * pIdx + 1] * invTotMol;
                const double cz = row.values[3 * pIdx + 2] * invTotMol;
                if (writeXyz_)
                {
                    std::fprintf(fp, numFormat_.c_str(), cx / 2.0);
                    std::fprintf(fp, numFormat_.c_str(), cy / 2.0);
                    std::fprintf(fp, numFormat_.c_str(), cz / 2.0);
                }
                std::fprintf(fp, numFormat_.c_str(), (cx + cy + cz) / 6.0);
            }
        }
        std::fprintf(fp, "\n");
    }

    commitAtomicTempFile(fp, tmpPath, filename_);
}

void OnsagerObservable::writeCheckpoint(gmx::KeyValueTreeObjectBuilder builder) const
{
    if (sampler_ == nullptr)
    {
        return;
    }
    const auto s = sampler_->packState();
    builder.addValue<double>("sumV", sumVolume_);
    builder.addValue<int64_t>("numV", numVolume_);
    writeInt64Vec(builder, "ints", s.ints);
    writeDoubleVec(builder, "reals", s.reals);
}

void OnsagerObservable::readCheckpointOnMain(const gmx::KeyValueTreeObject& tree)
{
    if (!tree.keyExists("ints"))
    {
        return;
    }
    hasPendingCkpt_    = true;
    pendingSumV_       = tree["sumV"].cast<double>();
    pendingNumV_       = tree["numV"].cast<int64_t>();
    pendingCkpt_.ints  = readInt64Vec(tree, "ints");
    pendingCkpt_.reals = readDoubleVec(tree, "reals");
}

void OnsagerObservable::broadcastCheckpoint(const gmx::MpiComm& ppComm)
{
    if (ppComm.isMainRank() && hasPendingCkpt_ && sampler_ != nullptr)
    {
        sumVolume_ = pendingSumV_;
        numVolume_ = pendingNumV_;
        sampler_->unpackState(pendingCkpt_);
        pendingCkpt_    = {};
        hasPendingCkpt_ = false;
    }
}

// ============================================================================
// ElectricalConductivityObservable
// ============================================================================

ElectricalConductivityObservable::ElectricalConductivityObservable(int64_t     sampleEvery,
                                                                   int64_t     outputEvery,
                                                                   std::string filename) :
    sampleEvery_(sampleEvery), outputEvery_(outputEvery), filename_(std::move(filename))
{
}

void ElectricalConductivityObservable::setup(const OrderNSetupContext& ctx)
{
    tracker_   = ctx.moleculeTracker;
    numFormat_ = " " + ctx.numberFormat;
    sumVolume_ = 0.0;
    numVolume_ = 0;

    if (std::abs(tracker_->totalSystemCharge()) > 1e-3)
    {
        GMX_THROW(gmx::InconsistentInputError(
                "Order-n electrical conductivity requires an overall charge-neutral system."));
    }

    if (ctx.simComm.isMainRank())
    {
        sampler_ = std::make_unique<OrderNSampler>(ctx.numBlocks,
                                                   ctx.blockElements,
                                                   static_cast<double>(sampleEvery_) * ctx.dt,
                                                   OrderNCorrelationMode::AutoMSD,
                                                   1,
                                                   3);
    }
}

void ElectricalConductivityObservable::sample(const OrderNStepContext& ctx)
{
    const int   nspec     = tracker_->numSpecies();
    const auto& unwrapped = tracker_->shardUnwrappedCom();
    const auto& intraDip  = tracker_->shardIntramolecularDipole();
    const auto& specs     = tracker_->species();

    double localDip[3] = { 0.0, 0.0, 0.0 };
    for (int s = 0; s < nspec; ++s)
    {
        const double qMol = specs[s].moleculeCharge;
        const int    mOff = tracker_->shardSpeciesOffset(s);
        const int    mCnt = tracker_->shardMoleculeCount(s);
        for (int m = 0; m < mCnt; ++m)
        {
            const int base = 3 * (mOff + m);
            localDip[0] += qMol * unwrapped[base + 0] + intraDip[base + 0];
            localDip[1] += qMol * unwrapped[base + 1] + intraDip[base + 1];
            localDip[2] += qMol * unwrapped[base + 2] + intraDip[base + 2];
        }
    }

    double globalDip[3] = { localDip[0], localDip[1], localDip[2] };
#if GMX_MPI
    if (ctx.ppComm.size() > 1)
    {
        MPI_Reduce(localDip, ctx.ppComm.isMainRank() ? globalDip : nullptr, 3, MPI_DOUBLE, MPI_SUM, 0, ctx.ppComm.comm());
    }
#endif

    if (ctx.ppComm.isMainRank())
    {
        sumVolume_ += boxVolumeNm3(ctx.box);
        ++numVolume_;
        sampler_->push(globalDip, 3);
    }
}

void ElectricalConductivityObservable::writeOutput(const OrderNStepContext* ctx)
{
    if (ctx == nullptr || !ctx->ppComm.isMainRank() || sampler_ == nullptr)
    {
        return;
    }

    std::string tmpPath;
    FILE*       fp = openAtomicTempFile(filename_, &tmpPath);

    const double meanV = (numVolume_ > 0) ? (sumVolume_ / static_cast<double>(numVolume_)) : 0.0;
    // Unit conversion factor from ((e * nm)^2 / ps) / (nm^3 * T[K]) to S/m:
    // e^2 * 1e-18 / (1e-12 * 1e-27 * k_B_SI) = e^2 * 1e21 / k_B_SI.
    const double siFactorPerVPerT =
            (gmx::c_electronCharge * gmx::c_electronCharge * 1e21) / gmx::c_boltzmann;

    std::fprintf(fp, "#OCTP_VERSION: %s\n", c_octpVersion);
    std::fprintf(fp, "#NOTE: Time is in ps and dipole MSDs are in (e * nm)^2.\n");
    std::fprintf(fp,
                 "#NOTE: MSDs have been divided by 6 (MSD_all) or 2 (MSD_x, MSD_y, MSD_z). "
                 "Multiply slope d(MSD)/dt by %.10g / (V_nm3 * T_K) to obtain sigma in S/m.\n",
                 siFactorPerVPerT);
    std::fprintf(fp, "#MEAN_VOLUME_NM3: %.10g\n", meanV);
    std::fprintf(fp, "#Time\tMSD_x\tMSD_y\tMSD_z\tMSD_all\n");

    const auto rows = sampler_->collectRows();
    for (const auto& row : rows)
    {
        const double mx   = row.values[0] / 2.0;
        const double my   = row.values[1] / 2.0;
        const double mz   = row.values[2] / 2.0;
        const double mall = (mx + my + mz) / 3.0;
        std::fprintf(fp, numFormat_.c_str(), row.time);
        std::fprintf(fp, numFormat_.c_str(), mx);
        std::fprintf(fp, numFormat_.c_str(), my);
        std::fprintf(fp, numFormat_.c_str(), mz);
        std::fprintf(fp, numFormat_.c_str(), mall);
        std::fprintf(fp, "\n");
    }

    commitAtomicTempFile(fp, tmpPath, filename_);
}

void ElectricalConductivityObservable::writeCheckpoint(gmx::KeyValueTreeObjectBuilder builder) const
{
    if (sampler_ == nullptr)
    {
        return;
    }
    const auto s = sampler_->packState();
    builder.addValue<double>("sumV", sumVolume_);
    builder.addValue<int64_t>("numV", numVolume_);
    writeInt64Vec(builder, "ints", s.ints);
    writeDoubleVec(builder, "reals", s.reals);
}

void ElectricalConductivityObservable::readCheckpointOnMain(const gmx::KeyValueTreeObject& tree)
{
    if (!tree.keyExists("ints"))
    {
        return;
    }
    hasPendingCkpt_    = true;
    pendingSumV_       = tree["sumV"].cast<double>();
    pendingNumV_       = tree["numV"].cast<int64_t>();
    pendingCkpt_.ints  = readInt64Vec(tree, "ints");
    pendingCkpt_.reals = readDoubleVec(tree, "reals");
}

void ElectricalConductivityObservable::broadcastCheckpoint(const gmx::MpiComm& ppComm)
{
    if (ppComm.isMainRank() && hasPendingCkpt_ && sampler_ != nullptr)
    {
        sumVolume_ = pendingSumV_;
        numVolume_ = pendingNumV_;
        sampler_->unpackState(pendingCkpt_);
        pendingCkpt_    = {};
        hasPendingCkpt_ = false;
    }
}

// ============================================================================
// ViscosityObservable
// ============================================================================

ViscosityObservable::ViscosityObservable(int64_t sampleEvery, int64_t outputEvery, std::string filename) :
    sampleEvery_(sampleEvery), outputEvery_(outputEvery), filename_(std::move(filename))
{
}

void ViscosityObservable::setup(const OrderNSetupContext& ctx)
{
    numFormat_ = " " + ctx.numberFormat;
    sumP_      = 0.0;
    sumVolume_ = 0.0;
    numP_      = 0;

    if (ctx.simComm.isMainRank())
    {
        sampler_ = std::make_unique<OrderNSampler>(ctx.numBlocks,
                                                   ctx.blockElements,
                                                   static_cast<double>(sampleEvery_) * ctx.dt,
                                                   OrderNCorrelationMode::AutoMSD,
                                                   10,
                                                   1,
                                                   /*simpsonChannels=*/10,
                                                   /*trackLinearDrift=*/true);
    }
}

void ViscosityObservable::sample(const OrderNStepContext& ctx)
{
    if (!ctx.ppComm.isMainRank() || sampler_ == nullptr)
    {
        return;
    }

    const double pxx = static_cast<double>(ctx.pres[XX][XX]);
    const double pyy = static_cast<double>(ctx.pres[YY][YY]);
    const double pzz = static_cast<double>(ctx.pres[ZZ][ZZ]);
    const double pxy = 0.5 * (static_cast<double>(ctx.pres[XX][YY]) + static_cast<double>(ctx.pres[YY][XX]));
    const double pxz = 0.5 * (static_cast<double>(ctx.pres[XX][ZZ]) + static_cast<double>(ctx.pres[ZZ][XX]));
    const double pyz = 0.5 * (static_cast<double>(ctx.pres[YY][ZZ]) + static_cast<double>(ctx.pres[ZZ][YY]));

    const double pIso = (pxx + pyy + pzz) / 3.0;
    double       channels[10];
    channels[0] = pxx - pIso;
    channels[1] = pyy - pIso;
    channels[2] = pzz - pIso;
    channels[3] = pxy;
    channels[4] = pxz;
    channels[5] = pyz;
    // Franco & Firoozabadi (2023) pairwise diagonal shear components:
    channels[6] = 0.5 * (pxx - pyy);
    channels[7] = 0.5 * (pyy - pzz);
    channels[8] = 0.5 * (pzz - pxx);
    channels[9] = pIso;

    sumP_ += pIso;
    sumVolume_ += boxVolumeNm3(ctx.box);
    ++numP_;

    sampler_->push(channels, 10);
}

void ViscosityObservable::writeOutput(const OrderNStepContext* ctx)
{
    if (ctx == nullptr || !ctx->ppComm.isMainRank() || sampler_ == nullptr || numP_ <= 0)
    {
        return;
    }

    std::string tmpPath;
    FILE*       fp = openAtomicTempFile(filename_, &tmpPath);

    const double meanV = sumVolume_ / static_cast<double>(numP_);
    const double avgP  = sumP_ / static_cast<double>(numP_);
    // Converts (bar * ps)^2 * nm^3 / (2 * k_B_SI) into (Pa * s) * ps * K:
    // (1e5 Pa)^2 * (1e-12 s) * (1e-27 m^3) = 1e-29 Pa^2 * s * m^3.
    const double coef = (meanV * 1e-29) / (2.0 * gmx::c_boltzmann);

    std::fprintf(fp, "#OCTP_VERSION: %s\n", c_octpVersion);
    std::fprintf(fp, "#NOTE: Time is in ps; divide slope d(MSD)/dt by temperature T (K) to obtain viscosity in Pa*s.\n");
    std::fprintf(fp, "#NOTE: MSDs have been divided by 2, 6, or 10 for direct component/isotropic averaging.\n");
    std::fprintf(fp, "#MEAN_VOLUME_NM3: %.10g\n", meanV);
    std::fprintf(fp, "#MEAN_PRESSURE_BAR: %.10g\n", avgP);
    std::fprintf(fp,
                 "#Time\tMSD_xx\tMSD_yy\tMSD_zz\tMSD_xy\tMSD_xz\tMSD_yz\tMSD_off\tMSD_all\tMSD_all2\t"
                 "MSD_bulkvisc\n");

    const auto rows = sampler_->collectRows();
    for (const auto& row : rows)
    {
        std::fprintf(fp, numFormat_.c_str(), row.time);

        double totalAll  = 0.0;
        double totalOff  = 0.0;
        double totalAll2 = 0.0;
        for (int k = 0; k < 6; ++k)
        {
            const double stressComp = coef * row.values[k];
            if (k < 3)
            {
                std::fprintf(fp, numFormat_.c_str(), stressComp * 0.75);
                totalAll += stressComp / 10.0;
            }
            else
            {
                std::fprintf(fp, numFormat_.c_str(), stressComp);
                totalAll += 2.0 * stressComp / 10.0;
                totalOff += stressComp / 3.0;
                totalAll2 += stressComp / 6.0;
            }
        }
        for (int k = 6; k < 9; ++k)
        {
            totalAll2 += (coef * row.values[k]) / 6.0;
        }
        std::fprintf(fp, numFormat_.c_str(), totalOff);
        std::fprintf(fp, numFormat_.c_str(), totalAll);
        std::fprintf(fp, numFormat_.c_str(), totalAll2);

        const double intP2   = row.values[9];
        const double intP    = row.linearDrift[9];
        const double avgPt   = avgP * row.time;
        const double bulkVis = coef * (intP2 - 2.0 * intP * avgPt + avgPt * avgPt);
        std::fprintf(fp, numFormat_.c_str(), bulkVis);
        std::fprintf(fp, "\n");
    }

    commitAtomicTempFile(fp, tmpPath, filename_);
}

void ViscosityObservable::writeCheckpoint(gmx::KeyValueTreeObjectBuilder builder) const
{
    if (sampler_ == nullptr)
    {
        return;
    }
    const auto s = sampler_->packState();
    builder.addValue<double>("sumP", sumP_);
    builder.addValue<double>("sumV", sumVolume_);
    builder.addValue<int64_t>("numP", numP_);
    writeInt64Vec(builder, "ints", s.ints);
    writeDoubleVec(builder, "reals", s.reals);
}

void ViscosityObservable::readCheckpointOnMain(const gmx::KeyValueTreeObject& tree)
{
    if (!tree.keyExists("ints"))
    {
        return;
    }
    hasPendingCkpt_    = true;
    pendingSumP_       = tree["sumP"].cast<double>();
    pendingSumV_       = tree["sumV"].cast<double>();
    pendingNumP_       = tree["numP"].cast<int64_t>();
    pendingCkpt_.ints  = readInt64Vec(tree, "ints");
    pendingCkpt_.reals = readDoubleVec(tree, "reals");
}

void ViscosityObservable::broadcastCheckpoint(const gmx::MpiComm& ppComm)
{
    if (ppComm.isMainRank() && hasPendingCkpt_ && sampler_ != nullptr)
    {
        sumP_      = pendingSumP_;
        sumVolume_ = pendingSumV_;
        numP_      = pendingNumP_;
        sampler_->unpackState(pendingCkpt_);
        pendingCkpt_    = {};
        hasPendingCkpt_ = false;
    }
}

} // namespace gmx
