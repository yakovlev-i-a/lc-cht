/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2022-2026 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "lcchtCoupling.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvcSnGrad.H"
#include "thermophysicalTransportModel.H"
#include "fixedGradientFvPatchFields.H"
#include "mixedFvPatchFields.H"
#include "OSspecific.H"
#include "Pstream.H"
#include "setDeltaT.H"
#include "localEulerDdtScheme.H"
#include "solid.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * Local helpers  * * * * * * * * * * * * * * //

//- Non-const mesh access for the driver: the solver exposes the mesh as a
//  const reference, but the driver must write boundary fields in memory.
static fvMesh& regionMesh(regionSolvers& solvers, const label i)
{
    return const_cast<fvMesh&>(solvers[i].mesh);
}


//- Find the region index by name (returns -1 if not found)
static label regionIndex(regionSolvers& solvers, const word& name)
{
    forAll(solvers, i)
    {
        if (solvers[i].mesh.name() == name)
        {
            return i;
        }
    }

    return -1;
}


//- Inverse-distance weighting of a patch field onto another patch: each
//  destination face centre gets a 1/d^2 weighted average of the k nearest
//  source face values.  This is the transfer the paper specifies for
//  non-matching meshes; because it is geometry-based it is independent of the
//  decomposition and of the face ordering of the two patches, so the serial
//  and parallel runs use exactly the same kernel and agree.
static scalarField idwMap
(
    const List<vector>& srcC,
    const List<scalar>& srcV,
    const vectorField& dstC,
    const label kNearest
)
{
    scalarField out(dstC.size(), 0);

    const label n = srcC.size();
    const label k = min(kNearest, n);

    if (k <= 0)
    {
        return out;
    }

    // d^2 + eps: for coincident faces (d = 0) this makes the copy exact
    // instead of 0/0.
    const scalar eps = 1e-20;

    forAll(dstC, i)
    {
        // The k nearest source faces for this destination face
        labelList best(k, -1);
        scalarField bestD2(k, GREAT);

        for (label j = 0; j < n; ++j)
        {
            const scalar d2 = magSqr(srcC[j] - dstC[i]);

            if (d2 < bestD2[k - 1])
            {
                label pos = k - 1;
                while (pos > 0 && d2 < bestD2[pos - 1])
                {
                    bestD2[pos] = bestD2[pos - 1];
                    best[pos] = best[pos - 1];
                    --pos;
                }

                bestD2[pos] = d2;
                best[pos] = j;
            }
        }

        scalar ws = 0;

        for (label b = 0; b < k; ++b)
        {
            if (best[b] < 0)
            {
                continue;
            }

            const scalar w = 1.0/(bestD2[b] + eps);
            out[i] += w*srcV[best[b]];
            ws += w;
        }

        out[i] /= ws;
    }

    return out;
}


//- Patch-to-patch scalar mapping, identical in serial and parallel: the
//  whole source patch is gathered on the master and sent to every rank,
//  then each rank maps its own slice of the destination patch with idwMap.
static scalarField mapPatchValues
(
    const fvMesh& srcMesh,
    const label srcPatch,
    const scalarField& src,
    const fvMesh& dstMesh,
    const label dstPatch,
    const label k
)
{
    const vectorField dstC = dstMesh.boundary()[dstPatch].Cf();

    List<vector> srcCAll;
    List<scalar> srcVAll;

    if (!Pstream::parRun())
    {
        srcCAll = srcMesh.boundary()[srcPatch].Cf();
        srcVAll = src;
    }
    else
    {
        // Master collects the local source patches of every rank
        if (Pstream::master())
        {
            srcCAll = srcMesh.boundary()[srcPatch].Cf();
            srcVAll = src;

            for (label p = 1; p < Pstream::nProcs(); ++p)
            {
                vectorField C;
                scalarField V;

                IPstream fromRank(Pstream::commsTypes::blocking, p);
                fromRank >> C >> V;

                srcCAll.append(C);
                srcVAll.append(V);
            }
        }
        else
        {
            OPstream toMaster
            (
                Pstream::commsTypes::blocking,
                Pstream::masterNo()
            );
            toMaster << srcMesh.boundary()[srcPatch].Cf() << src;
        }

        // The master hands the whole source patch to every rank
        if (Pstream::master())
        {
            for (label p = 1; p < Pstream::nProcs(); ++p)
            {
                OPstream toRank(Pstream::commsTypes::blocking, p);
                toRank << srcCAll << srcVAll;
            }
        }
        else
        {
            IPstream fromMaster
            (
                Pstream::commsTypes::blocking,
                Pstream::masterNo()
            );
            fromMaster >> srcCAll >> srcVAll;
        }
    }

    return idwMap(srcCAll, srcVAll, dstC, k);
}


//- Smooth a patch field by the uniform mean of the kNearest nearest faces on
//  the same patch (the face itself is included).  The whole patch is gathered
//  to the master and broadcast back, exactly like mapPatchValues, so the
//  smoothing is independent of the decomposition.  Used by the local r_n
//  sensor: a single noisy face is averaged out while a coherent heated region
//  (a flame landing on a ball) survives.
static scalarField smoothPatchValues
(
    const fvMesh& mesh,
    const label patchi,
    const scalarField& src,
    const label kNearest
)
{
    const vectorField dstC = mesh.boundary()[patchi].Cf();

    List<vector> srcCAll;
    List<scalar> srcVAll;

    if (!Pstream::parRun())
    {
        srcCAll = dstC;
        srcVAll = src;
    }
    else
    {
        if (Pstream::master())
        {
            srcCAll = dstC;
            srcVAll = src;

            for (label p = 1; p < Pstream::nProcs(); ++p)
            {
                vectorField C;
                scalarField V;

                IPstream fromRank(Pstream::commsTypes::blocking, p);
                fromRank >> C >> V;

                srcCAll.append(C);
                srcVAll.append(V);
            }
        }
        else
        {
            OPstream toMaster
            (
                Pstream::commsTypes::blocking,
                Pstream::masterNo()
            );
            toMaster << dstC << src;
        }

        if (Pstream::master())
        {
            for (label p = 1; p < Pstream::nProcs(); ++p)
            {
                OPstream toRank(Pstream::commsTypes::blocking, p);
                toRank << srcCAll << srcVAll;
            }
        }
        else
        {
            IPstream fromMaster
            (
                Pstream::commsTypes::blocking,
                Pstream::masterNo()
            );
            fromMaster >> srcCAll >> srcVAll;
        }
    }

    const label n = srcCAll.size();
    const label k = min(max(kNearest, label(1)), max(n, label(1)));
    scalarField out(dstC.size(), 0);

    forAll(dstC, i)
    {
        labelList best(k, -1);
        scalarField bestD2(k, GREAT);

        for (label j = 0; j < n; ++j)
        {
            const scalar d2 = magSqr(srcCAll[j] - dstC[i]);

            if (d2 < bestD2[k - 1])
            {
                label pos = k - 1;

                while (pos > 0 && d2 < bestD2[pos - 1])
                {
                    bestD2[pos] = bestD2[pos - 1];
                    best[pos] = best[pos - 1];
                    --pos;
                }

                bestD2[pos] = d2;
                best[pos] = j;
            }
        }

        scalar sum = 0;
        label count = 0;

        for (label b = 0; b < k; ++b)
        {
            if (best[b] >= 0)
            {
                sum += srcVAll[best[b]];
                ++count;
            }
        }

        out[i] = sum/max(count, label(1));
    }

    return out;
}


//- Wall heat flux of the gas [W/m^2], positive into the solid.  Uses the
//  thermophysical transport model's heat-flux surface field (fvc::snGrad(T)
//  with the corrected snGrad scheme), exactly like the wallHeatFlux function
//  object that the Python MVP read.
static scalarField gasWallHeatFlux
(
    const fvMesh& mesh,
    const label patchi,
    const word& fieldName
)
{
    const HashTable<const thermophysicalTransportModel*> ttms =
        mesh.lookupClass<thermophysicalTransportModel>();

    if (ttms.size())
    {
        scalarField q(ttms.begin()()->q()().boundaryField()[patchi]);

        // Add radiative wall flux when a radiation fvModel is active.  fvDOM
        // stores the net radiative flux into the solid on the wall patch as
        // `qr` [W/m2]; without radiation the field is absent.
        if (mesh.foundObject<volScalarField>("qr"))
        {
            q += mesh.lookupObject<volScalarField>("qr")
                     .boundaryField()[patchi];
        }

        return q;
    }

    // Fallback (no thermophysical transport registered): uncorrected boundary
    // gradient; only reachable for a mesh without a transport model.
    const volScalarField& T = mesh.lookupObject<volScalarField>(fieldName);

    return scalarField(-T.boundaryField()[patchi].snGrad());
}


//- Total |heat flux| through a patch: sum(|q| * |Sf|) using the SAME
//  corrected heat flux (thermophysical transport q()) that is transferred,
//  so the convergence check watches exactly the quantity that matters.
static scalar interfaceHeatFlux
(
    const fvMesh& mesh,
    const label patchi,
    const word& fieldName
)
{
    const scalarField qf =
        mag(gasWallHeatFlux(mesh, patchi, fieldName))
       *mesh.boundary()[patchi].magSf();

    return gSum(qf);
}


//- Area-weighted centroid of |q| on a patch:
//  sum(|q_i| x_i |S_i|) / sum(|q_i| |S_i|)
static vector patchFluxCentroid
(
    const fvMesh& mesh,
    const label patchi,
    const scalarField& q
)
{
    const vectorField& Cf = mesh.boundary()[patchi].Cf();
    const scalarField& magSf = mesh.boundary()[patchi].magSf();

    vector num(Zero);
    scalar den = 0;

    forAll(q, i)
    {
        const scalar w = mag(q[i])*magSf[i];
        num += w*Cf[i];
        den += w;
    }

    reduce(num, sumOp<vector>());
    reduce(den, sumOp<scalar>());

    return num/(den + SMALL);
}


//- Boundary flow monitor, no patch names required: sum phi over the physical
//  (non-coupled) boundary patches and split it by the sign of phi (positive is
//  out of the domain).  phi is the mass flux for a compressible solver (kg/s)
//  and the volume flux for an incompressible one (m^3/s).  Processor, cyclic
//  and mapped patches are internal to the domain and are skipped; walls and
//  empty/symmetry patches carry no flux.  This is a monitor only: it does not
//  enter the convergence decision.
static void boundaryFlow
(
    const fvMesh& mesh,
    scalar& flowIn,
    scalar& flowOut
)
{
    const surfaceScalarField& phi =
        mesh.lookupObject<surfaceScalarField>("phi");

    const surfaceScalarField::Boundary& phiBf = phi.boundaryField();

    scalar in = 0;
    scalar out = 0;

    forAll(phiBf, patchi)
    {
        if (mesh.boundary()[patchi].coupled())
        {
            continue;
        }

        const fvsPatchScalarField& pphi = phiBf[patchi];

        forAll(pphi, facei)
        {
            if (pphi[facei] < 0)
            {
                in -= pphi[facei];
            }
            else
            {
                out += pphi[facei];
            }
        }
    }

    reduce(in, sumOp<scalar>());
    reduce(out, sumOp<scalar>());

    flowIn = in;
    flowOut = out;
}


//- Perform one PIMPLE corrector iteration for the given regions using the
//  v14 solver interface (split transport predictors/correctors).
static void pimpleIteration
(
    regionSolvers& solvers,
    pimpleMultiRegionControl& pimple,
    const labelList& regions
)
{
    forAll(regions, i)
    {
        solver& s = solvers[regions[i]];
        if (s.pimple.flow())
        {
            s.moveMesh();
        }
    }

    forAll(regions, i)
    {
        solver& s = solvers[regions[i]];
        if (s.pimple.flow())
        {
            s.motionCorrector();
        }
    }

    forAll(regions, i)
    {
        solver& s = solvers[regions[i]];
        if (s.pimple.models())
        {
            s.fvModels().correct();
        }
    }

    forAll(regions, i)
    {
        solvers[regions[i]].prePredictor();
    }

    forAll(regions, i)
    {
        solver& s = solvers[regions[i]];
        if (s.pimple.predictTransport() && s.pimple.flow())
        {
            s.momentumTransportPredictor();
        }
    }

    forAll(regions, i)
    {
        solver& s = solvers[regions[i]];
        if (s.pimple.predictTransport() && s.pimple.thermophysics())
        {
            s.thermophysicalTransportPredictor();
        }
    }

    forAll(regions, i)
    {
        solver& s = solvers[regions[i]];
        if (s.pimple.flow())
        {
            s.momentumPredictor();
        }
    }

    while (pimple.correctEnergy())
    {
        forAll(regions, i)
        {
            solver& s = solvers[regions[i]];
            if (s.pimple.thermophysics())
            {
                s.thermophysicalPredictor();
            }
        }
    }

    forAll(regions, i)
    {
        solver& s = solvers[regions[i]];
        if (s.pimple.flow())
        {
            s.pressureCorrector();
        }
    }

    forAll(regions, i)
    {
        solver& s = solvers[regions[i]];
        if (s.pimple.correctTransport() && s.pimple.flow())
        {
            s.momentumTransportCorrector();
        }
    }

    forAll(regions, i)
    {
        solver& s = solvers[regions[i]];
        if (s.pimple.correctTransport() && s.pimple.thermophysics())
        {
            s.thermophysicalTransportCorrector();
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::lcchtCoupling::lcchtCoupling
(
    Time& runTime,
    regionSolvers& solvers,
    pimpleMultiRegionControl& pimple
)
:
    solvers_(solvers),
    pimple_(pimple),
    rtParams_(solvers.size()),
    dualMode_(false),
    adaptive_(false),
    TOL_(0.5),
    Kp_(0.075),
    Ki_(0.175),
    Kd_(0.01),
    dtMin_(1e-3),
    dtMax_(VGREAT),
    mMin_(1e-2),
    mMax_(1e2),
    mapK_(2),
    rNorm_("l2"),
    rSmoothK_(7),
    rTreg_(1e-3),
    eventDetector_(false),
    qJumpTol_(0.2),
    qJumpTreg_(0.01),
    qJumpDt_(1e-3),
    qJumpSmoothK_(7),
    qPrev_(solvers.size()),
    qPrevValid_(solvers.size(), false),
    qJumpCentroidTol_(0.2),
    qJumpLchar_(1.0),
    qJumpQdotTol_(0.5),
    qJumpIterTol_(1.5),
    qJumpHold_(0),
    qTol_(0.1),
    qNorm_("linf"),
    qPid_(false),
    qKp_(0.075),
    qKi_(0.175),
    qKd_(0.01),
    qPidDtMin_(1e-3),
    qNm1_(0),
    qNm2_(0),
    qPidCount_(0),
    qPidDeadband_(0.0),
    qPidSlew_(1e9),
    qPidQuant_(0.0),
    dtCUsedLast_(0),
    qCentroidPrev_(solvers.size(), Zero),
    qCentroidPrevValid_(solvers.size(), false),
    qdotPrev_(solvers.size(), scalar(0)),
    qdotPrevValid_(solvers.size(), false),
    qdotCentroidPrev_(solvers.size(), Zero),
    nIterPrev_(solvers.size(), label(0)),
    eventHoldLeft_(0),
    twoPass_(false),
    solidDeltaTMax_(runTime.deltaTValue()),
    dtC_(runTime.deltaTValue()),
    rNm1_(0),
    rNm2_(0),
    couplStep_(0)
{
    readRegionTimeParams(runTime);
    classifyRegions();
    openHistory(runTime);

    // ---- Coupling (adaptive PID) parameters, Eqs. (12)-(14) ----
    const dictionary& cDict = runTime.controlDict();

    adaptive_ = cDict.lookupOrDefault<bool>("adaptive", false);
    TOL_ = cDict.lookupOrDefault<scalar>("TOL", 0.5);
    Kp_ = cDict.lookupOrDefault<scalar>("Kp", 0.075);
    Ki_ = cDict.lookupOrDefault<scalar>("Ki", 0.175);
    Kd_ = cDict.lookupOrDefault<scalar>("Kd", 0.01);
    dtMin_ = cDict.lookupOrDefault<scalar>("dtMin", 1e-3);
    dtMax_ = cDict.lookupOrDefault<scalar>("dtMax", VGREAT);
    mMin_ = cDict.lookupOrDefault<scalar>("mMin", 1e-2);
    mMax_ = cDict.lookupOrDefault<scalar>("mMax", 1e2);
    mapK_ = cDict.lookupOrDefault<label>("mapK", 2);
    rNorm_ = cDict.lookupOrDefault<word>("rNorm", "l2");
    rSmoothK_ = cDict.lookupOrDefault<label>("rSmoothK", 7);
    rTreg_ = cDict.lookupOrDefault<scalar>("rTreg", 1e-3);
    eventDetector_ = cDict.lookupOrDefault<bool>("eventDetector", false);
    qJumpTol_ = cDict.lookupOrDefault<scalar>("qJumpTol", 0.2);
    qJumpTreg_ = cDict.lookupOrDefault<scalar>("qJumpTreg", 0.01);
    qJumpDt_ = cDict.lookupOrDefault<scalar>("qJumpDt", dtMin_);
    qJumpSmoothK_ = cDict.lookupOrDefault<label>("qJumpSmoothK", rSmoothK_);
    qJumpCentroidTol_ = cDict.lookupOrDefault<scalar>("qJumpCentroidTol", 0.2);
    qJumpLchar_ = cDict.lookupOrDefault<scalar>("qJumpLchar", 1.0);
    qJumpQdotTol_ = cDict.lookupOrDefault<scalar>("qJumpQdotTol", 0.5);
    qJumpIterTol_ = cDict.lookupOrDefault<scalar>("qJumpIterTol", 1.5);
    qJumpHold_ = cDict.lookupOrDefault<label>("qJumpHold", 0);
    qTol_ = cDict.lookupOrDefault<scalar>("qTol", 0.1);
    qNorm_ = cDict.lookupOrDefault<word>("qNorm", "linf");
    if (qNorm_ != "linf" && qNorm_ != "l2")
    {
        FatalErrorInFunction
            << "qNorm = " << qNorm_ << " is not one of (linf l2)"
            << exit(FatalError);
    }
    qPid_ = cDict.lookupOrDefault<bool>("qPid", false);
    qKp_ = cDict.lookupOrDefault<scalar>("qKp", Kp_);
    qKi_ = cDict.lookupOrDefault<scalar>("qKi", Ki_);
    qKd_ = cDict.lookupOrDefault<scalar>("qKd", Kd_);
    qPidDtMin_ = cDict.lookupOrDefault<scalar>("qPidDtMin", dtMin_);
    qPidDeadband_ = cDict.lookupOrDefault<scalar>("qPidDeadband", 0.0);
    qPidDeadband_ = max(qPidDeadband_, 0.0);
    qPidSlew_ = cDict.lookupOrDefault<scalar>("qPidSlew", 1e9);
    qPidSlew_ = max(qPidSlew_, 1.0);
    qPidQuant_ = cDict.lookupOrDefault<scalar>("qPidQuant", 0.0);
    qPidQuant_ = max(qPidQuant_, 0.0);
    twoPass_ = cDict.lookupOrDefault<bool>("twoPass", false);

    // ---- Solid sub-step / coupling-step settings ----
    if (dualMode_ && solidRegions_.size())
    {
        scalar gdt = VGREAT;

        forAll(solidRegions_, i)
        {
            gdt = min(gdt, rtParams_[solidRegions_[i]].deltaT);
        }

        solidDeltaTMax_ = gdt;
        dtC_ = rtParams_[solidRegions_[0]].interval;
    }
    else
    {
        // Gas-only case: the reference foamMultiRun's time-step control
        setDeltaT(runTime, solvers_);
        solidDeltaTMax_ = runTime.deltaTValue();
        dtC_ = runTime.deltaTValue();
    }

    Info<< "Partitioned coupling: dtC(initial) = " << dtC_
        << ", dtMin/dtMax = " << dtMin_ << '/' << dtMax_ << nl
        << "  adaptive = " << (adaptive_ ? "yes" : "no")
        << "  TOL = " << TOL_
        << "  Kp/Ki/Kd = " << Kp_ << '/' << Ki_ << '/' << Kd_
        << "  m/M = " << mMin_ << '/' << mMax_
        << "  twoPass = " << (twoPass_ ? "yes" : "no") << nl
        << "  rNorm = " << rNorm_ << "  rSmoothK = " << rSmoothK_
        << "  rTreg = " << rTreg_ << nl
        << "  eventDetector = " << (eventDetector_ ? "yes" : "no")
        << "  qJumpTol = " << qJumpTol_
        << "  qJumpTreg = " << qJumpTreg_
        << "  qJumpDt = " << qJumpDt_
        << "  qJumpSmoothK = " << qJumpSmoothK_ << nl
        << "  qJumpCentroidTol = " << qJumpCentroidTol_
        << "  qJumpLchar = " << qJumpLchar_
        << "  qJumpQdotTol = " << qJumpQdotTol_
        << "  qJumpIterTol = " << qJumpIterTol_
        << "  qJumpHold = " << qJumpHold_
        << "  qTol = " << qTol_
        << "  qNorm = " << qNorm_ << nl
        << "  qPid = " << (qPid_ ? "yes" : "no")
        << "  qKp/qKi/qKd = " << qKp_ << '/' << qKi_ << '/' << qKd_
        << "  qPidDtMin = " << qPidDtMin_
        << "  qPidDeadband = " << qPidDeadband_
        << "  qPidSlew = " << qPidSlew_
        << "  qPidQuant = " << qPidQuant_ << nl << endl;
}


Foam::lcchtCoupling::~lcchtCoupling()
{}


// * * * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * //

void Foam::lcchtCoupling::readRegionTimeParams(const Time& runTime)
{
    const dictionary& regionTimeDict =
        runTime.controlDict().subOrEmptyDict("regionTime");

    forAll(solvers_, i)
    {
        const word rname = solvers_[i].mesh.name();

        regionTimeParams& rp = rtParams_[i];

        rp.mode = "transient";
        rp.deltaT = runTime.deltaTValue();
        rp.interval = runTime.deltaTValue();
        rp.pseudoTime = 5e-5;
        rp.heatFluxTol = 1e-3;
        rp.heatFluxNorm = word("l2");
        rp.heatFluxSmoothK = 7;
        rp.heatFluxTreg = 1e-3;
        rp.maxIter = 200;
        rp.averageWindow = 200;
        rp.patch = word::null;
        rp.field = "T";
        rp.coupledRegion = word::null;
        rp.coupledPatch = word::null;
        rp.kappa = 16.24;

        if (!regionTimeDict.found(rname))
        {
            continue;
        }

        const dictionary& d = regionTimeDict.subDict(rname);

        rp.mode = d.lookupOrDefault<word>("mode", "transient");
        rp.deltaT = d.lookupOrDefault<scalar>("deltaT", runTime.deltaTValue());
        rp.interval = d.lookupOrDefault<scalar>("interval", rp.deltaT);
        rp.pseudoTime = d.lookupOrDefault<scalar>("pseudoTime", 5e-5);
        rp.heatFluxTol = d.lookupOrDefault<scalar>("heatFluxTol", 1e-3);
        rp.heatFluxNorm = d.lookupOrDefault<word>("heatFluxNorm", word("l2"));
        rp.heatFluxSmoothK = d.lookupOrDefault<label>("heatFluxSmoothK", 7);
        rp.heatFluxTreg = d.lookupOrDefault<scalar>("heatFluxTreg", 1e-3);
        rp.maxIter = d.lookupOrDefault<label>("maxIter", 200);
        rp.averageWindow = d.lookupOrDefault<label>("averageWindow", 200);
        rp.patch = d.lookupOrDefault<word>("patch", word::null);
        rp.field = d.lookupOrDefault<word>("field", "T");
        rp.coupledRegion = d.lookupOrDefault<word>("coupledRegion", word::null);
        rp.coupledPatch = d.lookupOrDefault<word>("coupledPatch", word::null);
        rp.kappa = d.lookupOrDefault<scalar>("kappa", 16.24);
    }
}


void Foam::lcchtCoupling::classifyRegions()
{
    forAll(solvers_, i)
    {
        allRegions_.append(i);

        if (rtParams_[i].mode == "quasiSteady")
        {
            gasRegions_.append(i);
        }
        else
        {
            solidRegions_.append(i);
        }
    }

    dualMode_ = (gasRegions_.size() > 0);
}


void Foam::lcchtCoupling::openHistory(const Time& runTime)
{
    // In parallel runTime.path() is the processor directory; write the
    // history beside the case itself so every rank reads the same file
    fileName caseDir(runTime.path());

    if (caseDir.name().find("processor") == 0)
    {
        caseDir = caseDir.path();
    }

    histDir_ = caseDir/"postProcessing";
    mkDir(histDir_);

    if (Pstream::master())
    {
        histPtr_.reset(new OFstream(histDir_/"couplingHistory.dat"));
        *histPtr_<< "# step\tt_start\tdtC\tr_n\tT_wall_start\tq_stag\tT_wall_end"
            << "\tr_l2\tr_linf"
            << "\tr_q_event\tdCentroid\tr_Qdot\tnIter\teventReason" << endl;
    }
}


void Foam::lcchtCoupling::transferSolidToGas
(
    const label solidI,
    const word& solidPatch,
    const label gasI,
    const word& gasPatch,
    const word& fieldName
)
{
    const fvMesh& solidMesh = solvers_[solidI].mesh;
    const fvMesh& gasMesh = solvers_[gasI].mesh;

    const label sPatch = solidMesh.boundary().findIndex(solidPatch);
    const label gPatch = gasMesh.boundary().findIndex(gasPatch);

    if (sPatch < 0 || gPatch < 0)
    {
        FatalErrorInFunction
            << "Cannot find interface patches " << solidPatch
            << " / " << gasPatch
            << exit(FatalError);
    }

    // Interface temperature: the solid's boundary value (evaluated).
    volScalarField& Ts = regionMesh(solvers_, solidI)
        .lookupObjectRef<volScalarField>(fieldName);
    Ts.boundaryFieldRef()[sPatch].evaluate();
    const scalarField Tif = Ts.boundaryField()[sPatch];

    const scalarField Twall =
        mapPatchValues(solidMesh, sPatch, Tif, gasMesh, gPatch, mapK_);

    volScalarField& Tg = regionMesh(solvers_, gasI)
        .lookupObjectRef<volScalarField>(fieldName);

    const label gN = gasMesh.boundary()[gPatch].size();
    if (Twall.size() != gN)
    {
        FatalErrorInFunction
            << "interface temperature field size " << Twall.size()
            << " does not match the gas wall size " << gN
            << exit(FatalError);
    }

    Tg.boundaryFieldRef()[gPatch] == Twall;
}


void Foam::lcchtCoupling::transferGasToSolid
(
    const label gasI,
    const word& gasPatch,
    const label solidI,
    const word& solidPatch,
    const word& fieldName,
    const scalar kSolid,
    const scalarField& qwall
)
{
    const fvMesh& gasMesh = solvers_[gasI].mesh;

    volScalarField& Ts = regionMesh(solvers_, solidI)
        .lookupObjectRef<volScalarField>(fieldName);

    const label gPatch = gasMesh.boundary().findIndex(gasPatch);
    const label sPatch = Ts.mesh().boundary().findIndex(solidPatch);

    if (gPatch < 0 || sPatch < 0)
    {
        FatalErrorInFunction
            << "Cannot find interface patches " << gasPatch
            << " / " << solidPatch
            << exit(FatalError);
    }

    const scalarField qif =
        mapPatchValues(gasMesh, gPatch, qwall, Ts.mesh(), sPatch, mapK_);

    // Neumann condition on the solid: dT/dn = q/k_s, where q is the heat
    // flux into the solid (gasWallHeatFlux is positive into the solid).
    // Prefer the solid's own thermophysicalTransportModel kappaEff on the
    // patch (it may be temperature dependent, e.g. an alumina polynomial);
    // fall back to the scalar regionTime kappa only if none is registered.
    scalarField kPatch(qif.size(), kSolid);
    const HashTable<const thermophysicalTransportModel*> ttmsSolid =
        Ts.mesh().lookupClass<thermophysicalTransportModel>();
    if (ttmsSolid.size())
    {
        kPatch = ttmsSolid.begin()()->kappaEff(sPatch);
    }

    scalarField grad(qif.size());

    forAll(qif, i)
    {
        grad[i] = qif[i]/max(kPatch[i], SMALL);
    }

    fixedGradientFvPatchScalarField& fg =
        refCast<fixedGradientFvPatchScalarField>
        (
            Ts.boundaryFieldRef()[sPatch]
        );

    fg.gradient() = grad;
    fg.evaluate();
}


Foam::lcchtCoupling::gasConvInfo Foam::lcchtCoupling::solveGasToConvergence
(
    Time& runTime,
    const label gasRegion,
    const regionTimeParams& p
)
{
    solver& gas = solvers_[gasRegion];

    const label patchi = gas.mesh.boundary().findIndex(p.patch);

    if (patchi < 0)
    {
        FatalErrorInFunction
            << "Cannot find the interface patch " << p.patch
            << " on region " << gas.mesh.name()
            << exit(FatalError);
    }

    // Remember the physical time.  The gas pseudo-time advances runTime during
    // the inner loop and is rewound afterwards via setTime, which keeps
    // timeIndex monotonic (this keeps ddt/oldTime consistent).
    const scalar tPhys = runTime.value();

    solvers_.setPrefix(gasRegion);

    Info<< nl
        << "### [GAS] quasi-steady inner loop, region " << gas.mesh.name()
        << ", deltaT = " << p.deltaT
        << ", maxIter = " << p.maxIter
        << ", heatFluxTol = " << p.heatFluxTol
        << ", heatFluxNorm = " << p.heatFluxNorm
        << ", heatFluxSmoothK = " << p.heatFluxSmoothK
        << ", heatFluxTreg = " << p.heatFluxTreg
        << ", averageWindow = " << p.averageWindow << nl << endl;

    const labelList gasRegions(1, gasRegion);

    // Phase 1 (paper Sec. III.A): when the gas region runs the localEuler
    // LTS ddtScheme, the per-cell step is set from the local CFL inside
    // shockFluid::setRDeltaT and the global runTime step is only a pseudo-time
    // counter -- it must stay fixed (there is no global CFL cap to grow to,
    // gas.maxDeltaT() returns vGreat in LTS mode).
    const bool gasLTS = fv::localEulerDdt::enabled(gas.mesh);

    // Start from the configured (CFL-stable) step.  In transient mode each
    // iteration the step grows by 20% and is capped by the CFL limit (maxCo)
    // through adjustDeltaT, mirroring setDeltaT.H.
    runTime.setDeltaTNoAdjust(p.deltaT);

    label iter = 0;

    // Flux-based convergence (paper Sec. III.C, step 2): the gas is converged
    // when the interface heat flux stops changing.  The boundary-layer flux
    // oscillates, so the change is measured on the mean over an averaging
    // window (averageWindow iterations) to avoid a false convergence on a
    // single oscillation phase.
    const label nAvg = max(p.averageWindow, label(1));
    const scalarField magSf(gas.mesh.boundary()[patchi].magSf());
    const label nf = gas.mesh.boundary()[patchi].size();

    scalarField qWin(nf, 0);
    scalarField qPrev(nf, 0);
    scalarField qOut(nf, 0);
    scalar flowInPrev = 0;
    scalar flowOutPrev = 0;
    label nInWin = 0;
    bool firstWindow = true;
    bool converged = false;
    scalar rqLast = 0;
    scalar imbalanceLast = 0;

    for (iter = 0; iter < p.maxIter; ++iter)
    {
        gas.preSolve();

        // CFL-limited step: grow by 20% but cap at the gas maxDeltaT()
        // (= maxCo/CoNum*deltaT), mirroring adjustDeltaT for the gas alone.
        // In LTS mode the global step is a fixed pseudo-time counter.
        if (!gasLTS)
        {
            runTime.setDeltaTNoAdjust
            (
                min(1.2*runTime.deltaTValue(), gas.maxDeltaT())
            );
        }

        runTime++;

        while (pimple_.loop())
        {
            pimpleIteration(solvers_, pimple_, gasRegions);
        }

        gas.postSolve();

        const scalarField q(gasWallHeatFlux(gas.mesh, patchi, p.field));
        qWin += q;
        ++nInWin;

        if (nInWin >= nAvg)
        {
            const scalarField qMean(qWin/nInWin);

            // Boundary-flow monitor (no patch names; not a stopping criterion):
            // phi is split into inflow and outflow by its sign over the
            // physical boundary.
            scalar flowIn = 0;
            scalar flowOut = 0;
            boundaryFlow(gas.mesh, flowIn, flowOut);
            const scalar flowNet = flowOut - flowIn;
            const scalar flowImbalance = mag(flowNet)/(flowIn + SMALL);
            imbalanceLast = flowImbalance;

            if (!firstWindow)
            {
                const scalar rqL2 = Foam::sqrt
                (
                    gSum(sqr(qMean - qPrev)*magSf)
                   /(gSum(sqr(qMean)*magSf) + SMALL)
                );

                // Local (Linf) flux-change norm, mirroring the r_n linf
                // sensor: per-face relative change, smoothed over the k
                // nearest interface faces, then the maximum over the patch.
                const scalar qScale = max(gMax(mag(qMean)), SMALL);
                scalarField eps(nf, 0);
                forAll(eps, i)
                {
                    eps[i] = mag(qMean[i] - qPrev[i])
                        /(mag(qPrev[i]) + p.heatFluxTreg*qScale);
                }
                const scalarField epsSmooth =
                    (p.heatFluxSmoothK > 1)
                  ? smoothPatchValues
                    (
                        gas.mesh,
                        patchi,
                        eps,
                        p.heatFluxSmoothK
                    )
                  : eps;
                const scalar rqLinf = gMax(epsSmooth);
                const scalar rq =
                    (p.heatFluxNorm == "linf") ? rqLinf : rqL2;
                rqLast = rq;

                const scalar rFlow = Foam::sqrt
                (
                    (sqr(flowIn - flowInPrev) + sqr(flowOut - flowOutPrev))
                   /(sqr(flowIn) + sqr(flowOut) + SMALL)
                );

                Info<< "    [GAS] iter " << iter
                    << ", averaged |q| integral = " << gSum(magSf*qMean)
                    << ", r_q = " << rq
                    << " (l2=" << rqL2 << ", linf=" << rqLinf << ")"
                    << ", flowIn = " << flowIn
                    << ", flowOut = " << flowOut
                    << ", net = " << flowNet
                    << ", imbalance = " << flowImbalance
                    << ", r_flow = " << rFlow << endl;

                if (rq < p.heatFluxTol)
                {
                    qOut = qMean;
                    converged = true;
                    ++iter;
                    break;
                }
            }
            else
            {
                Info<< "    [GAS] iter " << iter
                    << ", window 1 (q baseline)"
                    << ", flowIn = " << flowIn
                    << ", flowOut = " << flowOut
                    << ", net = " << flowNet
                    << ", imbalance = " << flowImbalance << endl;
            }

            flowInPrev = flowIn;
            flowOutPrev = flowOut;
            qPrev = qMean;
            qOut = qMean;
            qWin = 0;
            nInWin = 0;
            firstWindow = false;
        }
        else if (iter % 100 == 0)
        {
            scalar flowIn = 0;
            scalar flowOut = 0;
            boundaryFlow(gas.mesh, flowIn, flowOut);

            Info<< "    [GAS] iter " << iter
                << ", pseudo-time " << runTime.value() - tPhys
                << ", interface |q| integral = "
                << interfaceHeatFlux(gas.mesh, patchi, p.field)
                << ", flowIn = " << flowIn
                << ", flowOut = " << flowOut
                << ", net = " << (flowOut - flowIn) << endl;
        }
    }

    if (!converged)
    {
        if (nInWin > 0)
        {
            qOut = qWin/nInWin;
        }

        WarningInFunction
            << "Region " << gas.mesh.name()
            << " did not reach heatFluxTol " << p.heatFluxTol
            << " within " << p.maxIter << " inner iterations" << nl << endl;
    }

    // Rewind the physical time value only (timeIndex stays monotonic).
    runTime.setTime(tPhys, runTime.timeIndex());

    Info<< "### [GAS] region " << gas.mesh.name()
        << " completed in " << iter << " inner iterations"
        << (converged ? " (converged on the interface flux)" : " (maxIter)")
        << ", heatFluxTol = " << p.heatFluxTol
        << ", averaging window = " << nAvg << " iterations" << nl << endl;

    solvers_.setGlobalPrefix();

    gasConvInfo info;
    info.qOut = qOut;
    info.converged = converged;
    info.nIter = iter;
    info.rqLast = rqLast;
    info.imbalance = imbalanceLast;

    return info;
}


void Foam::lcchtCoupling::advanceSolid(Time& runTime, const scalar dtC)
{
    const label nSub = max(1, label(ceil(dtC/solidDeltaTMax_ - 1e-6)));
    const scalar subDt = dtC/nSub;

    // The gas pseudo-time loop rewinds runTime but leaves its deltaT at the
    // gas value; restore the solid sub-step here so runTime++ advances the
    // physical time by exactly subDt.
    runTime.setDeltaTNoAdjust(subDt);

    Info<< nl
        << "=== [SOLID] will advance global time by " << dtC << " = "
        << nSub << " sub-step(s) of " << subDt << nl << endl;

    const labelList& activeRegions = dualMode_ ? solidRegions_ : allRegions_;

    for (label sub = 0; sub < nSub; ++sub)
    {
        forAll(activeRegions, i)
        {
            solvers_[activeRegions[i]].preSolve();
        }

        solvers_.setGlobalPrefix();

        runTime++;

        Info<< "### [SOLID] sub-step " << (sub + 1) << '/' << nSub
            << ", Time = " << runTime.userTimeName() << nl << endl;

        while (pimple_.loop())
        {
            pimpleIteration(solvers_, pimple_, activeRegions);
        }

        forAll(activeRegions, i)
        {
            solvers_[activeRegions[i]].postSolve();
        }

        solvers_.setGlobalPrefix();

        runTime.write();
    }
}


void Foam::lcchtCoupling::updateCouplingStep(const scalar rN)
{
    if (!adaptive_)
    {
        return;
    }

    const scalar rSafe = max(rN, SMALL);
    scalar factor = 1.0;

    if (couplStep_ == 0)
    {
        // n = 1: Ki only
        factor = Foam::pow(TOL_/rSafe, Ki_);
    }
    else if (couplStep_ == 1)
    {
        // n = 2: Kp + Ki
        factor = Foam::pow(rNm1_/rSafe, Kp_)
                *Foam::pow(TOL_/rSafe, Ki_);
    }
    else
    {
        // n >= 3: full PID
        factor =
            Foam::pow(rNm1_/rSafe, Kp_)
           *Foam::pow(TOL_/rSafe, Ki_)
           *Foam::pow(sqr(rNm1_)/(rSafe*rNm2_ + SMALL), Kd_);
    }

    factor = min(max(factor, mMin_), mMax_);
    dtC_ = min(max(dtC_*factor, dtMin_), dtMax_);

    Info<< "  [COUPLING] n=" << (couplStep_ + 1)
        << "  r_n=" << rN
        << "  factor=" << factor
        << "  dtC(next)=" << dtC_ << endl;
}


void Foam::lcchtCoupling::updateCouplingStepGas(const scalar rQ)
{
    if (!qPid_ || rQ <= SMALL)
    {
        return;
    }

    const scalar rSafe = max(rQ, SMALL);
    scalar factor = 1.0;

    if (qPidCount_ == 0)
    {
        // first valid gas-side measurement: Ki only
        factor = Foam::pow(qTol_/rSafe, qKi_);
    }
    else if (qPidCount_ == 1)
    {
        // second measurement: Kp + Ki
        factor = Foam::pow(qNm1_/rSafe, qKp_)
               * Foam::pow(qTol_/rSafe, qKi_);
    }
    else
    {
        // n >= 3: full PID on the gas-side flux rate
        factor =
            Foam::pow(qNm1_/rSafe, qKp_)
           *Foam::pow(qTol_/rSafe, qKi_)
           *Foam::pow(sqr(qNm1_)/(rSafe*qNm2_ + SMALL), qKd_);
    }

    const bool inDeadband =
        qPidDeadband_ > 0
     && mag(rSafe/qTol_ - 1.0) <= qPidDeadband_;
    if (inDeadband)
    {
        factor = 1.0;
    }

    factor = min(max(factor, mMin_), mMax_);
    if (qPidSlew_ > 1.0)
    {
        factor = min(max(factor, 1.0/qPidSlew_), qPidSlew_);
    }

    // r_q is evaluated at the start of this step (after the gas solve) and
    // describes the change caused by the previous solid step, whose length is
    // dtCUsedLast_. This update runs before the solid is advanced, so the new
    // step h_n = h_{n-1} F(r_q^n) is applied in this very step: the controller
    // reacts to the flux change without a one-step lag.
    const scalar dtCBase = (dtCUsedLast_ > 0) ? dtCUsedLast_ : dtC_;
    dtC_ = min(max(dtCBase*factor, qPidDtMin_), dtMax_);
    if (qPidQuant_ > 0)
    {
        dtC_ = max(qPidQuant_*std::round(dtC_/qPidQuant_), qPidQuant_);
        dtC_ = min(dtC_, dtMax_);
    }
    dtC_ = min(max(dtC_, qPidDtMin_), dtMax_);

    Info<< "  [Q_PID] n=" << (couplStep_ + 1)
        << "  r_q=" << rQ
        << "  r_q_pid=" << rQ
        << "  qTol=" << qTol_
        << "  factor=" << factor
        << "  deadband=" << (inDeadband ? "yes" : "no")
        << "  dtC(base)=" << dtCBase
        << "  dtC(next)=" << dtC_ << endl;

    qNm2_ = qNm1_;
    qNm1_ = rSafe;
    ++qPidCount_;
}


scalar Foam::lcchtCoupling::fluxJumpEvent
(
    const label gasI,
    const label patchi,
    const scalarField& q
)
{
    if (!eventDetector_ && !qPid_)
    {
        return 0;
    }

    const fvMesh& mesh = solvers_[gasI].mesh;
    scalarField& qPrev = qPrev_[gasI];

    // Observable for the controller: the solver's interfacial wall flux.
    const scalarField& qS = q;

    // A per-region flag (not a per-rank size test): ranks whose slice of the
    // interface patch is empty have q.size() == qPrev.size() == 0, and must
    // still take the same branch as the ranks that own faces, otherwise the
    // collective gather in smoothPatchValues deadlocks/reads garbage.
    if (!qPrevValid_[gasI])
    {
        qPrev = qS;
        qPrevValid_[gasI] = true;
        return 0;
    }

    // Per-face relative flux change, normalized by the current flux scale so
    // the detector is dimensionless; qJumpTreg keeps near-zero faces finite.
    const scalar qScale = max(gMax(mag(qS)), SMALL);
    scalarField eps(qS.size(), 0);

    forAll(eps, i)
    {
        eps[i] = mag(qS[i] - qPrev[i])/(mag(qPrev[i]) + qJumpTreg_*qScale);
    }

    scalar rQ = 0;
    if (qNorm_ == "l2")
    {
        // Area-weighted L2 of the per-face relative change: same norm as the
        // gas-side convergence criterion (heatFluxNorm l2), without the
        // single-face spikes of the local maximum.
        const scalarField& magSf = mesh.boundary()[patchi].magSf();
        if (magSf.size() != eps.size())
        {
            FatalErrorInFunction
                << "Patch " << patchi << " magSf size " << magSf.size()
                << " differs from q size " << eps.size()
                << exit(FatalError);
        }
        const scalar area = gSum(magSf);
        rQ = Foam::sqrt(gSum(sqr(eps)*magSf)/(area + SMALL));
    }
    else
    {
        const scalarField epsSmooth =
            (qJumpSmoothK_ > 1)
          ? smoothPatchValues(mesh, patchi, eps, qJumpSmoothK_)
          : eps;

        rQ = gMax(epsSmooth);
    }
    qPrev = qS;

    Info<< "  [FLUX_EVENT] region " << mesh.name()
        << "  r_q = " << rQ
        << "  qScale = " << qScale << endl;

    return rQ;
}


Foam::lcchtCoupling::eventSignals Foam::lcchtCoupling::combineEvent
(
    const gasConvInfo& ci,
    const label gasI,
    const label patchi
)
{
    eventSignals es;
    es.rQ = fluxJumpEvent(gasI, patchi, ci.qOut);
    es.nIter = ci.nIter;
    es.converged = ci.converged;

    if (!eventDetector_)
    {
        return es;
    }

    const fvMesh& mesh = solvers_[gasI].mesh;

    // Global relocation signal: area-weighted centroid of |q| on the interface
    const vector qC = patchFluxCentroid(mesh, patchi, ci.qOut);

    if (qCentroidPrevValid_[gasI])
    {
        es.dCentroid =
            mag(qC - qCentroidPrev_[gasI])/max(qJumpLchar_, SMALL);
    }
    qCentroidPrev_[gasI] = qC;
    qCentroidPrevValid_[gasI] = true;

    // Optional reacting-flow signal: integral of Qdot and its centroid
    if (mesh.foundObject<volScalarField>("Qdot"))
    {
        const volScalarField& Qdot =
            mesh.lookupObject<volScalarField>("Qdot");

        scalar qdot = 0;
        vector qdotMoment(Zero);

        forAll(Qdot, cellI)
        {
            const scalar w = Qdot[cellI]*mesh.V()[cellI];
            qdot += w;
            qdotMoment += w*mesh.C()[cellI];
        }

        reduce(qdot, sumOp<scalar>());
        reduce(qdotMoment, sumOp<vector>());

        const vector qdotC = qdotMoment/(qdot + SMALL);

        if
        (
            qdotPrevValid_[gasI]
         && mag(qdotPrev_[gasI]) > SMALL
         && mag(qdot) > SMALL
        )
        {
            es.rQdot =
                mag(qdot - qdotPrev_[gasI])
               /(mag(qdotPrev_[gasI]) + SMALL);
            es.dQdotCentroid =
                mag(qdotC - qdotCentroidPrev_[gasI])
               /max(qJumpLchar_, SMALL);
        }

        // A zero Qdot (e.g. a stale/empty field at restart) must not poison
        // the next step's relative change or centroid.
        if (mag(qdot) > SMALL)
        {
            qdotPrev_[gasI] = qdot;
            qdotCentroidPrev_[gasI] = qdotC;
            qdotPrevValid_[gasI] = true;
        }
        else
        {
            qdotPrevValid_[gasI] = false;
        }
    }

    // Inner-loop health: non-convergence and step-to-step iteration spike
    const scalar iterRatio =
        (nIterPrev_[gasI] > 0)
      ? scalar(ci.nIter)/scalar(nIterPrev_[gasI])
      : 1;
    nIterPrev_[gasI] = ci.nIter;

    // Trigger precedence: broke > local jump > relocation > heat release > iters
    if (!ci.converged)
    {
        es.triggered = true;
        es.reason = "gas-not-converged";
    }
    else if (es.rQ > qJumpTol_)
    {
        es.triggered = true;
        es.reason = "flux-jump";
    }
    else if (es.dCentroid > qJumpCentroidTol_)
    {
        es.triggered = true;
        es.reason = "flux-relocation";
    }
    else if
    (
        es.rQdot > qJumpQdotTol_
     || es.dQdotCentroid > qJumpCentroidTol_
    )
    {
        es.triggered = true;
        es.reason = "heat-release-relocation";
    }
    else if (iterRatio > qJumpIterTol_)
    {
        es.triggered = true;
        es.reason = "iter-spike";
    }

    Info<< "  [EVENT_SIGNALS] region " << mesh.name()
        << "  r_q = " << es.rQ
        << "  dCentroid/L = " << es.dCentroid
        << "  r_Qdot = " << es.rQdot
        << "  dQdotCentroid/L = " << es.dQdotCentroid
        << "  nIter = " << ci.nIter
        << " (ratio " << iterRatio << ")"
        << "  converged = " << (ci.converged ? "yes" : "no")
        << "  triggered = " << (es.triggered ? "yes" : "no")
        << " (" << es.reason << ")" << endl;

    return es;
}


void Foam::lcchtCoupling::writeHistory
(
    const scalar tStart,
    const scalar dtCUsed,
    const scalar rN,
    const scalar TwallStart,
    const scalar qStag,
    const scalar Tstag,
    const scalar rL2,
    const scalar rLinf,
    const scalar rQEvent,
    const scalar dCentroidEvent,
    const scalar rQdotEvent,
    const label nIterEvent,
    const word& eventReason
)
{
    if (Pstream::master())
    {
        *histPtr_<< couplStep_ << '\t' << tStart << '\t' << dtCUsed << '\t'
            << rN << '\t' << TwallStart << '\t' << qStag << '\t'
            << Tstag << '\t' << rL2 << '\t' << rLinf << '\t'
            << rQEvent << '\t' << dCentroidEvent << '\t'
            << rQdotEvent << '\t' << nIterEvent << '\t'
            << eventReason << endl;
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::lcchtCoupling::run(Time& runTime)
{
    return pimple_.run(runTime);
}


void Foam::lcchtCoupling::step(Time& runTime)
{
    dtC_ = min(max(dtC_, dtMin_), dtMax_);

    // Do not overrun the end time with the last (adaptive) step
    const scalar tRemain = runTime.endTime().value() - runTime.value();

    if (tRemain > 0 && dtC_ > tRemain)
    {
        dtC_ = tRemain;
    }

    const scalar tStart = runTime.value();

    Info<< nl
        << "=== OUTER COUPLING STEP " << couplStep_ << nl << endl;

    scalar qStag = 0;
    scalar rQEvent = 0;
    scalar dCentroidEvent = 0;
    scalar rQdotEvent = 0;
    label nIterEvent = 0;
    bool eventTriggered = false;
    word eventReason("none");

    // --- Quasi-steady (gas) region: Dirichlet T from the solid, then iterate
    //     to convergence, then hand the Neumann flux back ---
    //
    // Two-pass coupling: when twoPass is enabled, the coupling interval is
    // split into two halves.  The gas is re-solved at the midpoint wall
    // temperature and the solid flux is refreshed for the second half, so the
    // whole interval is not advanced with a flux frozen at the old wall
    // temperature.  The event detector only runs on the first pass, keeping
    // qPrev_ updated once per coupling step.
    const bool twoPassActive =
        twoPass_ && dualMode_ && !solidRegions_.empty()
     && !gasRegions_.empty();

    // One gas pass: T solid -> gas, solve to convergence, optional event
    // detection, then optionally flux gas -> solid.  The converged interface
    // flux of every gas region is also returned in qStore so a higher-order
    // two-pass scheme can re-apply (or average) it after restoring the solid.
    auto applyFluxField =
        [&](const label gi, const scalarField& qf)
        {
            const label gasI = gasRegions_[gi];
            const regionTimeParams& gp = rtParams_[gasI];
            const label solidI = regionIndex(solvers_, gp.coupledRegion);

            transferGasToSolid
            (
                gasI, gp.patch, solidI, gp.coupledPatch, gp.field,
                rtParams_[solidI].kappa, qf
            );
        };

    auto gasPass =
        [&](const bool doEvent, List<scalarField>& qStore) -> scalar
    {
        scalar qStagPass = 0;

        forAll(gasRegions_, gi)
        {
            const label gasI = gasRegions_[gi];
            const regionTimeParams& gp = rtParams_[gasI];

            const label solidI = regionIndex(solvers_, gp.coupledRegion);

            if (solidI < 0)
            {
                FatalErrorInFunction
                    << "Gas region " << solvers_[gasI].mesh.name()
                    << " has no valid coupledRegion ("
                    << gp.coupledRegion << ")" << exit(FatalError);
            }

            const label gasPatchI =
                solvers_[gasI].mesh.boundary().findIndex(gp.patch);

            // 1) T: solid -> gas (Dirichlet)
            transferSolidToGas
            (
                solidI, gp.coupledPatch,
                gasI, gp.patch, gp.field
            );

            // 2) gas to quasi-steady convergence
            const gasConvInfo gasInfo =
                solveGasToConvergence(runTime, gasI, gp);
            const scalarField& qwall = gasInfo.qOut;

            if (qStore.size())
            {
                qStore[gi] = qwall;
            }

            // 2b) combined gas-side event detector (first pass only)
            if (doEvent)
            {
                if ((eventDetector_ || qPid_) && gasPatchI >= 0)
                {
                    const eventSignals es =
                        combineEvent(gasInfo, gasI, gasPatchI);

                    rQEvent = max(rQEvent, es.rQ);
                    dCentroidEvent = max(dCentroidEvent, es.dCentroid);
                    rQdotEvent =
                        max(rQdotEvent, max(es.rQdot, es.dQdotCentroid));
                    nIterEvent = max(nIterEvent, es.nIter);

                    if (es.triggered)
                    {
                        eventTriggered = true;

                        if (eventReason == "none")
                        {
                            eventReason = es.reason;
                        }
                    }
                }
            }

            // 3) q: gas -> solid (Neumann transfer)
            applyFluxField(gi, qwall);

            qStagPass = max(qStagPass, gMax(qwall));
        }

        return qStagPass;
    };

    // Interface temperature at the start of the step (T_{n-1}): capture it
    // before any solid advance so r_n compares against the true start.
    scalarField Tstart;

    if (dualMode_ && !solidRegions_.empty())
    {
        const label solidI = solidRegions_[0];
        const regionTimeParams& sp = rtParams_[solidI];
        const fvMesh& sm = solvers_[solidI].mesh;
        const label sPatch = sm.boundary().findIndex(sp.coupledPatch);

        if (sPatch >= 0)
        {
            volScalarField& Ts = regionMesh(solvers_, solidI)
                .lookupObjectRef<volScalarField>(sp.field);
            fvPatchScalarField& Tbf = Ts.boundaryFieldRef()[sPatch];
            Tbf.evaluate();
            Tstart = Tbf;
        }
    }

    // gMax is a collective: it must be posted by every rank, including those
    // whose slice of the interface patch is empty (gMax of an empty field
    // reduces -GREAT).  Gating it on Tstart.size() left the ranks with faces
    // waiting for a reduce the empty ranks never posted, which is what
    // MPI_ERR_TRUNCATE reported for a radially split mesh.
    const scalar TwallStart = gMax(Tstart);

    // --- Gas solve at the start of the step (first pass) ---
    // The first pass is the only one used by the gas-side controller and the
    // event detector.  For two-pass, the second pass follows the first solid
    // half-step.
    List<scalarField> q1(gasRegions_.size());
    List<scalarField> q2(gasRegions_.size());
    qStag = gasPass(true, q1);

    // --- Gas-side controller (qPid) and event detector act BEFORE the solid
    //     is advanced.  r_q just computed reflects the previous solid step
    //     (dtCUsedLast_), so the new step h_n = h_{n-1} F(r_q^n) is applied in
    //     this very step (no one-step reaction lag). ---
    if (qPid_)
    {
        updateCouplingStepGas(rQEvent);
    }

    if (eventDetector_)
    {
        if (eventTriggered)
        {
            eventHoldLeft_ = max(qJumpHold_, label(0));
        }

        if (eventTriggered || eventHoldLeft_ > 0)
        {
            const scalar dtCPID = dtC_;
            dtC_ = min(dtC_, max(dtMin_, qJumpDt_));
            Info<< "  [EVENT] reason = "
                << (eventTriggered ? eventReason : word("hold"))
                << "  r_q = " << rQEvent
                << "  dCentroid/L = " << dCentroidEvent
                << "  r_Qdot = " << rQdotEvent
                << "  nIter = " << nIterEvent
                << "  holdLeft = " << eventHoldLeft_
                << " : dtC " << dtCPID << " -> " << dtC_ << endl;
        }

        if (eventHoldLeft_ > 0)
        {
            --eventHoldLeft_;
        }
    }

    // Re-clamp the newly chosen step and do not overrun the end time.
    dtC_ = min(max(dtC_, dtMin_), dtMax_);
    const scalar tRemainNow = runTime.endTime().value() - runTime.value();
    if (tRemainNow > 0 && dtC_ > tRemainNow)
    {
        dtC_ = tRemainNow;
    }

    const scalar dtCUsed = dtC_;

    // --- Transient (solid) regions: advance the physical time ---
    if (twoPassActive)
    {
        // Split scheme (order 1): q1 over [0, dt/2], q2 over [dt/2, dt].
        advanceSolid(runTime, 0.5*dtCUsed);
        qStag = gasPass(false, q2);
        advanceSolid(runTime, 0.5*dtCUsed);
    }
    else
    {
        advanceSolid(runTime, dtCUsed);
    }

    // ---- Interface change r_n (Eq. 13) and the PID update (Eq. 12) ----
    scalar rN = 0;
    scalar rL2 = 0;
    scalar rLinf = 0;
    scalar Tstag = 0;

    if (dualMode_ && solidRegions_.size())
    {
        const label solidI = solidRegions_[0];
        const regionTimeParams& sp = rtParams_[solidI];
        const fvMesh& sm = solvers_[solidI].mesh;
        const label sPatch = sm.boundary().findIndex(sp.coupledPatch);

        if (sPatch >= 0)
        {
            volScalarField& Ts = regionMesh(solvers_, solidI)
                .lookupObjectRef<volScalarField>(sp.field);
            fvPatchScalarField& Tbf = Ts.boundaryFieldRef()[sPatch];
            Tbf.evaluate();
            const scalarField Tn(Tbf);

            const scalarField magSf = sm.boundary()[sPatch].magSf();

            // Zhang Eq. (13): area-weighted L2 over the whole interface
            const scalar num = gSum(sqr(Tn - Tstart)*magSf);
            const scalar den = gSum(sqr(Tn)*magSf);
            rL2 = Foam::sqrt(num/(den + SMALL));

            // Path A: per-face relative change, smoothed over the nearest
            // interface faces, then the maximum over the whole interface.
            // The smoothing removes single-face noise; a coherent heated
            // region (e.g. a flame landing on a ball) survives.
            scalarField eps(Tn.size(), 0);

            forAll(eps, i)
            {
                eps[i] = mag(Tn[i] - Tstart[i])/(mag(Tn[i]) + rTreg_);
            }

            const scalarField epsSmooth =
                (rSmoothK_ > 1)
              ? smoothPatchValues(sm, sPatch, eps, rSmoothK_)
              : eps;

            rLinf = gMax(epsSmooth);

            rN = (rNorm_ == "linf") ? rLinf : rL2;
            Tstag = gMax(Tn);

            Info<< "  [R_N] r_l2 = " << rL2
                << "  r_linf = " << rLinf
                << "  used = " << rNorm_
                << "  rSmoothK = " << rSmoothK_ << endl;

            if (!qPid_)
            {
                // Solid-side PID: r_n is measured after the solid advance
                // (Tstart -> Tn), so the step just used is its base.
                updateCouplingStep(rN);
            }

            rNm2_ = rNm1_;
            rNm1_ = rN;
        }
    }

    // The step actually applied here produced r_q at the start of the next
    // step: it is the base for the next qPid update.
    dtCUsedLast_ = dtCUsed;

    writeHistory
    (
        tStart, dtCUsed, rN, TwallStart, qStag, Tstag, rL2, rLinf,
        rQEvent, dCentroidEvent, rQdotEvent, nIterEvent, eventReason
    );

    Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
        << nl << endl;

    ++couplStep_;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
