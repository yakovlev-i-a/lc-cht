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

Class
    Foam::lcchtCoupling

Description
    Time-adaptive, loosely coupled conjugate heat transfer (LC-CHT) driver for
    partitioned multi-region cases, following

        Zhang, Chen, Liu, J. Thermophysics and Heat Transfer,
        28(4):635-646, 2014, DOI 10.2514/1.T4278.

    The class owns the coupling logic only: one coupling step transfers the
    interface temperature to the quasi-steady region (Dirichlet), advances that
    region to a pseudo-steady state, hands the interface heat flux back
    (Neumann), advances the transient region over the coupling interval, and
    chooses the next interval from the interface change r_n (Eq. 13) through the
    PID controller (Eqs. 12, 14).

    The application is expected to be thin:

    \verbatim
        regionSolvers solvers(runTime);
        pimpleMultiRegionControl pimple(runTime, solvers);
        lcchtCoupling coupling(runTime, solvers, pimple);

        while (coupling.run(runTime))
        {
            coupling.step(runTime);
        }
    \endverbatim

    Configuration is read from \c controlDict: the per-region \c regionTime
    dictionary (mode, deltaT, interval, pseudoTime, maxIter, patch, field,
    coupledRegion, coupledPatch, kappa) and the top-level adaptive parameters
    (adaptive, TOL, Kp, Ki, Kd, dtMin, dtMax, mMin, mMax, mapK).  The r_n
    sensor is selected by \c rNorm: \c l2 (Zhang Eq. 13, the default) or
    \c linf (the smoothed local maximum of the per-face relative change,
    configured by \c rSmoothK and \c rTreg).

SourceFiles
    lcchtCoupling.C

\*---------------------------------------------------------------------------*/

#ifndef lcchtCoupling_H
#define lcchtCoupling_H

#include "regionSolvers.H"
#include "pimpleMultiRegionControl.H"
#include "OFstream.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class lcchtCoupling Declaration
\*---------------------------------------------------------------------------*/

class lcchtCoupling
{
    public:

        //- Per-region control parameters (the regionTime dictionary)
        struct regionTimeParams
        {
            word    mode;           // transient | quasiSteady
            scalar  deltaT;         // gas pseudo step / solid sub-step
            scalar  interval;       // initial coupling interval
            scalar  pseudoTime;     // target gas pseudo-time per coupling step
            scalar  heatFluxTol;    // gas flux-change tolerance
            word    heatFluxNorm;   // l2 | linf norm for gas flux change
            label   heatFluxSmoothK;// nearest faces for linf smoothing
            scalar  heatFluxTreg;   // regularization for linf relative flux
            label   maxIter;        // max inner iterations of the quasi-steady
            label   averageWindow;  // iterations per flux-averaging window
            word    patch;          // interface patch on this region
            word    field;          // temperature field name
            word    coupledRegion;  // region this one couples to
            word    coupledPatch;   // interface patch on the coupled region
            scalar  kappa;          // solid thermal conductivity
        };


    private:

        // Private Data

            //- Region solvers
            regionSolvers& solvers_;

            //- Multi-region PIMPLE control
            pimpleMultiRegionControl& pimple_;

            //- Per-region controls, indexed like the solvers
            List<regionTimeParams> rtParams_;

            //- Region classification
            labelList gasRegions_;
            labelList solidRegions_;
            labelList allRegions_;
            bool dualMode_;

            //- Coupling step control (Eqs. 12-14)
            bool adaptive_;
            scalar TOL_;
            scalar Kp_;
            scalar Ki_;
            scalar Kd_;
            scalar dtMin_;
            scalar dtMax_;
            scalar mMin_;
            scalar mMax_;
            label mapK_;

            //- r_n criterion: "l2" (Zhang Eq. 13) or "linf" (smoothed local
            //  maximum of the per-face relative change)
            word rNorm_;

            //- Number of nearest interface faces averaged by the linf smoothing
            label rSmoothK_;

            //- Temperature floor [K] in the per-face relative change
            scalar rTreg_;

            //- Gas-side secondary event detector: local smoothed relative jump
            //  of the converged interface heat flux between coupling steps
            bool eventDetector_;
            scalar qJumpTol_;
            scalar qJumpTreg_;
            scalar qJumpDt_;
            label qJumpSmoothK_;
            List<scalarField> qPrev_;
            boolList qPrevValid_;

            //- Combined event criterion: global flux-centroid shift and
            //  inner-loop health (in addition to the local flux jump)
            scalar qJumpCentroidTol_;
            scalar qJumpLchar_;
            scalar qJumpQdotTol_;
            scalar qJumpIterTol_;
            label qJumpHold_;

            //- Target of the gas-side flux-rate signal r_q (qPid)
            scalar qTol_;

            //- Gas-side multiplicative PID prototype: r_q is driven to qTol
            //  like r_n is driven to TOL, but the controller is allowed to
            //  grow and shrink the step. It replaces the solid-side PID when
            //  enabled. qPidDtMin is the floor of the gas-PID step;
            //  dtCUsedLast_ holds the previous solid step, i.e. the step that
            //  produced r_q at the start of the current step. The update runs
            //  before the solid advance, so the new step is applied in-step.
            //- Norm of the gas-side flux-rate signal r_q: "linf" (smoothed
            //  local maximum, default) or "l2" (area-weighted relative change)
            word qNorm_;

            bool qPid_;
            scalar qKp_;
            scalar qKi_;
            scalar qKd_;
            scalar qPidDtMin_;
            scalar qNm1_;
            scalar qNm2_;
            label qPidCount_;
            //- qPid deadband: do not change the factor while
            //  |r_q/qTol - 1| <= qPidDeadband (0 disables)
            scalar qPidDeadband_;
            //- qPid slew-rate cap: the per-step factor is limited to
            //  [1/qPidSlew, qPidSlew] (1 disables)
            scalar qPidSlew_;
            //- qPid quantization of dtC to multiples of qPidQuant (0 disables)
            scalar qPidQuant_;
            scalar dtCUsedLast_;

            //- Per-gas-region previous-step state of the combined detector
            List<vector> qCentroidPrev_;
            boolList qCentroidPrevValid_;
            List<scalar> qdotPrev_;
            boolList qdotPrevValid_;
            List<vector> qdotCentroidPrev_;
            List<label> nIterPrev_;
            label eventHoldLeft_;

            //- Two-pass coupling: re-solve the gas at the midpoint wall
            //  temperature and refresh the solid flux for the second half of
            //  the coupling interval (removes part of the loose-coupling lag)
            bool twoPass_;

            //- State
            scalar solidDeltaTMax_;
            scalar dtC_;
            scalar rNm1_;
            scalar rNm2_;
            label couplStep_;

            //- Coupling-step history
            autoPtr<OFstream> histPtr_;
            fileName histDir_;

            //- Metadata returned by the quasi-steady gas inner loop
            struct gasConvInfo
            {
                scalarField qOut;
                bool converged;
                label nIter;
                scalar rqLast;
                scalar imbalance;

                gasConvInfo()
                :
                    qOut(),
                    converged(false),
                    nIter(0),
                    rqLast(0),
                    imbalance(0)
                {}
            };

            //- Combined gas-side event signals for one coupling step
            struct eventSignals
            {
                scalar rQ;
                scalar dCentroid;
                scalar rQdot;
                scalar dQdotCentroid;
                label nIter;
                bool converged;
                bool triggered;
                word reason;

                eventSignals()
                :
                    rQ(0),
                    dCentroid(0),
                    rQdot(0),
                    dQdotCentroid(0),
                    nIter(0),
                    converged(true),
                    triggered(false),
                    reason("none")
                {}
            };


        // Private Member Functions

            //- Read the regionTime dictionary
            void readRegionTimeParams(const Time& runTime);

            //- Classify the regions into quasi-steady and transient
            void classifyRegions();

            //- Open the coupling-step history file beside the case
            void openHistory(const Time& runTime);

            //- Transfer the interface temperature, solid -> gas (Dirichlet)
            void transferSolidToGas
            (
                const label solidI,
                const word& solidPatch,
                const label gasI,
                const word& gasPatch,
                const word& fieldName
            );

            //- Transfer the interface heat flux, gas -> solid (Neumann)
            void transferGasToSolid
            (
                const label gasI,
                const word& gasPatch,
                const label solidI,
                const word& solidPatch,
                const word& fieldName,
                const scalar kSolid,
                const scalarField& qwall
            );

            //- Advance the quasi-steady region and return the time-averaged
            //  interface heat flux together with the inner-loop metadata
            gasConvInfo solveGasToConvergence
            (
                Time& runTime,
                const label gasRegion,
                const regionTimeParams& p
            );

            //- Advance the transient regions over one coupling interval
            void advanceSolid(Time& runTime, const scalar dtC);

            //- Update the coupling step from r_n (Eqs. 12, 14)
            void updateCouplingStep(const scalar rN);

            //- Gas-side PID prototype: update the coupling step from r_q
            void updateCouplingStepGas(const scalar rQ);

            //- Gas-side flux-jump detector: smoothed local relative change of
            //  the interface flux between consecutive coupling steps
            scalar fluxJumpEvent
            (
                const label gasI,
                const label patchi,
                const scalarField& q
            );

            //- Combine the local flux jump with the global flux-centroid shift,
            //  the optional heat-release field and the inner-loop health flag
            eventSignals combineEvent
            (
                const gasConvInfo& ci,
                const label gasI,
                const label patchi
            );

            //- Write one row of the coupling history
            void writeHistory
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
            );


    public:

    // Constructors

        //- Construct from the region solvers and the multi-region control
        lcchtCoupling
        (
            Time& runTime,
            regionSolvers& solvers,
            pimpleMultiRegionControl& pimple
        );

        //- Disallow default bitwise copy construction
        lcchtCoupling(const lcchtCoupling&) = delete;


    //- Destructor
    ~lcchtCoupling();


    // Member Functions

        //- Return false when the end time is reached
        bool run(Time& runTime);

        //- Perform one coupling step
        void step(Time& runTime);

        //- Return the current coupling step interval
        scalar dtC() const
        {
            return dtC_;
        }


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const lcchtCoupling&) = delete;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
