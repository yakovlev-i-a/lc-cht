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

Application
    foamMultiRunLCCHT

Description
    Driver for the time-adaptive, loosely coupled conjugate heat transfer
    (LC-CHT) solver of

        Zhang, Chen, Liu, J. Thermophysics and Heat Transfer,
        28(4):635-646, 2014, DOI 10.2514/1.T4278.

    The coupling itself lives in Foam::lcchtCoupling (lcchtCoupling.H); this
    application only creates the region solvers and the multi-region control
    and runs the coupling loop.  Configuration is the \c regionTime dictionary
    plus the top-level adaptive entries (adaptive, TOL, Kp, Ki, Kd, dtMin,
    dtMax, mMin, mMax, mapK) in \c controlDict.

Usage
    \b foamMultiRunLCCHT [OPTION]

      - \par -libs '(\"lib1.so\" ... \"libN.so\")'
        Specify the additional libraries loaded

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "regionSolvers.H"
#include "pimpleMultiRegionControl.H"
#include "lcchtCoupling.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"

    // Create the region meshes and solvers
    regionSolvers solvers(runTime);

    // Create the outer PIMPLE loop and control structure
    pimpleMultiRegionControl pimple(runTime, solvers);

    // The loosely coupled CHT driver (reads the coupling parameters)
    lcchtCoupling coupling(runTime, solvers, pimple);

    solvers.setGlobalPrefix();

    Info<< nl << "Starting time loop\n" << endl;

    while (coupling.run(runTime))
    {
        coupling.step(runTime);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
