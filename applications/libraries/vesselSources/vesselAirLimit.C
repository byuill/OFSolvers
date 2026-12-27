/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

\*---------------------------------------------------------------------------*/
#include "vesselAirLimit.H"
#include "fvMatrices.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(vesselAirLimit, 0);
    addToRunTimeSelectionTable(option, vesselAirLimit, dictionary);
}
}

Foam::fv::vesselAirLimit::vesselAirLimit
(
    const word& name,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    cellSetOption(name, modelType, dict, mesh)
{
    read(dict);
    fieldNames_.setSize(1, "U");
    applied_.setSize(1, false);
}

bool Foam::fv::vesselAirLimit::read(const dictionary& dict)
{
    if (!cellSetOption::read(dict)) return false;
    coeffs_.readEntry("maxSpeed", maxSpeed_);
    if (maxSpeed_ <= 0)
    {
        FatalIOErrorInFunction(coeffs_)
            << "maxSpeed must be positive" << exit(FatalIOError);
    }
    return true;
}

void Foam::fv::vesselAirLimit::correct(volVectorField& U)
{
    const volScalarField& rho = mesh_.lookupObject<volScalarField>("rho");
    label n = 0;
    for (const label celli : cells_)
    {
        const scalar speed = mag(U[celli]);
        if (speed > maxSpeed_ && rho[celli] < 100)
        {
            U[celli] *= maxSpeed_/speed;
            ++n;
        }
    }
    reduce(n, sumOp<label>());
    if (n)
    {
        U.correctBoundaryConditions();
        if (mesh_.time().timeIndex() % 50 == 0)
        {
            Info<< name() << ": capped " << n << " air cells" << endl;
        }
    }
}
