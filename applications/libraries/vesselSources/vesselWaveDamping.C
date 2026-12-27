/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

\*---------------------------------------------------------------------------*/
#include "vesselWaveDamping.H"
#include "fvMatrices.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(vesselWaveDamping, 0);
    addToRunTimeSelectionTable(option, vesselWaveDamping, dictionary);
}
}

Foam::fv::vesselWaveDamping::vesselWaveDamping
(
    const word& name,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    cellSetOption(name, modelType, dict, mesh),
    speed_(coeffs_, 0),
    clockStart_(coeffs_.getOrDefault<scalar>("clockStart", 0))
{
    read(dict);
    fieldNames_.setSize(1, "U");
    applied_.setSize(1, false);
}

bool Foam::fv::vesselWaveDamping::read(const dictionary& dict)
{
    if (!cellSetOption::read(dict)) return false;
    coeffs_.readEntry("start", start_);
    coeffs_.readEntry("end", end_);
    coeffs_.readEntry("rate", rate_);
    coeffs_.readEntry("velocity", velocity_);
    if (mag(end_ - start_) < SMALL || rate_ < 0)
    {
        FatalIOErrorInFunction(coeffs_)
            << "start and end must differ and rate must not be negative"
            << exit(FatalIOError);
    }
    return true;
}

void Foam::fv::vesselWaveDamping::addSup
(
    const volScalarField& rho,
    fvMatrix<vector>& eqn,
    const label
)
{
    // F = -c (U - velocity), implicit. Signs are for a matrix on the
    // right-hand side of the momentum equation.
    if (coeffs_.found("speeds"))
        velocity_ = vector(-speed_.speed(mesh_.time().value() - clockStart_), 0, 0);
    const scalarField& V = mesh_.V();
    scalarField& diag = eqn.diag();
    vectorField& source = eqn.source();
    for (const label celli : cells_)
    {
        const scalar s = min
        (
            max((mesh_.C()[celli].x() - start_)/(end_ - start_), scalar(0)),
            scalar(1)
        );
        if (s > 0)
        {
            const scalar c = rate_*s*s*rho[celli]*V[celli];
            diag[celli] -= c;
            source[celli] -= c*velocity_;
        }
    }
}
