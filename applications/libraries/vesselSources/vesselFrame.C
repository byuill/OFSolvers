/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

\*---------------------------------------------------------------------------*/
#include "vesselFrame.H"
#include "fvMatrices.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(vesselFrame, 0);
    addToRunTimeSelectionTable(option, vesselFrame, dictionary);
}
}

Foam::fv::vesselFrame::vesselFrame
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
    fieldNames_.setSize(1, "U");
    applied_.setSize(1, false);
}

void Foam::fv::vesselFrame::addSup
(
    const volScalarField& rho,
    fvMatrix<vector>& eqn,
    const label
)
{
    const scalar t = mesh_.time().value() - clockStart_;
    const scalar dt = mesh_.time().deltaTValue();
    // The exact change of speed over this step
    const scalar a = -(speed_.speed(t) - speed_.speed(t - dt))/dt;
    const scalarField& V = mesh_.V();
    vectorField& source = eqn.source();
    for (const label celli : cells_)
        source[celli].x() -= rho[celli]*V[celli]*a;
}
