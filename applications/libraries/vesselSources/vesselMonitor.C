/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

Class
\*---------------------------------------------------------------------------*/
#include "vesselMonitor.H"
#include "hullForce.H"
#include "fvMatrices.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(vesselMonitor, 0);
    addToRunTimeSelectionTable(option, vesselMonitor, dictionary);
}
}

Foam::fv::vesselMonitor::vesselMonitor
(
    const word& name,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    cellSetOption(name, modelType, dict, mesh),
    lastIndex_(-1),
    shear_
    (
        IOobject
        (
            "wallShear",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedVector(dimPressure, Zero)
    )
{
    read(dict);
    fieldNames_.setSize(1, "U");
    applied_.setSize(1, false);

    if (Pstream::master())
    {
        const fileName folder
        (
            mesh.time().globalPath()/"postProcessing"/"vessel"
           /mesh.time().timeName()
        );
        mkDir(folder);
        file_.reset(new OFstream(folder/"forces.dat"));
        file_() << "# iteration  pressure(x y z)  shear(x y z)"
            << "  moment(x y z), N and N m on the modelled hull" << endl;
    }
}

bool Foam::fv::vesselMonitor::read(const dictionary& dict)
{
    if (!cellSetOption::read(dict)) return false;
    coeffs_.readEntry("hullPatches", hullPatches_);
    coeffs_.readEntry("wallPatches", wallPatches_);
    centre_ = coeffs_.getOrDefault<point>("centre", Zero);
    interval_ = coeffs_.getOrDefault<label>("interval", 5);
    return true;
}

void Foam::fv::vesselMonitor::addSup
(
    const volScalarField& rho,
    fvMatrix<vector>&,
    const label
)
{
    const label index = mesh_.time().timeIndex();
    if (index == lastIndex_) return;
    lastIndex_ = index;

    if (index % interval_ == 0)
    {
        const hullForce f
        (
            mesh_,
            mesh_.boundaryMesh().patchSet(hullPatches_),
            centre_
        );
        if (Pstream::master())
        {
            Ostream& os = file_();
            os << mesh_.time().timeOutputValue();
            for (const vector& v : {f.pressure, f.shear, f.moment})
            {
                os << ' ' << v.x() << ' ' << v.y() << ' ' << v.z();
            }
            os << endl;
        }
    }

    if (mesh_.time().writeTime())
    {
        const incompressible::turbulenceModel& turb =
            mesh_.lookupObject<incompressible::turbulenceModel>
            (
                turbulenceModel::propertiesName
            );
        const tmp<volSymmTensorField> tdev(turb.devReff());
        for (const label patchi : mesh_.boundaryMesh().patchSet(wallPatches_))
        {
            shear_.boundaryFieldRef()[patchi] =
                rho.boundaryField()[patchi]
               *(
                    mesh_.Sf().boundaryField()[patchi]
                   /mesh_.magSf().boundaryField()[patchi]
                  & tdev().boundaryField()[patchi]
                );
        }
    }
}
