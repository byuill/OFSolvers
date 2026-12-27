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
    ),
    window_(0),
    earliest_(0),
    tolerance_(0),
    sum_(0),
    lasted_(0),
    before_(mesh.time().value()),
    windows_(3)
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
    if (coeffs_.found("settle"))
    {
        const dictionary& s = coeffs_.subDict("settle");
        s.readEntry("window", window_);
        s.readEntry("tolerance", tolerance_);
        earliest_ = s.getOrDefault<scalar>("earliest", 0);
        windows_ = max(s.getOrDefault<label>("windows", 3), label(2));
    }
    return true;
}

void Foam::fv::vesselMonitor::watch(const scalar lift)
{
    const scalar now = mesh_.time().value();
    sum_ += lift*(now - before_);
    lasted_ += now - before_;
    before_ = now;
    if (lasted_ < window_) return;

    means_.append(sum_/lasted_);
    sum_ = lasted_ = 0;
    if (now < earliest_ || means_.size() < windows_) return;

    scalar low = GREAT, high = -GREAT;
    for (label i = means_.size() - windows_; i < means_.size(); ++i)
    {
        low = min(low, means_[i]);
        high = max(high, means_[i]);
    }
    if (high - low < tolerance_)
    {
        Info<< name_ << ": lift is steady within " << high - low
            << " N; stopping at the next step" << endl;
        const_cast<Time&>(mesh_.time()).stopAt(Time::saWriteNow);
        window_ = 0;
    }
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
        if (window_ > 0) watch(f.pressure.z() + f.shear.z());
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
