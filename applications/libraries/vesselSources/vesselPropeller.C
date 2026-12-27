/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

\*---------------------------------------------------------------------------*/
#include "vesselPropeller.H"
#include "fvMatrices.H"
#include "volFields.H"
#include "hullForce.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(vesselPropeller, 0);
    addToRunTimeSelectionTable(option, vesselPropeller, dictionary);
}
}

Foam::fv::vesselPropeller::vesselPropeller
(
    const word& name,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    cellSetOption(name, modelType, dict, mesh),
    thrust_(0),
    lastIndex_(-1)
{
    read(dict);
    fieldNames_.setSize(1, "U");
    applied_.setSize(1, false);
}

bool Foam::fv::vesselPropeller::read(const dictionary& dict)
{
    if (!cellSetOption::read(dict)) return false;

    coeffs_.readEntry("origin", origin_);
    coeffs_.readEntry("axis", axis_);
    coeffs_.readEntry("radius", radius_);
    hub_ = coeffs_.getOrDefault<scalar>("hubRadius", 0.2*radius_);
    coeffs_.readEntry("thickness", thickness_);
    torqueRatio_ = coeffs_.getOrDefault<scalar>("torqueRatio", 0);
    selfPropelled_ = coeffs_.getOrDefault<bool>("selfPropelled", false);
    relaxation_ = coeffs_.getOrDefault<scalar>("relaxation", 0.02);
    share_ = coeffs_.getOrDefault<scalar>("share", 1);
    maxThrust_ = coeffs_.getOrDefault<scalar>("maxThrust", GREAT);
    hullPatches_ = coeffs_.getOrDefault<wordRes>("hullPatches", wordRes());
    if (!selfPropelled_ || coeffs_.found("thrust"))
    {
        coeffs_.readEntry("thrust", thrust_);
    }

    if
    (
        mag(axis_) < VSMALL || radius_ <= hub_ || hub_ < 0 || thickness_ <= 0
     || relaxation_ <= 0 || relaxation_ > 1
    )
    {
        FatalIOErrorInFunction(coeffs_)
            << "Propeller needs a non-zero axis, radius > hubRadius >= 0,"
            << " thickness > 0 and relaxation in (0, 1]" << exit(FatalIOError);
    }
    axis_ /= mag(axis_);
    return true;
}

bool Foam::fv::vesselPropeller::loading
(
    const point& p,
    scalar& axial,
    vector& swirl
) const
{
    const vector d(p - origin_);
    const scalar along = d & axis_;
    const vector radial(d - along*axis_);
    const scalar r = mag(radial);
    if (mag(along) > 0.5*thickness_ || r <= hub_ || r >= radius_) return false;

    const scalar s = (r - hub_)/(radius_ - hub_);
    axial = s*Foam::sqrt(1 - s);
    swirl = (axis_ ^ (radial/r))*axial/r;
    return true;
}

Foam::scalar Foam::fv::vesselPropeller::drag() const
{
    const hullForce f
    (
        mesh_,
        mesh_.boundaryMesh().patchSet(hullPatches_),
        origin_
    );
    return -((f.pressure + f.shear) & axis_);
}

void Foam::fv::vesselPropeller::add
(
    const volScalarField& rho,
    fvMatrix<vector>& eqn
)
{
    // Update thrust once per time step, gradually, so it cannot chase noise.
    if (selfPropelled_ && lastIndex_ != mesh_.time().timeIndex())
    {
        lastIndex_ = mesh_.time().timeIndex();
        const scalar target = min(max(share_*drag(), scalar(0)), maxThrust_);
        thrust_ += relaxation_*(target - thrust_);
    }

    const scalarField& V = mesh_.V();
    DynamicList<label> cells;
    DynamicList<scalar> axials;
    DynamicList<vector> swirls;
    scalar sumAxial = 0, sumTorque = 0;

    for (const label celli : cells_)
    {
        scalar a;
        vector s;
        if (loading(mesh_.C()[celli], a, s))
        {
            // Load the water only: a ventilated blade gives little thrust.
            const scalar w = V[celli]*min(rho[celli]/1000.0, scalar(1));
            const vector d(mesh_.C()[celli] - origin_);
            cells.append(celli);
            axials.append(a*w);
            swirls.append(s*w);
            sumAxial += a*w;
            sumTorque += ((d ^ (s*w)) & axis_);
        }
    }
    reduce(sumAxial, sumOp<scalar>());
    reduce(sumTorque, sumOp<scalar>());

    const label n = returnReduce(cells.size(), sumOp<label>());
    if (n < 4 || sumAxial <= VSMALL)
    {
        FatalErrorInFunction
            << name() << ": only " << n << " wet cells in the propeller disk."
            << " Refine there, thicken the disk or lower it."
            << exit(FatalError);
    }

    const scalar torque = 2*radius_*torqueRatio_*thrust_;
    vectorField& source = eqn.source();
    forAll(cells, i)
    {
        // The jet leaves against the push direction. This matrix sits on the
        // right-hand side, where a force F on the fluid is stored as -F.
        const vector force
        (
           -axis_*axials[i]/sumAxial*thrust_
          + swirls[i]/max(sumTorque, VSMALL)*torque
        );
        source[cells[i]] -= force;
    }

    if (mesh_.time().timeIndex() % 50 == 0)
    {
        Info<< name() << ": thrust " << thrust_ << " N, torque " << torque
            << " N m, " << n << " cells" << endl;
    }
}

void Foam::fv::vesselPropeller::addSup
(
    const volScalarField& rho,
    fvMatrix<vector>& eqn,
    const label
)
{
    add(rho, eqn);
}
