/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

\*---------------------------------------------------------------------------*/
#include "vesselRiseMotionSolver.H"
#include "vesselRisePointPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(vesselRiseMotionSolver, 0);
    addToRunTimeSelectionTable(motionSolver, vesselRiseMotionSolver, dictionary);

//- 1 inside [a, b], fading smoothly to 0 at a - below and b + above
static scalar fade
(
    const scalar x, const scalar a, const scalar b,
    const scalar below, const scalar above
)
{
    const scalar r = max(max((a - x)/max(below, SMALL), (x - b)/max(above, SMALL)), scalar(0));
    return r >= 1 ? 0 : sqr(1 - r)*(1 + 2*r);
}
}

Foam::vesselRiseMotionSolver::vesselRiseMotionSolver
(
    const polyMesh& mesh,
    const IOdictionary& dict
)
:
    displacementMotionSolver(mesh, dict, typeName),
    hull_(coeffDict().lookup("hull")),
    min_(coeffDict().lookup("min")),
    max_(coeffDict().lookup("max")),
    reach_(coeffDict().lookup("reach")),
    weight_(points0().size())
{
    const scalar bottom = readScalar(coeffDict().lookup("bottom"));
    const scalar top = gMax(points0().component(vector::Z)());
    // A quarter of the gap under the keel moves with the hull unchanged
    const scalar gap = min_.z() - bottom, room = top - max_.z();
    gap_ = gap;
    room_ = room;
    if (gap <= 0 || room <= 0 || reach_.x() <= 0 || reach_.y() <= 0)
        FatalErrorInFunction << "The hull box must lie between bottom and the top, with a positive reach" << exit(FatalError);
    forAll(weight_, i)
    {
        const point& p = points0()[i];
        weight_[i] =
            fade(p.x(), min_.x() - 0.1*reach_.x(), max_.x() + 0.1*reach_.x(), 0.9*reach_.x(), 0.9*reach_.x())
           *fade(p.y(), min_.y() - 0.1*reach_.y(), max_.y() + 0.1*reach_.y(), 0.9*reach_.y(), 0.9*reach_.y())
           *min(max((p.z() - bottom)/(0.75*gap), scalar(0)), scalar(1))
           *min(max((top - p.z())/(0.75*room), scalar(0)), scalar(1));
    }
}

Foam::tmp<Foam::pointField> Foam::vesselRiseMotionSolver::curPoints() const
{
    tmp<pointField> tp(points0() + pointDisplacement().primitiveField());
    twoDCorrectPoints(tp.ref());
    return tp;
}

void Foam::vesselRiseMotionSolver::solve()
{
    movePoints(mesh().points());
    pointVectorField& D = pointDisplacement();
    D.boundaryFieldRef().updateCoeffs();
    const label patchi = mesh().boundaryMesh().findPatchID(hull_);
    if (patchi < 0 || !isA<vesselRisePointPatchVectorField>(D.boundaryField()[patchi]))
        FatalErrorInFunction << "Patch " << hull_ << " needs the vesselRise condition" << exit(FatalError);
    const vesselRisePointPatchVectorField& hull =
        refCast<const vesselRisePointPatchVectorField>(D.boundaryField()[patchi]);
    // The mesh above the deck and under the keel can give only so much
    const scalar half = 0.5*(max_.x() - min_.x());
    const vector fore(hull.shift(point(half, 0, 0))), aft(hull.shift(point(-half, 0, 0)));
    if (max(fore.z(), aft.z()) > 0.6*room_ || min(fore.z(), aft.z()) < -0.6*gap_)
        FatalErrorInFunction << "The vessel has moved " << hull.shift(Zero).z()
            << " m, more than the mesh around it can follow. Add height above the deck or"
            << " clearance under the keel" << exit(FatalError);
    vectorField& d = D.primitiveFieldRef();
    forAll(d, i) d[i] = weight_[i]*hull.shift(points0()[i]);
    D.correctBoundaryConditions();
}
