/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

\*---------------------------------------------------------------------------*/
#include "vesselSalt.H"
#include "fvMatrices.H"
#include "fvm.H"
#include "fvc.H"
#include "upwind.H"
#include "localMin.H"
#include "gravityMeshObject.H"
#include "turbulentTransportModel.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(vesselSalt, 0);
    addToRunTimeSelectionTable(option, vesselSalt, dictionary);
}
}

// Capacity of dry cells: keeps the equation solvable in air, and is counted
// in the salt budget.
static const Foam::scalar dryCapacity = 1e-8;

Foam::fv::vesselSalt::vesselSalt
(
    const word& name,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    cellSetOption(name, modelType, dict, mesh),
    S_
    (
        IOobject("salt", mesh.time().timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
        mesh
    ),
    alphaS_
    (
        IOobject("alphaSalt", mesh.time().timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("dry", dimless, dryCapacity)
    ),
    lastIndex_(-1),
    entered_(0)
{
    read(dict);
    mesh.setFluxRequired(S_.name());
    fieldNames_.setSize(2);
    fieldNames_[0] = "U";
    fieldNames_[1] = "k";
    applied_.setSize(2, false);
    if (S_.dimensions() != dimless || gMin(S_.primitiveField()) < 0)
        FatalErrorInFunction << "salt must be a dimensionless, non-negative field in g/kg" << exit(FatalError);
    if (Pstream::master())
    {
        const fileName folder(mesh.time().globalPath()/"postProcessing"/"salt"/mesh.time().timeName());
        mkDir(folder);
        file_.reset(new OFstream(folder/"salt.dat"));
        file_().precision(10);
        file_() << "# time, salt held (kg), net salt in through open ends (kg), least and most salinity (g/kg)" << endl;
    }
}

bool Foam::fv::vesselSalt::read(const dictionary& dict)
{
    if (!cellSetOption::read(dict)) return false;
    beta_ = coeffs_.getOrDefault<scalar>("contraction", 7.7e-4);
    ScT_ = coeffs_.getOrDefault<scalar>("ScT", 0.85);
    interval_ = coeffs_.getOrDefault<label>("interval", 10);
    if (beta_ < 0 || ScT_ <= 0)
        FatalIOErrorInFunction(coeffs_) << "contraction must not be negative and ScT must be positive" << exit(FatalIOError);
    return true;
}

void Foam::fv::vesselSalt::transport()
{
    const volScalarField& alpha = mesh_.lookupObject<volScalarField>("alpha.water");
    const surfaceScalarField& phi = mesh_.lookupObject<surfaceScalarField>("phi");
    const surfaceScalarField& alphaPhi = mesh_.lookupObject<surfaceScalarField>("alphaPhi0.water");
    const volScalarField& nut = mesh_.lookupObject<volScalarField>("nut");
    const scalar dt = mesh_.time().deltaTValue();

    // Capacity before and after the water moved this step
    alphaS_ = max(alpha.oldTime(), scalar(0)) + dryCapacity;
    const volScalarField old(alphaS_);
    alphaS_ = max(alpha, scalar(0)) + dryCapacity;

    const surfaceScalarField phiS("phiSalt", alphaPhi + dryCapacity*phi);

    // Mixing share of each cell; none inside walls and gates
    volScalarField D(IOobject("DSalt", mesh_.time().timeName(), mesh_), alphaS_*(nut/ScT_ + dimensionedScalar("molecular", dimViscosity, 1.4e-9)));
    if (mesh_.foundObject<volScalarField>("lockSolid"))
        D *= max(1 - 2*mesh_.lookupObject<volScalarField>("lockSolid"), scalar(1e-6));
    // Harmonic (set in fvSchemes): a face passes no more than its tighter side
    const surfaceScalarField Df("DSaltf", fvc::interpolate(D));

    // Upwind everywhere, sharpened inside the water. Cells holding little water
    // have almost no capacity, so any higher-order step there would run away.
    surfaceScalarField sharp
    (
        "sharpSalt",
        fvc::flux(phiS, S_, "div(phiSalt,salt)")
      - phiS*upwind<scalar>(mesh_, phiS).interpolate(S_)
    );
    sharp *= pos(localMin<scalar>(mesh_).interpolate(alpha) - 0.95);
    const tmp<volScalarField> tsharp(fvc::div(sharp));

    // Old content is written out so the capacity change is exact
    const scalarField& V = mesh_.V();
    const scalarField V0(mesh_.moving() ? scalarField(mesh_.V0()) : scalarField(V));
    fvScalarMatrix eqn
    (
        fvm::div(phiS, S_, "div(phiSaltUpwind,salt)") - fvm::laplacian(Df, S_)
    );
    eqn.diag() += alphaS_.primitiveField()*V/dt;
    eqn.source() += old.primitiveField()*S_.primitiveField()*V0/dt;
    eqn.source() -= tsharp().primitiveField()*V;
    eqn.solve(mesh_.solverDict("salt"));

    const surfaceScalarField flux(eqn.flux());
    forAll(mesh_.boundary(), p)
        if (!mesh_.boundary()[p].coupled())
            entered_ -= dt*gSum(flux.boundaryField()[p]);           // m3 g/kg = kg at 1000 kg/m3
}

void Foam::fv::vesselSalt::addSup
(
    const volScalarField& rho,
    fvMatrix<vector>& eqn,
    const label
)
{
    if (&eqn.psi() != &mesh_.lookupObject<volVectorField>("U")) return;
    const label index = mesh_.time().timeIndex();
    if (index != lastIndex_)
    {
        lastIndex_ = index;
        transport();
        if (index % interval_ == 0)
        {
            const scalar held = gSum(alphaS_.primitiveField()*S_.primitiveField()*mesh_.V());
            const volScalarField wet(pos(mesh_.lookupObject<volScalarField>("alpha.water") - 0.5)*S_);
            const scalar low = -gMax((-wet)().primitiveField()), high = gMax(wet.primitiveField());
            if (Pstream::master())
                file_() << mesh_.time().value() << ' ' << held << ' ' << entered_ << ' ' << low << ' ' << high << endl;
        }
    }
    const vector g(meshObjects::gravity::New(mesh_.time()).value());
    const volScalarField& alpha = mesh_.lookupObject<volScalarField>("alpha.water");
    const scalarField& V = mesh_.V();
    vectorField& source = eqn.source();
    for (const label c : cells_)
        source[c] -= 1000*beta_*S_[c]*max(alpha[c], scalar(0))*g*V[c];
}

void Foam::fv::vesselSalt::addSup(fvMatrix<scalar>& eqn, const label)
{
    const volScalarField& k = eqn.psi();
    const volScalarField& nut = mesh_.lookupObject<volScalarField>("nut");
    const volScalarField& alpha = mesh_.lookupObject<volScalarField>("alpha.water");
    const vector g(meshObjects::gravity::New(mesh_.time()).value());
    const tmp<volVectorField> tgrad(fvc::grad(S_));
    const vectorField& grad = tgrad();
    const scalarField& V = mesh_.V();
    scalarField& diag = eqn.diag();
    for (const label c : cells_)
    {
        // Positive where heavy water lies below light: turbulence loses energy
        const scalar loss = nut[c]/ScT_*beta_*(g & grad[c]);
        if (alpha[c] > 0.5 && loss > 0) diag[c] -= loss/max(k[c], SMALL)*V[c];
    }
}
