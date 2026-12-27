/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

\*---------------------------------------------------------------------------*/
#include "vesselPoolPressureFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "gravityMeshObject.H"

Foam::vesselPoolPressureFvPatchScalarField::vesselPoolPressureFvPatchScalarField(const fvPatch& p, const DimensionedField<scalar, volMesh>& iF)
:
    fixedValueFvPatchScalarField(p, iF), level_(0), salinity_(0), beta_(7.7e-4)
{}

Foam::vesselPoolPressureFvPatchScalarField::vesselPoolPressureFvPatchScalarField(const fvPatch& p, const DimensionedField<scalar, volMesh>& iF, const dictionary& dict)
:
    fixedValueFvPatchScalarField(p, iF, dict),
    level_(readScalar(dict.lookup("level"))),
    salinity_(dict.lookupOrDefault<scalar>("salinity", 0)),
    beta_(dict.lookupOrDefault<scalar>("contraction", 7.7e-4))
{}

Foam::vesselPoolPressureFvPatchScalarField::vesselPoolPressureFvPatchScalarField(const vesselPoolPressureFvPatchScalarField& o, const fvPatch& p, const DimensionedField<scalar, volMesh>& iF, const fvPatchFieldMapper& m)
:
    fixedValueFvPatchScalarField(o, p, iF, m), level_(o.level_), salinity_(o.salinity_), beta_(o.beta_)
{}

Foam::vesselPoolPressureFvPatchScalarField::vesselPoolPressureFvPatchScalarField(const vesselPoolPressureFvPatchScalarField& o)
:
    fixedValueFvPatchScalarField(o), level_(o.level_), salinity_(o.salinity_), beta_(o.beta_)
{}

Foam::vesselPoolPressureFvPatchScalarField::vesselPoolPressureFvPatchScalarField(const vesselPoolPressureFvPatchScalarField& o, const DimensionedField<scalar, volMesh>& iF)
:
    fixedValueFvPatchScalarField(o, iF), level_(o.level_), salinity_(o.salinity_), beta_(o.beta_)
{}

void Foam::vesselPoolPressureFvPatchScalarField::updateCoeffs()
{
    if (updated()) return;
    const scalar g = mag(meshObjects::gravity::New(db().time()).value());
    const scalarField depth(level_ - patch().Cf().component(vector::Z));
    // p_rgh = p + rho g z. The rest of the water column's salt weighs on top.
    operator==(1000*g*(level_*pos(depth) + beta_*salinity_*max(depth, scalar(0))));
    fixedValueFvPatchScalarField::updateCoeffs();
}

void Foam::vesselPoolPressureFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);
    os.writeEntry("level", level_);
    os.writeEntry("salinity", salinity_);
    os.writeEntry("contraction", beta_);
    writeEntry("value", os);
}

namespace Foam
{
    makePatchTypeField(fvPatchScalarField, vesselPoolPressureFvPatchScalarField);
}
