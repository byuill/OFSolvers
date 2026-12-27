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
    fixedValueFvPatchScalarField(p, iF), level_(), salinity_(0), beta_(7.7e-4)
{}

Foam::vesselPoolPressureFvPatchScalarField::vesselPoolPressureFvPatchScalarField(const fvPatch& p, const DimensionedField<scalar, volMesh>& iF, const dictionary& dict)
:
    fixedValueFvPatchScalarField(p, iF, dict),
    level_(dict),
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
    const scalar level = level_.at(db().time().value());
    scalarField low, high;
    poolLevel::heights(patch(), low, high);
    const scalarField wet(poolLevel::wetted(level, low, high));
    const scalarField depth(max(level - patch().Cf().component(vector::Z), scalar(0)));
    // p_rgh = p + rho g z. In a partly wet row, the value that balances the solver's own density
    // jumps at rest (`high`); below it, the level itself. The column's salt weighs on top.
    operator==(999*g*wet*(neg(wet - 1)*high + pos0(wet - 1)*level) + 1000*g*beta_*salinity_*depth);
    fixedValueFvPatchScalarField::updateCoeffs();
}

void Foam::vesselPoolPressureFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);
    level_.write(os);
    os.writeEntry("salinity", salinity_);
    os.writeEntry("contraction", beta_);
    writeEntry("value", os);
}

namespace Foam
{
    makePatchTypeField(fvPatchScalarField, vesselPoolPressureFvPatchScalarField);
}
