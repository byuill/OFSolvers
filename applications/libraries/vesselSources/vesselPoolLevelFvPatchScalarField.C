/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

\*---------------------------------------------------------------------------*/
#include "vesselPoolLevelFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "surfaceFields.H"

Foam::vesselPoolLevelFvPatchScalarField::vesselPoolLevelFvPatchScalarField(const fvPatch& p, const DimensionedField<scalar, volMesh>& iF)
:
    mixedFvPatchScalarField(p, iF), level_()
{
    refValue() = Zero;
    refGrad() = Zero;
    valueFraction() = 1;
}

Foam::vesselPoolLevelFvPatchScalarField::vesselPoolLevelFvPatchScalarField(const fvPatch& p, const DimensionedField<scalar, volMesh>& iF, const dictionary& dict)
:
    mixedFvPatchScalarField(p, iF),
    level_(dict)
{
    refValue() = scalarField("value", dict, p.size());
    refGrad() = Zero;
    valueFraction() = 1;
    fvPatchScalarField::operator=(refValue());
}

Foam::vesselPoolLevelFvPatchScalarField::vesselPoolLevelFvPatchScalarField(const vesselPoolLevelFvPatchScalarField& o, const fvPatch& p, const DimensionedField<scalar, volMesh>& iF, const fvPatchFieldMapper& m)
:
    mixedFvPatchScalarField(o, p, iF, m), level_(o.level_)
{}

Foam::vesselPoolLevelFvPatchScalarField::vesselPoolLevelFvPatchScalarField(const vesselPoolLevelFvPatchScalarField& o)
:
    mixedFvPatchScalarField(o), level_(o.level_)
{}

Foam::vesselPoolLevelFvPatchScalarField::vesselPoolLevelFvPatchScalarField(const vesselPoolLevelFvPatchScalarField& o, const DimensionedField<scalar, volMesh>& iF)
:
    mixedFvPatchScalarField(o, iF), level_(o.level_)
{}

void Foam::vesselPoolLevelFvPatchScalarField::updateCoeffs()
{
    if (updated()) return;
    scalarField low, high;
    poolLevel::heights(patch(), low, high);
    refValue() = poolLevel::wetted(level_.at(db().time().value()), low, high);
    valueFraction() = 1 - pos0(patch().lookupPatchField<surfaceScalarField, scalar>("phi"));
    mixedFvPatchScalarField::updateCoeffs();
}

void Foam::vesselPoolLevelFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);
    level_.write(os);
    writeEntry("value", os);
}

namespace Foam
{
    makePatchTypeField(fvPatchScalarField, vesselPoolLevelFvPatchScalarField);
}
