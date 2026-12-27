/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

Class
    Foam::vesselPoolPressureFvPatchScalarField

Description
    Pressure p_rgh of a still pool: water level `level` above the datum, and
    salinity `salinity` through its depth. Level and depth are along z. The
    level may change with time; use vesselPoolLevel for alpha.water with it.

    inlet { type vesselPoolPressure; level 0.5; salinity 20; contraction 7.7e-4; value uniform 0; }

\*---------------------------------------------------------------------------*/
#ifndef vesselPoolPressureFvPatchScalarField_H
#define vesselPoolPressureFvPatchScalarField_H

#include "fixedValueFvPatchFields.H"
#include "poolLevel.H"

namespace Foam
{

class vesselPoolPressureFvPatchScalarField
:
    public fixedValueFvPatchScalarField
{
    poolLevel level_;
    scalar salinity_, beta_;

public:

    TypeName("vesselPoolPressure");

    vesselPoolPressureFvPatchScalarField(const fvPatch&, const DimensionedField<scalar, volMesh>&);
    vesselPoolPressureFvPatchScalarField(const fvPatch&, const DimensionedField<scalar, volMesh>&, const dictionary&);
    vesselPoolPressureFvPatchScalarField(const vesselPoolPressureFvPatchScalarField&, const fvPatch&, const DimensionedField<scalar, volMesh>&, const fvPatchFieldMapper&);
    vesselPoolPressureFvPatchScalarField(const vesselPoolPressureFvPatchScalarField&);
    vesselPoolPressureFvPatchScalarField(const vesselPoolPressureFvPatchScalarField&, const DimensionedField<scalar, volMesh>&);

    virtual tmp<fvPatchScalarField> clone() const
    {
        return tmp<fvPatchScalarField>(new vesselPoolPressureFvPatchScalarField(*this));
    }
    virtual tmp<fvPatchScalarField> clone(const DimensionedField<scalar, volMesh>& iF) const
    {
        return tmp<fvPatchScalarField>(new vesselPoolPressureFvPatchScalarField(*this, iF));
    }

    virtual void updateCoeffs();
    virtual void write(Ostream&) const;
};

}
#endif
