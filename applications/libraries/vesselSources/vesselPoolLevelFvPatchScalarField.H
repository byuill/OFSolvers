/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

Class
    Foam::vesselPoolLevelFvPatchScalarField

Description
    alpha.water of a still pool: 1 below the water level, 0 above, and the
    wetted share in the row of faces it crosses. This is what flows in; water
    or air that leaves keeps its own value.

    inlet { type vesselPoolLevel; level 0.5; changes ((0 0) (3600 0.2)); value uniform 0; }

\*---------------------------------------------------------------------------*/
#ifndef vesselPoolLevelFvPatchScalarField_H
#define vesselPoolLevelFvPatchScalarField_H

#include "mixedFvPatchFields.H"
#include "poolLevel.H"

namespace Foam
{

class vesselPoolLevelFvPatchScalarField
:
    public mixedFvPatchScalarField
{
    poolLevel level_;

public:

    TypeName("vesselPoolLevel");

    vesselPoolLevelFvPatchScalarField(const fvPatch&, const DimensionedField<scalar, volMesh>&);
    vesselPoolLevelFvPatchScalarField(const fvPatch&, const DimensionedField<scalar, volMesh>&, const dictionary&);
    vesselPoolLevelFvPatchScalarField(const vesselPoolLevelFvPatchScalarField&, const fvPatch&, const DimensionedField<scalar, volMesh>&, const fvPatchFieldMapper&);
    vesselPoolLevelFvPatchScalarField(const vesselPoolLevelFvPatchScalarField&);
    vesselPoolLevelFvPatchScalarField(const vesselPoolLevelFvPatchScalarField&, const DimensionedField<scalar, volMesh>&);

    virtual tmp<fvPatchScalarField> clone() const
    {
        return tmp<fvPatchScalarField>(new vesselPoolLevelFvPatchScalarField(*this));
    }
    virtual tmp<fvPatchScalarField> clone(const DimensionedField<scalar, volMesh>& iF) const
    {
        return tmp<fvPatchScalarField>(new vesselPoolLevelFvPatchScalarField(*this, iF));
    }

    virtual void updateCoeffs();
    virtual void write(Ostream&) const;
};

}
#endif
