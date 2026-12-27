/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

Class
    Foam::vesselRisePointPatchVectorField

Description
    Lets a hull rise, sink and trim until water pressure carries its weight.
    The hull moves towards balance at a rate set by its hydrostatic stiffness
    and `response` seconds, using forces smoothed over `smoothing` seconds.
    Water pushed aside by a flat hull near the bed can weigh several times the
    hull, which makes free motion unstable; this stays stable, and is accurate
    for changes slower than those times, such as a filling lock. It does not
    give motion in waves.

    hull
    {
        type            vesselRise;
        weight          1.2e6;      // N on the modelled hull
        moment          0;          // bow-down moment that balances at rest
        heaveStiffness  6e6;        // N/m
        pitchStiffness  1.6e9;      // N m/rad
        centre          (0 0 0);
        value           uniform (0 0 0);
    }

\*---------------------------------------------------------------------------*/
#ifndef vesselRisePointPatchVectorField_H
#define vesselRisePointPatchVectorField_H

#include "fixedValuePointPatchField.H"
#include "OFstream.H"

namespace Foam
{

class vesselRisePointPatchVectorField
:
    public fixedValuePointPatchField<vector>
{
    scalar weight_, moment_, heaveK_, pitchK_, response_, smoothing_, start_;
    point centre_;
    pointField first_;
    scalar rise_, trim_, force_, torque_;
    label index_;
    autoPtr<OFstream> file_;

public:

    TypeName("vesselRise");

    vesselRisePointPatchVectorField(const pointPatch&, const DimensionedField<vector, pointMesh>&);
    vesselRisePointPatchVectorField(const pointPatch&, const DimensionedField<vector, pointMesh>&, const dictionary&);
    vesselRisePointPatchVectorField(const vesselRisePointPatchVectorField&, const pointPatch&, const DimensionedField<vector, pointMesh>&, const pointPatchFieldMapper&);
    vesselRisePointPatchVectorField(const vesselRisePointPatchVectorField&, const DimensionedField<vector, pointMesh>&);

    virtual autoPtr<pointPatchField<vector>> clone() const
    {
        return autoPtr<pointPatchField<vector>>(new vesselRisePointPatchVectorField(*this, this->internalField()));
    }
    virtual autoPtr<pointPatchField<vector>> clone(const DimensionedField<vector, pointMesh>& iF) const
    {
        return autoPtr<pointPatchField<vector>>(new vesselRisePointPatchVectorField(*this, iF));
    }

    //- Present rigid displacement of a point that started at p
    vector shift(const point& p) const;

    virtual void autoMap(const pointPatchFieldMapper&);
    virtual void rmap(const pointPatchField<vector>&, const labelList&);
    virtual void updateCoeffs();
    virtual void write(Ostream&) const;
};

}
#endif
