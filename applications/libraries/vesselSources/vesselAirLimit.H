/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

Class
    Foam::fv::vesselAirLimit

Description
    Caps the air speed, cell by cell, after each pressure correction. Thin
    pockets of air under an overhang can form jets of 50-150 m/s that carry
    almost no momentum but force tiny time steps and jolt the hull. Water is
    never touched.

    airLimit
    {
        type            vesselAirLimit;
        selectionMode   all;
        maxSpeed        13;
    }

\*---------------------------------------------------------------------------*/
#ifndef vesselAirLimit_H
#define vesselAirLimit_H

#include "cellSetOption.H"
#include "volFields.H"

namespace Foam
{
namespace fv
{

class vesselAirLimit
:
    public cellSetOption
{
    scalar maxSpeed_;

public:

    TypeName("vesselAirLimit");

    vesselAirLimit
    (
        const word& name,
        const word& modelType,
        const dictionary& dict,
        const fvMesh& mesh
    );

    virtual void correct(volVectorField& U);

    virtual bool read(const dictionary& dict);
};

}
}
#endif
