/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

Class
    Foam::fv::vesselWaveDamping

Description
    Absorbs waves near the ends of the domain by drawing the velocity towards
    the undisturbed stream. Long waves carry their energy in horizontal as
    well as vertical motion, so both are damped; otherwise surges bounce
    between the ends of a canal and a steady state is never reached.
    Implicit, so it cannot destabilise the solution. Strength grows smoothly
    from `start` to `end` along x.

    outletDamping
    {
        type            vesselWaveDamping;
        selectionMode   all;
        start           -90;
        end             -150;
        rate            2;           // 1/s at `end`
        velocity        (-2 0 0);
    }

\*---------------------------------------------------------------------------*/
#ifndef vesselWaveDamping_H
#define vesselWaveDamping_H

#include "cellSetOption.H"
#include "speedTable.H"

namespace Foam
{
namespace fv
{

class vesselWaveDamping
:
    public cellSetOption
{
    scalar start_;
    scalar end_;
    scalar rate_;
    vector velocity_;
    speedTable speed_;      // overrides velocity when `speeds` is given
    scalar clockStart_;

public:

    TypeName("vesselWaveDamping");

    vesselWaveDamping
    (
        const word& name,
        const word& modelType,
        const dictionary& dict,
        const fvMesh& mesh
    );

    virtual void addSup
    (
        const volScalarField& rho,
        fvMatrix<vector>& eqn,
        const label fieldi
    );

    virtual bool read(const dictionary& dict);
};

}
}
#endif
