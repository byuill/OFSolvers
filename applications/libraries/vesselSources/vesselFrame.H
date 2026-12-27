/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

Class
    Foam::fv::vesselFrame

Description
    Body force for a frame fixed to a vessel that changes speed. Water at rest
    on the ground then keeps moving at exactly minus the vessel's speed.

    frame { type vesselFrame; selectionMode all; clockStart 0; speeds ((0 1.5) (60 1.5) (120 0)); }

\*---------------------------------------------------------------------------*/
#ifndef vesselFrame_H
#define vesselFrame_H

#include "cellSetOption.H"
#include "speedTable.H"

namespace Foam
{
namespace fv
{

class vesselFrame
:
    public cellSetOption
{
    speedTable speed_;
    scalar clockStart_;

public:

    TypeName("vesselFrame");

    vesselFrame(const word&, const word&, const dictionary&, const fvMesh&);

    virtual void addSup(const volScalarField& rho, fvMatrix<vector>& eqn, const label);

    virtual bool read(const dictionary& dict) { return cellSetOption::read(dict); }
};

}
}
#endif
