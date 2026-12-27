/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

Class
    Foam::fv::vesselPropeller

Description
    Body-force propeller for a hull held in its own frame. Thrust and swirl
    follow the Hough and Ordway (1965) radial loading and are scaled so the
    summed force in the mesh is exactly the requested thrust.

    thrust > 0      : fixed thrust [N] inside this mesh (half for half models)
    selfPropelled   : thrust follows the measured drag on hullPatches

    propeller
    {
        type            vesselPropeller;
        selectionMode   all;
        origin          (-28 0 1.2);
        axis            (1 0 0);     // direction the vessel is pushed
        radius          0.9;
        hubRadius       0.18;
        thickness       0.6;
        torqueRatio     0.17;        // torque/(thrust x diameter); 0 = no swirl
        selfPropelled   true;
        hullPatches     (hull);
        share           1;           // of the hull drag, for several shafts
        relaxation      0.02;
        maxThrust       2e5;
    }

\*---------------------------------------------------------------------------*/
#ifndef vesselPropeller_H
#define vesselPropeller_H

#include "cellSetOption.H"
#include "wordRes.H"

namespace Foam
{
namespace fv
{

class vesselPropeller
:
    public cellSetOption
{
    point origin_;
    vector axis_;
    scalar radius_;
    scalar hub_;
    scalar thickness_;
    scalar torqueRatio_;
    bool selfPropelled_;
    wordRes hullPatches_;
    scalar relaxation_;
    scalar share_;
    scalar maxThrust_;
    scalar thrust_;
    label lastIndex_;

    //- Axial and swirl loading at a point, zero outside the disk
    bool loading(const point& p, scalar& axial, vector& swirl) const;

    //- Drag on the hull along -axis [N]
    scalar drag() const;

    void add(const volScalarField& rho, fvMatrix<vector>& eqn);

public:

    TypeName("vesselPropeller");

    vesselPropeller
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
