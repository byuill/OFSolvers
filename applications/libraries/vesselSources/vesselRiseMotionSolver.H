/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

Class
    Foam::vesselRiseMotionSolver

Description
    Carries the mesh along with a hull that has the vesselRise condition.
    Cells beside and just around the hull move with it unchanged; the motion
    fades to nothing at the bed, the top and `reach` metres away. A plain
    formula, so small cells against the hull cannot be crushed as they can be
    when the motion is found by diffusion.

    motionSolver    vesselRise;     // in constant/dynamicMeshDict
    vesselRiseCoeffs
    {
        hull    hull;
        min     (-10 -3 -1.6);      // box around the resting hull
        max     (10 3 1.5);
        reach   (12 8 0);           // fade distance ahead/astern and abeam
        bottom  -4;                 // highest level of the bed near the hull
    }

\*---------------------------------------------------------------------------*/
#ifndef vesselRiseMotionSolver_H
#define vesselRiseMotionSolver_H

#include "displacementMotionSolver.H"

namespace Foam
{

class vesselRiseMotionSolver
:
    public displacementMotionSolver
{
    word hull_;
    point min_, max_;
    vector reach_;
    scalar gap_, room_;
    scalarField weight_;

public:

    TypeName("vesselRise");

    vesselRiseMotionSolver(const polyMesh&, const IOdictionary&);

    virtual tmp<pointField> curPoints() const;
    virtual void solve();
};

}
#endif
