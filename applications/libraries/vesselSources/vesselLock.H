/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

Class
    Foam::fv::vesselLock

Description
    A navigation lock inside the domain: chamber walls, sill and gates that
    open and close to a timetable. Cells inside the structure are driven to
    the structure's own velocity, implicitly, so gates of any type can move
    without changing the mesh. In a vessel-fixed run the whole lock travels
    past the vessel at `velocity`.

    Gate types: sector (two arc leaves on vertical pivots), miter (two hinged
    straight leaves), slide (two leaves drawn into the walls), lift (one leaf
    raised from the sill). Convex or pointed side faces +x unless `facing -1`.
    `opening` is a table of (time, 0..1); motion between entries is smooth.

    lock
    {
        type            vesselLock;
        selectionMode   all;
        centre          120;        // x of the chamber centre at clockStart
        velocity        -1;         // of the lock along x, or
        speeds          ((0 1) (60 1) (120 0));     // vessel speed over time
        clockStart      0;          // solver time at which the timetable starts
        length          180;        // gate to gate
        width           25.6;
        approach        6;          // wall beyond each gate
        floor           -4;         // sill and chamber floor level
        top             3;
        smear           0.4;        // the skin outside the structure blends over twice this
        hullBox         ((-10 -3) (10 3));      // vessel, left out of level readings
        gates
        {
            upper { type sector; x 90; thickness 1; facing 1;
                    opening ((0 0) (30 0) (120 1)); }
        }
    }

    Writes postProcessing/lock/<start time>/lock.dat: time, then opening,
    level behind (-x), level ahead (+x) and discharge towards +x relative to
    the lock for each gate, then the chamber's mean level.

\*---------------------------------------------------------------------------*/
#ifndef vesselLock_H
#define vesselLock_H

#include "cellSetOption.H"
#include "volFields.H"
#include "OFstream.H"
#include "Tuple2.H"
#include "speedTable.H"
#include "vector2D.H"

namespace Foam
{
namespace fv
{

class vesselLock
:
    public cellSetOption
{
public:

    struct gate
    {
        word name;
        word type;
        scalar x;
        scalar thickness;
        scalar facing;
        List<Tuple2<scalar, scalar>> opening;
        scalar open;            // now
        scalar rate;            // d(open)/dt
    };

private:

    scalar centre_, velocity_, clockStart_, length_, width_, approach_;
    scalar floor_, top_, smear_, bed_;
    vector2D hullLow_, hullHigh_;   // plan box left out of level readings
    speedTable speed_;      // of the vessel, so the lock moves the other way
    List<gate> gates_;
    label interval_;
    label lastIndex_;
    autoPtr<OFstream> file_;
    volScalarField solid_;

    scalar clock() const;
    scalar place() const { return centre_ - speed_.distance(clock()); }
    scalar velocity() const { return -speed_.speed(clock()); }
    void setGates();

    //- Signed distance to the structure (negative inside) and its velocity,
    //  in the lock's own frame.
    scalar distance(const point& p, vector& U) const;
    scalar gateDistance(const gate& g, const point& p, vector& U) const;

    void report(const volScalarField& rho, const vectorField& U);

public:

    TypeName("vesselLock");

    vesselLock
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
