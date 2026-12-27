/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

Class

Class
    Foam::fv::vesselMonitor

Description
    Adds nothing to the flow. Records force and moment on the hull every few
    iterations in postProcessing/vessel/<start time>/forces.dat, and writes
    the shear stress on the bed and banks (wallShear, Pa, exerted by the
    water) with the other fields.

    With a `settle` block the run ends early once the lift holds still: when
    its averages over the last `windows` spells of `window` seconds lie within
    `tolerance` newtons of each other, and not before `earliest`.

    Written as a source, not a function object, because the OpenFOAM v1912
    package in Ubuntu 24.04 rejects every function object.

\*---------------------------------------------------------------------------*/
#ifndef vesselMonitor_H
#define vesselMonitor_H

#include "cellSetOption.H"
#include "wordRes.H"
#include "OFstream.H"
#include "volFields.H"

namespace Foam
{
namespace fv
{

class vesselMonitor
:
    public cellSetOption
{
    wordRes hullPatches_;
    wordRes wallPatches_;
    point centre_;
    label interval_;
    label lastIndex_;
    autoPtr<OFstream> file_;
    volVectorField shear_;

    scalar window_, earliest_, tolerance_, sum_, lasted_, before_;
    label windows_;
    DynamicList<scalar> means_;

    //- Add one step's lift to the running averages; stop the run if steady
    void watch(const scalar lift);

public:

    TypeName("vesselMonitor");

    vesselMonitor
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
