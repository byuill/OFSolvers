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
