/*---------------------------------------------------------------------------*\
License
    GPL-3.0-or-later. Part of OFSolvers, for use with OpenFOAM v1912.

Class
    Foam::fv::vesselSalt

Description
    Salt carried by the water, and its weight. Solves for salinity `salt`
    (g/kg) with the flux that moves the water phase, once per time step, and
    adds the extra weight of salty water to the momentum equation (Boussinesq:
    density differences matter for weight only). Layering also damps the
    turbulence that would mix it. Lock walls and shut gates pass no salt by
    mixing.

    salt
    {
        type            vesselSalt;
        selectionMode   all;
        contraction     7.7e-4;     // relative density per g/kg
        ScT             0.85;
    }

    Needs the field 0/salt. Writes postProcessing/salt/<start>/salt.dat.

\*---------------------------------------------------------------------------*/
#ifndef vesselSalt_H
#define vesselSalt_H

#include "cellSetOption.H"
#include "volFields.H"
#include "OFstream.H"

namespace Foam
{
namespace fv
{

class vesselSalt
:
    public cellSetOption
{
    volScalarField S_;
    volScalarField alphaS_;
    scalar beta_;
    scalar ScT_;
    label interval_;
    label lastIndex_;
    scalar entered_;                // net salt in through open ends, kg
    autoPtr<OFstream> file_;

    void transport();

public:

    TypeName("vesselSalt");

    vesselSalt(const word&, const word&, const dictionary&, const fvMesh&);

    //- Weight of salt in the momentum equation
    virtual void addSup(const volScalarField& rho, fvMatrix<vector>& eqn, const label);

    //- Work done against layering, in the k equation
    virtual void addSup(fvMatrix<scalar>& eqn, const label);

    virtual bool read(const dictionary& dict);
};

}
}
#endif
