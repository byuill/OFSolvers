// Pressure and shear force, and moment about a point, on a set of patches.
// Shared by the propeller and the monitor. GPL-3.0-or-later.
#ifndef hullForce_H
#define hullForce_H

#include "volFields.H"
#include "turbulentTransportModel.H"

namespace Foam
{

struct hullForce
{
    vector pressure = Zero;
    vector shear = Zero;
    vector moment = Zero;

    hullForce(const fvMesh& mesh, const labelHashSet& patches, const point& centre)
    {
        const volScalarField& p = mesh.lookupObject<volScalarField>("p");
        const volScalarField& rho = mesh.lookupObject<volScalarField>("rho");
        const incompressible::turbulenceModel& turb =
            mesh.lookupObject<incompressible::turbulenceModel>
            (
                turbulenceModel::propertiesName
            );
        const tmp<volSymmTensorField> tdev(turb.devReff());

        for (const label patchi : patches)
        {
            const vectorField& Sf = mesh.Sf().boundaryField()[patchi];
            const vectorField arm(mesh.Cf().boundaryField()[patchi] - centre);
            const vectorField fp(Sf*p.boundaryField()[patchi]);
            const vectorField fs
            (
                rho.boundaryField()[patchi]
               *(Sf & tdev().boundaryField()[patchi])
            );
            pressure += sum(fp);
            shear += sum(fs);
            moment += sum(arm ^ (fp + fs));
        }
        reduce(pressure, sumOp<vector>());
        reduce(shear, sumOp<vector>());
        reduce(moment, sumOp<vector>());
    }
};

}
#endif
