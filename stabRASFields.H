// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef stabRASFields_H
#define stabRASFields_H

#include "fvcGrad.H"
#include "gravityMeshObject.H"

namespace Foam
{
namespace stabRAS
{

// Add code: Use physical mixture density for buoyancy only, never as a flux weight.
inline tmp<volScalarField> buoyancyFrequencySqr
(
    const fvMesh& mesh,
    const dimensionedScalar& alphaBS
)
{
    const auto* rho = mesh.findObject<volScalarField>("rho");
    if (rho && alphaBS.value() != 0)
    {
        const auto& g = meshObjects::gravity::New(mesh.time());
        return (g & fvc::grad(*rho))/(*rho);
    }

    // A single-phase solver without a density field need not supply constant/g.
    return volScalarField::New
    (
        "N2",
        IOobject::NO_REGISTER,
        mesh,
        dimensionedScalar("zero", dimless/sqr(dimTime), 0)
    );
}

} // End namespace stabRAS
} // End namespace Foam

#endif
