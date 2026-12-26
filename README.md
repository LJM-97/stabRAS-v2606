# stabRAS for OpenFOAM v2606

This fork ports [Bjarke Eltard Larsen's stabRAS_v1712](https://github.com/BjarkeEltardLarsen/stabRAS_v1712/tree/46be844dcd54524c75a3ecdda381c66e1e6a0279)
to **OpenCFD OpenFOAM v2606**. The four stabilized RAS models for
free-surface wave simulations are `kOmegaStab`, `kOmegaSSTStab`,
`kEpsilonStab` and `RNGkEpsilonStab`.

## Build and load

In a fresh Bash shell, run these commands from the repository root.
Adjust the OpenFOAM path to match your installation.

```bash
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
wmake libso
```

The build writes `libstabRASModels.so` to `$FOAM_USER_LIBBIN`. Add
`"libstabRASModels.so"` to the `libs` list in `system/controlDict`.
Load only one version of this library per process.

Set `simulationType` to `RAS` in `constant/turbulenceProperties` and
select a model with `RASModel` in the `RAS` dictionary. Enable turbulence
and supply the corresponding fields, boundary conditions and solver entries.

For variable-density `interFoam`, set `density variable;` at the top level
of `turbulenceProperties`. Define `div(rhoPhi,k)` and either
`div(rhoPhi,omega)` or `div(rhoPhi,epsilon)` in `system/fvSchemes`.
Single-phase incompressible transport uses `phi`.

## Changes in this fork

- Register the four models in both the incompressible and variable-density
  VOF selection tables. Use v2606 field grouping and coupled boundary updates.
- Reuse the same viscosity limiter for production and eddy viscosity.
  The `lambda2` and `alphaBS` coefficients control the near-potential-flow
  limiter and buoyancy term independently. In the model's `<model>Coeffs`
  dictionary, set either coefficient to zero to disable its contribution.
  With a `rho` field and active buoyancy, provide `constant/g`.
- Use `sigmaEps` for epsilon diffusion. For `kEpsilonStab` its default is
  1.3. To reproduce the previous diffusion coefficient, set `sigmaEps` to
  the former `sigmak` value (1.0 by default).

The upstream `Tutorials` directory is unchanged and targets OpenFOAM v1712.

## Use of generative AI

OpenAI Codex assisted with comparing the v2606 port against the upstream
source, checking compilation and shared-library dependencies, and drafting
this README.

## Credit and license

Please cite B. E. Larsen and D. R. Fuhrman (2018),
[On the over-production of turbulence beneath surface waves in Reynolds-averaged Navier–Stokes models](https://doi.org/10.1017/jfm.2018.577),
*Journal of Fluid Mechanics* **853**, 419–460.

The original authors acknowledge funding from the Independent Research Fund
Denmark through the SWASH project (grant 8022-00137B).

The model source files use the [GNU General Public License, version 3](LICENSE)
or any later version. See the individual source headers for copyright notices.
