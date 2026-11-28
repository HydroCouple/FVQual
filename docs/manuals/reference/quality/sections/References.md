@page fvq_quality_ref_references References

@tableofcontents

## Literature cited in this volume

Barth, T. J., and Jespersen, D. C. (1989). "The design and application of upwind schemes on
unstructured meshes." AIAA Paper 89-0366, 27th AIAA Aerospace Sciences Meeting, Reno, NV.
— The gradient limiter of @ref fvq_quality_ref_ch5_transport "Section 5.6.2".

Bowen, I. S. (1926). "The ratio of heat losses by conduction and by evaporation from any water
surface." *Physical Review*, 27(6), 779–787. — The coupling of the sensible to the latent flux,
@ref fvq_quality_ref_ch2_surface_heat "Section 2.3.5".

Cash, J. R., and Karp, A. H. (1990). "A variable order Runge–Kutta method for initial value problems
with rapidly varying right-hand sides." *ACM Transactions on Mathematical Software*, 16(3),
201–222. DOI 10.1145/79505.79507. — The embedded tableau of
@ref fvq_quality_ref_ch8_integration "Section 8.4".

Chapra, S. C. (1997). *Surface Water-Quality Modeling*. McGraw-Hill, New York. — First-order decay with
temperature correction, Streeter–Phelps and the oxygen and nutrient stoichiometry of
@ref fvq_quality_ref_ch9_templates.

Chapra, S. C., Pelletier, G. J., and Tao, H. (2008). *QUAL2K: A Modeling Framework for Simulating
River and Stream Water Quality, Version 2.11: Documentation and Users Manual*. Civil and
Environmental Engineering Department, Tufts University, Medford, MA. — The form of the
dissolved-oxygen and eutrophication template.

Cole, T. M., and Wells, S. A. (2006). *CE-QUAL-W2: A Two-Dimensional, Laterally Averaged,
Hydrodynamic and Water Quality Model, Version 3.5*. Instruction Report EL-06-1, U.S. Army Engineer
Research and Development Center, Vicksburg, MS. Current documentation:
[CE-QUAL-W2 manuals](https://ce-qual-w2-erdc.github.io/documentation/). — The bulk surface heat
balance, the surface and penetrating shortwave split (`BETA`), the cloud corrections, the computed
shortwave when `SROC` is off, and the treatment of settling as a separate operator.

Cooper, P. I. (1969). "The absorption of radiation in solar stills." *Solar Energy*, 12(3), 333–346.
— The solar declination of @ref fvq_quality_ref_ch2_surface_heat "Section 2.6".

Griewank, A., and Walther, A. (2008). *Evaluating Derivatives: Principles and Techniques of
Algorithmic Differentiation*, 2nd ed. SIAM, Philadelphia. — Tape-based forward and reverse modes and
checkpointing, @ref fvq_quality_ref_ch10_derivatives.

Meinel, A. B., and Meinel, M. P. (1976). *Applied Solar Energy: An Introduction*. Addison-Wesley,
Reading, MA. — The clear-sky air-mass transmittance \f$0.7^{m^{0.678}}\f$.

Murray, F. W. (1967). "On the computation of saturation vapor pressure." *Journal of Applied
Meteorology*, 6(1), 203–204. — The Tetens form of the saturation vapor pressure,
@ref fvq_quality_ref_ch2_surface_heat "Section 2.3.4".

Press, W. H., Teukolsky, S. A., Vetterling, W. T., and Flannery, B. P. (1992). *Numerical Recipes in
C: The Art of Scientific Computing*, 2nd ed., Section 16.2. Cambridge University Press. — The
quality-controlled step and its constants (`SAFETY`, `PGROW`, `PSHRNK`, `ERRCON`), inherited through
SWMM's `odesolve.c`.

Shang, F., Uber, J. G., and Rossman, L. A. (2008). *EPANET Multi-Species Extension User's Manual*.
EPA/600/S-07/021, U.S. Environmental Protection Agency, Cincinnati, OH. — The declarative,
data-driven multispecies reaction network; the relationship is conceptual
([MSX manual, introduction](https://epanetmsx2manual.readthedocs.io/en/latest/1_introduction.html)).

Streeter, H. W., and Phelps, E. B. (1925). *A Study of the Pollution and Natural Purification of the
Ohio River*. Public Health Bulletin 146, U.S. Public Health Service, Washington, DC. — The oxygen-sag
solution the dissolved-oxygen template is tested against.

Swinbank, W. C. (1963). "Long-wave radiation from clear skies." *Quarterly Journal of the Royal
Meteorological Society*, 89(381), 339–348. — The clear-sky emissivity
\f$9.37\times10^{-6}\,T_{a,K}^2\f$ of @ref fvq_quality_ref_ch2_surface_heat "Section 2.3.2".

Tetens, O. (1930). "Über einige meteorologische Begriffe." *Zeitschrift für Geophysik*, 6, 297–309. —
The saturation vapor pressure formula.

van Leer, B. (1979). "Towards the ultimate conservative difference scheme. V. A second-order sequel to
Godunov's method." *Journal of Computational Physics*, 32(1), 101–136. — MUSCL reconstruction,
@ref fvq_quality_ref_ch5_transport "Section 5.6".

Zalesak, S. T. (1979). "Fully multidimensional flux-corrected transport algorithms for fluids."
*Journal of Computational Physics*, 31(3), 335–362. — The flux corrector of
@ref fvq_quality_ref_ch5_transport "Section 5.7".

## Software lineage

The expression evaluator and the ODE integrator began as OpenSWMM's `MathExpr` and `OdeSolver`
sources, which descend from SWMM's `mathexpr.c` and `odesolve.c`; the inspected upstream revision and
FVQual's first import are recorded in @ref fvq_lineage. FVQual adds the well-formedness check of the
parser, the reaction scopes and area conversions, the derived fields and the reaction-step derivatives.
The CE-QUAL-W2 material is used for coefficients and formulations, cited above; FVQual's finite-volume
deposition of heat, its settling sweep and its transport are its own implementations. The field
evidence for the assembled heat budget is the DeGray Lake comparison of
@ref fvq_application_ch4_degray.
