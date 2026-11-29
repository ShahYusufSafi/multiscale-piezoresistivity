# Uniaxial channel — theory

Theory for `Uniaxial.ipynb`, moved out of the notebook. The part and section numbers match the Parts of the notebook.


# Part 1 — Theory: valley repopulation

*Companion note to the effective-mass foundation (Part 2 of the notebook). Where the mass work ends — six fixed ellipsoids with their longitudinal and transverse masses — this picks up, and asks how strain moves carriers between those ellipsoids to produce a strain-dependent conductivity $\sigma(\varepsilon)$.*

**Note:** The masses never change; the populations do. This is the important fact of this channel, and the rest is its consequence.

Strain does not reshape any valley. It shifts each valley's energy, and by doing so redistributes carriers among the six fixed ellipsoids. Because those ellipsoids point along different axes and present a heavy mass along one direction and a light mass across the others, moving carriers from one group of valleys to another changes how the crystal conducts overall — even though none of the masses has moved. The valley shapes $m_l, m_t$ are frozen; only their occupations $n_i(\varepsilon)$ respond to this type of strain. The shapes stay fixed because the shift $\Xi_u(\hat m_i\cdot\varepsilon\cdot\hat m_i)$ is independent of $k$ and so leaves the curvature untouched, while the occupations move because they are Boltzmann weights evaluated on the shifted energies.

It is worth contrasting this with the cyclotron picture. There, tilting the magnetic field changed the *apparent* mass by geometrically projecting a fixed tensor onto a new direction (Hamaguchi, *Basic Semiconductor Physics*, 4th ed., Sect. 2.1, Eq. (2.21) and Fig. 2.6). Here, strain changes the *occupancy* of valleys whose tensors stay exactly as they were. Both leave the masses untouched; they simply do different things to the same set of cigars — one projects, the other repopulates.


## 1.1 Strain application and its effect on valley energies

It was shown by Herring (*Bell Syst. Tech. J.* **34**, 237 (1955); summarised in Herring & Vogt, *Phys. Rev.* **101**, 944 (1956), p. 950) that two effects dominate the change of resistivity with strain in a many-valley semiconductor. The first is the change in the population of the valleys, because strain shifts the constant-energy valleys by different amounts. The second is the change of the relaxation times, because strain also shifts the valleys that electrons can scatter into by intervalley scattering; this matters only when intervalley scattering is significant. Here we consider only the **change of the population, assuming a relaxation time that does not change with strain** and is the same in every valley. Both effects are included in the first-principles mobility calculation of Roisin et al., *npj Comput. Mater.* **10**, 242 (2024), which computes the phonon-limited mobility of strained Si from the full electron–phonon scattering.

Under strain each valley shifts in energy by the Herring–Vogt form (Herring & Vogt, *Phys. Rev.* **101**, 944 (1956), Sec. 3, Table II and Eqs. (25)–(29); written compactly as in Hamaguchi, Sect. 6.3.8, Eq. (6.244)):

$$\Delta E_i(\varepsilon) = \Xi_d\,\mathrm{Tr}(\varepsilon) \;+\; \Xi_u\,\big(\hat m_i^{\mathsf T}\, \varepsilon\, \hat m_i\big),$$

a sum of two contributions of very different character. The first, $\Xi_d\,\mathrm{Tr}(\varepsilon)$, is hydrostatic — it raises or lowers every valley by the same amount, belongs to the $\Gamma_1$ channel, and the valleys are indistinguishable under it. The second term depends on how each valley's own axis is oriented relative to the strain, and therefore shifts the six valleys by *different* amounts. Its traceless part is the $\Gamma_{12}$ piece (for a ⟨100⟩ valley, $\hat m_i^{\mathsf T}\varepsilon\,\hat m_i = \varepsilon_{xx}$ still contains the hydrostatic part $\mathrm{Tr}(\varepsilon)/3$), and it is the sole origin of the splitting.

**The quadratic form:** $\hat m_i$ is **not a mass** — it is the *unit vector* along valley $i$'s axis. The same unit vector defines the direction along which the mass is $m_l$:

$$M_i^{-1} = \frac{1}{m_t}\big(I - \hat m_i \hat m_i^{\mathsf T}\big) + \frac{1}{m_l}\,\hat m_i \hat m_i^{\mathsf T}$$

The sandwich $\hat m^{\mathsf T}\varepsilon\,\hat m$ computes **the fractional stretch of the crystal along the direction $\hat m$**:

$$\hat m^{\mathsf T}\varepsilon\,\hat m = \sum_{\alpha\beta} m_\alpha\, \varepsilon_{\alpha\beta}\, m_\beta$$

Mechanically it is two stages. First $\varepsilon\hat m$ (matrix × vector) gives how the arrow is *displaced*. Then $\hat m^{\mathsf T}(\cdot)$ (dot product) keeps only the component **along the original direction** — discarding sideways displacement, which is rotation rather than stretching.

For silicon's ⟨100⟩ valleys, $\hat m_{1,2}=(\pm1,0,0)$, $\hat m_{3,4}=(0,\pm1,0)$, $\hat m_{5,6}=(0,0,\pm1)$, so each valley feels only the diagonal strain along its own axis:

$$\Delta E_{x} = \Xi_d\,\mathrm{Tr}(\varepsilon) + \Xi_u\,\varepsilon_{xx}, \qquad
\Delta E_{y} = \Xi_d\,\mathrm{Tr}(\varepsilon) + \Xi_u\,\varepsilon_{yy}, \qquad
\Delta E_{z} = \Xi_d\,\mathrm{Tr}(\varepsilon) + \Xi_u\,\varepsilon_{zz}$$

Subtracting any two removes the hydrostatic term:

$$\Delta E_x - \Delta E_y = \Xi_u(\varepsilon_{xx} - \varepsilon_{yy})$$

**$\pi_{44}$ vanishes:**  For a pure shear ($\varepsilon_{xy}=\gamma$, all else zero) and $\hat m = (1,0,0)$: the displacement $\varepsilon\hat m = (0,\gamma,0)$ is *purely sideways*, so the dot product returns **zero**. All six axis-aligned valleys give zero — shear tilts an axis-aligned arrow without lengthening it. No splitting, no repopulation, no response.

The contrast proves it is geometry, not something special about shear: germanium's ⟨111⟩ valleys have $\hat m = (1,1,1)/\sqrt3$, giving $\hat m^{\mathsf T}\varepsilon\hat m = \tfrac{2}{3}(\varepsilon_{xy}+\varepsilon_{yz}+\varepsilon_{zx}) + \ldots \neq 0$. A diagonal arrow has components along two Cartesian directions at once, so part of the shear push lands along the arrow itself. Ge splits under trigonal shear; Si structurally cannot.


## 1.2 Repopulation, and annihilation of the hydrostatic part

The total carrier number is fixed. Strain cannot create or destroy electrons - only rearrange them, weighted by the thermal factor on the shifted edges:

$$n_i(\varepsilon) = n \cdot \frac{\exp\!\left(-\Delta E_i(\varepsilon)/k_BT\right)}{\sum_j \exp\!\left(-\Delta E_j(\varepsilon)/k_BT\right)}$$

The hydrostatic shift $\Xi_d\,\mathrm{Tr}(\varepsilon)$ is common to every valley, so it appears identically in the numerator and in every denominator term; the factor $\exp(-\Xi_d\,\mathrm{Tr}(\varepsilon)/k_BT)$ divides out and vanishes. **The coefficient $\Xi_d$ never appears** — which implies $\Gamma_1 \perp \Gamma_{12}$.

**Note:** the valley populations use Boltzmann weights, $n_i \propto e^{-\Delta E_i/k_BT}$. This assumes that all six valleys share one Fermi level, because intervalley scattering is much faster than any change in strain (Herring & Vogt 1956, Eq. (26)), and that the electrons are non-degenerate, i.e. $n \ll N_c \approx 2.8\times10^{19}\,\text{cm}^{-3}$, where Fermi–Dirac reduces to Boltzmann. Both hold for Smith's samples ($n \approx 4\times10^{14}\,\text{cm}^{-3}$) and for our e-ph runs ($10^{17}\,\text{cm}^{-3}$). Above about $10^{18}\,\text{cm}^{-3}$ the Fermi–Dirac form is needed and the repopulation becomes weaker, which makes the doping dependence of $\pi$ a useful later benchmark.


## 1.3 Conductivity

Using the population above:

$$\sigma_{\alpha\beta}(\varepsilon) = e^2\tau \sum_{i=1}^{6} n_i(\varepsilon)\,(M_i^{-1})_{\alpha\beta}$$

The six inverse-mass tensors are the same diagonal object permuted by valley axis: $\pm k_x$ carries $\mathrm{diag}(1/m_l,1/m_t,1/m_t)$, $\pm k_y$ carries $\mathrm{diag}(1/m_t,1/m_l,1/m_t)$, $\pm k_z$ carries $\mathrm{diag}(1/m_t,1/m_t,1/m_l)$. The *inverse* mass enters because a valley conducts least along the direction its electrons are heavy — Drude with the mass in the denominator.

Due to symmetry, at equal populations each Cartesian direction receives one heavy and two light contributions in identical proportion, so the anisotropies average away and the crystal conducts isotropically.

### Constraint: $\pi_{11} = -2\pi_{12}$

Every valley has the same $\mathrm{Tr}(M^{-1}) = 1/m_l + 2/m_t$. Repopulation only moves carriers *between* valleys, so

$$\sigma_{xx} + \sigma_{yy} + \sigma_{zz} = e^2\tau \sum_i n_i\,\mathrm{Tr}(M_i^{-1}) = \text{const}$$

is **conserved under any strain**. Differentiating at $\varepsilon=0$ with $\sigma_{yy}=\sigma_{zz}$ by symmetry gives $\delta\sigma_{yy} = -\tfrac12\delta\sigma_{xx}$, hence

$$\boxed{\pi_{11} = -2\,\pi_{12}}$$

This serves as a validation gate on our results, which constrains them physically. Smith's measured ratio is $\pi_{11}/\pi_{12} = -102.2/53.4 = -1.91$; the 4 % deviation from $-2$ comes from effects this model leaves out, mainly the change of the relaxation times with strain (Herring's second effect, §1.1).


# Part 2 — Theory: effective masses

## 2.1 The cyclotron experiment and the meaning of effective mass

The effective mass is a property of the band where electron lives in; not a property the electron. Where the band curves gently, an electron responds sluggishly to a force and behaves as if heavy; where the band curves sharply, it responds readily and behaves as if light. The mass is therefore the curvature of the energy surface, and because a valley curves differently along its axis than across it, a single valley has not one mass but two — a heavy one along its long direction and a light one across it.

Historically these masses were measured, not computed, and the cyclotron resonance experiment is the classic route. Placing the crystal in a magnetic field forces the electrons to orbit, and the frequency of that orbit depends on the mass they present to the field. By tilting the field relative to the crystal axes, one probes different combinations of the longitudinal and transverse masses and disentangles the two. Our task here is the computational counterpart: rather than watching electrons orbit, we read the curvature of the band directly from a first-principles calculation and recover the same two numbers the experiment yields.

**Validation target** — Hamaguchi, *Basic Semiconductor Physics*, Ch. 2 (Cyclotron Resonance and Energy Band Structures), p. 74: $m_l = 0.98\,m_e$, $m_t = 0.19\,m_e$.

*In the notebook: Part 2, "Effective masses: validation target".*


## 2.2 Effective masses from directional band curvature

The effective-mass relations used here are standard: the expansion of a nondegenerate band around its extremum and the resulting effective mass are derived in Yu & Cardona, *Fundamentals of Semiconductors*, 4th ed., Sect. 2.6.1, Eqs. (2.38)–(2.40), and the anisotropic mass tensor of the Si conduction valleys, $\mathrm{diag}(m_l, m_t, m_t)$ permuted for the other axes, is given in Sect. 4.2.3.

The effective mass is the curvature of $E(\mathbf{k})$ at the valley minimum, and curvature is **directional**. Expanding the band around the minimum $\mathbf{k}_0$,

$$E(\mathbf{k}) = E_0 + \frac{\hbar^2}{2}\sum_{ij}(k-k_0)_i\,(M^{-1})_{ij}\,(k-k_0)_j,
\qquad (M^{-1})_{ij} = \frac{1}{\hbar^2}\frac{\partial^2 E}{\partial k_i\,\partial k_j},$$

so the inverse-mass tensor **is** the Hessian of the band. For the ellipsoidal ⟨100⟩ valley it is diagonal in the valley frame:

$$\frac{\partial^2 E}{\partial k_\parallel^2} = \frac{\hbar^2}{m_l}, \qquad \frac{\partial^2 E}{\partial k_\perp^2} = \frac{\hbar^2}{m_t}.$$

*In the notebook: Part 2, "Effective masses from directional band curvature", which describes the two k-point legs used to measure these two curvatures.*


## 2.3 Why a parabolic fit, and not a direct second derivative

The effective mass is by definition the band curvature, so it is tempting to evaluate $\partial^2 E/\partial k^2$ directly by finite differences. We fit a parabola instead, for three reasons — all consequences of the data being **discrete and numerically noisy** rather than a smooth analytic function.

**Noise amplification.** A second difference $\big(E_{i+1}-2E_i+E_{i-1}\big)/\Delta k^2$ subtracts nearly-equal numbers twice, amplifying eigenvalue noise like $1/\Delta k^2$. A least-squares parabola uses *all* points in the window and averages the noise down instead.

**Use of all sampled points.** A three-point difference uses three neighbours and discards the rest; the fit extracts one curvature coefficient from $\sim\!11$ points, so no single off-point distorts the result.

**The minimum lies between grid points.** A finite difference is anchored to the grid; the fit locates the true vertex $k_0$ *and* its curvature simultaneously.

Crucially the fit does **not** avoid the second derivative — it is the robust estimator of it. Writing $E(k)\approx E_0 + C\,(k-k_0)^2$ gives $\partial^2E/\partial k^2 = 2C$, so

$$\frac{m^*}{m_e} = \frac{\hbar^2/2m_e}{C} = \frac{3.80998~\mathrm{eV\,\text{Å}^2}}{C}.$$

This is also the physically correct model: near the minimum the band genuinely *is* parabolic, so the parabola is the form the data is expected to obey. The residuals are themselves a diagnostic — systematic misfit signals the window has reached the anharmonic region and should be narrowed.

*In the notebook: Part 2, "Parabolic fit"; the formula is implemented in `effective_mass()`.*


## 2.4 Sampling the mass legs: step size and fit window

The masses are measured on two straight k-point lines ("legs") through the conduction-band minimum $\mathbf k_0$ of the unstrained cell: the L leg along the valley axis gives $m_l$, the T leg perpendicular to it gives $m_t$. Both are evaluated non-self-consistently on the SCF charge density, so only the k-points differ from a normal band run.

**Locating $\mathbf k_0$ and the leg directions.** $\mathbf k_0$ is the lowest conduction-band point on the sweep path ($X_\parallel \to \Gamma \to X_\perp$) of the $\varepsilon = 0$ run, checked to lie at $|\mathbf k_0| = 0.85\,(2\pi/a)$. The L direction is $\hat{\mathbf k}_0$ itself, and the T direction is $\hat{\mathbf k}_0 \times \hat z$, normalised. This works for the x- and y-valleys, which are the two on the path; it would fail for a valley along $z$.

**Leg half-width.** The sweep path has `KPATH_POINTS_PER_SEGMENT` = 40 points on each Γ–X segment, so its step is

$$h_\text{path} = \frac{|\Gamma X|}{39} = \frac{2\pi/a}{39} = \frac{1.157\ \text{Å}^{-1}}{39} = 0.0297\ \text{Å}^{-1}.$$

The leg half-width is set to one such step, $\delta = h_\text{path}$. Two conditions make this a sufficient choice:

1. The true minimum lies within half a step of the lowest grid point of the path, $\pm 0.0148\ \text{Å}^{-1}$, so it always lies inside a leg of $\pm 0.0297\ \text{Å}^{-1}$.
2. The fit window must also fit around the true minimum. With the window below, the worst case is $0.0148 + 0.0102 = 0.025\ \text{Å}^{-1} < 0.0297\ \text{Å}^{-1}$.

**Leg spacing and fit window.** Each leg has `MASS_LEG_POINTS` = 30 points over $2\delta = 0.0593\ \text{Å}^{-1}$, so the spacing is $h_\text{leg} = 0.0593/29 = 0.0020\ \text{Å}^{-1}$. The parabola is fitted with `half_window` = 5, i.e. 11 points over $w = 5\,h_\text{leg} = 0.0102\ \text{Å}^{-1}$ on each side of the minimum.

**Energy resolution.** Inside this window the band rises by $\hbar^2 w^2/2m$:

$$\Delta E_L = \frac{3.81 \times 0.0102^2}{0.956} = 0.42\ \text{meV}, \qquad \Delta E_T = \frac{3.81 \times 0.0102^2}{0.193} = 2.1\ \text{meV}.$$

`OUTCAR` and `vasprun.xml` round eigenvalues to 4 decimals (0.1 meV), which is a large part of $\Delta E_L$; this rounding caused the earlier unstable $m_l$. The eigenvalues are therefore read from `vaspout.band.h5`, which stores them in double precision. The noise there is about $10^{-7}$ eV, judged from the splitting of bands that are degenerate by symmetry.

**Independence of the window.** On an earlier run with $\delta = 0.039\ \text{Å}^{-1}$ ($h_\text{leg} = 0.0027\ \text{Å}^{-1}$), $m_l = 0.9558$ for `half_window` = 3, 4 and 5 ($w \le 0.013\ \text{Å}^{-1}$). Wider windows move $m_l$ by at most 0.5 %, because the minimum at $0.85\,\Gamma X$ is not a symmetry point and the band along the axis has a $k^3$ term there. As long as the two conditions above hold, the result therefore does not depend on the choice of $\delta$. $m_t$ changes smoothly by +0.6 % over the same range, as expected for a band that is symmetric across the valley.

The leg end points are written to `KPOINTS.line` with 4 decimals, which moves them by up to $10^{-4}\ \text{Å}^{-1}$. The fit uses the actual k-coordinates stored in `vaspout.band.h5`, so this has no effect on the masses.

*In the code: `config_generate_legs.py` builds the legs; `params.KPATH_POINTS_PER_SEGMENT` and `params.MASS_LEG_POINTS` set the counts; the fit and `half_window` are in notebook Part 2.*


# Part 3 — Theory: the strain sweep

## 3.1 The valley split under a broken-symmetry axis (2 vs 4)

Silicon's six ⟨100⟩ conduction valleys are equivalent when the cubic symmetry is intact, however when a Cartesian axis is singled out, by a magnetic field or by strain, the six valleys fall into two classes by their orientation relative to that axis: the 2 valleys whose long axis lies along the chosen direction, and the 4 whose long axes lie in the perpendicular plane.

The cyclotron-resonance experiment shows the same partition (Hamaguchi, Sect. 2.1, Fig. 2.6). With the magnetic field tilted by $\theta$ from $[001]$ in the $(110)$ plane, the direction cosine between the field and the valley axis is

$$\gamma = \pm\cos\theta \ \ (\text{valleys } 5,6:\ \pm z),
\qquad
\gamma = \pm\tfrac{1}{\sqrt{2}}\sin\theta \ \ (\text{valleys } 1,2,3,4:\ \pm x, \pm y),$$

so the $\pm z$ valleys present their heavy axis along $[001]$ and the others mainly a light axis.

Uniaxial strain along $[100]$ gives similar partition, rotated: $\{\pm x\}$ (2 on-axis) and $\{\pm y, \pm z\}$ (4 off-axis). $\Xi_u$ shifts the 2 relative to the 4, the carriers redistribute so that $n_x \neq n_y = n_z$, which the inequality breaks the isotropy of $\sigma$ and produces $\pi_{11} - \pi_{12}$.

*In the notebook: Part 3, the split of the band path into the $X_\parallel$ and $X_\perp$ legs.*


## 3.2 Split from deformation-potential tensor

The strain Hamiltonian is the deformation-potential tensor contracted with the strain tensor, $\hat H_\varepsilon = \Xi_{\alpha\beta}\,\varepsilon_{\alpha\beta}$. Each $\Delta$ valley is nondegenerate, and by nondegenrate perturbation  thoery; to first order this operator shifts the valley by its expectation value (one number per valley). In the Herring–Vogt form (§1.1), for a valley with axis $\hat a$,

$$\Delta E(\varepsilon)=\Xi_d\,\mathrm{Tr}(\varepsilon)+\Xi_u\,(\hat a\cdot\varepsilon\cdot\hat a).$$

For the two families ($\hat a=\hat x$ on-axis, $\hat a=\hat y$ off-axis):

$$\Delta E_\parallel=\Xi_d\,\mathrm{Tr}\,\varepsilon+\Xi_u\varepsilon_{xx},\qquad
\Delta E_\perp=\Xi_d\,\mathrm{Tr}\,\varepsilon+\Xi_u\varepsilon_{yy},$$

$$\text{split}=\Delta E_\parallel-\Delta E_\perp=\Xi_u(\varepsilon_{xx}-\varepsilon_{yy}).$$

The trace term is the same for both families and cancels, so the split depends on $\Xi_u$ alone, is linear in strain, and is zero at $\varepsilon = 0$.

**Clamped cell, not Poisson-relaxed.** A free bar stretched along $x$ contracts in the perpendicular directions by Poisson's ratio, $\varepsilon_{yy} = \varepsilon_{zz} = -\nu\,\varepsilon_{xx}$ (for Si along [100], $\nu = C_{12}/(C_{11}+C_{12}) \approx 0.28$). We do not reproduce this in the DFT cells. Instead we use a clamped cell: only the lattice vectors' $x$ components are scaled, $\mathrm{diag}(1+\varepsilon, 1, 1)$, and the transverse directions are held fixed ($\varepsilon_{yy} = \varepsilon_{zz} = 0$, see `config_generate.py`), so the strain tensor has a single nonzero component. This is allowed because the deformation potentials are coefficients of the individual strain components, not of a particular loading: the band shift for any strain state follows from them by linearity, and the conversion from strain to an applied stress is done afterwards with the elastic constants (notebook Part 5). With the clamped cell the slope of the split against $\varepsilon$ is $\Xi_u$ itself; with Poisson-relaxed transverse directions it would be $\Xi_u(1+\nu)$. The clamped cell also makes $\Xi_d$ directly visible, see below.

$\Xi_u$ is taken as the slope of a straight-line fit through all strain points, not as one $\Delta E$ divided by one $\varepsilon$. The fit shows whether the relation is linear over the strain range, and any extraction bias common to all strain points cancels in the slope.

**Where $\Xi_d$ is.** The split removes the hydrostatic term, so $\Xi_d$ cannot be obtained from it; it is in the absolute shift of each valley, which needs the energy alignment of §3.3. Averaging the three valley families gives

$$\tfrac13\left(\Delta E_x + \Delta E_y + \Delta E_z\right) = \Xi_d\,\mathrm{Tr}\,\varepsilon + \tfrac{\Xi_u}{3}\left(\varepsilon_{xx}+\varepsilon_{yy}+\varepsilon_{zz}\right) = \left(\Xi_d + \tfrac{\Xi_u}{3}\right)\mathrm{Tr}\,\varepsilon,$$

so the aligned, valley-averaged conduction shift per unit $\mathrm{Tr}\,\varepsilon$ is $\Xi_d + \Xi_u/3$, and with $\Xi_u$ known from the split, $\Xi_d$ follows by subtraction.

In the clamped cell this is simpler. The off-axis valleys have $\varepsilon_{yy} = 0$, so their shift contains only the trace term, $\Delta E_\perp = \Xi_d\,\mathrm{Tr}\,\varepsilon = \Xi_d\,\varepsilon$, and the slope of the aligned off-axis edge is $\Xi_d$ directly; the on-axis valleys give $\Xi_d + \Xi_u$. The nonlinear series gives $\Xi_d = -0.002$ eV and $\Xi_u = 8.887$ eV; the linear series gives $\Xi_d = -0.04$ eV and $\Xi_u = 8.897$ eV. The two $\Xi_d$ values differ because the core potential is printed in `OUTCAR` with only 4 decimals (0.1 meV), which adds about 0.03 meV of error to every aligned edge; divided by the spread of the strains this becomes about $\pm 0.02$ eV on the slope for the linear series ($|\varepsilon| \le 10^{-3}$) but only $\pm 0.002$ eV for the nonlinear series ($|\varepsilon| \le 10^{-2}$). Both are therefore consistent with zero, and $\Xi_d$ is best taken from the nonlinear series. $\Xi_u$ needs no alignment and is not affected. The hydrostatic channel gives an independent check: its aligned conduction shift, $a_c = 8.94$ eV per unit linear strain, is $2.98$ eV per unit $\mathrm{Tr}\,\varepsilon$, so $\Xi_d = 2.98 - \Xi_u/3 = +0.02$ eV. Both channels give $\Xi_d \approx 0$ in this reference. This small value is a property of Si with the core-potential alignment, not a consequence of the clamping; the clamping only makes the off-axis shift equal to $\Xi_d$. Published values of $\Xi_d$ scatter widely because they depend on the energy reference (Hamaguchi, Table 6.1, lists $\simeq 5$ and $1.1$ eV).

The split therefore belongs to the $\Gamma_{12}$ (uniaxial) channel and needs no alignment, while the aligned absolute edge belongs to the $\Gamma_1$ (hydrostatic) channel and depends on the alignment.

*In the notebook: Part 3, the sweep cell (`split`, `np.polyfit(eps, split, 1)`).*


## 3.3 Energy alignment across the strain sweep

In a periodic calculation there is no vacuum to define the zero of energy, so VASP sets the average electrostatic potential of the cell to zero. When the cell is strained, this average moves relative to the atoms, so eigenvalues from two strain states are measured from two different zeros, and subtracting them directly mixes the physical band shift with the shift of the zero.

We therefore measure eigenvalues from the average electrostatic potential at the ion cores, $E^\text{aligned} = E - \langle V_\text{core}\rangle$. The core regions hold deep, tightly bound levels far from the band-edge physics, so they follow the shift of the zero and respond only weakly to the strain (model-solid approach of Van de Walle & Martin). The size of the effect is large: in the hydrostatic sweep the raw CBM falls by 0.50 eV from $\varepsilon = -1\,\%$ to $+1\,\%$, while the aligned CBM rises by 0.18 eV, because the reference itself moves by 0.67 eV.

The alignment is needed for absolute band edges, i.e. for $\Xi_d$ and for the separate $a_c$, $a_v$. It is not needed for the valley split or for the gap, because both energies come from the same calculation and the offset cancels in the difference; this is also why $\Xi_u$ does not depend on the alignment.

*In the notebook: Part 3, `core_alignment` in the sweep cell.*


## 3.4 Band edges versus band curvatures

The masses (Part 2) are second derivatives in $k$, $(m^*)^{-1} \propto \partial^2 E/\partial k^2$: they need the shape of the band at its minimum, which is why they are measured on dedicated, densely sampled legs with full-precision eigenvalues (§2.4). The deformation potentials are first derivatives in strain, $\Xi \sim \partial E_\text{edge}/\partial\varepsilon$, and a band edge is a single number, the energy of the valley floor. The sweep therefore needs only the minimum of each leg of the ordinary band path $X_\parallel \to \Gamma \to X_\perp$, which passes through both valley floors; no curvature is fitted in the sweep and no mass enters it.

Running the mass legs at each strain point would give $dm/d\varepsilon$, the strain dependence of the masses, which is needed for the mass contribution to $\pi_{44}$.

*In the notebook: Part 3, the sweep cell uses `.min()` on each leg; the mass legs are built by `config_generate_legs.py` (§2.4).*


---

## Overlaps with other files (to resolve later)

The same theory also appears in these places:

| topic | here | also in |
|---|---|---|
| Herring–Vogt form $\Xi_d\,\mathrm{Tr}(\varepsilon) + \Xi_u\,\hat m^{\mathsf T}\varepsilon\hat m$ | §1.1 | `../DPT.md`, "The Herring–Vogt form" (as $\hat a$, Eq. (8)); `../structure_to_strain_tutorial.md`, §6 |
| $\Xi_d$ common to all valleys, cancels from occupation ratios | §1.1, §1.2 | `../DPT.md`, "The Herring–Vogt form" |
| $\pi_{44} = 0$ for ⟨100⟩ valleys under shear | §1.1 | `../DPT.md`, "Consequence for the shear channel"; `../structure_to_strain_tutorial.md`, §6 and summary |
| Ge ⟨111⟩ valleys split under trigonal shear | §1.1 | `../structure_to_strain_tutorial.md`, §6 "The Ge contrast" |
| Strain channels $\Gamma_1$, $\Gamma_{12}$, $\Gamma_{25'}$ | §1.1 | `../readme.md`, §3 "Strain channels" |
| Conductivity from band structure | §1.3 | `../readme.md`, §2 "From bands to conductivity" |
| Cyclotron picture: tilted field projects a fixed mass tensor | Part 1 intro, §2.1, §3.1 | — |
| Herring–Vogt form and the split $\Xi_u(\varepsilon_{xx}-\varepsilon_{yy})$ | §1.1, §3.2 | `../DPT.md`, "The Herring–Vogt form" |
| Energy alignment with the core potential | §3.3 | `../outcar_io.py` (`extract_run`), hydrostatic notebook Part 1 |
