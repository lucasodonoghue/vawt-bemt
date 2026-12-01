# VAWT BEMT: performance model for vertical-axis wind turbines

A Blade Element Momentum Theory (BEMT) model in Python that predicts the power coefficient $C_P$ of straight-bladed (H-rotor) vertical-axis wind turbines across a range of tip speed ratios $\lambda$. I wrote it for my MEng dissertation at the University of Manchester (2025), where it was validated against measured data from the 500 kW VAWT 850 and a 12 kW H-rotor.

BEMT trades some accuracy for speed. A $C_P$ estimate at one tip speed ratio takes seconds, and a full power curve ($C_P$ against $\lambda$) takes minutes rather than the hours or days needed for an equivalent CFD study, which makes it useful for early-stage design and parameter studies.

![VAWT 850 validation](docs/figures/vawt850_validation.png)

## How it works

The model uses a **double-multiple streamtube** approach:

1. The rotor is split into horizontal slices up the blade height (to allow for blade taper), and each half-revolution is split into streamtubes.
2. In each streamtube, the thrust from blade element theory is matched to the thrust from momentum theory to find the axial induction factor $a$. Momentum thrust uses Glauert's empirical correction for heavily loaded streamtubes:

$$
C_{T,\text{mom}} =
\begin{cases}
4a(1-a), & a < 0.4 \\
0.86 + 1.56\,(a - 0.143)^2, & a \ge 0.4
\end{cases}
$$

3. Rather than iterating, both thrust curves are evaluated over 1,000 trial values of $a$ and the first crossing is taken as the solution. This graphical approach is robust and can identify multiple solutions at high rotor loading.
4. The downwind half of the rotor sees the wake of the upwind half, with a reduced inflow velocity $U_{in} = (1 - 2a)\,U_\infty$.
5. Tangential forces are integrated around the rotation and up the blade to give the torque coefficient, and $C_P = C_Q \lambda$.

### Correction factors

| Correction | Model | Effect |
|---|---|---|
| Finite aspect ratio | Lift reduced by $1/(1 + 2/AR)$, induced drag $C_L^2/(\pi AR)$ added | Accounts for 3D flow over finite-length blades |
| Tip loss | Prandtl (1957) tip-loss factor | Reduces loading near the blade tips |
| Dynamic stall | Gormont (1973) model with Strickland's (1979) adaptation | Delays stall at low $\lambda$, where angles of attack exceed the static stall angle |
| Supporting struts | Parasitic $C_P$ loss proportional to strut drag and $\lambda^3$ | Captures the losses that dominate at high $\lambda$ |

## Quick start

```bash
git clone https://github.com/lucasodonoghue/vawt-bemt.git
cd vawt-bemt
pip install -r requirements.txt
python bemt_vawt.py
```

This runs the VAWT 850 case and plots the power curve ($C_P$ against $\lambda$). The tip speed ratios are set by `tsr2` inside `bemt_model`. For a smooth curve, increase the number of points (the dissertation used 50).

## Inputs

```python
bemt_model(N=2, c0=2, H=24.3, R=17.5, t=0.36, m=70, l=30, Nbst=2, Cd_strut=0.02, b=2, Uinf=8)
```

| Parameter | Description |
|---|---|
| `N` | Number of blades |
| `c0` | Blade chord length (m), tapered 25% to the tip |
| `H` | Blade height (m) |
| `R` | Rotor radius (m) |
| `t` | Blade thickness (m) |
| `m` | Number of streamtubes |
| `l` | Number of vertical sections |
| `Nbst` | Number of supporting struts |
| `Cd_strut` | Strut drag coefficient |
| `b` | Strut chord length (m) |
| `Uinf` | Free-stream wind speed (m/s) |

To model a different turbine, change these inputs and point `file_path` at a lift and drag polar for the blade section at the right Reynolds number, $Re = \rho U c / \mu$.

## Validation

The VAWT 850 was a two-bladed 500 kW H-rotor that ran at Carmarthen Bay from 1990. Its blades use a NACA0018 profile with a 2 m chord tapering 25% to the tip, a 17.5 m radius and a 24.3 m blade height. The struts were modelled as NACA0030 sections with an estimated drag coefficient of 0.02.

In the dissertation, each correction was added in turn and compared against the measured data. Including all four corrections substantially reduced the overprediction of peak $C_P$ for both the VAWT 850 and the 12 kW H-rotor. The finite aspect ratio and strut corrections had the largest effect on peak $C_P$, while dynamic stall mainly improved agreement at low tip speed ratios.

## Data sources

- **Aerofoil polars:** Sheldahl, R.E. and Klimas, P.C. (1981). *Aerodynamic characteristics of seven symmetrical airfoil sections through 180-degree angle of attack for use in aerodynamic analysis of vertical axis wind turbines.* Sandia National Laboratories, SAND80-2114. Polars that cover post-stall angles are essential here, because the blades pass through very high angles of attack at low $\lambda$. XFOIL polars, which don't capture post-stall behaviour, gave a large overprediction.
- **VAWT 850 data:** Mays, I.D. et al. (1990). *The 500 kW VAWT 850 is now operating.* Modern Power Systems.

## Limitations and future work

- The Reynolds number is fixed for each run, although in reality it varies with azimuth angle.
- Flow expansion through the rotor and virtual camber effects are not modelled.
- Strut drag coefficients were estimated from the strut aerofoil and Reynolds number. Higher values give closer agreement at high $\lambda$, suggesting strut and blade-strut junction losses are underestimated.
- The predicted peak $C_P$ varies with the number of streamtubes, so results should be compared at a consistent discretisation.

## Author

Lucas O'Donoghue, MEng Mechanical Engineering, University of Manchester. [LinkedIn](https://www.linkedin.com/in/lucas-o-donoghue-18537636b/)

Released under the MIT License.
