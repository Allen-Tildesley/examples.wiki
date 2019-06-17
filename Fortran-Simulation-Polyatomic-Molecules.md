## Polyatomic Lennard-Jones program
The program `mc_nvt_poly_lj` conducts Monte Carlo simulations of a system of rigid molecules
composed of Lennard-Jones interaction sites.
For simplicity the sites are taken to be identical, although the program is easily generalized.
Molecular orientations are represented by quaternions,
which are used to calculate the rotation matrix
and hence the interaction site positions.

We test this with the three-site model of orthoterphenyl, a fragile glassformer,
described in the following publications amongst others.

* [LJ Lewis, G Wahnstrom, _Sol State Commun,_ __86,__ 295 (1993)](https://doi.org/10.1016/0038-1098(93)90376-X).
* [LJ Lewis, G Wahnstrom, _Phys Rev E,_ __50,__ 3865 (1994)](https://doi.org/10.1103/PhysRevE.50.3865).
* [S Mossa, E La Nave, HE Stanley, C Donati, F Sciortino, P Tartaglia, _Phys Rev E,_ __65,__ 041205 (2002)](https://doi.org/10.1103/PhysRevE.65.041205).
* [E La Nave, S Mossa, F Sciortino, P Tartaglia, _J Chem Phys,_ __120,__ 6128 (2004)](https://doi.org/10.1063/1.1650295).

We compare with the results of [Mossa et al (2002)](https://doi.org/10.1103/PhysRevE.65.041205).
The sites are arranged at the vertices of an isosceles triangle with bond angle 75 degrees,
LJ parameters &epsilon; = 5.276 kJ mol<sup>-1</sup>,
&sigma;=0.483nm,
and two equal bonds of length &sigma;.
The program employs the usual reduced units based on &epsilon; and &sigma;
and in these units the potential cutoff of [Mossa et al (2002)](https://doi.org/10.1103/PhysRevE.65.041205) is _R_<sub>c</sub>=2.612;
the pair potential is Lennard-Jones with a shifted-force correction term, linear in _r_,
to make the potential and its derivative vanish at _r_=_R_<sub>c</sub>.
Apart from the temperatures,
default program parameters were used throughout the tests.

Tests were performed at &rho;=0.32655 which is equivalent to &rho;<sub>4</sub>=1.108g cm<sup>-3</sup>
in [Mossa et al (2002)](https://doi.org/10.1103/PhysRevE.65.041205).
Comparisons of potential energy (_PE_=_E_-3 _T_ converted to kJ/mol with a factor 5.276)
were made with the fit given by eqn (23) of that paper.
Note that &epsilon;/k<sub>B</sub>&asymp;635 K.

_T_   | _E_        | _P_       | _T_ (K) | _PE_ (kJ/mol) | _PE_ (kJ/mol) eqn (23)
----- | -----      | -----     | -----   | -----         | -----
0.5   | -12.993(3) |  1.773(8) |  317    | -76.47(2)     | -76.945
1.0   | -9.817(9)  |  5.86(2)  |  635    | -67.62(5)     | -67.634
1.5   | -6.84(1)   |  9.38(4)  |  952    | -59.83(5)     | -60.011
2.0   | -4.07(1)   | 12.37(4)  | 1270    | -53.13(5)     | -53.265

A second set of tests was performed at _T_=0.6&asymp;380K
at the specified densities &rho;<sub>1</sub>, &hellip; &rho;<sub>5</sub> of [Mossa et al (2002)](https://doi.org/10.1103/PhysRevE.65.041205).
A set of starting configurations is provided in the [Data repository](https://github.com/Allen-Tildesley/data).
Here the excess pressure (_P_(ex)=_P_-&rho;_T_ converted to MPa
with a factor 77.75 based on the values of &epsilon; and &sigma;)
is compared with the fit given by eqn (28) and the coefficients in Table III of [Mossa et al (2002)](https://doi.org/10.1103/PhysRevE.65.041205).
NB the volumes to insert into the equation are those of their Table I,
which are specific to their system size.
In addition their eqn (29) with coefficients in Table V is a fit to their potential energy,
which we calculate from the simulation as described above.

Id    | &rho;   | _E_        | _P_     | _P_(ex) (MPa) | _P_(ex) (MPa) eqn (28) | _PE_ (kJ/mol) | _PE_ (kJ/mol) eqn (29)
----- | -----   | -----      | -----   | -----         | -----                  | ------        | ------
1     | 0.30533 | -11.625(4) | 0.45(1) | 20.7(7)       | 19.077                 | -70.83(2)     | -70.818
2     | 0.31240 | -11.914(6) | 1.01(2) | 64(2)         | 60.143                 | -72.36(3)     | -72.289
3     | 0.31918 | -12.143(5) | 1.74(1) | 120(2)        | 112.798                | -73.56(3)     | -73.601
4     | 0.32655 | -12.400(4) | 2.53(1) | 181(1)        | 177.222                | -74.92(2)     | -74.886
5     | 0.33451 | -12.487(4) | 3.84(1) | 283(1)        | 253.510                | -75.38(2)     | -75.825

In making these comparisons,
our default run length (10 blocks of 20000 sweeps each) should be borne in mind,
since this system can show sluggish behaviour.
The MD simulations of [Mossa et al (2002)](https://doi.org/10.1103/PhysRevE.65.041205) are reported to extend to several hundred nanoseconds
(of order 10<sup>7</sup> MD timesteps) at the lowest temperatures.

For comparison we provide a molecular dynamics code `md_nvt_poly_lj` for the same model.
The program takes the molecular mass _M_ to be unity.
[Mossa et al (2002)](https://doi.org/10.1103/PhysRevE.65.041205) ascribe a notional mass of 78u to each of the three LJ sites,
so _M_&asymp;3.9&times;10<sup>-25</sup>kg.
Combined with the above values of &epsilon; and &sigma;,
this gives a time scale (_M_/&epsilon;)<sup>1/2</sup>&sigma; &asymp; 3.22 ps.
The timestep of &delta;t=0.01 ps used by [Mossa et al (2002)](https://doi.org/10.1103/PhysRevE.65.041205)
corresponds to the default value in the program `dt=0.003` in these units.
By default, the program simulates the constant-_NVE_ ensemble,
but there is an option to simulate at constant _NVT_ by velocity randomization (Andersen thermostat).
If the latter option is selected,
the program will read configurations in the same format as `mc_nvt_poly_lj` (positions and quaternions only),
selecting random initial velocities and angular momenta,
which can be convenient.

By default the program calculates the inertia tensor from the LJ site bond vectors,
assuming equal masses.
For simplicity it is assumed that the bond vectors are defined such that
the principal axes of the inertia tensor coincide with
the xyz axes of the molecular coordinate system,
with the centre of mass at the origin;
it is always possible to arrange this.
In general,
the three principal moments of inertia will all be different,
so the molecule is an asymmetric top.
The MD algorithm for rotation is a symplectic one
in which a `kick` propagator advances the space-fixed angular momenta,
using the torque on each molecule,
and a succession of `drift` steps implement free rotation about each of the principal axes.
This is described in the text, section 3.3; see

* [A Dullweber, B Leimkuhler, R McLachlan, _J Chem Phys,_ __107,__ 5840 (1997)](https://doi.org/10.1063/1.474310),
* [TF Miller, M Eleftheriou, P Pattnaik, A Ndirango, D Newns, GJ Martyna, _J Chem Phys,_ __116,__ 8649 (2002)](https://doi.org/10.1063/1.1473654).

The results below are for test runs in both constant-_NVE_  and constant-_NVT_ ensembles,
at (approximately) the same state points as those given above.
All runs were 10&times;20000 steps in length and used program defaults,
except for `t_interval=1` and the specified temperature in the _NVT_ case.
For constant-_NVE_ runs we report RMS energy fluctuations,
and _T_ is the average translational temperature.

 &rho;   | _T_       | _E_        | _P_       | _E_(RMS)
 -----   | -----     | -----      | -----     | -----
 0.32655 | 0.5       | -12.984(5) |  1.81(1)  |
 0.32655 | 0.5082(4) | -12.9838   |  1.755(6) | 1.23&times;10<sup>-8</sup>
 0.32655 | 1.0       | -9.80(2)   |  5.87(4)  |
 0.32655 | 1.004(1)  | -9.8006    |  5.896(5) | 9.88&times;10<sup>-8</sup>
 0.32655 | 1.5       | -6.83(1)   |  9.35(3)  |
 0.32655 | 1.506(1)  | -6.8326    |  9.378(6) | 3.67&times;10<sup>-7</sup>
 0.32655 | 2.0       | -4.05(1)   | 12.42(4)  |
 0.32655 | 2.007(1)  | -4.0507    | 12.405(4) | 9.39&times;10<sup>-7</sup>

 &rho;   |  _T_       | _E_        | _P_      | _E_ (RMS)
 -----   | -----      | -----      | -----    | -----
 0.30533 |  0.6       | -11.613(5) | 0.45(2)  |
 0.30533 |  0.6013(8) | -11.6131   | 0.485(4) | 1.31&times;10<sup>-8</sup>
 0.31240 |  0.6       | -11.892(6) | 1.04(2)  |
 0.31240 |  0.6039(8) | -11.8923   | 1.058(5) | 1.52&times;10<sup>-8</sup>
 0.31918 |  0.6       | -12.147(4) | 1.75(1)  |
 0.31918 |  0.603(1)  | -12.1465   | 1.710(9) | 1.73&times;10<sup>-8</sup>
 0.32655 |  0.6       | -12.362(3) | 2.61(1)  |
 0.32655 |  0.604(2)  | -12.3616   | 2.58(1)  | 2.05&times;10<sup>-8</sup>
 0.33451 |  0.6       | -12.453(7) | 3.96(2)  |
 0.33451 |  0.612(1)  | -12.4532   | 3.87(1)  | 2.53&times;10<sup>-8</sup>
