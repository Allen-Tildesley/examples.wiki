## Polyatomic Lennard-Jones program
The program `mc_nvt_poly_lj.py` conducts Monte Carlo simulations of a system of rigid molecules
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
Apart from the temperatures
and much longer runs (10 blocks of 20000 steps each, the same as the Fortran tests),
default program parameters were used throughout.

Tests were performed at &rho;=0.32655 which is equivalent to &rho;<sub>4</sub>=1.108g cm<sup>-3</sup>
in [Mossa et al (2002)](https://doi.org/10.1103/PhysRevE.65.041205).
Comparisons of potential energy (_PE_=_E_-3 _T_ converted to kJ/mol with a factor 5.276)
were made with the fit given by eqn (23) of that paper.
Note that &epsilon;/k<sub>B</sub>&asymp;635 K.

_T_   | _E_        | _P_       | _T_ (K) | _PE_ (kJ/mol) | _PE_ (kJ/mol) eqn (23)
----- | -----      | -----     | -----   | -----         | -----
0.5   | -12.995(2) |  1.763(9) |  317    | -76.48(2)     | -76.945
1.0   | -9.813(15) |  5.86(4)  |  635    | -67.60(8)     | -67.634
1.5   | -6.87(1)   |  9.33(2)  |  952    | -59.99(5)     | -60.011
2.0   | -4.10(1)   | 12.30(3)  | 1270    | -53.29(5)     | -53.265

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
1     | 0.30533 | -11.617(7) | 0.47(2) | 22(2)         | 19.077                 | -70.79(4)     | -70.818
2     | 0.31240 | -11.927(4) | 1.00(2) | 63(2)         | 60.143                 | -72.42(2)     | -72.289
3     | 0.31918 | -12.16(1)  | 1.66(3) | 114(2)        | 112.798                | -73.65(5)     | -73.601
4     | 0.32655 | -12.393(6) | 2.52(2) | 181(2)        | 177.222                | -74.88(3)     | -74.886
5     | 0.33451 | -12.498(3) | 3.82(1) | 281(1)        | 253.510                | -75.44(2)     | -75.825

In making these comparisons,
our limited run length (10 blocks of 20000 sweeps each) should be borne in mind,
since this system can show sluggish behaviour.
The MD simulations of [Mossa et al (2002)](https://doi.org/10.1103/PhysRevE.65.041205) are reported to extend to several hundred nanoseconds
(of order 10<sup>7</sup> MD timesteps) at the lowest temperatures.
It should be noted that this Python code is quite slow compared to the simpler atomic LJ examples.

For comparison we provide a molecular dynamics code `md_nvt_poly_lj.py` for the same model.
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
the program will read configurations in the same format as `mc_nvt_poly_lj.py` (positions and quaternions only),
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
All runs were 10&times;5000 steps in length and used program defaults,
except for `t_interval=1` and the specified temperature in the _NVT_ case.
Because of the slow execution of the Python code,
these runs are significantly shorter than the comparable Fortran examples,
and very much shorter than the runs of [Mossa et al (2002)](https://doi.org/10.1103/PhysRevE.65.041205).
For constant-_NVE_ runs we report RMS energy fluctuations,
and _T_ is the average translational temperature.

 &rho;   | _T_       | _E_        | _P_       | _E_(RMS)
 -----   | -----     | -----      | -----     | -----
 0.32655 | 0.5       | -13.035(7) |  1.66(2)  |
 0.32655 | 0.5025(9) | -13.0355   |  1.606(9) | 1.14&times;10<sup>-8</sup>
 0.32655 | 1.0       | -9.74(1)   |  6.03(3)  |
 0.32655 | 1.013(1)  | -9.7372    |  5.975(7) | 1.01&times;10<sup>-7</sup>
 0.32655 | 1.5       | -6.81(1)   |  9.41(4)  |
 0.32655 | 1.508(1)  | -6.8136    |  9.407(5) | 3.64&times;10<sup>-7</sup>
 0.32655 | 2.0       | -4.16(3)   | 12.26(7)  |
 0.32655 | 1.986(2)  | -4.1570    | 12.291(8) | 9.04&times;10<sup>-7</sup>

 &rho;   |  _T_       | _E_        | _P_      | _E_ (RMS)
 -----   | -----      | -----      | -----    | -----
 0.30533 |  0.6       | -11.624(6) | 0.48(2)  |
 0.30533 |  0.6018(7) | -11.6239   | 0.453(6) | 1.33&times;10<sup>-8</sup>
 0.31240 |  0.6       | -11.902(9) | 1.13(2)  |
 0.31240 |  0.604(1)  | -11.9018   | 1.049(7) | 1.49&times;10<sup>-8</sup>
 0.31918 |  0.6       | -12.206(7) | 1.59(2)  |
 0.31918 |  0.596(1)  | -12.2065   | 1.63(1)  | 1.64&times;10<sup>-8</sup>
 0.32655 |  0.6       | -12.379(8) | 2.50(2)  |
 0.32655 |  0.599(1)  | -12.3793   | 2.58(1)  | 1.93&times;10<sup>-8</sup>
 0.33451 |  0.6       | -12.541(4) | 3.66(1)  |
 0.33451 |  0.601(1)  | -12.5411   | 3.70(1)  | 2.40&times;10<sup>-8</sup>
